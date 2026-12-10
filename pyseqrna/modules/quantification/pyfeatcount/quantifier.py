#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyFeatCountQuantifier`` Orchestrator and SLURM Array Worker Driver.

Coordinates configuration parsing (``pyfeatcount.ini``), annotation indexing, multi-process
or SLURM array BAM quantification, count matrix assembly, and ``Gene_Lengths.tsv`` /
``Quantification_Summary.tsv`` export.

:Created: May 20, 2021
:Updated: November 24, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

import argparse
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from datetime import datetime
import json
import multiprocessing
import os
from pathlib import Path
import shlex
import shutil
import sys
from typing import Any, Dict, List, Mapping, Optional, Tuple

import numpy as np
import pandas as pd

from ..base import BaseQuantifier, QuantificationError
from .annotation import (
    build_chrom_bin_index,
    clean_gene_id_str,
    merge_exons_1based,
    parse_annotation_features,
)
from .models import BIN_SIZE, SUMMARY_KEYS, OverlapMode
from .overlap_engine import (
    init_pyfeatcount_worker,
    quantify_bam_single_pass,
    quantify_sample_bam_worker,
)

pysam: Any = None
try:
    import pysam as _pysam  # type: ignore[import-not-found]

    pysam = _pysam
except ImportError:
    pass


def _is_mocked_callable(func: Any) -> bool:
    """Determine whether a callable has been replaced with a ``unittest.mock`` object."""
    return bool(hasattr(func, "_mock_name") or hasattr(func, "assert_called"))


class PyFeatCountQuantifier(BaseQuantifier):
    """
    Single-pass CIGAR-aware RNA-seq quantifier supporting ``Union``, ``IntersectionStrict``,
    and ``IntersectionNotEmpty`` modes, paired-end fragments, 3-state/``auto`` strandedness,
    and optional ``fractional`` or Expectation-Maximization (``em``) multi-mapper rescue.
    """

    def __init__(
        self,
        bam_dict: Mapping[str, Any],
        annotation_file: str,
        out_dir: str,
        overlap_mode: Optional[OverlapMode | str] = None,
        min_mapping_quality: Optional[int] = None,
        stranded: Optional[str] = None,
        multi_mapping_mode: Optional[str] = None,
        count_multi_mapping: Optional[bool] = None,
        min_overlap: Optional[int] = None,
        fraction_overlap: Optional[float] = None,
        feature_type: Optional[str] = None,
        filter_strategy: Optional[str] = None,
        config_file: Optional[str] = None,
        **kwargs: Any,
    ) -> None:
        """Initialize ``PyFeatCountQuantifier`` and build the 4,096 bp genomic bin index."""
        super().__init__(bam_dict, annotation_file, out_dir, **kwargs)

        config = (
            self.config_manager.read_tool_config("pyfeatcount.ini", config_file)
            if config_file
            else self.load_config("pyfeatcount.ini")
        )
        raw_section = (config.get("pyfeatcount") or {}) if config else {}
        section = {str(k).strip().lower(): str(v).strip() for k, v in raw_section.items()}

        self.overlap_mode = self._resolve_overlap_mode(overlap_mode, section.get("overlap_mode", "Union"))
        self.filter_strategy = (
            str(filter_strategy).strip().lower()
            if filter_strategy is not None
            else section.get("filter_strategy", "strict").lower()
        )
        self.feature_type = str(feature_type).strip() if feature_type is not None else section.get("feature_type", "exon")
        self.min_mapping_quality = (
            int(min_mapping_quality)
            if min_mapping_quality is not None
            else self._resolve_nonneg_int(section.get("min_mapping_quality"), default=10)
        )
        self.min_overlap = (
            max(1, int(min_overlap))
            if min_overlap is not None
            else self._resolve_positive_int(section.get("min_overlap", 1), default=1)
        )
        self.fraction_overlap = (
            float(fraction_overlap)
            if fraction_overlap is not None
            else self._resolve_float(section.get("fraction_overlap", 0.0), default=0.0)
        )

        if stranded is not None:
            self.stranded = self._normalize_stranded(stranded)
        elif "stranded" in section:
            self.stranded = self._normalize_stranded(section["stranded"])
        else:
            self.stranded = "auto"

        if multi_mapping_mode is not None:
            self.multi_mapping_mode = self._normalize_mm_mode(multi_mapping_mode)
        elif count_multi_mapping is not None:
            self.multi_mapping_mode = "all" if bool(count_multi_mapping) else "none"
        elif "multi_mapping_mode" in section:
            self.multi_mapping_mode = self._normalize_mm_mode(section["multi_mapping_mode"])
        elif "count_multi_mapping" in section:
            self.multi_mapping_mode = self._normalize_mm_mode(section["count_multi_mapping"])
        else:
            self.multi_mapping_mode = "none"
        self.count_multi_mapping: bool = self.multi_mapping_mode != "none"

        self.parallel_samples = self._resolve_parallel_samples(section.get("parallel_samples", "auto"))
        self.worker_output_dir = self.out_dir / "pyfeatcount_intermediates"

        self.genes: Dict[str, Dict[str, Any]] = {}
        self.transcripts: Dict[str, Dict[str, Any]] = {}
        self.gene_to_transcripts: Dict[str, List[str]] = defaultdict(list)
        self.transcript_to_exons: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
        self.gene_exons: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
        self.gene_exons_0based: Dict[str, List[Tuple[str, int, int, str]]] = {}
        self.gene_lengths: Dict[str, int] = {}
        self.chrom_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = {}
        self.chrom_alias: Dict[str, str] = {}
        self.sample_assignment_summaries: Dict[str, Dict[str, Any]] = {}

        if not self.dryrun or os.path.exists(self.annotation_file):
            self._parse_annotation_file()
            self._build_gene_exon_intervals()

        self.logger.info(
            "Initialized PyFeatCount quantifier (mode=%s, filter=%s, stranded=%s, mapq>=%d, multimap=%s, genes=%d)",
            self.overlap_mode.value,
            self.filter_strategy,
            self.stranded,
            self.min_mapping_quality,
            self.multi_mapping_mode,
            len(self.gene_exons_0based),
        )

    @staticmethod
    def _resolve_overlap_mode(explicit: Optional[OverlapMode | str], default_str: str) -> OverlapMode:
        """Resolve an ``OverlapMode`` enum or string name case-insensitively."""
        if isinstance(explicit, OverlapMode):
            return explicit
        raw = str(explicit if explicit is not None else default_str).strip()
        lookup = {
            "union": OverlapMode.UNION,
            "intersectionstrict": OverlapMode.INTERSECTION_STRICT,
            "intersection-strict": OverlapMode.INTERSECTION_STRICT,
            "intersection_strict": OverlapMode.INTERSECTION_STRICT,
            "strict": OverlapMode.INTERSECTION_STRICT,
            "intersectionnotempty": OverlapMode.INTERSECTION_NOT_EMPTY,
            "intersection-nonempty": OverlapMode.INTERSECTION_NOT_EMPTY,
            "intersection_nonempty": OverlapMode.INTERSECTION_NOT_EMPTY,
            "intersection_not_empty": OverlapMode.INTERSECTION_NOT_EMPTY,
            "nonempty": OverlapMode.INTERSECTION_NOT_EMPTY,
        }
        key = raw.lower()
        if key not in lookup:
            raise QuantificationError(
                f"Unsupported overlap_mode '{raw}'. Expected Union, IntersectionStrict, or IntersectionNotEmpty."
            )
        return lookup[key]

    @staticmethod
    def _normalize_stranded(value: str) -> str:
        """Normalize library strand specificity string to ``'no'``, ``'yes'``, ``'reverse'``, or ``'auto'``."""
        norm = str(value).strip().lower()
        aliases = {
            "no": "no",
            "unstranded": "no",
            "0": "no",
            "false": "no",
            "yes": "yes",
            "forward": "yes",
            "sense": "yes",
            "1": "yes",
            "true": "yes",
            "reverse": "reverse",
            "antisense": "reverse",
            "rf": "reverse",
            "2": "reverse",
            "auto": "auto",
        }
        if norm not in aliases:
            raise QuantificationError(f"Unsupported stranded mode '{value}'. Expected 'no', 'yes', 'reverse', or 'auto'.")
        return aliases[norm]

    @staticmethod
    def _normalize_mm_mode(value: str) -> str:
        """Normalize multi-mapping mode string to ``'none'``, ``'all'``, ``'fractional'``, or ``'em'``."""
        norm = str(value).strip().lower()
        aliases = {
            "none": "none",
            "unique": "none",
            "ignore": "none",
            "false": "none",
            "all": "all",
            "true": "all",
            "fractional": "fractional",
            "fraction": "fractional",
            "em": "em",
        }
        if norm not in aliases:
            raise QuantificationError(
                f"Unsupported multi_mapping_mode '{value}'. Expected 'none', 'all', 'fractional', or 'em'."
            )
        return aliases[norm]

    def _resolve_parallel_samples(self, value: Any) -> Optional[int]:
        """Resolve concurrent worker sample count (``None`` = automatic)."""
        if value is None:
            return None
        value_str = str(value).strip().lower()
        if value_str in {"", "auto", "none"}:
            return None
        try:
            return max(1, int(value_str))
        except ValueError:
            self.logger.warning("Invalid parallel_samples value '%s', using auto", value)
            return None

    @staticmethod
    def _resolve_positive_int(value: Any, default: int = 1) -> int:
        """Parse a positive integer (>= 1) with fallback."""
        try:
            return max(1, int(str(value).strip()))
        except (TypeError, ValueError):
            return default

    @staticmethod
    def _resolve_nonneg_int(value: Any, default: int = 0) -> int:
        """Parse a non-negative integer (>= 0) with fallback."""
        try:
            return max(0, int(str(value).strip()))
        except (TypeError, ValueError):
            return default

    @staticmethod
    def _resolve_float(value: Any, default: float = 0.0) -> float:
        """Parse a finite float with fallback."""
        try:
            val = float(str(value).strip())
            return val if np.isfinite(val) else default
        except (TypeError, ValueError):
            return default

    def check_tool_availability(self) -> bool:
        """Verify ``pysam`` is importable (allowing dry-run simulation without ``pysam``)."""
        if pysam is None:
            if self.dryrun:
                self.logger.warning("pysam not found; continuing PyFeatCount in dry-run simulation mode")
                return True
            self.logger.error("pysam is required for PyFeatCount quantifier")
            return False
        return True

    def _record_internal_operation(self, operation_type: str, details: str, sample_id: Optional[str] = None) -> None:
        """Record internal execution telemetry on ``DryRunManager`` when enabled."""
        if hasattr(self, "dry_run_manager") and self.dry_run_manager:
            record = {
                "operation": "pyfeatcount_internal",
                "operation_type": operation_type,
                "details": details,
                "stage": "pyfeatcount_quantification",
                "timestamp": self.dry_run_manager._get_timestamp(),
                "filter_strategy": self.filter_strategy,
                "overlap_mode": self.overlap_mode.value,
            }
            if sample_id:
                record["sample"] = sample_id
            self.dry_run_manager.executed_operations.append(record)

    def _parse_annotation_file(self) -> None:
        """Parse annotation features into gene and transcript structures."""
        self.logger.info("Parsing annotation file: %s", self.annotation_file)
        self._record_internal_operation("annotation_parsing", f"Parsing annotation file: {self.annotation_file}")
        (
            self.genes,
            self.transcripts,
            self.gene_to_transcripts,
            self.transcript_to_exons,
            interval_count,
        ) = parse_annotation_features(
            annotation_file=self.annotation_file,
            feature_type=self.feature_type,
            logger=self.logger,
        )
        self.logger.info(
            "Parsed %d genes, %d transcripts, %d %s intervals",
            len(self.genes),
            len(self.transcripts),
            interval_count,
            self.feature_type,
        )

    def _build_gene_exon_intervals(self) -> None:
        """Precompute merged exonic intervals, effective gene lengths, and 4,096 bp genomic bins."""
        self.gene_exons = defaultdict(list)
        self.gene_exons_0based = {}
        self.gene_lengths = {}

        for gene_id in self.genes:
            exons: List[Tuple[str, int, int, str]] = []
            for tid in self.gene_to_transcripts.get(gene_id, []):
                exons.extend(self.transcript_to_exons.get(tid, []))
            merged_1based = merge_exons_1based(exons)
            self.gene_exons[gene_id] = merged_1based

            clean_id = clean_gene_id_str(gene_id)
            merged_0based = [(chrom, s1 - 1, e1, strand) for chrom, s1, e1, strand in merged_1based if e1 >= s1]
            if clean_id in self.gene_exons_0based:
                combined_1based = merge_exons_1based(
                    [(c, s0 + 1, e0, st) for c, s0, e0, st in self.gene_exons_0based[clean_id]] + merged_1based
                )
                merged_0based = [(c, s1 - 1, e1, st) for c, s1, e1, st in combined_1based]
            self.gene_exons_0based[clean_id] = merged_0based
            self.gene_lengths[clean_id] = sum(e0 - s0 for _c, s0, e0, _st in merged_0based)

        self.chrom_bins, self.chrom_alias = build_chrom_bin_index(self.gene_exons_0based, bin_size=BIN_SIZE)

    def _process_sample_with_summary(self, sample_id: str, bam_file: str) -> Tuple[Dict[str, int], Dict[str, Any]]:
        """Quantify a single sample via single-pass BAM streaming and return ``(counts, summary_meta)``."""
        safe_sid = str(sample_id).replace("\n", " ").replace("\r", " ")
        safe_bam = str(bam_file).replace("\n", " ").replace("\r", " ")
        self.logger.info("Processing sample %s: %s", safe_sid, safe_bam)

        clean_gene_ids = sorted(self.gene_exons_0based.keys())
        gene_counts, summary_meta = quantify_bam_single_pass(
            bam_file=bam_file,
            gene_ids=clean_gene_ids,
            gene_lengths=self.gene_lengths,
            chrom_bins=self.chrom_bins,
            chrom_alias=self.chrom_alias,
            overlap_mode=self.overlap_mode.value,
            filter_strategy=self.filter_strategy,
            stranded=self.stranded,
            min_mapping_quality=self.min_mapping_quality,
            min_overlap=self.min_overlap,
            fraction_overlap=self.fraction_overlap,
            multi_mapping_mode=self.multi_mapping_mode,
        )

        if self.stranded == "auto":
            self.logger.info(
                "Sample %s auto-inferred strandedness='%s' (sense=%.1f%%, antisense=%.1f%%)",
                safe_sid,
                summary_meta.get("Inferred_Strand"),
                100.0 * float(summary_meta.get("Sense_Fraction", 0.5)),
                100.0 * float(summary_meta.get("Antisense_Fraction", 0.5)),
            )
        missing_ann = int(summary_meta.get("Annotation_Contigs_Missing_In_BAM", 0) or 0)
        unann_bam = int(summary_meta.get("BAM_Contigs_Unannotated", 0) or 0)
        if missing_ann > 0 or unann_bam > 0:
            self.logger.warning(
                "Sample %s partially overlapping assembly contigs: %d shared annotated contigs, "
                "%d annotation contigs absent from BAM @SQ, %d BAM @SQ contigs without annotated features",
                safe_sid,
                int(summary_meta.get("Shared_Contigs", 0) or 0),
                missing_ann,
                unann_bam,
            )
        return gene_counts, summary_meta

    def _process_sample(self, sample_id: str, bam_file: str) -> Dict[str, int]:
        """Quantify a single sample and return ``{gene_id: count}``."""
        gene_counts, summary_meta = self._process_sample_with_summary(sample_id, bam_file)
        self.sample_assignment_summaries[sample_id] = summary_meta
        return gene_counts

    def _write_sample_counts(
        self,
        sample_id: str,
        gene_counts: Dict[str, int],
        summary_meta: Optional[Dict[str, Any]] = None,
    ) -> Path:
        """Write one SLURM worker sample's counts and summary JSON."""
        self.worker_output_dir.mkdir(parents=True, exist_ok=True)
        output_file = self.worker_output_dir / f"{sample_id}_pyfeatcount_counts.tsv"
        with open(output_file, "w", encoding="utf-8") as handle:
            handle.write("Gene\tCount\n")
            for gene_id in sorted(gene_counts):
                handle.write(f"{clean_gene_id_str(gene_id)}\t{gene_counts[gene_id]}\n")
        if summary_meta is not None:
            meta_file = self.worker_output_dir / f"{sample_id}_pyfeatcount_summary.json"
            with open(meta_file, "w", encoding="utf-8") as mhandle:
                json.dump(summary_meta, mhandle, indent=2)
        return output_file

    def _read_sample_counts(self, sample_id: str) -> Tuple[Dict[str, int], Dict[str, Any]]:
        """Read one SLURM worker sample's counts and summary metadata."""
        output_file = self.worker_output_dir / f"{sample_id}_pyfeatcount_counts.tsv"
        if not output_file.exists():
            raise QuantificationError(f"Missing PyFeatCount worker output for {sample_id}: {output_file}")
        df = pd.read_csv(output_file, sep="\t")
        counts = dict(zip(df["Gene"].astype(str), df["Count"].astype(int)))
        meta_file = self.worker_output_dir / f"{sample_id}_pyfeatcount_summary.json"
        meta: Dict[str, Any] = {}
        if meta_file.exists():
            with open(meta_file, "r", encoding="utf-8") as mhandle:
                meta = json.load(mhandle)
        return counts, meta

    def _build_command(self, sample_id: str, bam_file: str) -> str:
        """Return descriptive command string for dry-run and execution logs."""
        return (
            f"pyseqrna pyfeatcount --mode {self.overlap_mode.value} "
            f"--stranded {self.stranded} --multimap-mode {self.multi_mapping_mode} "
            f"-a {self.annotation_file} -b {sample_id}={bam_file} -o {self.out_dir}"
        )

    def _build_worker_config(self) -> Path:
        """Serialize SLURM worker configuration JSON."""
        self.worker_output_dir.mkdir(parents=True, exist_ok=True)
        config_file = self.worker_output_dir / "pyfeatcount_worker_config.json"
        samples = {sample_id: self._extract_bam_path(sample_info) for sample_id, sample_info in self.bam_dict.items()}
        config = {
            "samples": samples,
            "annotation_file": self.annotation_file,
            "out_dir": str(self.out_dir),
            "worker_output_dir": str(self.worker_output_dir),
            "param_dir": self.param_dir,
            "overlap_mode": self.overlap_mode.value,
            "filter_strategy": self.filter_strategy,
            "stranded": self.stranded,
            "min_mapping_quality": self.min_mapping_quality,
            "min_overlap": self.min_overlap,
            "fraction_overlap": self.fraction_overlap,
            "multi_mapping_mode": self.multi_mapping_mode,
            "cpu_threads": 1,
            "memory": self.memory,
        }
        with open(config_file, "w", encoding="utf-8") as handle:
            json.dump(config, handle, indent=2)
        return config_file

    def _export_gene_lengths_and_summary(self) -> None:
        """Write ``Gene_Lengths.tsv`` and ``Quantification_Summary.tsv`` into ``self.out_dir``."""
        if self.gene_exons_0based:
            rows = []
            for gid in sorted(self.gene_exons_0based):
                intervals = self.gene_exons_0based[gid]
                rows.append(
                    {
                        "Gene": gid,
                        "Chr": intervals[0][0] if intervals else "",
                        "Strand": intervals[0][3] if intervals else ".",
                        "Exon_Count": len(intervals),
                        "Length": int(self.gene_lengths.get(gid, 0)),
                    }
                )
            pd.DataFrame(rows).to_csv(self.out_dir / "Gene_Lengths.tsv", sep="\t", index=False)

        if self.sample_assignment_summaries:
            summary_rows = []
            for sample_id in self.bam_dict:
                meta = self.sample_assignment_summaries.get(sample_id)
                if not meta:
                    continue
                summary_rows.append(
                    {
                        "Sample": sample_id,
                        **{k: int(meta.get(k, 0)) for k in SUMMARY_KEYS},
                        "Assigned_Pct": float(meta.get("Assigned_Pct", 0.0)),
                        "Inferred_Strand": str(meta.get("Inferred_Strand", self.stranded)),
                    }
                )
            if summary_rows:
                pd.DataFrame(summary_rows).to_csv(self.out_dir / "Quantification_Summary.tsv", sep="\t", index=False)

    def _parameter_snapshot(self, execution: str = "local") -> Dict[str, Any]:
        """Return structured parameter metadata for logs and checkpoints."""
        return {
            "overlap_mode": self.overlap_mode.value,
            "filter_strategy": self.filter_strategy,
            "feature_type": self.feature_type,
            "stranded": self.stranded,
            "min_mapping_quality": self.min_mapping_quality,
            "min_overlap": self.min_overlap,
            "fraction_overlap": self.fraction_overlap,
            "multi_mapping_mode": self.multi_mapping_mode,
            "total_genes": len(self.gene_exons_0based),
            "total_transcripts": len(self.transcripts),
            "execution": execution,
        }

    def _run_slurm_quantification(self) -> Dict[str, Any]:
        """Dispatch per-sample single-pass workers via SLURM job array and merge results."""
        wait_cfg = str((self.slurm_config or {}).get("wait_for_completion", "true")).strip().lower()
        if wait_cfg in {"0", "false", "no", "off"}:
            raise QuantificationError(
                "Non-blocking SLURM execution (wait_for_completion=false) is not supported for PyFeatCount "
                "because Raw_Counts.xlsx requires materialized per-sample count outputs."
            )
        self.slurm_config = {**(self.slurm_config or {}), "wait_for_completion": "true"}
        config_file = self._build_worker_config()
        commands = {
            sample_id: (
                f"{shlex.quote(sys.executable)} -m pyseqrna.modules.quantification.pyfeatcount "
                f"--worker {shlex.quote(str(config_file))} {shlex.quote(str(sample_id))}"
            )
            for sample_id in self.bam_dict
        }
        job_ids = self.execute_command(commands, str(self.out_dir), "pyfeatcount")
        if self.slurm and job_ids:
            self.job_id = ",".join(str(jid) for jid in job_ids.values() if jid)
            raise QuantificationError(
                f"PyFeatCount SLURM array returned pending job IDs ({self.job_id}) before worker outputs materialized."
            )
        missing_samples = [
            str(sid) for sid in self.bam_dict if not (self.worker_output_dir / f"{sid}_pyfeatcount_counts.tsv").exists()
        ]
        if missing_samples:
            raise QuantificationError(
                f"PyFeatCount SLURM workers finished without output files for sample(s): {', '.join(missing_samples)}"
            )

        all_counts: Dict[str, Dict[str, int]] = {}
        results: Dict[str, Dict[str, Any]] = {}
        for sample_id in self.bam_dict:
            gene_counts, meta = self._read_sample_counts(sample_id)
            all_counts[sample_id] = gene_counts
            self.sample_assignment_summaries[sample_id] = meta
            results[sample_id] = {
                "total_genes": len(gene_counts),
                "genes_with_reads": sum(1 for count in gene_counts.values() if count > 0),
                "total_reads_counted": sum(gene_counts.values()),
                **meta,
            }

        count_matrix_file = self.out_dir / "pyfeatcount_count_matrix.txt"
        self._write_count_matrix(count_matrix_file, all_counts)
        self._export_gene_lengths_and_summary()
        summary_stats = self._calculate_summary_statistics(all_counts)
        shutil.rmtree(self.worker_output_dir, ignore_errors=True)

        return {
            "method": f"PyFeatCount_{self.overlap_mode.value}",
            "filter_strategy": self.filter_strategy,
            "samples": results,
            "count_matrix_file": str(count_matrix_file),
            "summary_statistics": summary_stats,
            "parameters": self._parameter_snapshot(execution="slurm_array"),
        }

    def run(self) -> pd.DataFrame:
        """Execute ``PyFeatCount`` quantification and write ``Raw_Counts.xlsx`` + QC tables."""
        try:
            if not self.check_tool_availability():
                raise QuantificationError("pyfeatcount is not available (pysam required)")

            if not self.dryrun:
                self.file_manager.create_subdirectory(str(self.out_dir), dry_run=False, preserve_existing=True)
                log_file = self.out_dir / "pyfeatcount_quantification.log"
                self._create_quantification_log(log_file)

                quantification_result = self._run_slurm_quantification() if self.slurm else self.quantify()
                count_matrix_file = quantification_result["count_matrix_file"]
                if not os.path.exists(count_matrix_file):
                    raise QuantificationError("Count matrix file was not created")

                count_df = pd.read_csv(count_matrix_file, sep="\t", index_col=None)
                count_df.attrs["filter_strategy"] = self.filter_strategy
                count_df.attrs["overlap_mode"] = self.overlap_mode.value

                output_excel = self.out_dir / "Raw_Counts.xlsx"
                count_df.to_excel(str(output_excel), index=False)
                os.remove(count_matrix_file)

                self._update_quantification_log(log_file, quantification_result)
                return count_df

            sample_names = ["Gene"] + list(self.bam_dict.keys())
            mock_df = pd.DataFrame(
                [["gene1"] + [100] * len(self.bam_dict), ["gene2"] + [200] * len(self.bam_dict)],
                columns=sample_names,
            )
            mock_df.attrs["filter_strategy"] = self.filter_strategy
            return mock_df

        except QuantificationError:
            raise
        except Exception as exc:
            raise QuantificationError(f"pyfeatcount quantification failed: {exc}") from exc

    def _create_quantification_log(self, log_file: Path) -> None:
        """Write header section of ``pyfeatcount_quantification.log``."""
        with open(log_file, "w", encoding="utf-8") as f:
            f.write("=" * 80 + "\nPYFEATCOUNT QUANTIFICATION LOG\n" + "=" * 80 + "\n")
            f.write(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"Mode: {self.overlap_mode.value}\n")
            f.write(f"Strandedness: {self.stranded}\n")
            f.write(f"Multi-mapping Mode: {self.multi_mapping_mode}\n")
            f.write(f"Annotation File: {self.annotation_file}\n")
            f.write(f"Total Samples: {len(self.bam_dict)}\n")
            f.write(f"Total Genes: {len(self.gene_exons_0based)}\n" + "-" * 80 + "\n")

    def _update_quantification_log(self, log_file: Path, quantification_result: Dict[str, Any]) -> None:
        """Append per-sample assignment breakdown and summary statistics to the quantification log."""
        with open(log_file, "a", encoding="utf-8") as f:
            f.write(f"\nCompleted: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            for sample_id, stats in quantification_result["samples"].items():
                f.write(
                    f"  {sample_id}: assigned={stats['total_reads_counted']} "
                    f"({stats.get('Assigned_Pct', 0.0)}%), expressed_genes={stats['genes_with_reads']}\n"
                )
            f.write("=" * 80 + "\n")

    def quantify(self) -> Dict[str, Any]:
        """Quantify all sample BAMs sequentially or in parallel across ``ProcessPoolExecutor`` workers."""
        results: Dict[str, Dict[str, Any]] = {}
        all_counts: Dict[str, Dict[str, int]] = {}
        sample_items = list(self.bam_dict.items())
        resolved_threads = max(1, int(self.cpu_threads or 1))
        auto_workers = min(len(sample_items), resolved_threads, 32)
        max_workers = self.parallel_samples or auto_workers
        max_workers = max(1, min(max_workers, len(sample_items))) if sample_items else 1

        use_multiprocess = max_workers > 1 and not _is_mocked_callable(self._process_sample)

        if use_multiprocess:
            clean_gene_ids = sorted(self.gene_exons_0based.keys())
            sample_bam_pairs = [(sid, self._extract_bam_path(sinfo)) for sid, sinfo in sample_items]
            init_args = (
                clean_gene_ids,
                dict(self.gene_lengths),
                dict(self.chrom_bins),
                dict(self.chrom_alias),
                self.overlap_mode.value,
                self.filter_strategy,
                self.stranded,
                self.min_mapping_quality,
                self.min_overlap,
                self.fraction_overlap,
                self.multi_mapping_mode,
            )
            raw_summaries: Dict[str, Dict[str, Any]] = {}
            try:
                mp_ctx = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(
                    max_workers=max_workers,
                    mp_context=mp_ctx,
                    initializer=init_pyfeatcount_worker,
                    initargs=init_args,
                ) as executor:
                    future_to_sample = {
                        executor.submit(quantify_sample_bam_worker, sid, bpath): sid for sid, bpath in sample_bam_pairs
                    }
                    for future in as_completed(future_to_sample):
                        sid = future_to_sample[future]
                        try:
                            _s, gene_counts, meta = future.result()
                            all_counts[sid] = gene_counts
                            raw_summaries[sid] = meta
                        except BrokenProcessPool:
                            raise
                        except Exception as exc:
                            raise QuantificationError(f"Failed to process sample {sid}: {exc}") from exc
            except (PermissionError, OSError, RuntimeError, BrokenProcessPool) as exc:
                self.logger.warning("ProcessPoolExecutor unavailable (%s); falling back to ThreadPoolExecutor", exc)
                with ThreadPoolExecutor(max_workers=max_workers) as executor:
                    future_to_sample = {
                        executor.submit(self._process_sample_with_summary, sid, bpath): sid for sid, bpath in sample_bam_pairs
                    }
                    for future in as_completed(future_to_sample):
                        sid = future_to_sample[future]
                        gene_counts, meta = future.result()
                        all_counts[sid] = gene_counts
                        raw_summaries[sid] = meta

            ordered_counts: Dict[str, Dict[str, int]] = {}
            for sid, _sinfo in sample_items:
                gc = all_counts[sid]
                meta = raw_summaries.get(sid, {})
                ordered_counts[sid] = gc
                self.sample_assignment_summaries[sid] = meta
                results[sid] = {
                    "total_genes": len(gc),
                    "genes_with_reads": sum(1 for c in gc.values() if c > 0),
                    "total_reads_counted": sum(gc.values()),
                    **meta,
                }
            all_counts = ordered_counts
        else:
            for sid, sinfo in sample_items:
                bam_file = self._extract_bam_path(sinfo)
                gc, meta = self._process_sample_with_summary(sid, bam_file)
                all_counts[sid] = gc
                self.sample_assignment_summaries[sid] = meta
                results[sid] = {
                    "total_genes": len(gc),
                    "genes_with_reads": sum(1 for c in gc.values() if c > 0),
                    "total_reads_counted": sum(gc.values()),
                    **meta,
                }

        count_matrix_file = self.out_dir / "pyfeatcount_count_matrix.txt"
        self._write_count_matrix(count_matrix_file, all_counts)
        self._export_gene_lengths_and_summary()
        summary_stats = self._calculate_summary_statistics(all_counts)

        return {
            "method": f"PyFeatCount_{self.overlap_mode.value}",
            "filter_strategy": self.filter_strategy,
            "samples": results,
            "count_matrix_file": str(count_matrix_file),
            "summary_statistics": summary_stats,
            "parameters": self._parameter_snapshot(execution="local_parallel" if use_multiprocess else "local_sequential"),
        }

    def _write_count_matrix(self, output_file: Path, all_counts: Dict[str, Dict[str, int]]) -> None:
        """Write combined ``Gene x Sample`` count matrix TSV."""
        sample_ids = list(self.bam_dict.keys())
        all_gene_ids = sorted({gid for counts in all_counts.values() for gid in counts}) if all_counts else []
        with open(output_file, "w", encoding="utf-8") as f:
            f.write("Gene\t" + "\t".join(sample_ids) + "\n")
            for gid in all_gene_ids:
                row = [str(all_counts.get(sid, {}).get(gid, 0)) for sid in sample_ids]
                f.write(f"{clean_gene_id_str(gid)}\t" + "\t".join(row) + "\n")

    @staticmethod
    def _calculate_summary_statistics(all_counts: Dict[str, Dict[str, int]]) -> Dict[str, Any]:
        """Compute fast vectorized summary statistics across all quantified samples."""
        if not all_counts:
            return {}
        df = pd.DataFrame(all_counts).fillna(0)
        if df.empty:
            return {}
        gene_totals = df.sum(axis=1)
        sample_totals = df.sum(axis=0)
        n_genes = len(df)
        n_zero = int((gene_totals == 0).sum())
        return {
            "total_samples": int(df.shape[1]),
            "total_genes": int(n_genes),
            "mean_reads_per_sample": float(sample_totals.mean()),
            "mean_reads_per_gene": float(gene_totals.mean()),
            "genes_with_zero_counts": n_zero,
            "percentage_genes_detected": (100.0 * (n_genes - n_zero) / n_genes) if n_genes > 0 else 0.0,
        }


def run_slurm_worker(config_file: str, sample_id: str) -> None:
    """Execute one SLURM array sample task and serialize counts + summary stats."""
    with open(config_file, "r", encoding="utf-8") as handle:
        config = json.load(handle)

    bam_file = config["samples"][sample_id]
    out_dir = Path(config["out_dir"])
    worker_output_dir = Path(config.get("worker_output_dir", out_dir / "pyfeatcount_intermediates"))
    quantifier = PyFeatCountQuantifier(
        bam_dict={sample_id: bam_file},
        annotation_file=config["annotation_file"],
        out_dir=str(out_dir),
        param_dir=config.get("param_dir"),
        overlap_mode=OverlapMode(config.get("overlap_mode", OverlapMode.UNION.value)),
        min_mapping_quality=int(config.get("min_mapping_quality", 10)),
        stranded=config.get("stranded", "no"),
        min_overlap=int(config.get("min_overlap", 1)),
        fraction_overlap=float(config.get("fraction_overlap", 0.0)),
        multi_mapping_mode=config.get("multi_mapping_mode", "none"),
        filter_strategy=config.get("filter_strategy", "strict"),
        slurm=False,
        dryrun=False,
        cpu_threads=int(config.get("cpu_threads", 1)),
        memory=config.get("memory"),
    )
    quantifier.worker_output_dir = worker_output_dir
    gene_counts, summary_meta = quantifier._process_sample_with_summary(sample_id, bam_file)
    quantifier._write_sample_counts(sample_id, gene_counts, summary_meta)


def main() -> int:
    """Command-line worker entry point for SLURM array tasks."""
    parser = argparse.ArgumentParser(description="Internal PySeqRNA PyFeatCount SLURM worker")
    parser.add_argument("--worker", nargs=2, metavar=("CONFIG", "SAMPLE_ID"))
    args = parser.parse_args()
    if not args.worker:
        parser.error("This module is intended for internal --worker execution")
    run_slurm_worker(args.worker[0], args.worker[1])
    return 0


__author__ = "Naveen Duhan"
