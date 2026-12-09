#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMGAnalyzer`` Orchestrator Module.

Coordinates single-pass primary + secondary BAM counting, support-gated inverted-index
subgroup collapsing, paralog/cis-overlap structural classification, spliced FASTA/BED
sequence rescue, and QC visualization for Multimapped Gene Groups (MMGs).

:Created: May 20, 2021
:Updated: November 26, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from concurrent.futures.process import BrokenProcessPool
from datetime import datetime
import json
import logging
import multiprocessing
import os
from pathlib import Path
import pickle
from typing import Any, Dict, List, Mapping, Optional, Tuple, Union

import numpy as np
import pandas as pd

from ...utils.command_executor import CommandExecutor
from ...utils.file_manager import FileManager
from ...utils.resource_manager import ResourceManager
from ...utils.slurm_worker import run_python_slurm_tasks
from .annotation_bins import (
    genes_overlapping_read_binned,
    load_mmg_gene_intervals,
    read_reference_blocks_standalone,
)
from .bam_counter import (
    count_mmg_for_bam,
    count_mmg_sample_worker,
    init_mmg_worker,
    is_mocked_callable,
)
from .collapsing import (
    collapse_mmg_subgroups,
    filter_mmg_by_sample_support,
    format_group_key,
    normalize_group_key,
)
from .exceptions import PyMMGError
from .plots import create_mmg_visualizations
from .sequences import classify_mmg_locus_structure, export_mmg_sequences_and_metadata


def _slurm_count_mmg_sample_worker(
    sample_name: str,
    bam_file: str,
    gene_bins_pickle_path: str,
    bin_size: int,
    min_overlap: int,
    fraction_overlap: float,
    include_ambiguous_unique: bool,
    stranded: str,
) -> Tuple[str, Counter, Dict[str, int]]:
    """Top-level SLURM array worker counting multimapped gene groups for one sample BAM."""
    with open(gene_bins_pickle_path, "rb") as handle:
        gene_bins = pickle.load(handle)
    return count_mmg_for_bam(
        sample_name=sample_name,
        bam_file=bam_file,
        gene_bins=gene_bins,
        bin_size=bin_size,
        min_overlap=min_overlap,
        fraction_overlap=fraction_overlap,
        include_ambiguous_unique=include_ambiguous_unique,
        stranded=stranded,
    )


class PyMMGAnalyzer:
    """
    Pure-Python Multimapped Gene Group (MMG) paralog/homeolog quantifier and sequence exporter.
    """

    def __init__(
        self,
        bam_files: Mapping[str, Any],
        gff_file: str,
        out_dir: str = ".",
        feature: str = "exon",
        min_count: int = 100,
        percent_sample: float = 0.5,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[Any] = None,
        **kwargs: Any,
    ) -> None:
        """Initialize ``PyMMGAnalyzer`` with BAM inputs, annotation path, and filtering thresholds."""
        if logger is None:
            logging.basicConfig(level=logging.INFO)
            self.logger = logging.getLogger(__name__)
        else:
            self.logger = logger

        self.bam_files: Dict[str, str] = self._normalize_bam_files(bam_files)
        self.gff_file = gff_file
        self.reference_genome: Optional[str] = kwargs.get("reference_genome")
        self.out_dir = Path(out_dir)
        self.feature = str(feature or "exon").strip()
        self.min_count = int(min_count)
        self.percent_sample = float(percent_sample)
        self.dryrun = dryrun
        self.dry_run_manager = dry_run_manager
        self.slurm = bool(kwargs.get("slurm", False))
        self.slurm_config: Dict[str, str] = dict(kwargs.get("slurm_config") or {})
        self.cpu_threads = int(kwargs.get("cpu_threads", kwargs.get("threads", 1)) or 1)
        max_worker_cap = int(kwargs.get("max_workers", 32) or 32)
        self.max_workers = min(max(1, len(self.bam_files)), max(1, self.cpu_threads), max(1, max_worker_cap))
        self.bin_size = int(kwargs.get("bin_size", 4096) or 4096)
        self.min_overlap = max(1, int(kwargs.get("min_overlap", 1) or 1))
        self.fraction_overlap = max(0.0, min(1.0, float(kwargs.get("fraction_overlap", 0.0) or 0.0)))
        self.include_ambiguous_unique = bool(kwargs.get("include_ambiguous_unique", True))
        self.collapse_contained_groups = bool(kwargs.get("collapse_contained_groups", True))

        raw_stranded = str(kwargs.get("stranded", "no") or "no").strip().lower()
        strand_aliases = {
            "0": "no",
            "false": "no",
            "unstranded": "no",
            "no": "no",
            "1": "yes",
            "true": "yes",
            "forward": "yes",
            "stranded": "yes",
            "yes": "yes",
            "2": "reverse",
            "reversely_stranded": "reverse",
            "reverse": "reverse",
        }
        self.stranded = strand_aliases.get(raw_stranded, "no")
        self.export_fasta = bool(kwargs.get("export_fasta", True))
        self.group_delimiter = str(kwargs.get("group_delimiter", ";") or ";")
        self.kwargs = kwargs

        self.file_manager = FileManager(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)
        self.command_executor = CommandExecutor(logger=self.logger)

        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)

        self.results: Dict[str, Any] = {}
        self.gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = {}
        self.gene_loci: Dict[str, Tuple[str, int, int, str]] = {}
        self.gene_exons: Dict[str, List[Tuple[str, int, int, str]]] = {}
        self.sample_summaries: Dict[str, Dict[str, int]] = {}
        self.metadata_df: pd.DataFrame = pd.DataFrame()
        self.sequence_files: Dict[str, str] = {}

        self.logger.info(
            "PyMMG analyzer initialized (bams=%d, workers=%d, feature=%s, stranded=%s, collapse=%s)",
            len(self.bam_files),
            self.max_workers,
            self.feature,
            self.stranded,
            self.collapse_contained_groups,
        )

    @staticmethod
    def _normalize_bam_files(bam_files: Mapping[str, Any]) -> Dict[str, str]:
        """Normalize sample-to-BAM mappings (str, Path, list/tuple, or dict with ``'bam'``) into ``Dict[str, str]``."""
        normalized: Dict[str, str] = {}
        for sample_id, entry in (bam_files or {}).items():
            if isinstance(entry, Mapping):
                bam_val = entry.get("bam") or entry.get("prepared_bam")
                if bam_val:
                    normalized[str(sample_id)] = str(bam_val)
                    continue
                raise PyMMGError(f"Could not extract BAM path for sample '{sample_id}' from {entry!r}")
            if isinstance(entry, (list, tuple)):
                seq_items = list(entry)
                bam_found: Optional[str] = None
                for item in reversed(seq_items):
                    if isinstance(item, str) and item.endswith(".bam"):
                        bam_found = item
                        break
                if bam_found is None and seq_items:
                    bam_found = str(seq_items[2] if len(seq_items) > 2 else seq_items[-1])
                if bam_found:
                    normalized[str(sample_id)] = bam_found
                    continue
                raise PyMMGError(f"Could not extract BAM path for sample '{sample_id}' from {entry!r}")
            if isinstance(entry, (str, Path)) and str(entry):
                normalized[str(sample_id)] = str(entry)
                continue
            raise PyMMGError(f"Invalid BAM entry for sample '{sample_id}': {entry!r}")
        return normalized

    def _create_mmg_log(self, log_file: Path) -> None:
        """Write execution header to ``pymmg_analysis.log``."""
        with open(log_file, "w", encoding="utf-8") as handle:
            handle.write("=" * 80 + "\nPYMMG MULTIMAPPED GROUPS ANALYSIS LOG\n" + "=" * 80 + "\n")
            handle.write(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            handle.write(f"Annotation: {self.gff_file}\n")
            handle.write(f"Reference Genome: {self.reference_genome or 'Not provided'}\n")
            handle.write(f"Feature Mode: {self.feature} | Strandedness: {self.stranded}\n")
            handle.write(f"Min Count: {self.min_count} | Percent Sample: {self.percent_sample}\n")
            handle.write("-" * 80 + "\n")

    def _update_mmg_log(self, log_file: Path, result_data: Dict[str, Any]) -> None:
        """Append completion summary to ``pymmg_analysis.log``."""
        with open(log_file, "a", encoding="utf-8") as handle:
            handle.write("-" * 80 + "\n")
            handle.write(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            handle.write(f"Total Multimapped Groups: {result_data.get('total_groups', 0)}\n")
            handle.write(f"Total Samples: {result_data.get('total_samples', 0)}\n")
            handle.write("=" * 80 + "\n")

    def _load_gene_intervals(self) -> Dict[str, Dict[int, List[Tuple[int, int, str, str]]]]:
        """Load gene loci and merged exon intervals into 4,096 bp sorted genomic bins."""
        if self.gene_bins:
            return self.gene_bins
        self.gene_bins, self.gene_loci, self.gene_exons = load_mmg_gene_intervals(
            gff_file=self.gff_file,
            feature=self.feature,
            bin_size=self.bin_size,
            logger=self.logger,
        )
        return self.gene_bins

    def _read_reference_blocks(self, read: Any) -> List[Tuple[int, int]]:
        """Return aligned 0-based half-open reference blocks for ``read``."""
        return read_reference_blocks_standalone(read)

    def _genes_overlapping_read(self, read: Any) -> Dict[str, int]:
        """Return ``{gene_id: overlap_bp}`` for features overlapped by ``read``."""
        return genes_overlapping_read_binned(
            read=read,
            gene_bins=self.gene_bins,
            bin_size=self.bin_size,
            min_overlap=self.min_overlap,
            fraction_overlap=self.fraction_overlap,
            stranded=self.stranded,
        )

    def _normalize_group_key(self, key: Union[Tuple[str, ...], str]) -> Tuple[str, ...]:
        """Normalize a group tuple or delimiter-joined string into a sorted ``Tuple[str, ...]``."""
        return normalize_group_key(key, delimiter=self.group_delimiter)

    def _format_group_key(self, group: Tuple[str, ...]) -> str:
        """Serialize a canonical sorted gene-ID tuple with ``self.group_delimiter``."""
        return format_group_key(group, delimiter=self.group_delimiter)

    def _count_sample_groups(self, sample_name: str, bam_file: str) -> Tuple[str, Counter, Dict[str, int]]:
        """Count multimapped gene groups for one sample BAM file."""
        return count_mmg_for_bam(
            sample_name=sample_name,
            bam_file=bam_file,
            gene_bins=self.gene_bins,
            bin_size=self.bin_size,
            min_overlap=self.min_overlap,
            fraction_overlap=self.fraction_overlap,
            include_ambiguous_unique=self.include_ambiguous_unique,
            stranded=self.stranded,
        )

    def _collapse_groups(self, group_counts_by_sample: Dict[str, Counter]) -> Dict[str, Counter]:
        """Collapse nested subgroups into supported parent groups via an inverted index."""
        return collapse_mmg_subgroups(
            group_counts_by_sample=group_counts_by_sample,
            collapse_enabled=self.collapse_contained_groups,
            min_count=self.min_count,
            percent_sample=self.percent_sample,
            delimiter=self.group_delimiter,
            logger=self.logger,
        )

    def _filter_genes(self, mmg_df: pd.DataFrame) -> pd.DataFrame:
        """Filter MMG rows by ``min_count`` and ``percent_sample`` and assign ``MMG_k`` IDs."""
        return filter_mmg_by_sample_support(
            mmg_df=mmg_df,
            min_count=self.min_count,
            percent_sample=self.percent_sample,
            delimiter=self.group_delimiter,
            logger=self.logger,
        )

    def _classify_mmg_locus_structure(self, genes: Tuple[str, ...], tandem_window_bp: int = 100_000) -> Tuple[str, str]:
        """Classify an MMG into ``cis_overlap``, ``tandem_paralog``, or ``trans_paralog``."""
        return classify_mmg_locus_structure(genes, self.gene_loci, tandem_window_bp=tandem_window_bp)

    def _export_mmg_sequences_and_metadata(self, results_df: pd.DataFrame) -> List[str]:
        """Export MMG structural metadata TSV and spliced transcript/footprint FASTA/BED files."""
        self.metadata_df, self.sequence_files, created = export_mmg_sequences_and_metadata(
            results_df=results_df,
            out_dir=self.out_dir,
            gene_loci=self.gene_loci,
            gene_exons=self.gene_exons,
            bam_files=self.bam_files,
            reference_genome=self.reference_genome,
            export_fasta=self.export_fasta,
            include_ambiguous_unique=self.include_ambiguous_unique,
            max_workers=self.max_workers,
            group_delimiter=self.group_delimiter,
            dryrun=self.dryrun,
            logger=self.logger,
        )
        return created

    def _create_visualizations(self, results_df: pd.DataFrame) -> List[str]:
        """Generate 4-panel PNG and PDF diagnostic plots for filtered MMGs."""
        return create_mmg_visualizations(results_df=results_df, out_dir=self.out_dir, logger=self.logger)

    def _count_samples_on_slurm(self) -> Tuple[Dict[str, Counter], Dict[str, Dict[str, int]]]:
        """Dispatch per-sample MMG BAM counting across SLURM compute nodes (1 sample per array task)."""
        bins_cache = self.out_dir / f".pymmg_gene_bins_{os.getpid()}.pkl"
        tmp_bins = self.out_dir / f".pymmg_gene_bins_{os.getpid()}.pkl.tmp"
        try:
            with open(tmp_bins, "wb") as handle:
                pickle.dump(self.gene_bins, handle, protocol=pickle.HIGHEST_PROTOCOL)
            os.replace(tmp_bins, bins_cache)

            tasks = {
                sample: (
                    _slurm_count_mmg_sample_worker,
                    (
                        sample,
                        bam_file,
                        str(bins_cache),
                        self.bin_size,
                        self.min_overlap,
                        self.fraction_overlap,
                        self.include_ambiguous_unique,
                        self.stranded,
                    ),
                    {},
                )
                for sample, bam_file in self.bam_files.items()
            }
            worker_results = run_python_slurm_tasks(
                tasks=tasks,
                outdir=self.out_dir,
                tool_name="pymmg",
                slurm_config=self.slurm_config,
                command_executor=self.command_executor,
                logger=self.logger,
                dry_run_manager=self.dry_run_manager,
                job_name="pymmg",
            )
            group_counts_map: Dict[str, Counter] = {}
            summaries_map: Dict[str, Dict[str, int]] = {}
            for sample in self.bam_files:
                if sample in worker_results:
                    sample_name, group_counts, sample_summary = worker_results[sample]
                    group_counts_map[sample_name] = group_counts
                    summaries_map[sample_name] = sample_summary
            return group_counts_map, summaries_map
        finally:
            for path in (bins_cache, tmp_bins):
                try:
                    if path.exists():
                        path.unlink()
                except OSError:
                    pass

    def analyze_multimapped_groups(self) -> pd.DataFrame:
        """Run BAM MMG counting (SLURM array, parallel local, or sequential), subgroup collapsing, and filtering."""
        try:
            log_file = self.out_dir / "pymmg_analysis.log"
            if not self.dryrun:
                self._create_mmg_log(log_file)
            else:
                if self.slurm and self.dry_run_manager is not None:
                    self.dry_run_manager.simulate_command_execution(
                        stage_name="pymmg",
                        commands={s: f"python -m pyseqrna.utils.slurm_worker [pymmg:{s}]" for s in self.bam_files},
                        execution_type="slurm",
                    )
                self.logger.info("DRYRUN: Would count multimapped groups directly from BAM files")
                return pd.DataFrame()

            self._load_gene_intervals()
            if not self.gene_bins:
                return pd.DataFrame()

            sample_group_counts: Dict[str, Counter] = {}
            self.sample_summaries = {}

            not_mocked = not is_mocked_callable(self._count_sample_groups) and not is_mocked_callable(
                self._genes_overlapping_read
            )
            if self.slurm and self.bam_files and not_mocked:
                self.logger.info(
                    "Submitting PyMMG per-sample BAM counting across SLURM (%d sample task(s))",
                    len(self.bam_files),
                )
                sample_group_counts, self.sample_summaries = self._count_samples_on_slurm()
            elif self.max_workers > 1 and not_mocked:
                init_args = (
                    self.gene_bins,
                    self.bin_size,
                    self.min_overlap,
                    self.fraction_overlap,
                    self.include_ambiguous_unique,
                    self.stranded,
                )
                raw_summaries: Dict[str, Dict[str, int]] = {}
                try:
                    mp_ctx = multiprocessing.get_context("spawn")
                    with ProcessPoolExecutor(
                        max_workers=self.max_workers,
                        mp_context=mp_ctx,
                        initializer=init_mmg_worker,
                        initargs=init_args,
                    ) as executor:
                        future_to_sample = {
                            executor.submit(count_mmg_sample_worker, sample, bam_file): sample
                            for sample, bam_file in self.bam_files.items()
                        }
                        for future in as_completed(future_to_sample):
                            sample = future_to_sample[future]
                            try:
                                sample_name, group_counts, sample_summary = future.result()
                                sample_group_counts[sample_name] = group_counts
                                raw_summaries[sample_name] = sample_summary
                            except BrokenProcessPool:
                                raise
                            except Exception as exc:
                                self.logger.error("Failed to count MMGs for %s: %s", sample, exc)
                except (PermissionError, OSError, RuntimeError, BrokenProcessPool) as exc:
                    self.logger.warning("ProcessPoolExecutor unavailable (%s); falling back to ThreadPoolExecutor", exc)
                    with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
                        future_to_sample = {
                            executor.submit(self._count_sample_groups, sample, bam_file): sample
                            for sample, bam_file in self.bam_files.items()
                        }
                        for future in as_completed(future_to_sample):
                            sample = future_to_sample[future]
                            sample_name, group_counts, sample_summary = future.result()
                            sample_group_counts[sample_name] = group_counts
                            raw_summaries[sample_name] = sample_summary

                self.sample_summaries = {s: raw_summaries[s] for s in self.bam_files if s in raw_summaries}
            else:
                for sample, bam_file in self.bam_files.items():
                    sample_name, group_counts, sample_summary = self._count_sample_groups(sample, bam_file)
                    sample_group_counts[sample_name] = group_counts
                    self.sample_summaries[sample_name] = sample_summary

            sample_group_counts = self._collapse_groups(sample_group_counts)
            all_groups = sorted({group for counts in sample_group_counts.values() for group in counts})
            if not all_groups:
                return pd.DataFrame()

            sample_names = list(self.bam_files.keys())
            rows = [
                [self._format_group_key(group)]
                + [int(sample_group_counts.get(sample, Counter()).get(group, 0)) for sample in sample_names]
                for group in all_groups
            ]
            df_filtered = self._filter_genes(pd.DataFrame(rows, columns=["Gene"] + sample_names))
            if df_filtered.empty:
                return pd.DataFrame()

            self._update_mmg_log(
                log_file,
                {"total_groups": len(df_filtered), "total_samples": len(self.bam_files), "output_files": 1},
            )
            return df_filtered
        except PyMMGError:
            raise
        except Exception as exc:
            raise PyMMGError(f"PyMMG analysis failed: {exc}") from exc

    def run(self, save_results: bool = True) -> Dict[str, Any]:
        """Execute full ``PyMMG`` pipeline including counts, metadata, FASTA/BED export, and plots."""
        try:
            results_df = self.analyze_multimapped_groups()
            output_files: List[str] = []

            if save_results and not self.dryrun and not results_df.empty:
                output_files.extend(self._export_mmg_sequences_and_metadata(results_df))

                output_file = self.out_dir / "multimapped_groups_results.xlsx"
                with pd.ExcelWriter(output_file) as writer:
                    results_df.to_excel(writer, sheet_name="MMG_Counts", index=False)
                    if not self.metadata_df.empty:
                        self.metadata_df.to_excel(writer, sheet_name="MMG_Metadata", index=False)
                output_files.append(str(output_file))

                csv_file = self.out_dir / "multimapped_groups_results.csv"
                results_df.to_csv(csv_file, index=False)
                output_files.append(str(csv_file))

                if self.sample_summaries:
                    sample_summary_file = self.out_dir / "multimapped_groups_sample_summary.tsv"
                    sample_summary_df = pd.DataFrame.from_dict(self.sample_summaries, orient="index")
                    sample_summary_df.index.name = "Sample_ID"
                    sample_summary_df.reset_index().to_csv(sample_summary_file, sep="\t", index=False)
                    output_files.append(str(sample_summary_file))

                    sample_summary_json = self.out_dir / "multimapped_groups_sample_summary.json"
                    with open(sample_summary_json, "w", encoding="utf-8") as handle:
                        json.dump(self.sample_summaries, handle, indent=2)
                    output_files.append(str(sample_summary_json))

                output_files.extend(self._create_visualizations(results_df))
            elif not self.dryrun and not results_df.empty:
                if not self.gene_loci:
                    self._load_gene_intervals()
                self.metadata_df = pd.DataFrame(
                    [
                        {
                            "MMG": str(row["MMG"]),
                            "Gene": str(row["Gene"]),
                            "Group_Size": len(self._normalize_group_key(str(row["Gene"]))),
                            "Group_Class": self._classify_mmg_locus_structure(self._normalize_group_key(str(row["Gene"])))[0],
                        }
                        for _, row in results_df.iterrows()
                    ]
                )

            class_counts: Dict[str, int] = {}
            if not self.metadata_df.empty and "Group_Class" in self.metadata_df.columns:
                class_counts = {str(k): int(v) for k, v in self.metadata_df["Group_Class"].value_counts().to_dict().items()}

            summary_stats = {
                "total_groups": len(results_df) if not results_df.empty else 0,
                "total_samples": len(self.bam_files),
                "feature": self.feature,
                "stranded": self.stranded,
                "min_count": self.min_count,
                "percent_sample": self.percent_sample,
                "group_classes": class_counts,
                "sequence_files": dict(self.sequence_files),
                "output_files": len(output_files),
                "total_grouped_reads": (
                    int(results_df[[col for col in results_df.columns if col in self.bam_files]].sum().sum())
                    if not results_df.empty
                    else 0
                ),
            }
            return {
                "results": results_df,
                "metadata": self.metadata_df,
                "sequence_files": dict(self.sequence_files),
                "summary": summary_stats,
                "output_files": output_files,
            }
        except PyMMGError:
            raise
        except Exception as exc:
            raise PyMMGError(f"PyMMG analysis failed: {exc}") from exc

    def get_summary_stats(self, results: Dict[str, Any]) -> Dict[str, Any]:
        """Convert ``results['summary']`` to plain Python scalars for JSON checkpointing."""
        if "summary" in results:
            summary = results["summary"].copy()
            for key, value in summary.items():
                if isinstance(value, np.integer):
                    summary[key] = int(value)
                elif isinstance(value, np.floating):
                    summary[key] = float(value)
                elif isinstance(value, np.ndarray):
                    summary[key] = value.tolist()
            return summary
        return {
            "total_groups": 0,
            "total_samples": len(self.bam_files),
            "min_count": self.min_count,
            "percent_sample": self.percent_sample,
            "output_files": 0,
        }


def create_pymmg_analyzer(
    bam_files: Mapping[str, Any],
    gff_file: str,
    out_dir: str = ".",
    feature: str = "exon",
    min_count: int = 100,
    percent_sample: float = 0.5,
    dryrun: bool = False,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[Any] = None,
    **kwargs: Any,
) -> PyMMGAnalyzer:
    """Factory function creating a configured ``PyMMGAnalyzer`` instance."""
    return PyMMGAnalyzer(
        bam_files=bam_files,
        gff_file=gff_file,
        out_dir=out_dir,
        feature=feature,
        min_count=min_count,
        percent_sample=percent_sample,
        dryrun=dryrun,
        logger=logger,
        dry_run_manager=dry_run_manager,
        **kwargs,
    )


__author__ = "Naveen Duhan"
