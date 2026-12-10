#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Expression Quantification Runner

This module coordinates transcript/gene expression quantification, count normalization,
and multimapped groups (MMG) analyses. It interfaces with quantification engines,
executes normalization algorithms, and manages checkpoint logging.

Features:
    - Gene expression quantification using PyFeatCount, FeatureCounts, or HTSeq
    - Expression count normalization using RPKM, TPM, CPM, or TMM
    - Multimapped gene group (PyMMG) analysis using aligned BAM files
    - Dynamic verification of sorted BAM files before quantification runs
    - Checkpoint metadata generation including summary statistics and output file logs
    - Diagnostic plot generation during normalization stages

Configuration:
    - Configured via Pipeline context properties (quant_method, skip_quantification, threads, memory, slurm, local_jobs, param_dir, feature_file, normalize_counts, normalization_method, skip_normalization_plots, enable_multimapped_groups, mmg_feature, mmg_min_count, mmg_percent_sample, mmg_min_overlap, mmg_fraction_overlap, mmg_include_ambiguous_unique, mmg_collapse_contained_groups).

Dependencies:
    - Python packages: pathlib, pandas, datetime
    - External tools: featureCounts, HTSeq (optional, depends on chosen method)

Classes / Functions / Exceptions:
    - QuantificationRunner: Coordinates expression quantification, count normalization, and multimapped groups analyses.

:Created: May 20, 2021
:Updated: November 24, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
import shutil
from typing import TYPE_CHECKING, Any, Dict, Optional, Union, cast

import pandas as pd

from ...modules.normalization import create_normalizer, get_available_normalizers
from ...modules.pymmg import create_pymmg_analyzer
from ...modules.quantification import create_quantifier, get_available_quantifiers

if TYPE_CHECKING:
    from ..pipeline import Pipeline


class QuantificationRunner:
    """Coordinate expression quantification, count normalization, and multimapped groups analyses."""

    def __init__(self, pipeline_context: Pipeline) -> None:
        """
        Initialize the quantification runner with a pipeline context.

        Args:
            pipeline_context: Active ``Pipeline`` context instance.
        """
        self.ctx = pipeline_context

    @staticmethod
    def _fingerprint_matches(stored_fp: Any, current_fp: Dict[str, Any]) -> bool:
        """Compare a stored checkpoint settings fingerprint against the current stage fingerprint."""
        if not isinstance(stored_fp, dict):
            return False
        for key, cur_val in current_fp.items():
            if key not in stored_fp:
                if key.startswith("upstream_"):
                    continue
                return False
            st_val = stored_fp.get(key)
            if isinstance(cur_val, float) and isinstance(st_val, (int, float)):
                if abs(float(st_val) - cur_val) >= 1e-12:
                    return False
            elif st_val != cur_val:
                return False
        return True

    def _mmg_settings_fingerprint(self) -> Dict[str, Any]:
        """Return settings and upstream-alignment fingerprint for PyMMG quantification."""
        ckpt = self.ctx.checkpoint_manager
        bam_meta = ckpt.get_stage_metadata("bam_preparation") if ckpt is not None else None
        aln_meta = ckpt.get_stage_metadata("alignment") if ckpt is not None else None
        return {
            "tool": "pymmg",
            "feature_file": str(Path(self.ctx.feature_file).resolve()) if self.ctx.feature_file else None,
            "reference_genome": str(Path(self.ctx.reference_genome).resolve()) if self.ctx.reference_genome else None,
            "mmg_feature": str(self.ctx.mmg_feature),
            "mmg_min_count": int(self.ctx.mmg_min_count),
            "mmg_percent_sample": float(self.ctx.mmg_percent_sample),
            "mmg_stranded": str(getattr(self.ctx, "mmg_stranded", "no") or "no").lower(),
            "mmg_min_overlap": int(self.ctx.mmg_min_overlap),
            "mmg_fraction_overlap": float(self.ctx.mmg_fraction_overlap),
            "mmg_include_ambiguous_unique": bool(self.ctx.mmg_include_ambiguous_unique),
            "mmg_collapse_contained_groups": bool(self.ctx.mmg_collapse_contained_groups),
            "upstream_bam_time": (bam_meta or {}).get("completion_time") or (aln_meta or {}).get("completion_time"),
        }

    def _quantification_settings_fingerprint(self) -> Dict[str, Any]:
        """Return settings and input fingerprint for gene expression quantification."""
        quant_method_name = str(self.ctx.quant_method).lower()
        ckpt = self.ctx.checkpoint_manager
        bam_meta = ckpt.get_stage_metadata("bam_preparation") if ckpt is not None else None
        aln_meta = ckpt.get_stage_metadata("alignment") if ckpt is not None else None
        tx_meta = ckpt.get_stage_metadata("transcript_assembly") if ckpt is not None else None
        fp: Dict[str, Any] = {
            "tool": quant_method_name,
            "feature_file": str(Path(self.ctx.feature_file).resolve()) if self.ctx.feature_file else None,
            "quantification_annotation": str(self.ctx.quantification_annotation).lower(),
            "downstream_count_source": str(self.ctx.downstream_count_source).lower(),
            "param_dir": str(Path(self.ctx.param_dir).resolve()) if self.ctx.param_dir else None,
            "upstream_bam_time": (bam_meta or {}).get("completion_time") or (aln_meta or {}).get("completion_time"),
            "upstream_transcript_assembly_time": (tx_meta or {}).get("completion_time"),
        }
        if quant_method_name == "pyfeatcount":
            fp["quant_overlap_mode"] = str(getattr(self.ctx, "quant_overlap_mode", None) or "Union")
            fp["quant_stranded"] = str(getattr(self.ctx, "quant_stranded", None) or "auto").lower()
            raw_mapq = getattr(self.ctx, "quant_min_mapq", None)
            fp["quant_min_mapq"] = int(raw_mapq if raw_mapq is not None else 10)
            fp["quant_multimap_mode"] = str(getattr(self.ctx, "quant_multimap_mode", None) or "none").lower()
        return fp

    def _normalization_settings_fingerprint(self) -> Dict[str, Any]:
        """Return settings and upstream-quantification fingerprint for count normalization."""
        ckpt = self.ctx.checkpoint_manager
        q_meta = ckpt.get_stage_metadata("quantification") if ckpt is not None else None
        ann_path = getattr(self.ctx, "quantification_annotation_file", None) or self.ctx.feature_file
        return {
            "method": str(self.ctx.normalization_method).lower(),
            "annotation_file": str(Path(ann_path).resolve()) if ann_path else None,
            "param_dir": str(Path(self.ctx.param_dir).resolve()) if self.ctx.param_dir else None,
            "upstream_quantification_time": (q_meta or {}).get("completion_time"),
            "upstream_quantification_file": (q_meta or {}).get("output_file"),
        }

    def run_multimapped_groups(self) -> bool:
        """
        Run multimapped groups analysis using aligned BAM files.

        Returns:
            True if successful, False otherwise
        """
        ckpt = self.ctx.checkpoint_manager
        current_mmg_fp = self._mmg_settings_fingerprint()

        # Only check for completed stages if we're in resume mode (not 'all')
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("multimapped_groups"):
            stage_metadata = ckpt.get_stage_metadata("multimapped_groups")
            completed_tool = str(stage_metadata.get("tool", "unknown")) if stage_metadata else "unknown"
            stored_fp = (stage_metadata or {}).get("settings_fingerprint")
            mmg_settings_changed = (completed_tool.lower() != "pymmg") or (
                stored_fp is not None and not self._fingerprint_matches(stored_fp, current_mmg_fp)
            )

            # Ask user if they want to re-run or skip
            user_choice = self.ctx._ask_user_rerun_stage(
                "multimapped_groups",
                f"{completed_tool} (different settings)" if mmg_settings_changed else completed_tool,
                settings_changed=mmg_settings_changed,
            )

            if user_choice is None:  # User cancelled
                return False
            elif user_choice is False:  # User chose to skip
                if hasattr(self.ctx, "_record_reused_stage"):
                    self.ctx._record_reused_stage("multimapped_groups", stage_metadata)
                self.ctx.logger.info("Multimapped groups analysis already completed, skipping")
                return True
            else:  # User chose to re-run
                self.ctx.logger.info("Re-running multimapped groups analysis")
                # Mark as incomplete to force re-run
                ckpt.mark_stage_incomplete("multimapped_groups")

        self.ctx.logger.info("Starting multimapped groups analysis")

        # Check dependencies - need alignment results
        if (
            not self.ctx.alignment._load_prepared_bams_from_checkpoint()
            and not self.ctx.alignment._load_alignment_results_from_checkpoint()
        ):
            self.ctx.logger.error("Alignment must be completed before multimapped groups analysis")
            return False

        # Validate annotation file exists
        if not Path(self.ctx.feature_file).exists():
            self.ctx.logger.error(f"Annotation file not found: {self.ctx.feature_file}")
            return False

        try:
            # Create multimapped groups output directory within quantification directory
            quantification_dir = Path(self.ctx.output_dir) / "3.Quantification"
            mmg_dir = quantification_dir / "multimapped_groups"
            self.ctx._clean_and_create_directory(mmg_dir, "multimapped_groups")

            # Extract BAM files from alignment results
            bam_files: Dict[str, str] = {}
            for sample_name, file_info in (self.ctx.alignment_results or {}).items():
                bam_path = self.ctx._extract_bam_path(file_info)
                if isinstance(bam_path, str) and bam_path.endswith(".bam"):
                    bam_files[sample_name] = bam_path

            if not bam_files:
                self.ctx.logger.error("No BAM files found in alignment results")
                return False

            self.ctx.logger.info(f"Found {len(bam_files)} BAM files for multimapped groups analysis")

            mmg_task_threads, mmg_slurm_config = self.ctx._get_sample_parallel_resources("pymmg", len(bam_files))

            # Create PyMMG analyzer
            mmg_analyzer = create_pymmg_analyzer(
                bam_files=bam_files,
                gff_file=self.ctx.feature_file,
                reference_genome=self.ctx.reference_genome,
                out_dir=str(mmg_dir),
                feature=self.ctx.mmg_feature,
                min_count=self.ctx.mmg_min_count,
                percent_sample=self.ctx.mmg_percent_sample,
                stranded=getattr(self.ctx, "mmg_stranded", "no"),
                export_fasta=getattr(self.ctx, "mmg_export_fasta", True),
                logger=self.ctx.logger.logger,
                dryrun=self.ctx.dryrun,
                dry_run_manager=self.ctx.dry_run_manager,
                cpu_threads=mmg_task_threads if self.ctx.slurm else self.ctx.threads,
                slurm=self.ctx.slurm,
                slurm_config=mmg_slurm_config,
                min_overlap=self.ctx.mmg_min_overlap,
                fraction_overlap=self.ctx.mmg_fraction_overlap,
                include_ambiguous_unique=self.ctx.mmg_include_ambiguous_unique,
                collapse_contained_groups=self.ctx.mmg_collapse_contained_groups,
            )

            # Run multimapped groups analysis
            results = mmg_analyzer.run()

            if results:
                results_df = results.get("results")
                raw_mmg_file = None
                if isinstance(results_df, pd.DataFrame) and not results_df.empty and not self.ctx.dryrun:
                    raw_mmg_tsv = quantification_dir / "Raw_MMGcounts.tsv"
                    results_df.to_csv(raw_mmg_tsv, sep="\t", index=False)
                    results.setdefault("output_files", []).append(str(raw_mmg_tsv))
                    raw_mmg_file = quantification_dir / "Raw_MMGcounts.xlsx"
                    if len(results_df) <= 1_048_575:
                        results_df.to_excel(raw_mmg_file, index=False)
                        results.setdefault("output_files", []).append(str(raw_mmg_file))
                    else:
                        raw_mmg_file = raw_mmg_tsv
                    self.ctx.logger.info(f"Saved raw multimapped group counts to: {raw_mmg_file}")

                # Save results to checkpoint
                summary_stats = mmg_analyzer.get_summary_stats(results)

                # Convert NumPy types for JSON serialization
                summary_stats = self.ctx._convert_numpy_for_json(summary_stats)

                if ckpt is not None:
                    ckpt.mark_stage_complete(
                        "multimapped_groups",
                        metadata={
                            "tool": "pymmg",
                            "settings_fingerprint": self._mmg_settings_fingerprint(),
                            "output_files": results.get("output_files", []),
                            "output_file": str(raw_mmg_file) if raw_mmg_file else None,
                            "summary_stats": summary_stats,
                            "bam_files_processed": len(bam_files),
                        },
                        dry_run=self.ctx.dryrun,
                    )

                self.ctx.logger.info("Multimapped groups analysis completed successfully")
                return True
            else:
                self.ctx.logger.error("Multimapped groups analysis failed")
                return False

        except Exception as e:
            self.ctx.logger.error(f"Multimapped groups analysis failed: {e}")
            return False

    def run_quantification(self) -> bool:
        """
        Run gene expression quantification using the selected quantification tool.

        Returns:
            True if successful, False otherwise
        """
        ckpt = self.ctx.checkpoint_manager
        quant_method_name = str(self.ctx.quant_method).lower()
        current_quant_fp = self._quantification_settings_fingerprint()

        # Only check for completed stages if we're in resume mode (not 'all')
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("quantification"):
            stage_metadata = ckpt.get_stage_metadata("quantification")
            completed_tool = str(stage_metadata.get("tool", "unknown")) if stage_metadata else "unknown"
            stored_fp = (stage_metadata or {}).get("settings_fingerprint")
            legacy_changed = False
            if stage_metadata and stored_fp is None:
                stored_feat = stage_metadata.get("feature_file")
                if stored_feat and str(Path(str(stored_feat)).resolve()) != current_quant_fp["feature_file"]:
                    legacy_changed = True
                if stage_metadata.get("quantification_annotation") not in (None, self.ctx.quantification_annotation):
                    legacy_changed = True
                if stage_metadata.get("downstream_count_source") not in (None, self.ctx.downstream_count_source):
                    legacy_changed = True
                if quant_method_name == "pyfeatcount" and any(
                    getattr(self.ctx, attr, None) is not None
                    for attr in ("quant_overlap_mode", "quant_stranded", "quant_min_mapq", "quant_multimap_mode")
                ):
                    legacy_changed = True

            settings_match = completed_tool.lower() == quant_method_name and (
                self._fingerprint_matches(stored_fp, current_quant_fp) if stored_fp is not None else not legacy_changed
            )

            if settings_match:
                # Ask user if they want to re-run or skip
                user_choice = self.ctx._ask_user_rerun_stage("quantification", completed_tool)

                if user_choice is None:  # User cancelled
                    return False
                elif user_choice is False:  # User chose to skip
                    if hasattr(self.ctx, "_record_reused_stage"):
                        self.ctx._record_reused_stage("quantification", stage_metadata)
                    # Load quantification results from checkpoint
                    if stage_metadata and "output_file" in stage_metadata:
                        self.ctx.quantification_results = stage_metadata["output_file"]
                        self.ctx.quantification_annotation_file = stage_metadata.get("annotation_file", self.ctx.feature_file)
                        self.ctx.logger.info(
                            f"Quantification already completed with {self.ctx.quant_method}, loaded results from checkpoint"
                        )
                    else:
                        self.ctx.logger.info(f"Quantification already completed with {self.ctx.quant_method}, skipping")
                    return True
                else:  # User chose to re-run
                    self.ctx.logger.info("User chose to re-run quantification stage")
                    # Mark as incomplete to force re-run
                    ckpt.mark_stage_incomplete("quantification")
            else:
                # Tool or quantification settings mismatch - inform user and re-run under skip policy
                self.ctx.logger.warning(
                    f"Quantification stage completed with {completed_tool}, but requested tool or quantification settings changed."
                )
                user_choice = self.ctx._ask_user_rerun_stage(
                    "quantification", f"{completed_tool} (different settings)", settings_changed=True
                )

                if user_choice is None:  # User cancelled
                    return False
                elif user_choice is False:  # User chose to skip
                    if hasattr(self.ctx, "_record_reused_stage"):
                        self.ctx._record_reused_stage("quantification", stage_metadata)
                    if stage_metadata and "output_file" in stage_metadata:
                        self.ctx.quantification_results = stage_metadata["output_file"]
                        self.ctx.quantification_annotation_file = stage_metadata.get("annotation_file", self.ctx.feature_file)
                    self.ctx.logger.warning(
                        "User chose to skip despite quantification settings mismatch. This may cause issues."
                    )
                    return True
                else:  # User chose to re-run
                    self.ctx.logger.info("Re-running quantification stage with updated settings")
                    # Mark as incomplete to force re-run
                    ckpt.mark_stage_incomplete("quantification")

        self.ctx.logger.info(f"Starting gene expression quantification with {self.ctx.quant_method}")

        # Check dependencies - need alignment results
        if (
            not self.ctx.alignment._load_prepared_bams_from_checkpoint()
            and not self.ctx.alignment._load_alignment_results_from_checkpoint()
        ):
            self.ctx.logger.error("Alignment must be completed before quantification")
            return False

        # Validate annotation file exists
        if not Path(self.ctx.feature_file).exists():
            self.ctx.logger.error(f"Annotation file not found: {self.ctx.feature_file}")
            return False

        try:
            # Create quantification directory while preserving any completed multimapped_groups outputs
            quantification_dir = Path(self.ctx.output_dir) / "3.Quantification"
            if quantification_dir.exists() and not self.ctx.dryrun:
                preserved = {"multimapped_groups", "Raw_MMGcounts.tsv", "Raw_MMGcounts.xlsx"}
                for entry in list(quantification_dir.iterdir()):
                    if entry.name in preserved:
                        continue
                    if entry.is_dir():
                        shutil.rmtree(entry, ignore_errors=True)
                    else:
                        entry.unlink(missing_ok=True)
            elif not self.ctx.dryrun:
                quantification_dir.mkdir(parents=True, exist_ok=True)
            else:
                self.ctx.logger.info(f"Would create quantification directory: {quantification_dir}")

            # Validate quantification method
            available_quantifiers = get_available_quantifiers()
            if quant_method_name not in available_quantifiers:
                self.ctx.logger.error(
                    f"Unsupported quantification tool: {self.ctx.quant_method}. Available: {', '.join(available_quantifiers)}"
                )
                return False

            annotation_sources = self._get_annotation_sources()
            count_matrices: Dict[str, pd.DataFrame] = {}
            output_files: Dict[str, str] = {}
            source_length_files: Dict[str, str] = {}
            source_annotations: Dict[str, str] = {}
            source_modules: Dict[str, Any] = {}

            for source_name, annotation_file in annotation_sources.items():
                source_dir = (
                    quantification_dir if len(annotation_sources) == 1 else quantification_dir / f"{source_name}_annotation"
                )
                if not self.ctx.dryrun:
                    source_dir.mkdir(parents=True, exist_ok=True)
                self.ctx.logger.info("Quantifying reads with the %s annotation: %s", source_name, annotation_file)

                extra_quant_kwargs: Dict[str, Any] = {}
                if quant_method_name == "pyfeatcount":
                    if getattr(self.ctx, "quant_overlap_mode", None) is not None:
                        extra_quant_kwargs["overlap_mode"] = self.ctx.quant_overlap_mode
                    if getattr(self.ctx, "quant_stranded", None) is not None:
                        extra_quant_kwargs["stranded"] = self.ctx.quant_stranded
                    if getattr(self.ctx, "quant_min_mapq", None) is not None:
                        extra_quant_kwargs["min_mapping_quality"] = self.ctx.quant_min_mapq
                    if getattr(self.ctx, "quant_multimap_mode", None) is not None:
                        extra_quant_kwargs["multi_mapping_mode"] = self.ctx.quant_multimap_mode

                quant_annotation_arg = (
                    self.ctx.feature_file if (self.ctx.dryrun and not Path(annotation_file).exists()) else annotation_file
                )

                bam_map = self.ctx.alignment_results or {}
                if quant_method_name in {"pyfeatcount", "htseq"}:
                    sample_threads, quant_slurm_config = self.ctx._get_sample_parallel_resources(
                        quant_method_name, len(bam_map)
                    )
                    quant_cpu_threads = sample_threads if self.ctx.slurm else self.ctx.threads
                    quant_memory = int(quant_slurm_config.get("memory", self.ctx.memory or 8))
                    quant_local_jobs = int(quant_slurm_config.get("local_jobs", self.ctx.local_jobs))
                else:
                    quant_slurm_config = self.ctx._get_slurm_config()
                    quant_cpu_threads = self.ctx.threads
                    quant_memory = self.ctx.memory
                    quant_local_jobs = self.ctx.local_jobs

                quantification_module = create_quantifier(
                    quantifier_name=quant_method_name,
                    bam_dict=bam_map,
                    annotation_file=quant_annotation_arg,
                    out_dir=str(source_dir),
                    param_dir=self.ctx.param_dir,
                    paired=self.ctx._detect_paired_end_data(),
                    slurm=self.ctx.slurm,
                    dryrun=self.ctx.dryrun,
                    job_id=self.ctx._last_slurm_job_id,
                    cpu_threads=quant_cpu_threads,
                    memory=quant_memory,
                    logger=self.ctx.logger.logger,
                    dry_run_manager=self.ctx.dry_run_manager,
                    slurm_config=quant_slurm_config,
                    local_jobs=quant_local_jobs,
                    **extra_quant_kwargs,
                )
                count_matrix = quantification_module.run()
                source_output = source_dir / "Raw_Counts.xlsx"
                if not self.ctx.dryrun and (not source_output.exists() or source_output.stat().st_size == 0):
                    raise RuntimeError(f"{source_name} quantification completed without a valid count matrix: {source_output}")

                count_matrices[source_name] = count_matrix
                source_modules[source_name] = quantification_module
                source_annotations[source_name] = annotation_file
                source_lengths = source_dir / "Gene_Lengths.tsv"
                if len(annotation_sources) > 1:
                    named_output = quantification_dir / f"Raw_Counts_{source_name}.xlsx"
                    named_lengths = quantification_dir / f"Gene_Lengths_{source_name}.tsv"
                    if not self.ctx.dryrun:
                        shutil.copy2(source_output, named_output)
                        if source_lengths.is_file():
                            shutil.copy2(source_lengths, named_lengths)
                            source_length_files[source_name] = str(named_lengths)
                    output_files[source_name] = str(named_output)
                else:
                    output_files[source_name] = str(source_output)
                    if source_lengths.is_file():
                        source_length_files[source_name] = str(source_lengths)

                cmd_exec = getattr(quantification_module, "command_executor", None)
                executed = getattr(cmd_exec, "executed_commands", None)
                if isinstance(executed, list):
                    self.ctx.dry_run_manager.record_executed_commands(executed)

            selected_source = self.ctx.downstream_count_source
            count_matrix = count_matrices[selected_source]
            quantification_module = source_modules[selected_source]
            selected_annotation = source_annotations[selected_source]
            output_excel_path = quantification_dir / "Raw_Counts.xlsx"
            output_tsv = quantification_dir / "Raw_Counts.tsv"
            output_lengths_path = quantification_dir / "Gene_Lengths.tsv"
            selected_source_output = Path(output_files[selected_source])
            selected_source_lengths = (
                Path(source_length_files[selected_source]) if selected_source in source_length_files else None
            )
            if not self.ctx.dryrun:
                if selected_source_output != output_excel_path and selected_source_output.exists():
                    shutil.copy2(selected_source_output, output_excel_path)
                if (
                    selected_source_lengths is not None
                    and selected_source_lengths != output_lengths_path
                    and selected_source_lengths.is_file()
                ):
                    shutil.copy2(selected_source_lengths, output_lengths_path)
                if isinstance(count_matrix, pd.DataFrame) and not count_matrix.empty:
                    count_matrix.to_csv(output_tsv, sep="\t", index=False)

            self.ctx.quantification_results = count_matrix
            self.ctx.quantification_annotation_file = selected_annotation

            # Generate summary statistics
            stats: Dict[str, Any] = {}
            if not count_matrix.empty:
                stats = quantification_module.get_summary_stats(count_matrix)
                self.ctx.logger.info("Quantification completed successfully:")
                self.ctx.logger.info(f"  - Tool: {self.ctx.quant_method}")
                self.ctx.logger.info(f"  - Genes: {stats.get('total_genes', 0)}")
                self.ctx.logger.info(f"  - Samples: {stats.get('total_samples', 0)}")
                self.ctx.logger.info(f"  - Total reads: {stats.get('total_reads', 0):,}")
                self.ctx.logger.info(f"  - Genes with zero counts: {stats.get('genes_with_zero_counts', 0)}")

            # Enhanced metadata collection for quantification
            output_excel = str(output_excel_path)

            # Collect detailed file information
            detailed_output_files: Dict[str, Any] = {}
            total_size = 0

            if output_excel_path.exists():
                file_size = output_excel_path.stat().st_size
                detailed_output_files[output_excel] = {
                    "size_bytes": file_size,
                    "size_mb": round(file_size / (1024 * 1024), 2),
                    "exists": True,
                    "modified": datetime.fromtimestamp(output_excel_path.stat().st_mtime).isoformat(),
                    "type": "count_matrix",
                }
                total_size += file_size

            # Enhanced metadata with comprehensive information
            metadata = {
                "tool": quant_method_name,
                "settings_fingerprint": self._quantification_settings_fingerprint(),
                "output_file": output_excel,
                "gene_lengths_file": str(output_lengths_path) if output_lengths_path.is_file() else None,
                "detailed_output_files": detailed_output_files,
                "total_output_size_mb": round(total_size / (1024 * 1024), 2),
                "feature_file": self.ctx.feature_file,
                "annotation_file": selected_annotation,
                "quantification_annotation": self.ctx.quantification_annotation,
                "downstream_count_source": selected_source,
                "source_output_files": output_files,
                "execution_time": datetime.now().isoformat(),
                "paired_end": self.ctx._detect_paired_end_data(),
                "summary_stats": self.ctx._convert_numpy_for_json(stats),
            }

            if ckpt is not None:
                ckpt.mark_stage_complete("quantification", metadata=metadata, dry_run=self.ctx.dryrun)

            return True

        except Exception as e:
            self.ctx.logger.error(f"Quantification with {self.ctx.quant_method} failed: {e}")
            return False

    def _get_annotation_sources(self) -> Dict[str, str]:
        """Return annotation files required by the selected count-matrix strategy."""
        source = self.ctx.quantification_annotation
        sources: Dict[str, str] = {}
        if source in {"reference", "both"}:
            sources["reference"] = self.ctx.feature_file
        if source in {"stringtie", "both"}:
            ckpt = self.ctx.checkpoint_manager
            transcript_metadata = self.ctx.transcript_assembly_results or (
                ckpt.get_stage_metadata("transcript_assembly") if ckpt is not None else None
            )
            merged_gtf = (transcript_metadata or {}).get("merged_gtf")
            if self.ctx.dryrun:
                default_merged = Path(self.ctx.output_dir) / "2.Alignment" / "transcript_assembly" / "stringtie_merged.gtf"
                sources["stringtie"] = str(merged_gtf or default_merged)
            else:
                if not merged_gtf or not Path(merged_gtf).is_file() or Path(merged_gtf).stat().st_size == 0:
                    raise RuntimeError(
                        "StringTie quantification requires a non-empty merged GTF from the transcript_assembly stage"
                    )
                sources["stringtie"] = str(merged_gtf)
        return sources

    def run_normalization(self) -> bool:
        """
        Run count normalization step.

        Returns:
            bool: True if normalization successful, False otherwise
        """
        if not self.ctx.normalize_counts:
            self.ctx.logger.info("Skipping count normalization (not requested)")
            return True

        ckpt = self.ctx.checkpoint_manager
        norm_method_name = str(self.ctx.normalization_method).lower()
        current_norm_fp = self._normalization_settings_fingerprint()

        # Only check for completed stages if we're in resume mode (not 'all')
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("normalization"):
            stage_metadata = ckpt.get_stage_metadata("normalization")
            completed_method = str(stage_metadata.get("method", "unknown")) if stage_metadata else "unknown"
            stored_fp = (stage_metadata or {}).get("settings_fingerprint")
            norm_matches = completed_method.lower() == norm_method_name and (
                self._fingerprint_matches(stored_fp, current_norm_fp) if stored_fp is not None else True
            )

            if norm_matches:
                # Ask user if they want to re-run or skip
                user_choice = self.ctx._ask_user_rerun_stage("normalization", completed_method)

                if user_choice is None:  # User cancelled
                    return False
                elif user_choice is False:  # User chose to skip
                    if hasattr(self.ctx, "_record_reused_stage"):
                        self.ctx._record_reused_stage("normalization", stage_metadata)
                    self.ctx.logger.info(f"Normalization already completed with {self.ctx.normalization_method}, skipping")
                    return True
                else:  # User chose to re-run
                    self.ctx.logger.info("User chose to re-run normalization stage")
                    # Mark as incomplete to force re-run
                    ckpt.mark_stage_incomplete("normalization")
            else:
                # Method or upstream quantification mismatch - inform user and ask
                self.ctx.logger.warning(
                    f"Normalization stage completed with {completed_method}, but requested method or inputs changed."
                )
                user_choice = self.ctx._ask_user_rerun_stage(
                    "normalization", f"{completed_method} (different settings)", settings_changed=True
                )

                if user_choice is None:  # User cancelled
                    return False
                elif user_choice is False:  # User chose to skip
                    if hasattr(self.ctx, "_record_reused_stage"):
                        self.ctx._record_reused_stage("normalization", stage_metadata)
                    self.ctx.logger.warning("User chose to skip despite method/settings mismatch. This may cause issues.")
                    return True
                else:  # User chose to re-run
                    self.ctx.logger.info("Re-running normalization stage with updated settings")
                    # Mark as incomplete to force re-run
                    ckpt.mark_stage_incomplete("normalization")

        self.ctx.logger.info(f"Starting count normalization with {self.ctx.normalization_method}")

        count_matrix_file: Path
        count_matrix_input: Union[str, pd.DataFrame]

        # Check if quantification results are available
        if self.ctx.quantification_results is None:
            quantification_metadata = ckpt.get_stage_metadata("quantification") if ckpt is not None else None
            if quantification_metadata:
                candidate_file = (
                    Path(str(quantification_metadata["output_file"])) if "output_file" in quantification_metadata else None
                )
                self.ctx.quantification_annotation_file = quantification_metadata.get("annotation_file", self.ctx.feature_file)

                if candidate_file and (self.ctx.dryrun or candidate_file.exists()):
                    count_matrix_file = candidate_file
                    count_matrix_input = str(count_matrix_file)
                    self.ctx.logger.info(f"Found count matrix file from checkpoint: {count_matrix_file}")
                else:
                    self.ctx.logger.error("Quantification results not found in checkpoint or file missing")
                    return False
            else:
                self.ctx.logger.error("Quantification results not available. Run quantification first.")
                return False
        elif isinstance(self.ctx.quantification_results, pd.DataFrame):
            quantification_dir = Path(self.ctx.output_dir) / "3.Quantification"
            count_matrix_file = quantification_dir / "Raw_Counts.xlsx"
            count_matrix_input = self.ctx.quantification_results

            # If we have a DataFrame but no saved file, save the DataFrame first
            if not count_matrix_file.exists():
                self.ctx.logger.info("Saving quantification DataFrame to Excel file for normalization")
                if not self.ctx.dryrun:
                    count_matrix_file.parent.mkdir(parents=True, exist_ok=True)
                    self.ctx.quantification_results.to_excel(str(count_matrix_file), index=False)
                    self.ctx.logger.info(f"Saved count matrix to: {count_matrix_file}")
                else:
                    self.ctx.logger.info(f"DRYRUN: Would save count matrix to: {count_matrix_file}")
        else:
            count_matrix_file = Path(str(self.ctx.quantification_results))
            count_matrix_input = str(count_matrix_file)
            if not self.ctx.dryrun and not count_matrix_file.exists():
                self.ctx.logger.error(f"Count matrix file not found: {count_matrix_file}")
                return False

        try:
            # Create normalization directory structure
            normalization_dir = Path(self.ctx.output_dir) / "4.Normalization"
            self.ctx._clean_and_create_directory(normalization_dir, "normalization")

            # Validate normalization method
            available_normalizers = get_available_normalizers()
            if norm_method_name not in available_normalizers:
                self.ctx.logger.error(
                    f"Unknown normalization method: {self.ctx.normalization_method}. Available: {', '.join(available_normalizers)}"
                )
                return False

            # Resolve precomputed exon-union gene lengths table from quantification when available
            quant_meta = ckpt.get_stage_metadata("quantification") if ckpt is not None else None
            gene_lengths_candidate: Optional[Path] = None
            if quant_meta and quant_meta.get("gene_lengths_file"):
                cand = Path(str(quant_meta["gene_lengths_file"]))
                if cand.is_file():
                    gene_lengths_candidate = cand
            if gene_lengths_candidate is None:
                sibling_lengths = count_matrix_file.parent / "Gene_Lengths.tsv"
                if sibling_lengths.is_file():
                    gene_lengths_candidate = sibling_lengths

            # Create the normalizer
            normalizer = create_normalizer(
                normalizer_name=norm_method_name,
                count_matrix_file=cast(Any, count_matrix_input),
                annotation_file=self.ctx.quantification_annotation_file,
                gene_lengths_file=str(gene_lengths_candidate) if gene_lengths_candidate is not None else None,
                out_dir=str(normalization_dir),
                param_dir=self.ctx.param_dir,
                logger=self.ctx.logger.logger,
                dryrun=self.ctx.dryrun,
                dry_run_manager=self.ctx.dry_run_manager,
            )

            # Run normalization
            normalized_data = normalizer.run(plot=not self.ctx.skip_normalization_plots, save_results=True)

            # Store normalization results
            self.ctx.normalization_results = normalized_data

            # Enhanced metadata collection for normalization
            output_filename = f"{self.ctx.normalization_method.upper()}_normalized_counts.xlsx"
            output_file_path = normalization_dir / output_filename
            self.ctx.normalization_results = {
                "normalized_counts_file": str(output_file_path),
                "data": normalized_data,
            }

            # Collect detailed file information
            detailed_output_files = {}
            total_size = 0

            if Path(output_file_path).exists():
                file_size = Path(output_file_path).stat().st_size
                detailed_output_files[str(output_file_path)] = {
                    "size_bytes": file_size,
                    "size_mb": round(file_size / (1024 * 1024), 2),
                    "exists": True,
                    "modified": datetime.fromtimestamp(Path(output_file_path).stat().st_mtime).isoformat(),
                    "type": "normalized_counts",
                }
                total_size += file_size

            # Check for plot files if plots were created
            if not self.ctx.skip_normalization_plots:
                plot_files = list(normalization_dir.glob("*.png")) + list(normalization_dir.glob("*.pdf"))
                for plot_file in plot_files:
                    if plot_file.exists():
                        plot_size = plot_file.stat().st_size
                        detailed_output_files[str(plot_file)] = {
                            "size_bytes": plot_size,
                            "size_mb": round(plot_size / (1024 * 1024), 2),
                            "exists": True,
                            "modified": datetime.fromtimestamp(plot_file.stat().st_mtime).isoformat(),
                            "type": "plot",
                        }
                        total_size += plot_size

            # Enhanced metadata with comprehensive information
            normalization_metadata = {
                "method": norm_method_name,
                "settings_fingerprint": self._normalization_settings_fingerprint(),
                "input_file": str(count_matrix_file),
                "output_file": str(output_file_path),
                "detailed_output_files": detailed_output_files,
                "total_output_size_mb": round(total_size / (1024 * 1024), 2),
                "plots_created": not self.ctx.skip_normalization_plots,
                "total_genes": len(normalized_data) if normalized_data is not None else 0,
                "total_samples": len(normalized_data.columns) - 1 if normalized_data is not None else 0,  # Exclude gene column
                "execution_time": datetime.now().isoformat(),
                "summary_stats": {
                    "total_genes": len(normalized_data) if normalized_data is not None else 0,
                    "total_samples": len(normalized_data.columns) - 1 if normalized_data is not None else 0,
                    "plot_files": len([f for f in detailed_output_files.values() if f.get("type") == "plot"]),
                },
            }

            # Mark normalization as complete
            if not self.ctx.dryrun and ckpt is not None:
                ckpt.mark_stage_complete("normalization", normalization_metadata)
                self.ctx.logger.info("Normalization stage marked as complete")

            self.ctx.logger.info(f"Count normalization completed successfully using {self.ctx.normalization_method}")
            return True

        except Exception as e:
            self.ctx.logger.error(f"Count normalization failed: {str(e)}")
            return False


__author__ = "Naveen Duhan"
