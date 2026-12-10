#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Checkpoint, Stage Recovery, and Resume Orchestration Helpers

This module provides checkpoint inspection, filesystem result recovery, upstream
prerequisite verification, completed-stage rerun policy resolution, and pre-stage
execution readiness checks for ``Pipeline``.

Features:
    - Direct-dependency validation for ``--resume`` entry points
    - Filesystem recovery for completed alignment BAMs and differential-expression workbooks
    - Deterministic ``resume_policy`` enforcement (``skip``, ``rerun``, ``fail``, ``prompt``)
    - Pre-stage input readiness checks preventing silent stage drops when required outputs are missing

Dependencies:
    - Python packages: pathlib, shutil, typing
    - Internal modules: pyseqrna.utils.stage_registry

Classes / Functions / Exceptions:
    - CheckpointResumeMixin: Mixin supplying checkpoint and resume orchestration methods to ``Pipeline``.

:Created: January 18, 2026
:Updated: October 23, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from pathlib import Path
import shutil
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Set, Tuple, Union

from ...utils.stage_registry import PIPELINE_STAGE_NAMES

if TYPE_CHECKING:
    from ...utils import CheckpointManager, LogManager
    from ..pipeline import _RawLoggerAdapter


class CheckpointResumeMixin:
    """Mixin providing checkpoint recovery, resume prerequisite checks, and stage readiness helpers."""

    checkpoint_manager: Optional[CheckpointManager]
    logger: Union[LogManager, _RawLoggerAdapter]
    output_dir: str
    feature_file: str
    dryrun: bool
    resume: str
    resume_policy: str
    skip_quality: bool
    skip_trim: bool
    skip_alignment: bool
    alignment_tool: str
    alignment_stats: bool
    enable_transcript_assembly: bool
    enable_multimapped_groups: bool
    skip_quantification: bool
    normalize_counts: bool
    skip_diffexp: bool
    diffexp_tool: str
    run_clustering: bool
    enable_coexpression: bool
    skip_functional_annotation: bool
    gene_ontology: bool
    kegg_pathway: bool
    reactome_pathway: bool
    interpro_domains: bool
    anatomy_ontology: bool
    species: Optional[str]
    gmt_file: Optional[str]
    gaf_file: Optional[str]
    xref_file: Optional[str]
    sample_dict: Dict[str, List[str]]
    alignment_results: Optional[Dict[str, Any]]
    quantification_results: Optional[Any]
    quantification_annotation_file: str
    differential_expression_results: Optional[Any]

    if TYPE_CHECKING:

        def validate_stage_results(self, stage_name: str, results: Dict[str, Any]) -> bool:
            """Verify that all file and directory paths in a stage results dictionary exist on disk."""
            ...

        def _validate_stage_files(self, stage_name: str, metadata: Dict[str, Any]) -> bool:
            """Validate checkpoint-recorded stage output files including existence and size tolerance."""
            ...

        def _can_prompt_user(self) -> bool:
            """Return True when running interactively on a local TTY outside SLURM."""
            ...

        def _write_run_record(self, success: bool, error: Optional[str] = None) -> Path:
            """Write a structured pyseqrna_run_record.json file for reproducibility and support."""
            ...

        def _load_prepared_bams_from_checkpoint(self) -> bool:
            """Load coordinate-sorted prepared BAM outputs from checkpoint into pipeline state."""
            ...

        def _load_alignment_results_from_checkpoint(self) -> bool:
            """Load per-sample alignment outputs from checkpoint into pipeline state."""
            ...

        def run_bam_preparation(self) -> bool:
            """Coordinate-sort and index alignment BAMs once for downstream reuse."""
            ...

    def validate_resume_prerequisites(self, resume_stage: str) -> bool:
        """Validate that direct upstream prerequisites for resuming from ``resume_stage`` are satisfied."""
        if resume_stage == "all":
            return True
        if resume_stage not in PIPELINE_STAGE_NAMES:
            err_msg = f"Invalid resume stage: '{resume_stage}'. Valid stages: all, {', '.join(PIPELINE_STAGE_NAMES)}"
            setattr(self, "_last_setup_error", err_msg)
            self.logger.error(err_msg)
            return False
        if self.checkpoint_manager is None:
            err_msg = "Checkpoint manager is not initialized"
            setattr(self, "_last_setup_error", err_msg)
            self.logger.error(err_msg)
            return False
        ckpt = self.checkpoint_manager

        stage_dependencies = {
            "quality": [],
            "trimming": [] if self.skip_quality else ["quality"],
            "quality_trim": [] if self.skip_trim else ["trimming"],
            "alignment": [] if self.skip_trim else ["trimming"],
            "bam_preparation": ["alignment"],
            "alignment_stats": ["alignment"],
            "transcript_assembly": ["alignment"],
            "quantification": ["alignment"],
            "multimapped_groups": ["alignment"] if self.skip_quantification else ["alignment", "quantification"],
            "normalization": ["quantification"],
            "sample_clustering": ["normalization"],
            "coexpression": ["normalization"],
            "differential": ["quantification"],
            "visualization": ["differential"],
            "annotation": ["differential"],
        }

        missing_stages: List[str] = []
        invalid_stages: List[str] = []

        for stage in stage_dependencies.get(resume_stage, []):
            if not ckpt.is_stage_complete(stage):
                if stage == "differential":
                    recovered = self._discover_differential_results()
                    if recovered:
                        self.differential_expression_results = recovered["output_file"]
                        ckpt.mark_stage_complete("differential", metadata=recovered, dry_run=self.dryrun)
                        self.logger.info("Recovered differential expression results from existing files")
                        continue
                if stage == "alignment":
                    discovered = self._discover_alignment_results()
                    if discovered:
                        self.alignment_results = discovered
                        meta = {"tool": self.alignment_tool, "output_files": discovered, "recovered_from_filesystem": True}
                        ckpt.mark_stage_complete("alignment", metadata=meta, dry_run=self.dryrun)
                        self.logger.info("Recovered alignment results from existing BAM files")
                        continue
                missing_stages.append(stage)
                continue

            metadata = ckpt.get_stage_metadata(stage)
            validation_targets = self._get_stage_validation_targets(stage, metadata, resume_stage)

            if validation_targets:
                if not self.validate_stage_results(stage, validation_targets):
                    if stage == "alignment":
                        discovered = self._discover_alignment_results()
                        if discovered and self.validate_stage_results(stage, discovered):
                            self.alignment_results = discovered
                            meta = {"tool": self.alignment_tool, "output_files": discovered, "recovered_from_filesystem": True}
                            ckpt.mark_stage_complete("alignment", metadata=meta, dry_run=self.dryrun)
                            self.logger.info("Recovered alignment results from existing BAM files")
                            continue
                    invalid_stages.append(stage)
                elif stage == "alignment" and metadata and isinstance(metadata.get("output_files"), dict):
                    self.alignment_results = self._normalize_alignment_output_files(metadata["output_files"])
            elif metadata and metadata.get("detailed_output_files"):
                if not self._validate_stage_files(stage, metadata):
                    invalid_stages.append(stage)

        if missing_stages and not self.dryrun:
            err_msg = f"Cannot resume from '{resume_stage}'. Missing completed stages: {missing_stages}"
            setattr(self, "_last_setup_error", err_msg)
            self.logger.error(err_msg)
            return False
        if missing_stages:
            self.logger.info(f"DRYRUN: Would require completed stages before '{resume_stage}': {missing_stages}")

        if invalid_stages and not self.dryrun:
            err_msg = f"Cannot resume from '{resume_stage}'. Upstream stage outputs are missing or invalid: {invalid_stages}"
            setattr(self, "_last_setup_error", err_msg)
            self.logger.error(err_msg)
            return False
        if invalid_stages:
            self.logger.info(f"DRYRUN: Would require valid upstream outputs before '{resume_stage}': {invalid_stages}")

        return True

    def _discover_differential_results(self) -> Optional[Dict[str, Any]]:
        """Recover existing differential-expression workbooks and gene lists from disk."""
        diffexp_dir = Path(self.output_dir) / "4.Differential_Expression"
        if not diffexp_dir.exists():
            return None

        output_files: List[str] = []
        main_output = diffexp_dir / "All_gene_expression.xlsx"
        main_tsv = diffexp_dir / "All_gene_expression.tsv"
        candidates = (
            "All_gene_expression.xlsx",
            "All_gene_expression.tsv",
            "All_gene_expression_sheet.xlsx",
            "Filtered_DEGs.xlsx",
            "Filtered_upDEGs.xlsx",
            "Filtered_downDEGs.xlsx",
            "Filtered_DEGs_summary.xlsx",
            "Filtered_DEG.png",
        )
        for name in candidates:
            path = diffexp_dir / name
            if path.exists():
                output_files.append(str(path))

        output_files.extend(str(path) for path in self._find_annotation_deg_files(diffexp_dir))
        if not output_files:
            return None

        primary_file = main_output if main_output.exists() else (main_tsv if main_tsv.exists() else Path(output_files[0]))
        return {
            "tool": self.diffexp_tool,
            "output_file": str(primary_file),
            "output_files": output_files,
            "recovered_from_filesystem": True,
        }

    def _get_stage_validation_targets(
        self,
        stage_name: str,
        metadata: Optional[dict],
        resume_stage: Optional[str] = None,
    ) -> Dict[str, Any]:
        """Extract concrete checkpoint output paths that can be validated on disk."""
        _ = resume_stage
        if not metadata:
            return {}

        if stage_name == "alignment" and isinstance(metadata.get("output_files"), dict):
            output_files = self._normalize_alignment_output_files(metadata["output_files"])
            bam_targets: Dict[str, str] = {}
            for sample_name, file_info in output_files.items():
                bam_path = file_info.get("bam") if isinstance(file_info, dict) else file_info
                if isinstance(bam_path, str):
                    bam_targets[sample_name] = bam_path
            return bam_targets

        if isinstance(metadata.get("output_directories"), dict):
            return metadata["output_directories"]

        output_files = metadata.get("output_files")
        if isinstance(output_files, dict):
            return output_files
        if isinstance(output_files, list):
            return {f"output_{idx + 1}": path for idx, path in enumerate(output_files)}

        output_file = metadata.get("output_file")
        if isinstance(output_file, str):
            return {"primary_output": output_file}
        return {}

    def _normalize_alignment_output_files(self, output_files: Dict[str, Any]) -> Dict[str, Any]:
        """Normalize alignment output metadata into a sample-keyed mapping."""
        return dict(output_files.items())

    def _discover_alignment_results(self) -> Dict[str, Dict[str, str]]:
        """Reconstruct per-sample alignment BAM outputs from ``2.Alignment/<tool>_results``."""
        if not self.sample_dict:
            return {}
        results_dir = Path(self.output_dir) / "2.Alignment" / f"{self.alignment_tool.lower()}_results"
        if not results_dir.exists():
            return {}

        discovered: Dict[str, Dict[str, str]] = {}
        for sample_name in self.sample_dict:
            bam_path = next((p for p in self._alignment_bam_candidates(results_dir, sample_name) if p.exists()), None)
            if bam_path is None:
                self.logger.warning(f"Could not find alignment BAM for sample {sample_name} in {results_dir}")
                return {}
            discovered[sample_name] = {"bam": str(bam_path)}
        return discovered

    def _alignment_bam_candidates(self, results_dir: Path, sample_name: str) -> List[Path]:
        """Return expected BAM file path candidates for the configured alignment tool."""
        if self.alignment_tool.lower() == "star":
            return [
                results_dir / f"{sample_name}_Aligned.out.bam",
                results_dir / f"{sample_name}_Aligned.sortedByCoord.out.bam",
            ]
        return [results_dir / f"{sample_name}_aligned.bam"]

    def _get_required_directories_for_stage(self, stage: str) -> List[str]:
        """Return prerequisite output directories expected to exist prior to ``stage``."""
        b = self.output_dir
        q_dir, a_dir, c_dir = f"{b}/1.Quality_and_trimming", f"{b}/2.Alignment", f"{b}/3.Quantification"
        n_dir, d_dir = f"{b}/4.Normalization", f"{b}/4.Differential_Expression"
        stage_dirs = {
            "quality": [],
            "quality_trim": [q_dir],
            "trimming": [q_dir],
            "alignment": [q_dir],
            "bam_preparation": [a_dir],
            "alignment_stats": [a_dir],
            "transcript_assembly": [a_dir],
            "quantification": [q_dir, a_dir],
            "multimapped_groups": [q_dir, a_dir, c_dir],
            "normalization": [q_dir, a_dir, c_dir],
            "sample_clustering": [n_dir],
            "coexpression": [n_dir],
            "differential": [q_dir, a_dir, c_dir],
            "annotation": [d_dir],
            "visualization": [q_dir, a_dir, c_dir, d_dir],
        }
        return stage_dirs.get(stage, [])

    def _log_resume_status(self, resume_stage: str) -> None:
        """Log completed and scheduled stages when resuming from ``resume_stage``."""
        completed_stages = self.checkpoint_manager.get_completed_stages() if self.checkpoint_manager else []
        pipeline_stages = list(PIPELINE_STAGE_NAMES)
        if resume_stage not in pipeline_stages:
            return
        stages_to_run = pipeline_stages[pipeline_stages.index(resume_stage) :]
        self.logger.info(f"Resuming PySeqRNA pipeline from: {resume_stage}")
        self.logger.info(f"Completed stages: {', '.join(completed_stages)}")
        self.logger.info(f"Stages to run: {', '.join(stages_to_run)}")

    def _get_resume_stage_plan(self) -> Tuple[List[str], List[str]]:
        """Return ``(satisfied_stages, stages_to_run)`` for the configured resume point."""
        pipeline_stages = list(PIPELINE_STAGE_NAMES)
        if self.resume == "all" or self.resume not in pipeline_stages:
            return [], pipeline_stages
        idx = pipeline_stages.index(self.resume)
        return pipeline_stages[:idx], pipeline_stages[idx:]

    def _log_pipeline_status_for_current_run(self) -> None:
        """Log overall checkpoint completion or active resume plan for the current run."""
        status = self.get_pipeline_status()
        self.logger.info(f"Pipeline: {status['pipeline_name']}")
        if self.resume == "all":
            self.logger.info(f"Total stages: {status['total_stages']}")
            self.logger.info(f"Completed stages: {status['completed_stages']}")
            self.logger.info(f"Incomplete stages: {status['incomplete_stages']}")
            self.logger.info(f"Completion percentage: {status['completion_percentage']:.1f}%")
            return
        satisfied, scheduled = self._get_resume_stage_plan()
        self.logger.info(f"Resume stage: {self.resume}")
        self.logger.info(f"Stages satisfied before resume: {len(satisfied)}")
        self.logger.info(f"Stages scheduled for this run: {', '.join(scheduled)}")

    def _check_required_directories(self, resume_stage: str) -> None:
        """Inspect and log prerequisite directory status across scheduled resume stages."""
        self.logger.info("Checking required directories...")
        pipeline_stages = list(PIPELINE_STAGE_NAMES)
        if resume_stage not in pipeline_stages:
            return
        for stage in pipeline_stages[pipeline_stages.index(resume_stage) :]:
            for dir_path in self._get_required_directories_for_stage(stage):
                msg = "Using existing directory" if Path(dir_path).exists() else "Will create directory"
                self.logger.info(f"{msg}: {dir_path}")

    def _ask_user_rerun_stage(
        self,
        stage_name: str,
        completed_tool: Optional[str] = None,
        settings_changed: bool = False,
    ) -> Optional[bool]:
        """Resolve whether to re-run a completed stage according to ``self.resume_policy``."""
        tool_info = f" with {completed_tool}" if completed_tool else ""
        safe_stage = str(stage_name).replace("\n", "").replace("\r", "").replace("\t", "")

        if self.resume_policy == "skip":
            if settings_changed:
                self.logger.warning(
                    f"Re-running {safe_stage} stage: it was completed{tool_info}, but the requested "
                    "tool or settings differ (resume_policy=skip only reuses matching results)"
                )
                return True
            self.logger.info(f"Skipping completed {safe_stage} stage{tool_info}; resume_policy=skip")
            return False
        if self.resume_policy == "rerun":
            self.logger.info(f"Re-running completed {safe_stage} stage{tool_info}; resume_policy=rerun")
            return True
        if self.resume_policy == "fail":
            raise ValueError(
                f"Stage '{safe_stage}' is already complete{tool_info}; resume_policy=fail prevents implicit reuse or overwrite."
            )
        if not self._can_prompt_user():
            raise ValueError(
                f"Stage '{safe_stage}' is already complete{tool_info}, but this run is non-interactive. "
                "Set resume_policy to skip, rerun, or fail."
            )

        print(f"\n{'=' * 60}\nWARNING: STAGE ALREADY COMPLETED: {stage_name.upper()}{tool_info}\n{'=' * 60}")
        print(f"Stage '{stage_name}' has already been completed successfully.\nWhat would you like to do?")
        print("1. Skip this stage (use existing results)\n2. Re-run this stage (overwrite existing results)")
        print(f"3. Cancel the entire pipeline\n{'=' * 60}")

        while True:
            try:
                choice = input("Enter your choice (1/2/3): ").strip()
                if choice == "1":
                    self.logger.info(f"User chose to skip {stage_name} stage (using existing results)")
                    return False
                if choice == "2":
                    self.logger.info(f"User chose to re-run {safe_stage} stage (will overwrite existing results)")
                    return True
                if choice == "3":
                    self.logger.info("User chose to cancel the pipeline")
                    return None
                print("Invalid choice. Please enter 1, 2, or 3.")
            except (KeyboardInterrupt, EOFError):
                print("\nPipeline cancelled by user.")
                return None

    def _clean_and_create_directory(self, dir_path: Path, stage_name: str) -> None:
        """Remove an existing stage output directory and recreate it cleanly."""
        if dir_path.exists() and not self.dryrun:
            self.logger.info(f"Removing existing {stage_name} directory for fresh start: {dir_path}")
            shutil.rmtree(dir_path)
        if not self.dryrun:
            dir_path.mkdir(parents=True, exist_ok=True)
            self.logger.info(f"Created {stage_name} directory: {dir_path}")
        else:
            self.logger.info(f"Would create {stage_name} directory: {dir_path}")

    def _find_annotation_deg_files(self, diffexp_dir: Path) -> List[Path]:
        """Find primary per-comparison DEG gene-list ``.txt`` files from ``diffexp_dir``."""
        deg_files: List[Path] = []
        for search_dir in (diffexp_dir / "diff_genes", diffexp_dir):
            if not search_dir.exists():
                continue
            for file_path in sorted(search_dir.glob("*.txt")):
                if not file_path.stem.endswith(("_up", "_down", "_mmg")) and file_path.is_file():
                    if self.dryrun or file_path.stat().st_size > 0:
                        deg_files.append(file_path)
            if deg_files:
                self.logger.info("Found %d annotation DEG gene-list file(s) in %s", len(deg_files), search_dir)
                break
        return deg_files

    def get_pipeline_status(self) -> dict:
        """Return current pipeline completion status from ``CheckpointManager``."""
        if not self.checkpoint_manager:
            return {"status": "not_initialized"}
        return self.checkpoint_manager.get_pipeline_status()

    def _handle_missing_stage_inputs(
        self,
        stage_name: str,
        stage_label: str,
        input_label: str,
        upstream: Tuple[str, ...],
        skipped_stages: Set[str],
    ) -> str:
        """Record or skip a stage when required upstream inputs are unavailable."""
        if skipped_stages.intersection(upstream):
            self.logger.warning(f"Skipping {stage_label} because {input_label} were skipped")
            skipped_stages.add(stage_name)
            return "skip"
        message = (
            f"Cannot run {stage_label}: {input_label} are missing. Run the earlier stages, "
            f"resume from an earlier stage, or turn {stage_label} off."
        )
        self.logger.error(message)
        self._write_run_record(success=False, error=message)
        return "abort"

    def _ensure_prepared_bams_for_stage(self, stage_name: str, stage_label: str, skipped_stages: Set[str]) -> str:
        """Ensure coordinate-sorted prepared BAMs exist before running a BAM-consuming stage."""
        alignment_inputs = ("alignment", "bam_preparation")
        if not self._load_prepared_bams_from_checkpoint():
            if self._load_alignment_results_from_checkpoint():
                if not self.run_bam_preparation():
                    return "failed"
            else:
                return self._handle_missing_stage_inputs(
                    stage_name, stage_label, "alignment results", alignment_inputs, skipped_stages
                )
        if not self.alignment_results:
            return self._handle_missing_stage_inputs(
                stage_name, stage_label, "alignment results", alignment_inputs, skipped_stages
            )
        return "ready"

    def _prepare_stage_for_execution(self, stage_name: str, skipped_stages: Set[str]) -> str:
        """Check opt-out flags and hydrate checkpoint prerequisites before running ``stage_name``."""
        if stage_name == "bam_preparation":
            if self.skip_alignment:
                self.logger.info("Skipping BAM preparation because alignment is disabled")
                skipped_stages.add(stage_name)
                return "skip"
            if not self.alignment_results and not self._load_alignment_results_from_checkpoint():
                return self._handle_missing_stage_inputs(
                    stage_name, "BAM preparation", "alignment results", ("alignment",), skipped_stages
                )
            return "ready"

        bam_specs = {
            "alignment_stats": (
                self.alignment_stats,
                "Skipping alignment statistics as requested",
                "alignment statistics",
                False,
            ),
            "transcript_assembly": (
                self.enable_transcript_assembly,
                "Skipping transcript assembly as requested",
                "transcript assembly",
                False,
            ),
            "multimapped_groups": (
                self.enable_multimapped_groups,
                "Skipping multimapped groups analysis as requested",
                "multimapped groups analysis",
                False,
            ),
            "quantification": (not self.skip_quantification, "Skipping quantification as requested", "quantification", True),
        }
        if stage_name in bam_specs:
            enabled, skip_msg, label, mark_skipped = bam_specs[stage_name]
            if not enabled:
                self.logger.info(skip_msg)
                if mark_skipped:
                    skipped_stages.add(stage_name)
                return "skip"
            return self._ensure_prepared_bams_for_stage(stage_name, label, skipped_stages)

        if stage_name in {"normalization", "differential"}:
            is_norm = stage_name == "normalization"
            if (is_norm and not self.normalize_counts) or ((not is_norm) and self.skip_diffexp):
                msg = (
                    "Skipping normalization as requested (--skip-normalization)"
                    if is_norm
                    else "Skipping differential expression as requested"
                )
                self.logger.info(msg)
                return "skip"
            label = "normalization" if is_norm else "differential expression"
            if (
                self.quantification_results is None
                and self.checkpoint_manager is not None
                and self.checkpoint_manager.is_stage_complete("quantification")
            ):
                meta = self.checkpoint_manager.get_stage_metadata("quantification")
                if meta and "output_file" in meta:
                    self.quantification_results = meta["output_file"]
                    if is_norm:
                        self.quantification_annotation_file = meta.get("annotation_file", self.feature_file)
                    self.logger.info(f"Loaded quantification results from checkpoint for {label}")
            if self.quantification_results is None:
                return self._handle_missing_stage_inputs(
                    stage_name, label, "quantification results", ("quantification",), skipped_stages
                )
            return "ready"

        if stage_name in {"sample_clustering", "coexpression"}:
            is_clust = stage_name == "sample_clustering"
            label = "sample clustering" if is_clust else "co-expression analysis"
            if not (self.run_clustering if is_clust else self.enable_coexpression):
                self.logger.info(f"Skipping {label} as requested")
                return "skip"
            if not self.normalize_counts:
                self.logger.warning(f"Skipping {label} as normalization is disabled")
                skipped_stages.add(stage_name)
                return "skip"
            if "normalization" in skipped_stages:
                return self._handle_missing_stage_inputs(
                    stage_name, label, "normalized counts", ("normalization",), skipped_stages
                )
            return "ready"

        if stage_name == "annotation":
            if self.skip_functional_annotation:
                self.logger.info("Skipping functional annotation as requested")
                return "skip"
            has_db = any(
                (
                    self.gene_ontology,
                    self.kegg_pathway,
                    getattr(self, "reactome_pathway", False),
                    getattr(self, "interpro_domains", False),
                    getattr(self, "anatomy_ontology", False),
                )
            )
            if not has_db:
                self.logger.info("No functional annotation analyses requested")
                return "skip"
            if not self.species and not self.gmt_file and not self.gaf_file and not getattr(self, "xref_file", None):
                self.logger.warning("Skipping functional annotation: neither species nor custom GMT/GAF specified")
                return "skip"
            if self.checkpoint_manager is None or not self.checkpoint_manager.is_stage_complete("differential"):
                recovered = self._discover_differential_results()
                if recovered:
                    self.differential_expression_results = recovered["output_file"]
                    if self.checkpoint_manager is not None:
                        self.checkpoint_manager.mark_stage_complete("differential", metadata=recovered, dry_run=self.dryrun)
                    self.logger.info("Recovered differential expression results from existing files")
                else:
                    return self._handle_missing_stage_inputs(
                        stage_name,
                        "functional annotation",
                        "differential expression results",
                        ("differential",),
                        skipped_stages,
                    )
        return "ready"


__author__ = "Naveen Duhan"
