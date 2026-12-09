#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Alignment Runner

This module coordinates sequence alignment steps as part of the pipeline execution.
It handles indexing the reference genome, executing read alignment, sorting and indexing
resulting BAM files using samtools, and calculating alignment statistics.

Features:
    - Reference genome index building for supported aligners (STAR, HISAT2, Bowtie2)
    - Local or SLURM cluster-based read alignment execution
    - Dynamic resource allocation for parallel sample processing
    - BAM post-processing including coordinate sorting and indexing using samtools
    - Alignment statistics computation and reporting

Configuration:
    - Configured via Pipeline context properties (alignment_tool, reference_genome, skip_alignment, alignment_stats, alignment_stats_source, threads, memory, slurm).

Dependencies:
    - Python packages: shlex, pathlib
    - External tools: samtools, STAR, HISAT2, Bowtie2

Classes / Functions / Exceptions:
    - AlignmentRunner: Coordinates the alignment, BAM preparation, and alignment statistics stages of the pipeline.

:Created: May 20, 2021
:Updated: September 14, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from pathlib import Path
import shlex
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Union

from ...modules.alignment import create_aligner, get_available_aligners

if TYPE_CHECKING:
    from ..pipeline import Pipeline


class AlignmentRunner:
    """Coordinate genome indexing, read alignment, BAM preparation, and alignment statistics."""

    def __init__(self, pipeline_context: Pipeline) -> None:
        """
        Initialize the alignment runner with a pipeline context.

        Args:
            pipeline_context: Active ``Pipeline`` context instance.
        """
        self.ctx = pipeline_context

    def run_alignment(self) -> bool:
        """
        Run read alignment using the selected alignment tool.

        Returns:
            True if successful, False otherwise
        """
        if self.ctx.skip_alignment:
            self.ctx.logger.info("Alignment skipped by user request")
            return True

        ckpt = self.ctx.checkpoint_manager
        aligner_name = str(self.ctx.alignment_tool).lower()

        # Only check for completed stages if we're in resume mode (not 'all')
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("alignment"):
            stage_metadata = ckpt.get_stage_metadata("alignment")
            completed_tool = str(stage_metadata.get("tool", "unknown")) if stage_metadata else "unknown"
            same_tool = completed_tool.lower() == aligner_name
            if not same_tool:
                self.ctx.logger.warning(
                    f"Alignment stage completed with {completed_tool}, but {self.ctx.alignment_tool} requested."
                )
            user_choice = self.ctx._ask_user_rerun_stage(
                "alignment",
                completed_tool if same_tool else f"{completed_tool} (different tool)",
                settings_changed=not same_tool,
            )
            if user_choice is None:
                return False
            if user_choice is False:
                if stage_metadata and "output_files" in stage_metadata:
                    loaded_align = stage_metadata["output_files"]
                    self.ctx.alignment_results = loaded_align
                    if not same_tool:
                        self.ctx.logger.warning("Skipping alignment despite tool mismatch.")
                        return True
                    if isinstance(loaded_align, dict) and self.ctx.validate_stage_results("alignment", loaded_align):
                        self.ctx.logger.info(
                            f"Alignment already completed with {self.ctx.alignment_tool}, loaded and validated results from checkpoint"
                        )
                        return True
                    self.ctx.logger.warning("Alignment results missing, will re-run stage")
                    ckpt.mark_stage_incomplete("alignment")
                    if ckpt.is_stage_complete("bam_preparation"):
                        ckpt.mark_stage_incomplete("bam_preparation")
                    self.ctx.alignment_results = None
                    self.ctx.prepared_bam_results = None
                else:
                    self.ctx.logger.info(f"Alignment already completed with {self.ctx.alignment_tool}, skipping")
                    return True
            else:
                self.ctx.logger.info("Re-running read alignment stage")
                ckpt.mark_stage_incomplete("alignment")
                if ckpt.is_stage_complete("bam_preparation"):
                    ckpt.mark_stage_incomplete("bam_preparation")
                self.ctx.alignment_results = None
                self.ctx.prepared_bam_results = None

        self.ctx.logger.info(f"Starting read alignment with {self.ctx.alignment_tool}")

        # Load trimming results from checkpoint if not already loaded
        if self.ctx.trimming_results is None and ckpt is not None:
            trimming_metadata = ckpt.get_stage_metadata("trimming")
            if trimming_metadata and "output_files" in trimming_metadata:
                self.ctx.trimming_results = trimming_metadata["output_files"]
                self.ctx.logger.info("Loaded trimming results from checkpoint")

        try:
            # Create alignment directory structure
            alignment_dir = Path(self.ctx.output_dir) / "2.Alignment"
            if not self.ctx.dryrun:
                alignment_dir.mkdir(parents=True, exist_ok=True)
                self.ctx.logger.info(f"Created alignment directory: {alignment_dir}")
            else:
                self.ctx.logger.info(f"Would create alignment directory: {alignment_dir}")

            # Validate alignment tool
            available_aligners = get_available_aligners()
            if aligner_name not in available_aligners:
                self.ctx.logger.error(
                    f"Unknown alignment tool: {self.ctx.alignment_tool}. Available: {', '.join(available_aligners)}"
                )
                return False

            # Create the alignment module
            aligner = create_aligner(
                aligner_name=aligner_name,
                genome=self.ctx.reference_genome,
                out_dir=str(self.ctx.output_dir),
                param_dir=self.ctx.param_dir,
                logger=self.ctx.logger.logger,
                dryrun=self.ctx.dryrun,
                cpu_threads=self.ctx.threads,
                slurm=self.ctx.slurm,
                dep=self.ctx._last_slurm_job_id,
                dry_run_manager=self.ctx.dry_run_manager,
                slurm_config=self.ctx._get_slurm_config(),
            )

            # Keep index checks quiet inside aligners and log the user-facing
            # message here based on whether this is a resume/reuse path.
            index_exists = aligner.check_index()
            if index_exists:
                if self.ctx.resume != "all":
                    self.ctx.logger.info(f"Using existing {self.ctx.alignment_tool} index in {aligner.index_dir}")
                else:
                    self.ctx.logger.info(f"Found existing {self.ctx.alignment_tool} index in {aligner.index_dir}")
            else:
                self.ctx.logger.info(f"Building {self.ctx.alignment_tool} index")
                try:
                    aligner.build_index(gff=self.ctx.feature_file)
                except Exception as e:
                    self.ctx.logger.error(f"Failed to build {self.ctx.alignment_tool} index: {e}")
                    return False

            # In dry-run mode, skip the second index check since files weren't actually created
            if not self.ctx.dryrun:
                # Double-check index exists after building (only in non-dry-run mode)
                if not aligner.check_index():
                    self.ctx.logger.error(f"{self.ctx.alignment_tool} index still not found after building")
                    return False

            # Run alignment
            try:
                # Auto-detect paired-end from sample data
                paired = self.ctx._detect_paired_end_data()

                # Determine which files to use for alignment
                alignment_target: Dict[str, List[str]] = {}

                if self.ctx.skip_trim or self.ctx.trimming_results is None:
                    # Use original input files when trimming was skipped or not performed
                    self.ctx.logger.info("Using original input files for alignment")
                    for sample_name, sample_info in self.ctx.sample_dict.items():
                        if paired and len(sample_info) >= 4:
                            alignment_target[sample_name] = [
                                sample_info[2],
                                sample_info[3],
                            ]
                        else:
                            alignment_target[sample_name] = [sample_info[2]]
                else:
                    # Use trimmed files when trimming was performed
                    self.ctx.logger.info("Using trimmed files for alignment")
                    for sample_name, sample_info in self.ctx.sample_dict.items():
                        if sample_name in self.ctx.trimming_results:
                            # Get the trimmed file path from trimming results
                            trimmed_file = self.ctx.trimming_results[sample_name]
                            if paired and isinstance(trimmed_file, (list, tuple)) and len(trimmed_file) >= 2:
                                file_path = [str(trimmed_file[0]), str(trimmed_file[1])]
                            elif isinstance(trimmed_file, str) and trimmed_file:
                                file_path = [trimmed_file]
                            elif (
                                not paired
                                and isinstance(trimmed_file, (list, tuple))
                                and len(trimmed_file) >= 1
                                and trimmed_file[0]
                            ):
                                file_path = [str(trimmed_file[0])]
                            else:
                                # Fallback to original file if trimmed file not found
                                self.ctx.logger.warning(f"Trimmed file not found for {sample_name}, using original file")
                                file_path = (
                                    [sample_info[2], sample_info[3]] if paired and len(sample_info) >= 4 else [sample_info[2]]
                                )
                        else:
                            # Fallback to original file if sample not in trimming results
                            self.ctx.logger.warning(f"Sample {sample_name} not found in trimming results, using original file")
                            file_path = (
                                [sample_info[2], sample_info[3]] if paired and len(sample_info) >= 4 else [sample_info[2]]
                            )
                        alignment_target[sample_name] = file_path

                alignment_threads, alignment_slurm_config = self.ctx._get_sample_parallel_resources(
                    f"{aligner_name}_alignment", len(alignment_target)
                )
                aligner.cpu_threads = alignment_threads
                aligner.slurm_config = alignment_slurm_config
                aligner.local_jobs = int(alignment_slurm_config.get("local_jobs", 1))

                results = aligner.run_alignment(target=alignment_target, paired=paired)
                self.ctx.logger.info(f"{self.ctx.alignment_tool} alignment completed successfully")
                self.ctx.logger.info(f"{self.ctx.alignment_tool} results: {len(results)} samples processed")

                # Store alignment results for potential resume and purge stale prepared BAMs
                self.ctx.alignment_results = results
                self.ctx.prepared_bam_results = None
                if not self.ctx.dryrun:
                    self._purge_stale_prepared_bams((results or {}).keys())

                # Capture SLURM job IDs for dependency chaining
                if self.ctx.slurm:
                    job_ids = [
                        str(info.get("job_id", ""))
                        for info in (results or {}).values()
                        if isinstance(info, dict) and info.get("job_id")
                    ]
                    self.ctx._last_slurm_job_id = ",".join(job_ids) if job_ids else ""

                # Record executed commands from the module
                cmd_exec = getattr(aligner, "command_executor", None)
                executed = getattr(cmd_exec, "executed_commands", None)
                if isinstance(executed, list):
                    self.ctx.dry_run_manager.record_executed_commands(executed)

                # Mark alignment as complete and invalidate downstream BAM preparation checkpoint
                if ckpt is not None:
                    if ckpt.is_stage_complete("bam_preparation"):
                        ckpt.mark_stage_incomplete("bam_preparation")
                    ckpt.mark_stage_complete(
                        "alignment",
                        metadata={
                            "tool": aligner_name,
                            "output_files": results,
                            "input_files": alignment_target,
                        },
                        dry_run=self.ctx.dryrun,
                    )
                return True
            except Exception as e:
                self.ctx.logger.error(f"{self.ctx.alignment_tool} alignment failed: {e}")
                return False

        except Exception as e:
            self.ctx.logger.error(f"{self.ctx.alignment_tool} alignment failed: {e}")
            return False

    def _extract_bam_path(self, sample_info: Any) -> Optional[str]:
        """Extract a BAM path from a string, list, or result dictionary."""
        if isinstance(sample_info, dict):
            return sample_info.get("bam")
        if isinstance(sample_info, str):
            return sample_info
        if isinstance(sample_info, (list, tuple)):
            for value in reversed(sample_info):
                if isinstance(value, str) and value.endswith(".bam"):
                    return value
        return None

    def _load_alignment_results_from_checkpoint(self) -> bool:
        """Load alignment outputs from checkpoint into pipeline state."""
        if self.ctx.alignment_results:
            return True
        if self.ctx.checkpoint_manager and self.ctx.checkpoint_manager.is_stage_complete("alignment"):
            alignment_metadata = self.ctx.checkpoint_manager.get_stage_metadata("alignment")
            if alignment_metadata and "output_files" in alignment_metadata:
                self.ctx.alignment_results = alignment_metadata["output_files"]
                self.ctx.logger.info("Loaded alignment results from checkpoint")
                return True
        return False

    def _merge_alignment_metadata(
        self,
        prepared: Dict[str, Any],
        source_alignment: Optional[Dict[str, Any]] = None,
    ) -> Dict[str, Any]:
        """
        Preserve aligner log, splice-junction, and job metadata on prepared BAM entries.

        Args:
            prepared: Mapping of sample IDs to prepared BAM dictionaries.
            source_alignment: Optional pre-BAM-preparation alignment results dictionary.

        Returns:
            Dict[str, Any]: Enriched prepared BAM dictionary retaining aligner log paths.
        """
        raw_meta: Dict[str, Any] = {}
        if isinstance(source_alignment, dict):
            raw_meta.update(source_alignment)
        if self.ctx.checkpoint_manager and self.ctx.checkpoint_manager.is_stage_complete("alignment"):
            stage_meta = self.ctx.checkpoint_manager.get_stage_metadata("alignment") or {}
            if isinstance(stage_meta.get("output_files"), dict):
                for sample_id, info in stage_meta["output_files"].items():
                    raw_meta.setdefault(sample_id, info)

        merged: Dict[str, Any] = {}
        for sample_name, sample_info in prepared.items():
            if isinstance(sample_info, dict):
                entry = dict(sample_info)
                orig_info = raw_meta.get(sample_name)
                if isinstance(orig_info, dict):
                    for extra_key in ("log", "sj", "summary", "stderr", "err", "job_id"):
                        if extra_key in orig_info and extra_key not in entry:
                            entry[extra_key] = orig_info[extra_key]
                merged[sample_name] = entry
            else:
                merged[sample_name] = sample_info
        return merged

    def _load_prepared_bams_from_checkpoint(self) -> bool:
        """Load prepared BAM outputs from checkpoint into pipeline state."""
        if self.ctx.prepared_bam_results:
            self.ctx.prepared_bam_results = self._merge_alignment_metadata(self.ctx.prepared_bam_results)
            self.ctx.alignment_results = self.ctx.prepared_bam_results
            return True
        if self.ctx.checkpoint_manager and self.ctx.checkpoint_manager.is_stage_complete("bam_preparation"):
            bam_metadata = self.ctx.checkpoint_manager.get_stage_metadata("bam_preparation")
            if bam_metadata and "output_files" in bam_metadata:
                prepared = bam_metadata["output_files"]
                if not self.ctx.dryrun:
                    align_meta = (
                        self.ctx.checkpoint_manager.get_stage_metadata("alignment")
                        if self.ctx.checkpoint_manager.is_stage_complete("alignment")
                        else None
                    )
                    align_outputs = align_meta.get("output_files", {}) if isinstance(align_meta, dict) else {}
                    for sample_name, sample_info in prepared.items():
                        bam_path = self._extract_bam_path(sample_info)
                        orig_bam = sample_info.get("original_bam") if isinstance(sample_info, dict) else None
                        current_align_bam = (
                            self._extract_bam_path(align_outputs.get(sample_name)) if isinstance(align_outputs, dict) else None
                        )
                        source_mismatch = bool(
                            current_align_bam and orig_bam and Path(current_align_bam).resolve() != Path(orig_bam).resolve()
                        )
                        source_str = str(current_align_bam or orig_bam or "").strip()
                        source_ref = Path(source_str) if source_str else None
                        if (
                            not bam_path
                            or source_mismatch
                            or not self._prepared_bam_is_current(
                                Path(bam_path),
                                Path(str(bam_path) + ".bai"),
                                source_bam=source_ref,
                            )
                        ):
                            self.ctx.logger.warning(
                                f"Prepared BAM checkpoint is stale or incomplete for {sample_name}; BAM preparation will be rerun"
                            )
                            self.ctx.checkpoint_manager.mark_stage_incomplete("bam_preparation")
                            return False
                self.ctx.prepared_bam_results = self._merge_alignment_metadata(prepared)
                self.ctx.alignment_results = self.ctx.prepared_bam_results
                self.ctx.logger.info("Loaded prepared BAMs from checkpoint")
                return True
        return False

    def _purge_stale_prepared_bams(self, sample_names: Any) -> None:
        """Remove stale prepared BAM, BAI, and marker files for re-aligned samples."""
        prep_dir = Path(self.ctx.output_dir) / "2.Alignment" / "bam_preparation"
        if not prep_dir.is_dir():
            return
        for sample_name in sample_names:
            for stale_file in (
                prep_dir / f"{sample_name}_sorted.bam",
                prep_dir / f"{sample_name}_sorted.bam.bai",
                prep_dir / f"{sample_name}.prepared_bam.path",
            ):
                try:
                    if stale_file.exists():
                        stale_file.unlink()
                except OSError:
                    pass

    @staticmethod
    def _read_prepared_bam_marker(marker_file: Path) -> tuple[Optional[Path], Optional[Path]]:
        """Read ``(prepared_bam_path, source_input_bam_path)`` from a BAM preparation marker file."""
        try:
            lines = [ln.strip() for ln in marker_file.read_text(encoding="utf-8").splitlines() if ln.strip()]
        except OSError:
            return None, None
        if not lines:
            return None, None
        prepared_path = Path(lines[0])
        source_path = Path(lines[1]) if len(lines) >= 2 else None
        return prepared_path, source_path

    def _prepared_bam_is_current(
        self,
        bam_file: Path,
        bai_file: Path,
        source_bam: Optional[Path] = None,
    ) -> bool:
        """Return True when a prepared BAM and its .bai exist and are at least as recent as source_bam."""
        if not bam_file.exists() or not bai_file.exists():
            return False
        bam_mtime_ns = bam_file.stat().st_mtime_ns
        bai_mtime_ns = bai_file.stat().st_mtime_ns
        if bai_mtime_ns < bam_mtime_ns:
            return False
        if source_bam is not None:
            if not source_bam.exists():
                return False
            if bam_mtime_ns < source_bam.stat().st_mtime_ns:
                return False
        return True

    def _build_bam_preparation_command(
        self,
        sample_id: str,
        input_bam: Path,
        prepared_bam: Path,
        marker_file: Path,
        threads: int,
        memory_gb: int,
    ) -> str:
        """Build a portable shell command that coordinate-sorts and indexes one BAM."""
        sort_memory_gb = max(1, int(memory_gb or 4) // max(1, int(threads or 1) + 1))
        quoted_input = shlex.quote(str(input_bam))
        quoted_output = shlex.quote(str(prepared_bam))
        quoted_marker = shlex.quote(str(marker_file))
        quoted_outdir = shlex.quote(str(prepared_bam.parent))
        return (
            "set -eu\n"
            f"mkdir -p {quoted_outdir}\n"
            f"INPUT_BAM={quoted_input}\n"
            f"OUTPUT_BAM={quoted_output}\n"
            f"MARKER_FILE={quoted_marker}\n"
            "if samtools view -H \"$INPUT_BAM\" | grep -q 'SO:coordinate'; then\n"
            '  PREPARED_BAM="$INPUT_BAM"\n'
            "else\n"
            '  rm -f "$OUTPUT_BAM" "${OUTPUT_BAM}.bai"\n'
            f'  samtools sort -@ {int(threads)} -m {sort_memory_gb}G -o "$OUTPUT_BAM" "$INPUT_BAM"\n'
            '  PREPARED_BAM="$OUTPUT_BAM"\n'
            "fi\n"
            'if [ ! -s "${PREPARED_BAM}.bai" ] || [ "${PREPARED_BAM}.bai" -ot "$PREPARED_BAM" ]; then\n'
            f'  samtools index -@ {int(threads)} "$PREPARED_BAM"\n'
            "fi\n"
            'printf \'%s\\n%s\\n\' "$PREPARED_BAM" "$INPUT_BAM" > "$MARKER_FILE"\n'
        )

    def run_bam_preparation(self) -> bool:
        """
        Prepare alignment BAMs once for downstream reuse.

        Coordinate-sorted and indexed BAMs are reused by alignment statistics,
        quantification, and multimapped-group analysis.
        """
        if self.ctx.skip_alignment:
            self.ctx.logger.info("Skipping BAM preparation because alignment is skipped")
            return True

        ckpt = self.ctx.checkpoint_manager
        force_rerun_bam_prep = False
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("bam_preparation"):
            user_choice = self.ctx._ask_user_rerun_stage("bam_preparation", "samtools")
            if user_choice is None:
                return False
            if user_choice is False:
                if self._load_prepared_bams_from_checkpoint():
                    return True
                ckpt.mark_stage_incomplete("bam_preparation")
            else:
                force_rerun_bam_prep = True
                ckpt.mark_stage_incomplete("bam_preparation")
                self.ctx.prepared_bam_results = None
                self.ctx.alignment_results = None

        if not self._load_alignment_results_from_checkpoint():
            self.ctx.logger.error("Alignment must be completed before BAM preparation")
            return False

        raw_alignment_snapshot = dict(self.ctx.alignment_results or {})
        bam_inputs = {}
        for sample_name, sample_info in raw_alignment_snapshot.items():
            bam_path = self._extract_bam_path(sample_info)
            if bam_path:
                bam_inputs[sample_name] = Path(bam_path)

        if not bam_inputs:
            self.ctx.logger.error("No BAM files found for BAM preparation")
            return False

        prep_dir = Path(self.ctx.output_dir) / "2.Alignment" / "bam_preparation"
        if not self.ctx.dryrun:
            prep_dir.mkdir(parents=True, exist_ok=True)

        task_threads, slurm_config = self.ctx._get_sample_parallel_resources("bam_preparation", len(bam_inputs))
        memory_gb = int(slurm_config.get("memory", self.ctx.memory or 16)) if self.ctx.slurm else int(self.ctx.memory or 16)
        commands = {}
        marker_files = {}
        prepared_results = {}

        prev_bam_meta = ckpt.get_stage_metadata("bam_preparation") if ckpt is not None else None
        prev_bam_outputs = prev_bam_meta.get("output_files", {}) if isinstance(prev_bam_meta, dict) else {}

        for sample_name, input_bam in bam_inputs.items():
            prepared_bam = prep_dir / f"{sample_name}_sorted.bam"
            marker_file = prep_dir / f"{sample_name}.prepared_bam.path"
            marker_files[sample_name] = marker_file

            if not self.ctx.dryrun and not input_bam.exists():
                self.ctx.logger.error(f"BAM file not found for {sample_name}: {input_bam}")
                return False

            prev_sample_info = prev_bam_outputs.get(sample_name) if isinstance(prev_bam_outputs, dict) else None
            ckpt_orig_str = prev_sample_info.get("original_bam") if isinstance(prev_sample_info, dict) else None
            ckpt_orig_path = Path(ckpt_orig_str) if ckpt_orig_str else None

            # Only reuse a prepared BAM if its recorded provenance matches input_bam AND its mtime >= input_bam
            reused = False
            if not force_rerun_bam_prep and not self.ctx.dryrun and marker_file.exists():
                reused_path, marked_source = self._read_prepared_bam_marker(marker_file)
                provenance = marked_source or ckpt_orig_path
                if (
                    reused_path is not None
                    and provenance is not None
                    and provenance.resolve() == input_bam.resolve()
                    and self._prepared_bam_is_current(
                        reused_path,
                        Path(str(reused_path) + ".bai"),
                        source_bam=input_bam,
                    )
                ):
                    if marked_source is None:
                        marker_file.write_text(f"{reused_path}\n{input_bam}\n", encoding="utf-8")
                    self.ctx.logger.info(f"Using existing prepared BAM for {sample_name}: {reused_path}")
                    reused = True

            if reused:
                continue

            if (
                not force_rerun_bam_prep
                and not self.ctx.dryrun
                and ckpt_orig_path is not None
                and ckpt_orig_path.resolve() == input_bam.resolve()
                and self._prepared_bam_is_current(
                    prepared_bam,
                    Path(str(prepared_bam) + ".bai"),
                    source_bam=input_bam,
                )
            ):
                marker_file.write_text(f"{prepared_bam}\n{input_bam}\n", encoding="utf-8")
                self.ctx.logger.info(f"Using existing prepared BAM for {sample_name}: {prepared_bam}")
            else:
                commands[sample_name] = self._build_bam_preparation_command(
                    sample_id=sample_name,
                    input_bam=input_bam,
                    prepared_bam=prepared_bam,
                    marker_file=marker_file,
                    threads=max(1, int(task_threads or 1)),
                    memory_gb=max(1, int(memory_gb or 16)),
                )

        try:
            if self.ctx.dryrun:
                self.ctx.dry_run_manager.simulate_command_execution(
                    stage_name="bam_preparation",
                    commands=commands or {sample: "reuse existing prepared BAM" for sample in bam_inputs},
                    execution_type="slurm" if self.ctx.slurm else "local",
                )
                for sample_name, input_bam in bam_inputs.items():
                    prepared_results[sample_name] = {
                        "bam": str(prep_dir / f"{sample_name}_sorted.bam"),
                        "original_bam": str(input_bam),
                        "bai": str(prep_dir / f"{sample_name}_sorted.bam.bai"),
                    }
            elif commands:
                self.ctx.logger.info(f"Preparing {len(commands)} BAM file(s) for downstream reuse")
                if self.ctx.slurm:
                    slurm_jobs = self.ctx.command_executor.execute_slurm(
                        commands=commands,
                        tool_name="bam_preparation",
                        job_name="bam_preparation",
                        outdir=str(prep_dir),
                        dependency=self.ctx._last_slurm_job_id,
                        slurm_config=slurm_config,
                    )
                    self.ctx._last_slurm_job_id = ",".join(slurm_jobs.values()) if slurm_jobs else ""
                else:
                    local_results = self.ctx.command_executor.execute_local(
                        commands=commands,
                        tool_name="bam_preparation",
                        outdir=str(prep_dir),
                        max_workers=int(slurm_config.get("local_jobs", 1)),
                    )
                    failed = [sample for sample, ok in local_results.items() if not ok]
                    if failed:
                        self.ctx.logger.error(f"BAM preparation failed for sample(s): {', '.join(failed)}")
                        return False

            if not self.ctx.dryrun:
                for sample_name, input_bam in bam_inputs.items():
                    marker_file = marker_files[sample_name]
                    marked_bam, _ = self._read_prepared_bam_marker(marker_file) if marker_file.exists() else (None, None)
                    prepared_path = marked_bam if marked_bam is not None else input_bam
                    bai_path = Path(str(prepared_path) + ".bai")
                    if not self._prepared_bam_is_current(prepared_path, bai_path, source_bam=input_bam):
                        self.ctx.logger.error(f"Prepared BAM or index is missing or stale for {sample_name}: {prepared_path}")
                        return False
                    prepared_results[sample_name] = {
                        "bam": str(prepared_path),
                        "original_bam": str(input_bam),
                        "bai": str(bai_path),
                    }

            prepared_results = self._merge_alignment_metadata(prepared_results, source_alignment=raw_alignment_snapshot)
            self.ctx.prepared_bam_results = prepared_results
            self.ctx.alignment_results = prepared_results
            if ckpt is not None:
                ckpt.mark_stage_complete(
                    "bam_preparation",
                    metadata={
                        "tool": "samtools",
                        "output_files": prepared_results,
                        "samples_processed": len(prepared_results),
                    },
                    dry_run=self.ctx.dryrun,
                )
            self.ctx.logger.info("BAM preparation completed successfully")
            return True

        except Exception as e:
            self.ctx.logger.error(f"BAM preparation failed: {e}")
            return False

    def run_alignment_statistics(self) -> bool:
        """Run alignment statistics using logs first when configured."""
        if not self.ctx.alignment_stats:
            self.ctx.logger.info("Skipping alignment statistics as requested")
            return True

        ckpt = self.ctx.checkpoint_manager
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("alignment_stats"):
            user_choice = self.ctx._ask_user_rerun_stage("alignment_stats", str(self.ctx.alignment_stats_source))
            if user_choice is None:
                return False
            if user_choice is False:
                self.ctx.logger.info("Alignment statistics already completed, skipping")
                return True
            ckpt.mark_stage_incomplete("alignment_stats")

        if not self._load_prepared_bams_from_checkpoint() and not self._load_alignment_results_from_checkpoint():
            self.ctx.logger.error("Alignment or BAM preparation must be completed before alignment statistics")
            return False

        if self.ctx.trimming_results is None and ckpt is not None and ckpt.is_stage_complete("trimming"):
            trim_meta = ckpt.get_stage_metadata("trimming") or {}
            if "output_files" in trim_meta:
                self.ctx.trimming_results = trim_meta["output_files"]

        self.ctx.logger.info(f"Calculating alignment statistics (source={self.ctx.alignment_stats_source})")
        try:
            from pyseqrna.modules.alignment import AlignmentStats

            trimmed_dict: Dict[str, Union[str, List[str]]] = {}
            if isinstance(self.ctx.trimming_results, dict):
                for sample_key, paths in self.ctx.trimming_results.items():
                    if isinstance(paths, (list, tuple)):
                        trimmed_dict[sample_key] = [str(p) for p in paths]
                    elif isinstance(paths, str):
                        trimmed_dict[sample_key] = paths

            alignment_stats_dir = Path(self.ctx.output_dir) / "2.Alignment" / "alignment_stats"
            _, align_stats_slurm_config = self.ctx._get_sample_parallel_resources("alignment_stats", len(self.ctx.sample_dict))
            stats_module = AlignmentStats(
                sample_dict=self.ctx.sample_dict,
                trimmed_dict=trimmed_dict,
                bam_dict=self.ctx.alignment_results or {},
                trimming_stats=self.ctx.trimming_stats_results,
                out_dir=str(alignment_stats_dir),
                cpu_threads=self.ctx.threads,
                paired=self.ctx._detect_paired_end_data(),
                logger=self.ctx.logger.logger,
                dryrun=self.ctx.dryrun,
                dry_run_manager=self.ctx.dry_run_manager,
                source=self.ctx.alignment_stats_source,
                alignment_tool=self.ctx.alignment_tool,
                slurm=self.ctx.slurm,
                slurm_config=align_stats_slurm_config,
            )

            stats_ok = stats_module.run()
            stats_exec = getattr(stats_module, "command_executor", None)
            stats_cmds = getattr(stats_exec, "executed_commands", None)
            if isinstance(stats_cmds, list):
                self.ctx.dry_run_manager.record_executed_commands(stats_cmds)
            if stats_ok is False:
                self.ctx.logger.error("Alignment statistics calculation reported failure")
                return False
            self.ctx.alignment_stats_results = (
                stats_ok if isinstance(stats_ok, dict) else dict(getattr(stats_module, "sample_stats", {}) or {})
            )
            summary = stats_module.summarize_results(self.ctx.alignment_stats_results)
            self.ctx.logger.info("Alignment statistics summary:")
            for line in summary.split("\n"):
                if line.strip():
                    self.ctx.logger.info(line)

            if ckpt is not None:
                ckpt.mark_stage_complete(
                    "alignment_stats",
                    metadata={
                        "tool": "alignment_stats",
                        "source": stats_module.resolved_source,
                        "output_dir": str(alignment_stats_dir),
                    },
                    dry_run=self.ctx.dryrun,
                )
            self.ctx.logger.info("Alignment statistics completed successfully")
            return True

        except Exception as e:
            self.ctx.logger.error(f"Alignment statistics failed: {e}")
            return False


__author__ = "Naveen Duhan"
