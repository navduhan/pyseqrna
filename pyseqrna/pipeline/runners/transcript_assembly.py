#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Transcript Assembly Runner

This module coordinates transcript assembly stages such as StringTie after BAM
preparation and before count quantification.

Classes:
    TranscriptAssemblyRunner: Runs configured transcript assembly tools.

:Created: June 17, 2025
:Updated: June 17, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from typing import Any, Dict

from ...modules.transcript_assembly import (
    create_transcript_assembler,
    get_available_transcript_assemblers,
)


class TranscriptAssemblyRunner:
    """Pipeline runner for transcript assembly."""

    def __init__(self, pipeline_context):
        """Initialize the transcript assembly stage runner with the active Pipeline context."""
        self.ctx = pipeline_context

    def run_transcript_assembly(self) -> bool:
        """Run transcript assembly with the configured assembler."""
        if self.ctx.resume != "all" and self.ctx.checkpoint_manager.is_stage_complete("transcript_assembly"):
            stage_metadata = self.ctx.checkpoint_manager.get_stage_metadata("transcript_assembly")
            completed_tool = stage_metadata.get("tool", "unknown") if stage_metadata else "unknown"

            if completed_tool == self.ctx.transcript_assembler:
                user_choice = self.ctx._ask_user_rerun_stage("transcript_assembly", completed_tool)
                if user_choice is None:
                    return False
                if user_choice is False:
                    self.ctx.transcript_assembly_results = stage_metadata or {}
                    self.ctx.logger.info("Transcript assembly already completed, skipping")
                    return True
                self.ctx.logger.info("Re-running transcript assembly stage")
                self.ctx.checkpoint_manager.mark_stage_incomplete("transcript_assembly")
            else:
                self.ctx.logger.warning(
                    "Transcript assembly completed with %s, but %s was requested.",
                    completed_tool,
                    self.ctx.transcript_assembler,
                )
                user_choice = self.ctx._ask_user_rerun_stage(
                    "transcript_assembly", f"{completed_tool} (different tool)", settings_changed=True
                )
                if user_choice is None:
                    return False
                if user_choice is False:
                    return True
                self.ctx.checkpoint_manager.mark_stage_incomplete("transcript_assembly")

        self.ctx.logger.info("Starting transcript assembly with %s", self.ctx.transcript_assembler)

        if (
            not self.ctx.alignment._load_prepared_bams_from_checkpoint()
            and not self.ctx.alignment._load_alignment_results_from_checkpoint()
        ):
            self.ctx.logger.error("Alignment must be completed before transcript assembly")
            return False

        available = get_available_transcript_assemblers()
        assembler_name = str(self.ctx.transcript_assembler).lower()
        if assembler_name not in available:
            self.ctx.logger.error(
                "Unsupported transcript assembler: %s. Available: %s",
                self.ctx.transcript_assembler,
                ", ".join(available),
            )
            return False

        try:
            transcript_dir = Path(self.ctx.output_dir) / "2.Alignment" / "transcript_assembly"
            self.ctx._clean_and_create_directory(transcript_dir, "transcript_assembly")

            bam_files = self._extract_bam_files(self.ctx.alignment_results)
            if not bam_files:
                self.ctx.logger.error("No BAM files found for transcript assembly")
                return False

            threads_per_task, slurm_config = self.ctx._get_sample_parallel_resources(
                f"{assembler_name}_transcript_assembly",
                len(bam_files),
            )

            assembler = create_transcript_assembler(
                assembler_name=assembler_name,
                bam_dict=bam_files,
                annotation_file=self.ctx.feature_file,
                out_dir=str(transcript_dir),
                param_dir=self.ctx.param_dir,
                slurm=self.ctx.slurm,
                dryrun=self.ctx.dryrun,
                job_id=self.ctx._last_slurm_job_id,
                cpu_threads=threads_per_task,
                memory=self.ctx.memory,
                logger=self.ctx.logger.logger,
                dry_run_manager=self.ctx.dry_run_manager,
                slurm_config=slurm_config,
                local_jobs=self.ctx.local_jobs,
                merge=self.ctx.stringtie_merge,
                estimate_abundance=self.ctx.stringtie_estimate_abundance,
                ballgown=self.ctx.stringtie_ballgown,
            )

            results = assembler.run()
            self.ctx.transcript_assembly_results = results

            if hasattr(assembler, "command_executor") and hasattr(assembler.command_executor, "executed_commands"):
                self.ctx.dry_run_manager.record_executed_commands(assembler.command_executor.executed_commands)

            metadata = self.ctx._convert_numpy_for_json(
                {
                    "tool": assembler_name,
                    "output_directory": str(transcript_dir),
                    "output_files": results.get("output_files", {}),
                    "assembly_list": results.get("assembly_list"),
                    "merged_gtf": results.get("merged_gtf"),
                    "samples_processed": results.get("samples_processed", len(bam_files)),
                    "merge": results.get("merged", False),
                    "estimate_abundance": results.get("estimate_abundance", False),
                    "ballgown": results.get("ballgown", False),
                }
            )

            self.ctx.checkpoint_manager.mark_stage_complete(
                "transcript_assembly",
                metadata=metadata,
                dry_run=self.ctx.dryrun,
            )
            self.ctx.logger.info("Transcript assembly completed successfully")
            return True

        except Exception:
            self.ctx.logger.exception("Transcript assembly failed")
            return False

    def _extract_bam_files(self, alignment_results: Dict[str, Any]) -> Dict[str, str]:
        """Extract sample-keyed BAM paths from alignment metadata."""
        bam_files = {}
        for sample_name, file_info in (alignment_results or {}).items():
            bam_path = self.ctx._extract_bam_path(file_info)
            if isinstance(bam_path, str) and bam_path.endswith(".bam"):
                bam_files[sample_name] = bam_path
        return bam_files

__author__ = "Naveen Duhan"
