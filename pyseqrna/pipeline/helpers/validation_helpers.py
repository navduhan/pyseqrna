#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Parameter, Stage Output, and Paired-End Input Validation Helpers

This module implements fail-fast initialization parameter checks, checkpoint file
integrity verification, stage result validation, and paired-end versus single-end
FASTQ layout detection and interactive user confirmation for ``Pipeline``.

Features:
    - Range, enum, and tool-registry validation for ``Pipeline.__init__`` settings
    - Detailed file-existence and size-tolerance checks for checkpoint outputs
    - Sample-level paired-end FASTQ pattern detection and mismatch guardrails
    - Safe TTY detection preventing interactive prompts on SLURM or batch runs

Dependencies:
    - Python packages: pathlib, sys, typing
    - Internal modules: pyseqrna.modules, pyseqrna.utils.file_manager

Classes / Functions / Exceptions:
    - ValidationHelpersMixin: Mixin supplying parameter, stage, and FASTQ validation methods.

:Created: May 20, 2021
:Updated: August 19, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from pathlib import Path
import sys
from typing import Dict

from ...modules.alignment import get_available_aligners
from ...modules.quality import get_available_quality_tools
from ...modules.quantification import get_available_quantifiers
from ...modules.transcript_assembly import get_available_transcript_assemblers
from ...modules.trimming import get_available_trimmers


class ValidationHelpersMixin:
    """
    Mixin providing initialization validation, stage output checks, and paired-end detection.
    """

    def _validate_init_params(self) -> None:
        """Validate critical initialization parameters before running the pipeline."""
        prob_params = (
            ("fdr_threshold", self.fdr_threshold),
            ("pvalue_threshold", self.pvalue_threshold),
            ("go_pvalue_threshold", self.go_pvalue_threshold),
            ("kegg_pvalue_threshold", self.kegg_pvalue_threshold),
            ("go_fdr_threshold", self.go_fdr_threshold),
            ("kegg_fdr_threshold", self.kegg_fdr_threshold),
        )
        for name, val in prob_params:
            if not (0 < float(val) <= 1):
                raise ValueError(f"{name} must be in (0, 1], got {val}")

        if self.enrichment_direction not in {"all", "up_down", "both"}:
            raise ValueError("enrichment_direction must be one of: all, up_down, both")
        if self.go_simplify is not None and not (0 < float(self.go_simplify) < 1):
            raise ValueError("go_simplify must be in (0, 1) when provided")
        if int(self.threads) < 1:
            raise ValueError(f"threads must be >= 1, got {self.threads}")
        if int(self.memory) < 1:
            raise ValueError(f"memory must be >= 1 GB, got {self.memory}")
        if int(self.local_jobs) < 1:
            raise ValueError(f"local_jobs must be >= 1, got {self.local_jobs}")
        if int(self.slurm_array_max_parallel) < 1:
            raise ValueError(f"slurm_array_max_parallel must be >= 1, got {self.slurm_array_max_parallel}")
        if int(self.slurm_cpus_per_task) < 0:
            raise ValueError(f"slurm_cpus_per_task must be >= 0, got {self.slurm_cpus_per_task}")
        if int(self.slurm_memory_per_task) < 0:
            raise ValueError(f"slurm_memory_per_task must be >= 0, got {self.slurm_memory_per_task}")
        if float(self.slurm_wait_timeout_hours) <= 0:
            raise ValueError(f"slurm_wait_timeout_hours must be > 0, got {self.slurm_wait_timeout_hours}")
        if self.resume_policy not in {"skip", "rerun", "fail", "prompt"}:
            raise ValueError("resume_policy must be one of: skip, rerun, fail, prompt")
        if self.alignment_stats_source not in {"auto", "logs", "bam"}:
            raise ValueError("alignment_stats_source must be one of: auto, logs, bam")

        transcript_assemblers = get_available_transcript_assemblers()
        if str(self.transcript_assembler).lower() not in transcript_assemblers:
            raise ValueError(
                f"Unknown transcript_assembler: {self.transcript_assembler!r}. Available: {', '.join(transcript_assemblers)}"
            )
        if self.quantification_annotation not in {"reference", "stringtie", "both"}:
            raise ValueError("quantification_annotation must be one of: reference, stringtie, both")
        if self.downstream_count_source not in {"reference", "stringtie"}:
            raise ValueError("downstream_count_source must be one of: reference, stringtie")
        if self.quantification_annotation == "reference" and self.downstream_count_source != "reference":
            raise ValueError("downstream_count_source must be reference when quantification_annotation is reference")
        if self.quantification_annotation == "stringtie" and self.downstream_count_source != "stringtie":
            raise ValueError("downstream_count_source must be stringtie when quantification_annotation is stringtie")
        if self.quantification_annotation in {"stringtie", "both"} and not self.enable_transcript_assembly:
            raise ValueError("StringTie quantification requires run_transcript_assembly=True")
        if self.quantification_annotation in {"stringtie", "both"} and not self.stringtie_merge:
            raise ValueError("StringTie quantification requires stringtie_merge=True")
        if int(self.volcano_label_top_n) < 0:
            raise ValueError("volcano_label_top_n must be >= 0")
        if int(self.upset_min_intersection) < 1:
            raise ValueError("upset_min_intersection must be >= 1")
        if int(self.upset_max_intersections) < 1:
            raise ValueError("upset_max_intersections must be >= 1")

        quality_tools = get_available_quality_tools()
        if str(self.quality_tool).lower() not in quality_tools:
            raise ValueError(f"Unknown quality_tool: {self.quality_tool!r}. Available: {', '.join(quality_tools)}")
        trimmers = get_available_trimmers()
        if str(self.trimming_tool).lower() not in trimmers:
            raise ValueError(f"Unknown trimming_tool: {self.trimming_tool!r}. Available: {', '.join(trimmers)}")
        aligners = get_available_aligners()
        if str(self.alignment_tool).lower() not in aligners:
            raise ValueError(f"Unknown alignment_tool: {self.alignment_tool!r}. Available: {', '.join(aligners)}")
        quantifiers = get_available_quantifiers()
        quant_method = str(self.quant_method).lower()
        if quant_method not in {str(item).lower() for item in quantifiers}:
            raise ValueError(f"Unknown quant_method: {self.quant_method!r}. Available: {', '.join(quantifiers)}")

    def _can_prompt_user(self) -> bool:
        """Return ``True`` when running interactively on a local TTY outside SLURM."""
        return (not self.slurm) and sys.stdin.isatty()

    def _validate_stage_files(self, stage_name: str, metadata: dict) -> bool:
        """
        Validate checkpoint-recorded stage output files including existence and size tolerance.

        Args:
            stage_name: Name of the stage being validated.
            metadata: Stage metadata dictionary loaded from ``CheckpointManager``.

        Returns:
            bool: ``True`` if all recorded files exist within a 1% byte-size tolerance.
        """
        if not metadata:
            self.logger.warning(f"No metadata found for {stage_name}")
            return False

        detailed_files = metadata.get("detailed_output_files", {})
        if not detailed_files:
            self.logger.warning(f"No detailed file information for {stage_name}")
            return True

        all_valid = True
        total_size = 0
        self.logger.info(f"Validating {stage_name} output files:")

        for file_path, file_info in detailed_files.items():
            if file_info.get("exists", False):
                current_path = Path(file_path)
                if current_path.exists():
                    current_size = current_path.stat().st_size
                    expected_size = file_info.get("size_bytes", 0)
                    size_diff = abs(current_size - expected_size) / expected_size if expected_size > 0 else 0

                    if size_diff <= 0.01:
                        self.logger.info(f"  OK: {current_path.name}: {file_info.get('size_mb', 0)} MB")
                        total_size += current_size
                    else:
                        actual_mb = round(current_size / (1024 * 1024), 2)
                        self.logger.warning(
                            f"  WARNING: {current_path.name}: Size mismatch "
                            f"(expected {file_info.get('size_mb', 0)} MB, got {actual_mb} MB)"
                        )
                        all_valid = False
                else:
                    safe_filename = str(current_path.name).replace("\n", "").replace("\r", "").replace("\t", "")
                    self.logger.error(f"  ERROR: {safe_filename}: File missing")
                    all_valid = False
            else:
                self.logger.error(f"  ERROR: {file_path}: {file_info.get('error', 'Unknown error')}")
                all_valid = False

        if all_valid:
            self.logger.info(
                f"All {stage_name} files validated successfully (Total: {round(total_size / (1024 * 1024), 2)} MB)"
            )
        else:
            self.logger.warning(f"WARNING: Some {stage_name} files failed validation")

        return all_valid

    def validate_stage_results(self, stage_name: str, results: Dict) -> bool:
        """
        Verify that all file and directory paths in a stage ``results`` dictionary exist on disk.

        Args:
            stage_name: Name of the stage whose results are checked.
            results: Sample- or label-keyed output mapping.

        Returns:
            bool: ``True`` if ``results`` is non-empty and every referenced path exists.
        """
        if not results:
            self.logger.warning(f"No results to validate for stage: {stage_name}")
            return False

        all_valid = True
        metadata_keys = {"job_id", "slurm_job_id", "dependency", "status", "tool", "command"}

        for sample_name, result_path in results.items():
            if isinstance(result_path, (list, tuple)):
                for path in result_path:
                    if not Path(path).exists():
                        self.logger.warning(f"Missing result file for {stage_name} {sample_name}: {path}")
                        all_valid = False
            elif isinstance(result_path, dict):
                for file_type, path in result_path.items():
                    if file_type in metadata_keys:
                        continue
                    if isinstance(path, str) and not Path(path).exists():
                        self.logger.warning(f"Missing {file_type} file for {stage_name} {sample_name}: {path}")
                        all_valid = False
            elif isinstance(result_path, str):
                if not Path(result_path).exists():
                    self.logger.warning(f"Missing result for {stage_name} {sample_name}: {result_path}")
                    all_valid = False

        if all_valid:
            self.logger.info(f"All {stage_name} results validated successfully")
        else:
            self.logger.warning(f"Some {stage_name} results are missing or invalid")

        return all_valid

    def _detect_paired_end_data(self) -> bool:
        """
        Detect whether input samples are paired-end with mismatch guardrails and caching.

        Returns:
            bool: ``True`` when paired-end processing should be used, ``False`` for single-end.

        Raises:
            ValueError: If ``--paired`` is forced on single-end inputs in non-interactive mode.
        """
        if self._paired_end_cache is not None:
            return self._paired_end_cache

        if not self.sample_dict:
            self.logger.warning("No sample data available for paired-end detection")
            self._paired_end_cache = False
            return self._paired_end_cache

        appears_paired = self._check_if_data_appears_paired()

        if self.force_paired:
            if not appears_paired:
                if self.dryrun:
                    self.logger.warning("User specified --paired but data appears to be single-end (dry-run mode)")
                    self._paired_end_cache = True
                    return self._paired_end_cache
                if not self._can_prompt_user():
                    raise ValueError(
                        "User specified paired-end mode, but input files appear single-end. "
                        "Non-interactive runs cannot ask for confirmation; fix the sample sheet "
                        "or disable paired-end mode."
                    )
                self._paired_end_cache = self._confirm_forced_paired_with_single_data()
                return self._paired_end_cache
            self.logger.info("Using paired-end mode (user specified --paired)")
            self._paired_end_cache = True
            return self._paired_end_cache

        if self.force_single_end:
            if appears_paired:
                if self.dryrun:
                    self.logger.warning("User specified --single-end but data appears to be paired-end (dry-run mode)")
                    self._paired_end_cache = False
                    return self._paired_end_cache
                if not self._can_prompt_user():
                    self.logger.warning(
                        "User specified single-end mode but data appears paired-end; "
                        "continuing with single-end mode in non-interactive run"
                    )
                    self._paired_end_cache = False
                    return self._paired_end_cache
                self._paired_end_cache = self._confirm_forced_single_with_paired_data()
                return self._paired_end_cache
            self.logger.info("Using single-end mode (user specified --single-end)")
            self._paired_end_cache = False
            return self._paired_end_cache

        if appears_paired:
            if self.dryrun:
                self.logger.info("Auto-detected paired-end data (dry-run mode)")
                self._paired_end_cache = True
                return self._paired_end_cache
            if not self._can_prompt_user():
                self.logger.info("Auto-detected paired-end data; using paired-end mode in non-interactive run")
                self._paired_end_cache = True
                return self._paired_end_cache
            self._paired_end_cache = self._confirm_paired_end_with_user()
            return self._paired_end_cache

        self.logger.info("Auto-detected single-end data")
        self._paired_end_cache = False
        return self._paired_end_cache

    def _check_if_data_appears_paired(self) -> bool:
        """Inspect sample-sheet filename patterns to determine whether majority of samples are paired-end."""
        paired_samples = 0
        total_samples = len(self.sample_dict)
        r1_patterns = ("_r1", "_1", ".r1", "_1.")
        r2_patterns = ("_r2", "_2", ".r2", "_2.")

        for sample_id, sample_info in self.sample_dict.items():
            if len(sample_info) >= 4:
                file1 = sample_info[2] if len(sample_info) > 2 else ""
                file2 = sample_info[3] if len(sample_info) > 3 else ""
                has_r1 = any(pat in file1.lower() for pat in r1_patterns)
                has_r2 = any(pat in file2.lower() for pat in r2_patterns)
                if has_r1 and has_r2:
                    paired_samples += 1
                    self.logger.debug(f"Sample {sample_id} appears paired-end: {file1} & {file2}")

        is_paired = paired_samples > (total_samples * 0.5)
        if is_paired:
            self.logger.debug(f"Found {paired_samples}/{total_samples} samples with paired-end patterns")
        return is_paired

    def _confirm_paired_end_with_user(self) -> bool:
        """Prompt user interactively to confirm paired-end versus single-end execution."""
        try:
            from ...utils.file_manager import colored_output

            print(colored_output("\nPAIRED-END DATA DETECTED", "yellow"))
            print(colored_output("Your data appears to contain paired-end reads (R1/R2 files).", "white"))
            print(colored_output("How would you like to proceed?\n", "white"))
            print(colored_output("Options:", "cyan"))
            print(colored_output("  [P] Paired-end mode (recommended) - Use both R1 and R2 files", "white"))
            print(colored_output("  [S] Single-end mode - Use only R1 files", "white"))
            print(colored_output("  [A] Abort - Exit to review data", "white"))

            while True:
                try:
                    choice = input(colored_output("\nYour choice [P/S/A]: ", "green")).strip().upper()
                    if choice in {"P", "PAIRED", "PAIRED-END"}:
                        self.logger.info("User confirmed paired-end mode")
                        return True
                    if choice in {"S", "SINGLE", "SINGLE-END"}:
                        self.logger.info("User selected single-end mode for paired data")
                        return False
                    if choice in {"A", "ABORT", "EXIT", "Q", "QUIT"}:
                        self.logger.info("User chose to abort for data review")
                        raise ValueError("Pipeline aborted by user for data review")
                    print(colored_output("Invalid choice. Please enter P, S, or A.", "red"))
                except KeyboardInterrupt as exc:
                    print(colored_output("\n\nPipeline interrupted by user.", "red"))
                    raise ValueError("Pipeline interrupted by user") from exc
        except ImportError:
            print("\nPAIRED-END DATA DETECTED")
            print("Your data appears to contain paired-end reads (R1/R2 files).")
            while True:
                try:
                    choice = input("Use paired-end mode? [Y/n]: ").strip().lower()
                    if choice in {"", "y", "yes"}:
                        return True
                    if choice in {"n", "no"}:
                        return False
                    print("Please enter Y or N.")
                except KeyboardInterrupt as exc:
                    raise ValueError("Pipeline interrupted by user") from exc

    def _confirm_forced_paired_with_single_data(self) -> bool:
        """Prompt user interactively when ``--paired`` was specified on apparent single-end data."""
        try:
            from ...utils.file_manager import colored_output

            print(colored_output("\nWARNING: DATA TYPE MISMATCH", "red"))
            print(colored_output("You specified --paired but your data appears to be single-end.", "white"))
            print(colored_output("This might cause errors during processing.\n", "white"))
            print(colored_output("Options:", "cyan"))
            print(colored_output("  [C] Continue with paired-end mode (may cause errors)", "white"))
            print(colored_output("  [A] Abort - Exit to review data and remove --paired flag", "white"))

            while True:
                try:
                    choice = input(colored_output("\nYour choice [C/A]: ", "green")).strip().upper()
                    if choice in {"C", "CONTINUE"}:
                        self.logger.warning("User chose to continue with --paired despite single-end data")
                        return True
                    if choice in {"A", "ABORT", "EXIT", "Q", "QUIT"}:
                        self.logger.info("User chose to abort due to data type mismatch")
                        raise ValueError("Pipeline aborted due to --paired flag with single-end data")
                    print(colored_output("Invalid choice. Please enter C or A.", "red"))
                except KeyboardInterrupt as exc:
                    print(colored_output("\n\nPipeline interrupted by user.", "red"))
                    raise ValueError("Pipeline interrupted by user") from exc
        except ImportError:
            print("\nWARNING: DATA TYPE MISMATCH")
            print("You specified --paired but your data appears to be single-end.")
            while True:
                try:
                    choice = input("Continue with paired-end mode anyway? [y/N]: ").strip().lower()
                    if choice in {"y", "yes"}:
                        return True
                    if choice in {"", "n", "no"}:
                        raise ValueError("Pipeline aborted due to data type mismatch")
                    print("Please enter Y or N.")
                except KeyboardInterrupt as exc:
                    raise ValueError("Pipeline interrupted by user") from exc

    def _confirm_forced_single_with_paired_data(self) -> bool:
        """Prompt user interactively when ``--single-end`` was specified on apparent paired-end data."""
        try:
            from ...utils.file_manager import colored_output

            print(colored_output("\nWARNING: DATA TYPE MISMATCH", "yellow"))
            print(colored_output("You specified --single-end but your data appears to be paired-end.", "white"))
            print(colored_output("You might be missing out on better analysis with paired-end mode.\n", "white"))
            print(colored_output("Options:", "cyan"))
            print(colored_output("  [C] Continue with single-end mode (only use R1 files)", "white"))
            print(colored_output("  [A] Abort - Exit to review data and remove --single-end flag", "white"))

            while True:
                try:
                    choice = input(colored_output("\nYour choice [C/A]: ", "green")).strip().upper()
                    if choice in {"C", "CONTINUE"}:
                        self.logger.warning("User chose to continue with --single-end despite paired-end data")
                        return False
                    if choice in {"A", "ABORT", "EXIT", "Q", "QUIT"}:
                        self.logger.info("User chose to abort due to data type mismatch")
                        raise ValueError("Pipeline aborted due to --single-end flag with paired-end data")
                    print(colored_output("Invalid choice. Please enter C or A.", "red"))
                except KeyboardInterrupt as exc:
                    print(colored_output("\n\nPipeline interrupted by user.", "red"))
                    raise ValueError("Pipeline interrupted by user") from exc
        except ImportError:
            print("\nWARNING: DATA TYPE MISMATCH")
            print("You specified --single-end but your data appears to be paired-end.")
            while True:
                try:
                    choice = input("Continue with single-end mode anyway? [C/A]: ").strip().upper()
                    if choice in {"C", "CONTINUE"}:
                        return False
                    if choice in {"A", "ABORT", "EXIT", "Q", "QUIT"}:
                        raise ValueError("Pipeline aborted due to data type mismatch")
                    print("Please enter C or A.")
                except KeyboardInterrupt as exc:
                    raise ValueError("Pipeline interrupted by user") from exc


__author__ = "Naveen Duhan"
