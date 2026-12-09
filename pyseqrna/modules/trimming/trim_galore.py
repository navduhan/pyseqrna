#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Trim Galore Read Trimmer Module

This module provides functionality for trimming sequencing reads using Trim Galore,
a wrapper tool around Cutadapt and FastQC. It automates quality control and adapter trimming
for eukaryotic and prokaryotic RNA-seq read libraries, supporting single-end and paired-end modes.

Features:
    - High-throughput adapter and quality trimming via Trim Galore / Cutadapt
    - Automatic single-end and paired-end sequencing reads validation and trimming
    - FastQC integration for pre- and post-trim quality control assessment
    - Intelligent CPU resource scaling using the `--cores` setting resolved via ResourceManager
    - Execution scheduling supporting SLURM cluster execution and multi-threaded local runs
    - Consistent output renaming using sample basenames (e.g. `_val_1.fq.gz` / `_val_2.fq.gz`)

Configuration:
    Configured via `trim_galore.ini` under the `[trim_galore]` section, allowing options
    for quality thresholds, adapter sequences, stringency, and read parameters. Tool paths
    and execution variables are passed using constructor parameters.

Dependencies:
    - Trim Galore: Must be installed and available in system PATH
    - Cutadapt: Required backend dependency for Trim Galore
    - FastQC: Optional dependency for automated quality reports

Classes / Functions / Exceptions:
    - TrimGaloreTrimmer: ReadTrimmer subclass implementing Trim Galore execution methods.

:Created: May 20, 2021
:Updated: January 15, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import shutil
import subprocess
from typing import Any, Dict, List, Tuple, Union
from pathlib import Path

from .base import ReadTrimmer, TrimmingError
from ...utils.command_builder import join_command, split_option


class TrimGaloreTrimmer(ReadTrimmer):
    """
    Trim Galore implementation of the ReadTrimmer interface.

    Trim Galore is a wrapper around Cutadapt and FastQC that provides
    automated quality and adapter trimming optimized for Illumina data.
    """

    def __init__(self, **kwargs: Any) -> None:
        """Initialize TrimGalore trimmer with tool-specific attributes."""
        self.name = "trim_galore"
        self.has_fastqc = True  # Trim Galore has built-in FastQC support
        self._pre_run_snapshot: Dict[str, Dict[str, Tuple[int, int, int]]] = {}

        super().__init__(**kwargs)

    def _init_specific(self, **kwargs: Any) -> None:
        """
        Perform TrimGalore-specific initialization after base initialization.

        Args:
            **kwargs: Additional keyword arguments
        """
        # Initialize has_fastqc attribute to False by default
        self.has_fastqc = False

        # Ensure paired attribute exists (inherited from parent but add as a safeguard)
        # This prevents errors like "'TrimGaloreTrimmer' object has no attribute 'paired'"
        if not hasattr(self, "paired"):
            self.paired = kwargs.get("paired", False)

        # Check for Trim Galore executable
        trim_galore_path = shutil.which("trim_galore")
        if trim_galore_path is None:
            if self.dryrun:
                self.logger.warning("Trim Galore executable not found in PATH; continuing because dry-run mode is enabled")
                trim_galore_path = "trim_galore"
            else:
                self.logger.error("Trim Galore executable not found in system PATH")
                raise TrimmingError("Trim Galore executable not found in system PATH")

        self.executable_path = trim_galore_path
        self.logger.debug(f"Found Trim Galore at: {self.executable_path}")

        # Check for Cutadapt dependency
        cutadapt_path = shutil.which("cutadapt")
        if cutadapt_path is None:
            self.logger.warning("Cutadapt not found in PATH - Trim Galore requires this dependency")
        else:
            self.logger.debug(f"Found Cutadapt at: {cutadapt_path}")

        # Check for FastQC (optional)
        fastqc_path = shutil.which("fastqc")
        if fastqc_path is None:
            self.logger.warning("FastQC not found in PATH - QC reports will not be generated")
        else:
            self.logger.debug(f"Found FastQC at: {fastqc_path}")
            self.has_fastqc = True

        # Load configuration once during initialization
        self.trim_galore_config = self.load_config("trim_galore.ini")
        if not self.trim_galore_config:
            raise TrimmingError("Failed to load configuration file: trim_galore.ini")

        # Pre-resolve thread counts in config to avoid repeated ResourceManager calls
        self._resolve_config_threads()

        self.logger.debug(f"TrimGalore trimmer initialization complete. FastQC available: {self.has_fastqc}")

    def _resolve_config_threads(self) -> None:
        """Pre-resolve thread counts in config to avoid repeated ResourceManager calls."""
        trim_galore_config = self.trim_galore_config.get("trim_galore", {})

        for key, value in list(trim_galore_config.items()):
            if value and value.strip() != "NA":
                arg_parts = value.split()
                arg_key = arg_parts[0]

                # Check if this is a cores parameter (Trim Galore uses --cores)
                if arg_key in {"--cores", "-cores"}:
                    # Extract thread count from config
                    config_threads = None
                    if len(arg_parts) > 1:
                        try:
                            config_threads = int(arg_parts[1])
                        except (ValueError, IndexError):
                            self.logger.warning(f"Could not parse thread count from config: {value}")

                    # Use ResourceManager to determine thread count once
                    if config_threads is not None:
                        resolved_threads = self.resource_manager.resolve_threads(config_threads)
                        # Replace with the resolved thread count
                        trim_galore_config[key] = f"--cores {resolved_threads}"
                    else:
                        # If thread count couldn't be parsed, use the auto-determined count
                        trim_galore_config[key] = f"--cores {self.cpu_threads}"

                # Check older Trim Galore style thread parameters (using -j or --threads)
                elif "--threads" in arg_key or "-j" in arg_key:
                    self.logger.warning("Trim Galore now prefers --cores instead of --threads or -j")

                    # Extract thread count from config
                    config_threads = None
                    if len(arg_parts) > 1:
                        try:
                            config_threads = int(arg_parts[1])
                        except (ValueError, IndexError):
                            self.logger.warning(f"Could not parse thread count from config: {value}")

                    # Use ResourceManager to determine thread count once
                    resolved_threads = (
                        self.resource_manager.resolve_threads(config_threads) if config_threads else self.cpu_threads
                    )

                    # Replace with the recommended --cores parameter
                    trim_galore_config[key] = f"--cores {resolved_threads}"

    def _effective_cores(self) -> int:
        """
        Translate allocated per-sample OS thread budget into Trim Galore ``--cores``.

        Trim Galore's ``--cores N`` multiplies across ``cutadapt`` and ``pigz`` streams
        (``actual OS threads ~= 3 * N + 3`` for paired-end reads) and is capped at ``8``.
        For a 24-thread sample budget, ``(24 - 3) // 3 = 7`` utilizes all ~24 OS threads.
        """
        budget = max(1, int(self.cpu_threads or 1))
        if budget < 5:
            return 1
        return min(8, max(2, (budget - 3) // 3))

    def _get_trimmer_command(self) -> str:
        """
        Get the command for Trim Galore.

        Returns:
            str: Command name for Trim Galore
        """
        return "trim_galore"

    def get_version(self) -> str:
        """
        Get the version of Trim Galore.

        Returns:
            str: Version string of Trim Galore

        Raises:
            TrimmingError: If version check fails
        """
        try:
            cmd = [self.executable_path, "--version"]
            result = subprocess.run(cmd, shell=False, capture_output=True, text=True)

            if result.returncode == 0:
                # Extract version from output
                for line in result.stdout.splitlines():
                    if "version" in line.lower():
                        return line.strip()

                # If no version line found, return first line
                return result.stdout.strip().split("\n")[0]
            else:
                return "Unknown (installed but version check failed)"
        except Exception as e:
            self.logger.error(f"Failed to get Trim Galore version: {str(e)}")
            return "Unknown"

    def prepare_command(self, sample_name: str, reads: List[str]) -> str:
        """
        Prepare Trim Galore command for the given sample.

        Args:
            sample_name: Name of the sample
            reads: List of read files [R1] or [R1, R2]

        Returns:
            str: Command string to run Trim Galore

        Raises:
            TrimmingError: If command preparation fails
        """
        # Use configuration loaded during initialization
        config = self.trim_galore_config

        # Get trim_galore-specific config
        trim_galore_config = config.get("trim_galore", {})

        # Use the quality and trimming directory created by pipeline
        quality_trim_dir = Path(self.out_dir) / "1.Quality_and_trimming"
        output_dir = quality_trim_dir / f"{self.name}_results"

        # Create tool-specific directory if it doesn't exist
        if not self.dryrun:
            output_dir.mkdir(parents=True, exist_ok=True)

        self.logger.debug(f"Using output directory: {output_dir}")

        # Prepare output file paths
        self.prepare_output_file(sample_name)

        # Build Trim Galore arguments from config
        trim_galore_args = []

        # Track if cores/threads or compression parameters are already included
        has_cores_param = False
        has_gzip_param = False
        has_dont_gzip_param = False

        effective_cores = self._effective_cores()

        # Process other arguments
        for key, value in trim_galore_config.items():
            raw_val = "" if value is None else str(value).strip()
            if raw_val.upper() == "NA":
                continue
            if str(key).startswith("-"):
                if not raw_val:
                    arg_parts = split_option(str(key))
                elif raw_val.startswith("-"):
                    arg_parts = split_option(raw_val)
                else:
                    arg_parts = split_option(f"{key} {raw_val}")
            else:
                arg_parts = split_option(raw_val)
            if not arg_parts:
                continue
            arg_key = arg_parts[0]

            # Skip outdir/basename parameters as we set them manually
            if key == "outdir" or arg_key in {"-o", "--output_dir", "--outdir", "--basename"}:
                self.logger.debug(f"Skipping output parameter from config: {value}")
                continue

            if arg_key == "--gzip":
                has_gzip_param = True
            elif arg_key == "--dont_gzip":
                has_dont_gzip_param = True

            # Cores/threads are translated from the per-sample thread budget
            if arg_key in {"--cores", "-cores", "-j", "--threads"}:
                has_cores_param = True
                trim_galore_args.extend(["--cores", str(effective_cores)])
                continue

            trim_galore_args.extend(arg_parts)

        # Add cores parameter if not already included in config
        if not has_cores_param:
            trim_galore_args.extend(["--cores", str(effective_cores)])
            self.logger.debug(f"Adding cores parameter: --cores {effective_cores}")

        # Request gzipped output by default unless --dont_gzip was explicitly requested
        if not has_gzip_param and not has_dont_gzip_param:
            trim_galore_args.append("--gzip")

        # Build final command
        command_parts = [self.executable_path]

        # Add output directory
        command_parts.extend(["-o", str(output_dir)])

        # Add basename to use sample name for output files
        command_parts.extend(["--basename", sample_name])

        # Add paired option if needed
        if self.paired:
            if len(reads) < 2:
                raise TrimmingError(f"Paired-end mode requires 2 read files, but only {len(reads)} provided for {sample_name}")
            command_parts.append("--paired")

        # Add other Trim Galore arguments (post-trim FastQC is handled by Stage 3 quality_trim)
        command_parts.extend(trim_galore_args)

        # Add input file paths
        if self.paired:
            command_parts.extend([reads[0], reads[1]])
        else:
            if len(reads) < 1:
                raise TrimmingError(f"No read file provided for {sample_name}")
            command_parts.append(reads[0])

        # Join all command parts into a single command string
        cmd = join_command(command_parts)
        self.logger.debug(f"Prepared Trim Galore command for {sample_name}: {cmd}")
        return cmd

    def validate_output_files(self, output_files: Union[str, Tuple[str, str]]) -> bool:
        """
        Validate that trimming output files exist and are not empty.

        Args:
            output_files: Output file path(s)

        Returns:
            True if output files exist and are valid
        """
        if self.dryrun:
            return True
        return super().validate_output_files(output_files)

    def _uses_dont_gzip(self) -> bool:
        """
        Check whether ``--dont_gzip`` is configured under ``[trim_galore]``.

        Returns:
            bool: True when uncompressed trimmed output was explicitly requested.
        """
        trim_galore_config = self.trim_galore_config.get("trim_galore", {})
        for key, value in trim_galore_config.items():
            raw_val = "" if value is None else str(value).strip()
            if raw_val.upper() == "NA":
                continue
            if str(key).strip() == "--dont_gzip" or "--dont_gzip" in split_option(raw_val):
                return True
        return False

    def prepare_output_file(self, sample_name: str) -> Union[str, Tuple[str, str]]:
        """
        Override base method to return the expected trimmed file path(s).

        Args:
            sample_name: Name of the sample

        Returns:
            Path (single-end) or ``(R1, R2)`` tuple (paired-end) to the trimmed file(s) for the sample.
        """
        quality_trim_dir = Path(self.out_dir) / "1.Quality_and_trimming"
        output_dir = quality_trim_dir / f"{self.name}_results"

        if not self.dryrun:
            output_dir.mkdir(parents=True, exist_ok=True)

        ext = "fq" if self._uses_dont_gzip() else "fq.gz"
        if self.paired:
            trimmed_file_r1 = output_dir / f"{sample_name}_val_1.{ext}"
            trimmed_file_r2 = output_dir / f"{sample_name}_val_2.{ext}"
            return (str(trimmed_file_r1), str(trimmed_file_r2))
        trimmed_file = output_dir / f"{sample_name}_trimmed.{ext}"
        return str(trimmed_file)

    def _candidate_extensions(self) -> Tuple[str, ...]:
        """Return candidate trimmed FASTQ suffixes ordered by configuration preference."""
        return ("fq", "fq.gz", "fastq", "fastq.gz") if self._uses_dont_gzip() else ("fq.gz", "fq", "fastq.gz", "fastq")

    @staticmethod
    def _file_signature(path: Path) -> Tuple[int, int, int]:
        """Return ``(st_mtime_ns, st_ctime_ns, st_size)`` signature for staleness detection."""
        st = path.stat()
        return (st.st_mtime_ns, st.st_ctime_ns, st.st_size)

    def _before_execute_commands(self, sample_names: List[str]) -> None:
        """Snapshot pre-existing trimmed FASTQ candidates so reruns never pick untouched stale files."""
        output_dir = Path(self.out_dir) / "1.Quality_and_trimming" / f"{self.name}_results"
        self._pre_run_snapshot.clear()
        for sample_name in sample_names:
            snap: Dict[str, Tuple[int, int, int]] = {}
            if output_dir.is_dir():
                for ext in ("fq.gz", "fq", "fastq.gz", "fastq"):
                    for candidate in (
                        output_dir / f"{sample_name}_val_1.{ext}",
                        output_dir / f"{sample_name}_val_2.{ext}",
                        output_dir / f"{sample_name}_trimmed.{ext}",
                    ):
                        if candidate.is_file():
                            snap[str(candidate)] = self._file_signature(candidate)
            self._pre_run_snapshot[sample_name] = snap

    def resolve_output_file(
        self,
        sample_name: str,
        expected: Union[str, Tuple[str, str]],
    ) -> Union[str, Tuple[str, str]]:
        """
        Resolve actual trimmed FASTQ file(s) on disk across Perl and Rust Trim Galore versions.

        Rust Trim Galore 2.4+ (or ``--dont_gzip``) may emit ``.fq`` instead of ``.fq.gz``
        when given uncompressed ``.fastq`` inputs. Prefers freshly created or updated outputs
        from the active run (and newest modification timestamps across candidate extensions)
        so reruns never return stale FASTQs from an earlier run.

        Args:
            sample_name: Sample identifier passed to ``--basename``.
            expected: Initial predicted output file path(s).

        Returns:
            Resolved output path (single-end) or ``(R1, R2)`` tuple (paired-end).
        """
        output_dir = Path(self.out_dir) / "1.Quality_and_trimming" / f"{self.name}_results"
        exts = self._candidate_extensions()
        has_snapshot = sample_name in self._pre_run_snapshot
        snap = self._pre_run_snapshot.get(sample_name, {})

        if self.paired:
            paired_candidates: List[Tuple[int, int, Tuple[str, str], bool]] = []
            for idx, ext in enumerate(exts):
                r1 = output_dir / f"{sample_name}_val_1.{ext}"
                r2 = output_dir / f"{sample_name}_val_2.{ext}"
                if r1.is_file() and r2.is_file():
                    sig1 = self._file_signature(r1)
                    sig2 = self._file_signature(r2)
                    if sig1[2] > 0 and sig2[2] > 0:
                        fresh = (snap.get(str(r1)) != sig1) and (snap.get(str(r2)) != sig2)
                        paired_candidates.append((idx, min(sig1[0], sig2[0]), (str(r1), str(r2)), fresh))
            if has_snapshot:
                fresh_pairs = [c for c in paired_candidates if c[3]]
                if fresh_pairs:
                    return min(fresh_pairs, key=lambda c: (-c[1], c[0]))[2]
                return ("", "") if snap else expected
            if paired_candidates:
                return min(paired_candidates, key=lambda c: (-c[1], c[0]))[2]
            return expected

        single_candidates: List[Tuple[int, int, str, bool]] = []
        for idx, ext in enumerate(exts):
            single = output_dir / f"{sample_name}_trimmed.{ext}"
            if single.is_file():
                sig = self._file_signature(single)
                if sig[2] > 0:
                    fresh = snap.get(str(single)) != sig
                    single_candidates.append((idx, sig[0], str(single), fresh))
        if has_snapshot:
            fresh_singles = [c for c in single_candidates if c[3]]
            if fresh_singles:
                return min(fresh_singles, key=lambda c: (-c[1], c[0]))[2]
            return "" if snap else expected
        if single_candidates:
            return min(single_candidates, key=lambda c: (-c[1], c[0]))[2]
        return expected


__author__ = "Naveen Duhan"
