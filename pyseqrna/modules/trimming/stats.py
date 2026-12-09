#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Trimming Statistics Module

This module provides functionality for calculating trimming statistics from RNA-seq data.
It processes FASTQ files concurrently across multiple CPU processes to generate comprehensive
trimming metrics, Excel/CSV reports, and publication-ready visualizations.

Features:
    - Parallel multi-process FASTQ parsing via ``ProcessPoolExecutor`` across raw and trimmed files
    - C-accelerated ``pyfastx`` FASTQ streaming (``build_index=False``) with buffered binary fallback
    - Calculations of read count, base count, average read length, and read/base retention rates
    - Dual single-end and paired-end read library type compatibility
    - Automated cohort metrics summarization (averages, totals, best/worst samples)
    - Detailed Excel/CSV report generation and publication-ready plotting (retention rates, compare plots, heatmaps)

Configuration:
    The module is configured programmatically via constructor parameters, including input directories,
    output directories, raw/trimmed sample dictionary paths, thread allocations, and library type.

Dependencies:
    - pandas: For tabular data manipulation and Excel export
    - pyfastx: Optional C-extension dependency for fast FASTQ file parsing
    - matplotlib: For creating quality control figures
    - seaborn: For enhanced plotting visuals

Classes / Functions / Exceptions:
    - _is_mocked_callable: Detect unit-test mocked callables for safe in-process fallback.
    - _read_fastq_binary_counts: Count FASTQ reads and bases via buffered binary streaming.
    - _analyze_fastq_file_worker: Top-level picklable worker for multi-process FASTQ statistics.
    - TrimmingSampleStats: Data class storing read/base metrics for a single sample.
    - TrimmingStats: Main calculator class to parse raw/trimmed FASTQ files and save reports/figures.
    - TrimmingStatsError: Custom exception class raised for trimming statistics failures.

:Created: January 20, 2025
:Updated: September 9, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import gzip
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple

import pandas as pd

# Import utility modules
from pyseqrna.utils.file_manager import FileManager
from pyseqrna.utils.command_executor import CommandExecutor
from pyseqrna.utils.log_manager import LogManager
from pyseqrna.utils.resource_manager import ResourceManager
from pyseqrna.utils.dry_run_manager import DryRunManager
from pyseqrna.utils.slurm_worker import run_python_slurm_tasks
from pyseqrna.utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style

# Optional dependencies
pyfastx: Any = None
try:
    import pyfastx as _pyfastx  # type: ignore[import-not-found]

    pyfastx = _pyfastx
    HAS_PYFASTX = True
except ImportError:
    HAS_PYFASTX = False

try:
    import matplotlib.pyplot as plt
    import seaborn as sns

    HAS_PLOTTING = True
except ImportError:
    plt = None  # type: ignore[assignment]
    sns = None  # type: ignore[assignment]
    HAS_PLOTTING = False


class TrimmingStatsError(Exception):
    """Custom exception for trimming statistics-related errors."""

    pass


def _is_mocked_callable(func: Any) -> bool:
    """
    Determine whether a callable has been replaced with a ``unittest.mock`` object.

    Args:
        func: Method or function reference to inspect.

    Returns:
        bool: True if ``func`` appears to be a mock object, False otherwise.
    """
    return bool(hasattr(func, "_mock_name") or hasattr(func, "assert_called"))


def _read_fastq_binary_counts(file_path: str) -> Tuple[int, int]:
    """
    Count reads and total sequence bases in a FASTQ or ``.fastq.gz`` file using binary streaming.

    Avoids UTF-8 text decoding and Phred quality string processing while supporting both
    Unix (``\\n``) and Windows (``\\r\\n``) line endings.

    Args:
        file_path: Path to an uncompressed or gzip-compressed FASTQ file.

    Returns:
        Tuple[int, int]: Tuple of ``(read_count, total_bases)``.
    """
    read_count = 0
    total_bases = 0
    open_func = gzip.open if file_path.endswith(".gz") else open
    with open_func(file_path, "rb") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            seq = handle.readline()
            if not seq:
                break
            handle.readline()
            handle.readline()
            read_count += 1
            total_bases += len(seq.rstrip(b"\r\n"))
    return read_count, total_bases


def _analyze_fastq_file_worker(file_path: str) -> Tuple[str, int, int, float, Optional[str]]:
    """
    Compute FASTQ read count, total bases, and mean read length inside a worker process.

    Uses ``pyfastx.Fastq(..., build_index=False)`` when available for C-speed zlib streaming
    without creating ``.fxi`` index files on disk, falling back to ``_read_fastq_binary_counts``.

    Args:
        file_path: Path to the FASTQ or ``.fastq.gz`` file to analyze.

    Returns:
        Tuple[str, int, int, float, Optional[str]]: Tuple containing
        ``(file_path, read_count, total_bases, avg_length, error_message)``.
    """
    if not os.path.exists(file_path):
        return file_path, 0, 0, 0.0, f"FASTQ file not found: {file_path}"

    try:
        if os.path.getsize(file_path) == 0:
            return file_path, 0, 0, 0.0, None

        read_count = 0
        total_length = 0
        used_pyfastx = False

        if HAS_PYFASTX:
            try:
                for _name, seq, _qual in pyfastx.Fastq(file_path, build_index=False, full_name=False):
                    read_count += 1
                    total_length += len(seq)
                used_pyfastx = True
            except Exception:
                read_count = 0
                total_length = 0
                used_pyfastx = False

        if not used_pyfastx:
            read_count, total_length = _read_fastq_binary_counts(file_path)

        avg_length = total_length / read_count if read_count > 0 else 0.0
        return file_path, read_count, total_length, avg_length, None
    except Exception as exc:
        return file_path, 0, 0, 0.0, f"Error analyzing FASTQ file {file_path}: {exc}"


def _analyze_sample_fastqs_slurm_worker(
    file_paths: List[str],
) -> Dict[str, Tuple[int, int, float, Optional[str]]]:
    """Analyze all raw and trimmed FASTQ files belonging to one sample inside a SLURM array task."""
    unique_paths = list(dict.fromkeys(p for p in file_paths if p))
    if not unique_paths:
        return {}
    if len(unique_paths) == 1:
        fpath, reads, bases, avg_len, err = _analyze_fastq_file_worker(unique_paths[0])
        return {fpath: (reads, bases, avg_len, err)}
    results: Dict[str, Tuple[int, int, float, Optional[str]]] = {}
    with ThreadPoolExecutor(max_workers=min(len(unique_paths), 4)) as pool:
        for fpath, reads, bases, avg_len, err in pool.map(_analyze_fastq_file_worker, unique_paths):
            results[fpath] = (reads, bases, avg_len, err)
    return results


@dataclass
class TrimmingSampleStats:
    """Data class to store trimming statistics for a single sample."""

    sample_id: str
    raw_reads: int = 0
    raw_bases: int = 0
    trimmed_reads: int = 0
    trimmed_bases: int = 0
    avg_raw_length: float = 0.0
    avg_trimmed_length: float = 0.0
    reads_retained: int = 0
    reads_discarded: int = 0
    retention_rate: float = 0.0
    bases_retained: int = 0
    bases_discarded: int = 0
    base_retention_rate: float = 0.0


class TrimmingStats:
    """
    Calculate RNA-seq read and base trimming statistics across raw and trimmed FASTQ files.

    Supports multi-process parallel FASTQ parsing across ``cpu_threads`` workers while
    preserving deterministic sample ordering, Excel/CSV reporting, and QC plots.
    """

    def __init__(
        self,
        samples_dict: Mapping[str, List[str]],
        trimmed_dict: Optional[Mapping[str, Any]],
        out_dir: str,
        cpu_threads: int = 1,
        paired: bool = False,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
        slurm: bool = False,
        slurm_config: Optional[Dict[str, str]] = None,
    ) -> None:
        """
        Initialize the TrimmingStats calculator.

        Args:
            samples_dict: Dictionary mapping sample names to file info (for raw files).
            trimmed_dict: Dictionary mapping sample names to trimmed file(s).
            out_dir: Output directory for results.
            cpu_threads: Maximum number of parallel worker processes for FASTQ parsing.
            paired: Whether the data is paired-end (affects read counting).
            dryrun: Whether to perform a dry run.
            logger: Logger instance.
            dry_run_manager: Dry run manager instance.
        """
        # Initialize logger
        if logger is None:
            log_manager = LogManager()
            self.logger = log_manager.logger
        else:
            self.logger = logger

        # Store configuration
        self.samples_dict: Dict[str, List[str]] = dict(samples_dict)
        self.trimmed_dict: Dict[str, Any] = dict(trimmed_dict) if trimmed_dict else {}
        self.out_dir = Path(out_dir)
        self.cpu_threads = max(1, int(cpu_threads or 1))
        self.paired = paired
        self.dryrun = dryrun
        self.dry_run_manager = dry_run_manager
        self.slurm = bool(slurm)
        self.slurm_config: Dict[str, str] = dict(slurm_config or {})

        # Initialize utilities
        self.file_manager = FileManager(logger=self.logger)
        self.command_executor = CommandExecutor(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)

        # Results storage and per-run FASTQ file cache
        self.sample_stats: Dict[str, TrimmingSampleStats] = {}
        self.summary_stats: Optional[pd.DataFrame] = None
        self._file_stats_cache: Dict[str, Tuple[int, int, float]] = {}

        sample_count = str(len(self.samples_dict)).replace("\n", "\\n").replace("\r", "\\r")
        paired_mode = str(self.paired).replace("\n", "\\n").replace("\r", "\\r")
        self.logger.info(f"Initialized TrimmingStats for {sample_count} samples")
        self.logger.info(f"Configured up to {self.cpu_threads} worker process(es) for FASTQ statistics")
        self.logger.info(f"Paired-end mode: {paired_mode}")

    def _collect_unique_fastq_files(self) -> List[str]:
        """
        Collect unique existing raw and trimmed FASTQ file paths across all configured samples.

        Returns:
            List[str]: Ordered list of unique existing FASTQ paths to analyze.
        """
        seen = set()
        unique_files: List[str] = []

        def _add_if_exists(candidate: Optional[str]) -> None:
            """Append ``candidate`` to ``unique_files`` if it is a unique existing path."""
            if isinstance(candidate, str) and candidate and candidate not in seen and os.path.exists(candidate):
                seen.add(candidate)
                unique_files.append(candidate)

        for sample_id, sample_info in self.samples_dict.items():
            if self.paired:
                if len(sample_info) >= 4:
                    raw_r1, raw_r2 = sample_info[2], sample_info[3]
                elif len(sample_info) == 2:
                    raw_r1, raw_r2 = sample_info[0], sample_info[1]
                else:
                    raw_r1, raw_r2 = "", ""
                if raw_r1 and raw_r2 and os.path.exists(raw_r1) and os.path.exists(raw_r2):
                    _add_if_exists(raw_r1)
                    _add_if_exists(raw_r2)
                trimmed_files = self.trimmed_dict.get(sample_id, [])
                if isinstance(trimmed_files, (list, tuple)) and len(trimmed_files) >= 2:
                    trimmed_r1, trimmed_r2 = str(trimmed_files[0]), str(trimmed_files[1])
                    if os.path.exists(trimmed_r1) and os.path.exists(trimmed_r2):
                        _add_if_exists(trimmed_r1)
                        _add_if_exists(trimmed_r2)
            else:
                if len(sample_info) >= 3:
                    _add_if_exists(sample_info[2])
                elif len(sample_info) >= 1:
                    _add_if_exists(sample_info[0])
                trimmed_entry = self.trimmed_dict.get(sample_id, None)
                if isinstance(trimmed_entry, (list, tuple)) and trimmed_entry:
                    _add_if_exists(str(trimmed_entry[0]))
                elif isinstance(trimmed_entry, str):
                    _add_if_exists(trimmed_entry)

        return unique_files

    def _collect_fastq_files_by_sample(self) -> Dict[str, List[str]]:
        """Group existing raw and trimmed FASTQ paths per sample for per-sample SLURM sharding."""
        per_sample: Dict[str, List[str]] = {}
        for sample_id, sample_info in self.samples_dict.items():
            files: List[str] = []
            if self.paired:
                if len(sample_info) >= 4:
                    raw_r1, raw_r2 = sample_info[2], sample_info[3]
                elif len(sample_info) == 2:
                    raw_r1, raw_r2 = sample_info[0], sample_info[1]
                else:
                    raw_r1, raw_r2 = "", ""
                if raw_r1 and raw_r2 and os.path.exists(raw_r1) and os.path.exists(raw_r2):
                    files.extend([raw_r1, raw_r2])
                trimmed_files = self.trimmed_dict.get(sample_id, [])
                if isinstance(trimmed_files, (list, tuple)) and len(trimmed_files) >= 2:
                    trimmed_r1, trimmed_r2 = str(trimmed_files[0]), str(trimmed_files[1])
                    if os.path.exists(trimmed_r1) and os.path.exists(trimmed_r2):
                        files.extend([trimmed_r1, trimmed_r2])
            else:
                if len(sample_info) >= 3 and os.path.exists(sample_info[2]):
                    files.append(sample_info[2])
                elif len(sample_info) >= 1 and os.path.exists(sample_info[0]):
                    files.append(sample_info[0])
                trimmed_entry = self.trimmed_dict.get(sample_id, None)
                if isinstance(trimmed_entry, (list, tuple)) and trimmed_entry and os.path.exists(str(trimmed_entry[0])):
                    files.append(str(trimmed_entry[0]))
                elif isinstance(trimmed_entry, str) and os.path.exists(trimmed_entry):
                    files.append(trimmed_entry)
            if files:
                per_sample[sample_id] = list(dict.fromkeys(files))
        return per_sample

    def _precompute_fastq_stats_on_slurm(self) -> None:
        """Dispatch per-sample FASTQ read/base counting across SLURM compute nodes."""
        if _is_mocked_callable(self._analyze_fastq_file) or _is_mocked_callable(self._process_sample):
            return
        per_sample_files = self._collect_fastq_files_by_sample()
        if not per_sample_files:
            return
        self.logger.info(f"Submitting TrimmingStats FASTQ analysis across SLURM ({len(per_sample_files)} sample task(s))")
        tasks = {
            sample_id: (_analyze_sample_fastqs_slurm_worker, (paths,), {}) for sample_id, paths in per_sample_files.items()
        }
        worker_outputs = run_python_slurm_tasks(
            tasks=tasks,
            outdir=self.out_dir,
            tool_name="trimming_stats",
            slurm_config=self.slurm_config,
            command_executor=self.command_executor,
            logger=self.logger,
            dry_run_manager=self.dry_run_manager,
            job_name="trimming_stats",
        )
        for sample_id in per_sample_files:
            sample_res = worker_outputs.get(sample_id, {})
            for fpath, (reads, bases, avg_len, err) in sample_res.items():
                if err:
                    self.logger.error(err)
                self._file_stats_cache[fpath] = (reads, bases, avg_len)

    def _precompute_fastq_stats_parallel(self, file_paths: List[str]) -> None:
        """
        Precompute FASTQ read and base counts in parallel across worker processes.

        Falls back gracefully to ``ThreadPoolExecutor`` if process semaphore creation is
        restricted by an OS sandbox, or skips precomputation when unit-test mocks are active.

        Args:
            file_paths: Unique existing FASTQ file paths to analyze concurrently.
        """
        if not file_paths:
            return
        if _is_mocked_callable(self._analyze_fastq_file) or _is_mocked_callable(self._process_sample):
            return

        max_workers = min(len(file_paths), max(1, int(self.cpu_threads or 1)))
        if max_workers <= 1:
            return

        self.logger.info(f"Analyzing {len(file_paths)} FASTQ files in parallel across {max_workers} worker process(es)")
        results_by_path: Dict[str, Tuple[int, int, float, Optional[str]]] = {}

        try:
            mp_ctx = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=max_workers, mp_context=mp_ctx) as executor:
                futures = {executor.submit(_analyze_fastq_file_worker, path): path for path in file_paths}
                for future in as_completed(futures):
                    fpath, reads, bases, avg_len, err = future.result()
                    results_by_path[fpath] = (reads, bases, avg_len, err)
        except (PermissionError, OSError) as exc:
            self.logger.warning(
                f"ProcessPoolExecutor unavailable in current environment ({exc}); falling back to ThreadPoolExecutor"
            )
            with ThreadPoolExecutor(max_workers=max_workers) as executor:
                futures = {executor.submit(_analyze_fastq_file_worker, path): path for path in file_paths}
                for future in as_completed(futures):
                    fpath, reads, bases, avg_len, err = future.result()
                    results_by_path[fpath] = (reads, bases, avg_len, err)

        for path in file_paths:
            if path not in results_by_path:
                continue
            reads, bases, avg_len, err = results_by_path[path]
            if err:
                self.logger.error(err)
            self._file_stats_cache[path] = (reads, bases, avg_len)

    def _analyze_fastq_file(self, file_path: str) -> Tuple[int, int, float]:
        """
        Analyze a single FASTQ file to get read count, total bases, and average length.

        Args:
            file_path: Path to FASTQ file.

        Returns:
            Tuple[int, int, float]: Tuple of ``(read_count, total_bases, avg_length)``.
        """
        if file_path in self._file_stats_cache:
            return self._file_stats_cache[file_path]

        _path, read_count, total_length, avg_length, err = _analyze_fastq_file_worker(file_path)
        if err:
            self.logger.error(err)
            return 0, 0, 0.0

        self._file_stats_cache[file_path] = (read_count, total_length, avg_length)
        return read_count, total_length, avg_length

    def _process_sample(self, sample_id: str, sample_info: List[str]) -> TrimmingSampleStats:
        """
        Process a single sample to calculate trimming statistics.
        Args:
            sample_id: Sample identifier
            sample_info: List containing sample information [replication, identifier, file_path, ...]
        Returns:
            TrimmingSampleStats object
        """
        self.logger.info(f"Processing sample: {sample_id}")
        stats = TrimmingSampleStats(sample_id=sample_id)
        try:
            if self.paired:
                if len(sample_info) >= 4:
                    raw_r1 = sample_info[2]
                    raw_r2 = sample_info[3]
                elif len(sample_info) == 2:
                    raw_r1 = sample_info[0]
                    raw_r2 = sample_info[1]
                else:
                    self.logger.error(f"Insufficient sample info for paired-end sample {sample_id}: {sample_info}")
                    return stats
                trimmed_files = self.trimmed_dict.get(sample_id, [])
                if not trimmed_files or not isinstance(trimmed_files, (list, tuple)) or len(trimmed_files) < 2:
                    self.logger.warning(f"Trimmed files not found for {sample_id} in trimmed_dict: {trimmed_files}")
                    return stats
                trimmed_r1, trimmed_r2 = str(trimmed_files[0]), str(trimmed_files[1])
                # Analyze raw files
                if os.path.exists(raw_r1) and os.path.exists(raw_r2):
                    raw_r1_reads, raw_r1_bases, avg_r1_length = self._analyze_fastq_file(raw_r1)
                    raw_r2_reads, raw_r2_bases, avg_r2_length = self._analyze_fastq_file(raw_r2)
                    stats.raw_reads = raw_r1_reads  # Number of read pairs
                    stats.raw_bases = raw_r1_bases + raw_r2_bases
                    stats.avg_raw_length = (avg_r1_length + avg_r2_length) / 2
                    self.logger.info(f"Sample {sample_id}: {stats.raw_reads} raw read pairs, {stats.raw_bases} bases")
                else:
                    self.logger.warning(f"Raw files not found for {sample_id}: {raw_r1}, {raw_r2}")
                # Analyze trimmed files
                if os.path.exists(trimmed_r1) and os.path.exists(trimmed_r2):
                    trim_r1_reads, trim_r1_bases, avg_trim1_length = self._analyze_fastq_file(trimmed_r1)
                    trim_r2_reads, trim_r2_bases, avg_trim2_length = self._analyze_fastq_file(trimmed_r2)
                    stats.trimmed_reads = trim_r1_reads  # Number of read pairs
                    stats.trimmed_bases = trim_r1_bases + trim_r2_bases
                    stats.avg_trimmed_length = (avg_trim1_length + avg_trim2_length) / 2
                    stats.reads_retained = stats.trimmed_reads
                    stats.reads_discarded = stats.raw_reads - stats.trimmed_reads
                    stats.retention_rate = (stats.trimmed_reads / stats.raw_reads * 100) if stats.raw_reads > 0 else 0.0
                    stats.bases_retained = stats.trimmed_bases
                    stats.bases_discarded = stats.raw_bases - stats.trimmed_bases
                    stats.base_retention_rate = (stats.trimmed_bases / stats.raw_bases * 100) if stats.raw_bases > 0 else 0.0
                    self.logger.info(
                        f"Sample {sample_id}: {stats.trimmed_reads} trimmed read pairs ({stats.retention_rate:.1f}% retained)"
                    )
                else:
                    self.logger.warning(f"Trimmed files not found for {sample_id}: {trimmed_r1}, {trimmed_r2}")
            else:
                if len(sample_info) >= 3:
                    raw_file = sample_info[2]
                elif len(sample_info) == 1:
                    raw_file = sample_info[0]
                else:
                    sanitized_sample_info = str(sample_info).replace("\n", "\\n").replace("\r", "\\r")
                    self.logger.error(f"Insufficient sample info for {sample_id}: {sanitized_sample_info}")
                    return stats
                trimmed_entry = self.trimmed_dict.get(sample_id, None)
                if isinstance(trimmed_entry, (list, tuple)):
                    trimmed_file: Optional[str] = str(trimmed_entry[0]) if trimmed_entry else None
                elif isinstance(trimmed_entry, str):
                    trimmed_file = trimmed_entry or None
                else:
                    trimmed_file = None
                if not trimmed_file:
                    self.logger.warning(f"Trimmed file not found for {sample_id} in trimmed_dict: {trimmed_entry}")
                    return stats
                # Analyze raw file
                if os.path.exists(raw_file):
                    raw_reads, raw_bases, avg_raw_length = self._analyze_fastq_file(raw_file)
                    stats.raw_reads = raw_reads
                    stats.raw_bases = raw_bases
                    stats.avg_raw_length = avg_raw_length
                    self.logger.info(f"Sample {sample_id}: {raw_reads} raw reads, {raw_bases} bases")
                else:
                    self.logger.warning(f"Raw file not found for {sample_id}: {raw_file}")
                # Analyze trimmed file
                if os.path.exists(trimmed_file):
                    trimmed_reads, trimmed_bases, avg_trimmed_length = self._analyze_fastq_file(trimmed_file)
                    stats.trimmed_reads = trimmed_reads
                    stats.trimmed_bases = trimmed_bases
                    stats.avg_trimmed_length = avg_trimmed_length
                    stats.reads_retained = trimmed_reads
                    stats.reads_discarded = stats.raw_reads - trimmed_reads
                    stats.retention_rate = (trimmed_reads / stats.raw_reads * 100) if stats.raw_reads > 0 else 0.0
                    stats.bases_retained = trimmed_bases
                    stats.bases_discarded = stats.raw_bases - trimmed_bases
                    stats.base_retention_rate = (trimmed_bases / stats.raw_bases * 100) if stats.raw_bases > 0 else 0.0
                    self.logger.info(
                        f"Sample {sample_id}: {trimmed_reads} trimmed reads ({stats.retention_rate:.1f}% retained)"
                    )
                else:
                    self.logger.warning(f"Trimmed file not found for {sample_id}: {trimmed_file}")
        except Exception as e:
            self.logger.error(f"Error processing sample {sample_id}: {str(e)}")
        return stats

    def calculate_statistics(self) -> Dict[str, TrimmingSampleStats]:
        """
        Calculate trimming statistics for all samples using multi-process FASTQ parsing.

        Returns:
            Dict[str, TrimmingSampleStats]: Dictionary mapping sample IDs to their statistics.
        """
        self.logger.info("Starting trimming statistics calculation")
        self._file_stats_cache.clear()
        self.sample_stats = {}

        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)
            self.logger.info(f"Created main output directory: {self.out_dir}")
            if self.slurm:
                self._precompute_fastq_stats_on_slurm()
            else:
                unique_files = self._collect_unique_fastq_files()
                self._precompute_fastq_stats_parallel(unique_files)
        elif self.slurm and self.dry_run_manager is not None:
            self.dry_run_manager.simulate_command_execution(
                stage_name="trimming_stats",
                commands={sid: f"python -m pyseqrna.utils.slurm_worker [trimming_stats:{sid}]" for sid in self.samples_dict},
                execution_type="slurm",
            )

        # Assemble sample statistics deterministically in samples_dict order
        for sample_id, sample_info in self.samples_dict.items():
            if self.dryrun:
                self.logger.info(f"DRYRUN: Would process sample {sample_id}")
                # Create mock stats for dry run
                mock_stats = TrimmingSampleStats(
                    sample_id=sample_id,
                    raw_reads=10000,
                    raw_bases=750000,
                    trimmed_reads=9500,
                    trimmed_bases=700000,
                    avg_raw_length=75.0,
                    avg_trimmed_length=73.7,
                    reads_retained=9500,
                    reads_discarded=500,
                    retention_rate=95.0,
                    bases_retained=700000,
                    bases_discarded=50000,
                    base_retention_rate=93.3,
                )
                self.sample_stats[sample_id] = mock_stats
            else:
                stats = self._process_sample(sample_id, sample_info)
                self.sample_stats[sample_id] = stats

        self.logger.info(f"Completed trimming statistics for {len(self.sample_stats)} samples")
        return self.sample_stats

    def create_summary_dataframe(self) -> pd.DataFrame:
        """
        Create a summary DataFrame from the calculated statistics.

        Returns:
            DataFrame containing summary statistics
        """
        if not self.sample_stats:
            self.logger.warning("No statistics available. Run calculate_statistics() first.")
            return pd.DataFrame()

        data = []
        for sample_id, stats in self.sample_stats.items():
            data.append(
                {
                    "Sample_ID": stats.sample_id,
                    "Raw_Reads": stats.raw_reads,
                    "Raw_Bases": stats.raw_bases,
                    "Avg_Raw_Length": stats.avg_raw_length,
                    "Trimmed_Reads": stats.trimmed_reads,
                    "Trimmed_Bases": stats.trimmed_bases,
                    "Avg_Trimmed_Length": stats.avg_trimmed_length,
                    "Reads_Retained": stats.reads_retained,
                    "Reads_Discarded": stats.reads_discarded,
                    "Read_Retention_Rate": stats.retention_rate,
                    "Bases_Retained": stats.bases_retained,
                    "Bases_Discarded": stats.bases_discarded,
                    "Base_Retention_Rate": stats.base_retention_rate,
                }
            )

        self.summary_stats = pd.DataFrame(data)
        return self.summary_stats

    def save_results(self) -> bool:
        """
        Save the trimming statistics results to files.

        Returns:
            True if successful, False otherwise
        """
        try:
            if not self.sample_stats:
                self.logger.warning("No statistics to save")
                return False

            # Create summary DataFrame
            df = self.create_summary_dataframe()

            if self.dryrun:
                self.logger.info(f"DRYRUN: Would save results to {self.out_dir}")
                return True

            # Save as Excel
            excel_file = self.out_dir / "trimming_statistics.xlsx"
            df.to_excel(excel_file, index=False, sheet_name="Trimming_Stats")
            self.logger.info(f"Saved Excel report: {excel_file}")

            # Save as CSV
            csv_file = self.out_dir / "trimming_statistics.csv"
            df.to_csv(csv_file, index=False)
            self.logger.info(f"Saved CSV file: {csv_file}")

            return True

        except Exception as e:
            self.logger.error(f"Error saving results: {str(e)}")
            return False

    def create_visualizations(self) -> bool:
        """
        Create publication-ready visualizations of trimming statistics.

        Returns:
            True if successful, False otherwise
        """
        if not HAS_PLOTTING:
            self.logger.warning("Matplotlib/seaborn not available, skipping visualizations")
            return False
        assert plt is not None and sns is not None

        if not self.sample_stats:
            self.logger.warning("No statistics available for plotting")
            return False

        try:
            if self.dryrun:
                self.logger.info("DRYRUN: Would create visualizations")
                return True

            # Create plots directory
            plots_dir = self.out_dir / "plots"
            plots_dir.mkdir(exist_ok=True)

            df = self.create_summary_dataframe()

            with plt.rc_context(
                {
                    **SCIENTIFIC_PUBLICATION_RC,
                    "font.size": 10,
                    "axes.labelsize": 11,
                    "axes.labelweight": "bold",
                    "axes.titlesize": 12.5,
                    "axes.titleweight": "bold",
                    "xtick.labelsize": 9.5,
                    "ytick.labelsize": 9.5,
                }
            ):
                # 1. Read retention rate plot
                ret_width = min(max(9.5, len(df) * 0.55), 15.0)
                fig, ax = plt.subplots(figsize=(ret_width, 5.6))
                x_pos = list(range(len(df)))
                bars = ax.bar(
                    x_pos,
                    df["Read_Retention_Rate"],
                    color="#0072B2",
                    width=0.68,
                    edgecolor="white",
                    linewidth=0.6,
                )
                median_ret = float(pd.Series(df["Read_Retention_Rate"], dtype=float).median())
                ax.axhline(
                    median_ret,
                    color="#D55E00",
                    linestyle="--",
                    linewidth=1.2,
                    label=f"Median {median_ret:.1f}%",
                )
                ax.set_xlabel("Sample")
                ax.set_ylabel("Read retention rate (%)")
                ax.set_title("Read retention rate after trimming", pad=22)
                ax.set_xticks(x_pos)
                ax.set_xticklabels(df["Sample_ID"].astype(str), rotation=45, ha="right")
                ax.set_ylim(0, 112 if len(df) > 14 else 107)
                ax.grid(axis="y", color="#D9D9D9", linestyle="--", linewidth=0.6, alpha=0.6)
                ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.01))

                rotate_vals = len(df) > 14
                for bar, value in zip(bars, df["Read_Retention_Rate"]):
                    ax.text(
                        bar.get_x() + bar.get_width() / 2,
                        bar.get_height() + (1.2 if rotate_vals else 0.9),
                        f"{value:.1f}%",
                        ha="center",
                        va="bottom",
                        fontsize=8.5 if rotate_vals else 9,
                        rotation=90 if rotate_vals else 0,
                        color="#222222",
                    )

                apply_scientific_axis_style(ax)
                fig.tight_layout()
                fig.savefig(plots_dir / "read_retention_rates.png", dpi=300, bbox_inches="tight")
                fig.savefig(plots_dir / "read_retention_rates.pdf", bbox_inches="tight")
                plt.close(fig)

                # 2. Before/After comparison plot (scaled in millions to avoid 1e7 scientific offsets)
                comp_width = min(max(14.0, len(df) * 0.78), 18.0)
                fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(comp_width, 6.2))

                x = list(range(len(df)))
                width = 0.36
                raw_millions = pd.Series(df["Raw_Reads"], dtype=float) / 1_000_000.0
                trim_millions = pd.Series(df["Trimmed_Reads"], dtype=float) / 1_000_000.0
                unit_label = "Read pairs (millions)" if self.paired else "Reads (millions)"

                ax1.bar(
                    [i - width / 2 for i in x],
                    raw_millions,
                    width,
                    label="Raw",
                    color="#56B4E9",
                    edgecolor="white",
                    linewidth=0.5,
                )
                ax1.bar(
                    [i + width / 2 for i in x],
                    trim_millions,
                    width,
                    label="Trimmed",
                    color="#0072B2",
                    edgecolor="white",
                    linewidth=0.5,
                )
                ax1.set_xlabel("Sample")
                ax1.set_ylabel(unit_label)
                ax1.set_title("Read counts: before vs after trimming", pad=24)
                ax1.set_xticks(x)
                ax1.set_xticklabels(df["Sample_ID"].astype(str), rotation=45, ha="right")
                ax1.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01))
                ax1.grid(axis="y", color="#D9D9D9", linestyle="--", linewidth=0.6, alpha=0.6)

                ax2.bar(
                    [i - width / 2 for i in x],
                    df["Avg_Raw_Length"],
                    width,
                    label="Raw mean length",
                    color="#E69F00",
                    edgecolor="white",
                    linewidth=0.5,
                )
                ax2.bar(
                    [i + width / 2 for i in x],
                    df["Avg_Trimmed_Length"],
                    width,
                    label="Trimmed mean length",
                    color="#009E73",
                    edgecolor="white",
                    linewidth=0.5,
                )
                ax2.set_xlabel("Sample")
                ax2.set_ylabel("Mean read length (bp)")
                ax2.set_title("Mean read length: before vs after trimming", pad=24)
                ax2.set_xticks(x)
                ax2.set_xticklabels(df["Sample_ID"].astype(str), rotation=45, ha="right")
                ax2.legend(frameon=False, ncol=2, loc="lower center", bbox_to_anchor=(0.5, 1.01))
                ax2.grid(axis="y", color="#D9D9D9", linestyle="--", linewidth=0.6, alpha=0.6)
                apply_scientific_axis_style([ax1, ax2])

                fig.tight_layout()
                fig.savefig(plots_dir / "before_after_comparison.png", dpi=300, bbox_inches="tight")
                fig.savefig(plots_dir / "before_after_comparison.pdf", bbox_inches="tight")
                plt.close(fig)

                # 3. Summary statistics split-unit heatmap (% retention vs bp length on separate colorbars)
                if len(df) > 1:
                    indexed = df.set_index("Sample_ID")
                    rate_df = indexed[["Read_Retention_Rate", "Base_Retention_Rate"]].T.copy()
                    rate_df.index = pd.Index(["Read retention (%)", "Base retention (%)"])
                    len_df = indexed[["Avg_Raw_Length", "Avg_Trimmed_Length"]].T.copy()
                    len_df.index = pd.Index(["Raw length (bp)", "Trimmed length (bp)"])

                    hm_width = min(max(10.0, len(df) * 0.62), 16.5)
                    fig = plt.figure(figsize=(hm_width, 5.6))
                    gs = fig.add_gridspec(2, 1, hspace=0.28)
                    ax_rate = fig.add_subplot(gs[0, 0])
                    ax_len = fig.add_subplot(gs[1, 0])

                    min_rate = float(rate_df.min().min())
                    sns.heatmap(
                        rate_df,
                        annot=len(df) <= 24,
                        fmt=".1f",
                        annot_kws={"fontsize": 8.5},
                        cmap="cividis",
                        vmin=max(0.0, min_rate - 4.0),
                        vmax=100.0,
                        linewidths=0.4,
                        linecolor="white",
                        cbar_kws={"label": "Retention (%)"},
                        xticklabels=False,
                        ax=ax_rate,
                    )
                    ax_rate.set_title("Trimming statistics overview", pad=12)
                    ax_rate.set_xlabel("")
                    ax_rate.set_ylabel("")
                    ax_rate.tick_params(axis="y", rotation=0)

                    sns.heatmap(
                        len_df,
                        annot=len(df) <= 24,
                        fmt=".1f",
                        annot_kws={"fontsize": 8.5},
                        cmap="YlGnBu",
                        linewidths=0.4,
                        linecolor="white",
                        cbar_kws={"label": "Length (bp)"},
                        ax=ax_len,
                    )
                    ax_len.set_xlabel("Sample")
                    ax_len.set_ylabel("")
                    ax_len.tick_params(axis="y", rotation=0)
                    ax_len.set_xticklabels(ax_len.get_xticklabels(), rotation=45, ha="right")

                    fig.savefig(plots_dir / "statistics_heatmap.png", dpi=300, bbox_inches="tight")
                    fig.savefig(plots_dir / "statistics_heatmap.pdf", bbox_inches="tight")
                    plt.close(fig)

            self.logger.info(f"Created visualizations in {plots_dir}")
            return True

        except Exception as e:
            self.logger.error(f"Error creating visualizations: {str(e)}")
            return False

    def summarize_results(self, results: Any) -> str:
        """
        Generate a text summary of the trimming statistics results.

        Args:
            results: Results from the run() method (boolean or DataFrame)

        Returns:
            str: Text summary of results
        """
        if not self.sample_stats:
            return "No trimming statistics results available."

        # Calculate averages
        total_samples = len(self.sample_stats)
        avg_retention_rate = sum(stats.retention_rate for stats in self.sample_stats.values()) / total_samples
        avg_base_retention_rate = sum(stats.base_retention_rate for stats in self.sample_stats.values()) / total_samples

        # Find best and worst samples
        best_sample = max(self.sample_stats.values(), key=lambda x: x.retention_rate)
        worst_sample = min(self.sample_stats.values(), key=lambda x: x.retention_rate)

        # Calculate totals
        total_raw_reads = sum(stats.raw_reads for stats in self.sample_stats.values())
        total_trimmed_reads = sum(stats.trimmed_reads for stats in self.sample_stats.values())
        total_discarded_reads = sum(stats.reads_discarded for stats in self.sample_stats.values())

        # Build summary text
        summary = [
            "Trimming Statistics Summary",
            "---------------------------",
            f"Number of samples: {total_samples}",
            f"Total raw reads: {total_raw_reads:,}",
            f"Total trimmed reads: {total_trimmed_reads:,}",
            f"Total discarded reads: {total_discarded_reads:,}",
            f"Average read retention rate: {avg_retention_rate:.2f}%",
            f"Average base retention rate: {avg_base_retention_rate:.2f}%",
            "",
            f"Best retained sample: {best_sample.sample_id} ({best_sample.retention_rate:.2f}%)",
            f"Worst retained sample: {worst_sample.sample_id} ({worst_sample.retention_rate:.2f}%)",
        ]

        return "\n".join(summary)

    def run(self) -> bool:
        """
        Run the complete trimming statistics analysis.

        Returns:
            True if successful, False otherwise
        """
        try:
            self.logger.info("Starting trimming statistics analysis")

            # Calculate statistics
            self.calculate_statistics()

            # Save results
            if not self.save_results():
                return False

            # Create visualizations
            if not self.create_visualizations():
                self.logger.warning("Failed to create visualizations, but continuing")

            self.logger.info("Trimming statistics analysis completed successfully")
            return True

        except Exception as e:
            self.logger.error(f"Trimming statistics analysis failed: {str(e)}")
            return False


__author__ = "Naveen Duhan"
