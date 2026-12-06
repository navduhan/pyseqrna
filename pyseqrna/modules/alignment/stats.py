#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Alignment Statistics Module

This module calculates alignment statistics from RNA-seq data. It prioritizes ultra-fast
parsing of aligner summary logs (STAR ``Log.final.out``, HISAT2, and Bowtie2 stderr summaries)
and falls back per sample to multi-process ``ProcessPoolExecutor`` BAM analysis whenever logs
are unavailable (e.g., BWA, minimap2, or externally supplied BAM files).

Features:
    - Instant aligner log parsing for STAR, HISAT2, and Bowtie2 in ``auto`` and ``logs`` modes
    - Automatic discovery of aligner logs across prepared BAMs, ``original_bam``, ``*_results``, and ``logs/``
    - Reuse of precomputed raw and trimmed read counts from ``trimming_stats`` or ``trimming_statistics.csv``
    - Per-sample fallback to true multi-process ``ProcessPoolExecutor`` BAM scanning (up to 32 workers)
    - C-accelerated ``pyfastx`` FASTQ read counting (``build_index=False``) with buffered binary fallback
    - Comprehensive spreadsheet reports (Excel/CSV) and publication-ready multi-panel QC plots

Configuration:
    Configured programmatically via constructor arguments, specifying sample maps,
    trimmed file maps, BAM locations, output directories, thread allocations, and library type (paired-end).

Dependencies:
    - pandas: For data manipulation and Excel output
    - pysam: For BAM file processing and indexing
    - pyfastx: Optional C-extension for fast FASTQ read counting
    - matplotlib: For creating summary plots
    - seaborn: For enhanced publication-style visualizations

Classes / Functions / Exceptions:
    - _is_mocked_callable: Detect unit-test mocked callables for safe in-process fallback.
    - _count_single_fastq_reads_fast: Count reads in one FASTQ/``.fastq.gz`` file via ``pyfastx`` or binary streaming.
    - _count_fastq_reads_standalone: Count single-end or paired-end FASTQ read units.
    - _ensure_sorted_indexed_bam: Ensure BAM coordinate sort and ``.bai`` index inside a worker.
    - _analyze_bam_file_standalone: Compute alignment, unique, and multi-mapped counts from a BAM file.
    - _calculate_bam_sample_stats_worker: Top-level picklable worker for ``ProcessPoolExecutor`` BAM fallback.
    - SampleStats: Data class to store alignment statistics for a single sample.
    - AlignmentStats: Core class to calculate alignment statistics, export reports, and generate plots.
    - AlignmentStatsError: Custom exception for alignment statistics-related errors.

:Created: January 20, 2025
:Updated: December 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import gzip
import multiprocessing
import os
import re
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import pandas as pd

# Import utility modules
from pyseqrna.utils.file_manager import FileManager
from pyseqrna.utils.command_executor import CommandExecutor
from pyseqrna.utils.log_manager import LogManager
from pyseqrna.utils.resource_manager import ResourceManager
from pyseqrna.utils.dry_run_manager import DryRunManager

# Optional dependencies
try:
    import pysam

    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False

try:
    import pyfastx

    HAS_PYFASTX = True
except ImportError:
    HAS_PYFASTX = False

try:
    import matplotlib.pyplot as plt
    import seaborn as sns

    HAS_PLOTTING = True
except ImportError:
    HAS_PLOTTING = False


class AlignmentStatsError(Exception):
    """Custom exception for alignment statistics-related errors."""

    pass


@dataclass
class SampleStats:
    """Data class to store alignment statistics for a single sample."""

    sample_id: str
    total_reads: int = 0
    aligned_reads: int = 0
    unique_mapped: int = 0
    multi_mapped: int = 0
    unmapped_reads: int = 0
    alignment_rate: float = 0.0
    unique_rate: float = 0.0
    multi_rate: float = 0.0
    trimmed_reads: int = 0


def _is_mocked_callable(func: Any) -> bool:
    """
    Determine whether a callable has been replaced with a ``unittest.mock`` object.

    Args:
        func: Method or function reference to inspect.

    Returns:
        bool: True if ``func`` appears to be a mock object, False otherwise.
    """
    return bool(hasattr(func, "_mock_name") or hasattr(func, "assert_called"))


def _count_single_fastq_reads_fast(file_path: str) -> int:
    """
    Count reads in a single FASTQ or ``.fastq.gz`` file using ``pyfastx`` or binary streaming.

    Args:
        file_path: Path to an uncompressed or gzip-compressed FASTQ file.

    Returns:
        int: Number of FASTQ records in ``file_path``.
    """
    if not os.path.exists(file_path) or os.path.getsize(file_path) == 0:
        return 0

    if HAS_PYFASTX:
        try:
            count = 0
            for _record in pyfastx.Fastq(file_path, build_index=False, full_name=False):
                count += 1
            return count
        except Exception:
            pass

    count = 0
    open_func = gzip.open if file_path.endswith(".gz") else open
    with open_func(file_path, "rb") as handle:
        while True:
            header = handle.readline()
            if not header:
                break
            if not handle.readline():
                break
            handle.readline()
            handle.readline()
            count += 1
    return count


def _count_fastq_reads_standalone(
    file_paths: Union[str, List[str], Tuple[str, ...]],
    paired: bool = False,
) -> Tuple[int, List[str]]:
    """
    Count read units (single-end reads or paired-end read pairs) across FASTQ path(s).

    Args:
        file_paths: Single FASTQ path or sequence of paired FASTQ paths.
        paired: Whether paired-end read pairs are represented as one read unit.

    Returns:
        Tuple[int, List[str]]: ``(read_units, error_messages)``.
    """
    paths = [file_paths] if isinstance(file_paths, str) else list(file_paths)
    errors: List[str] = []
    if not paths:
        return 0, errors

    # Notice: for paired-end R1/R2 with identical read counts, reading R1 alone yields
    # the exact pair count in half the I/O time! If R1 is missing, check R2.
    if paired and len(paths) >= 2 and os.path.exists(paths[0]):
        try:
            return _count_single_fastq_reads_fast(paths[0]), errors
        except Exception as exc:
            errors.append(f"Error counting reads in {paths[0]}: {exc}")

    total_reads = 0
    for file_path in paths:
        if not os.path.exists(file_path):
            errors.append(f"FASTQ file not found: {file_path}")
            continue
        try:
            total_reads += _count_single_fastq_reads_fast(file_path)
        except Exception as exc:
            errors.append(f"Error counting reads in {file_path}: {exc}")

    if paired and len(paths) == 2:
        total_reads = total_reads // 2
    return total_reads, errors


def _ensure_sorted_indexed_bam(bam_file: str) -> str:
    """
    Ensure a BAM file is coordinate-sorted and has a current ``.bai`` index.

    Args:
        bam_file: Path to the input BAM file.

    Returns:
        str: Path to the coordinate-sorted and indexed BAM file.

    Raises:
        AlignmentStatsError: If ``pysam`` is unavailable or indexing fails.
    """
    if not HAS_PYSAM:
        raise AlignmentStatsError("pysam is required for BAM-based alignment statistics")

    is_sorted = False
    try:
        with pysam.AlignmentFile(bam_file, "rb") as bam:
            hd = bam.header.get("HD", {})
            is_sorted = hd.get("SO", "") == "coordinate"
    except Exception:
        is_sorted = False

    target_bam = bam_file
    if not is_sorted:
        sorted_bam = bam_file[:-4] + ".sorted.bam" if bam_file.endswith(".bam") else bam_file + ".sorted.bam"
        pysam.sort("-o", sorted_bam, bam_file)
        target_bam = sorted_bam

    bai_path = Path(target_bam + ".bai")
    bam_path = Path(target_bam)
    if not bai_path.exists() or bai_path.stat().st_mtime < bam_path.stat().st_mtime:
        pysam.index(target_bam)

    return target_bam


def _analyze_bam_file_standalone(bam_file: str, sample_id: str, paired: bool = False) -> SampleStats:
    """
    Compute aligned, unique, multi-mapped, and unmapped read counts from a BAM file.

    Args:
        bam_file: Path to the coordinate-sorted BAM file.
        sample_id: Sample identifier.
        paired: Whether counts should represent paired-end read pairs.

    Returns:
        SampleStats: Populated alignment statistics for ``sample_id``.
    """
    stats = SampleStats(sample_id=sample_id)
    if not HAS_PYSAM or not os.path.exists(bam_file):
        return stats

    with pysam.AlignmentFile(bam_file, "rb") as bam:
        aligned = 0
        unique = 0
        multi = 0
        unmapped = 0

        for read in bam.fetch(until_eof=True):
            if read.is_secondary or read.is_supplementary:
                continue
            if read.is_unmapped:
                unmapped += 1
            else:
                aligned += 1
                try:
                    nh_tag = read.get_tag("NH")
                    if nh_tag == 1:
                        unique += 1
                    elif nh_tag > 1:
                        multi += 1
                except KeyError:
                    unique += 1

    if paired:
        aligned //= 2
        unique //= 2
        multi //= 2
        unmapped //= 2

    total_reads = aligned + unmapped
    stats.total_reads = total_reads
    stats.trimmed_reads = total_reads
    stats.aligned_reads = aligned
    stats.unique_mapped = unique
    stats.multi_mapped = multi
    stats.unmapped_reads = unmapped

    if total_reads > 0:
        stats.alignment_rate = (aligned / total_reads) * 100.0
        stats.unique_rate = (unique / total_reads) * 100.0
        stats.multi_rate = (multi / total_reads) * 100.0

    return stats


def _calculate_bam_sample_stats_worker(
    sample_id: str,
    bam_file: str,
    paired: bool,
    raw_files: List[str],
    trimmed_files: List[str],
    known_raw_reads: Optional[int],
    known_trimmed_reads: Optional[int],
) -> Tuple[str, Optional[SampleStats], List[str]]:
    """
    Top-level ``ProcessPoolExecutor`` worker for computing BAM-based alignment statistics.

    Args:
        sample_id: Sample identifier.
        bam_file: Path to the sample BAM file.
        paired: Whether library is paired-end.
        raw_files: Raw FASTQ file path(s) for fallback counting when ``known_raw_reads`` is None.
        trimmed_files: Trimmed FASTQ file path(s) for fallback counting when ``known_trimmed_reads`` is None.
        known_raw_reads: Precomputed raw read count if available.
        known_trimmed_reads: Precomputed trimmed read count if available.

    Returns:
        Tuple[str, Optional[SampleStats], List[str]]: ``(sample_id, stats, warnings_or_errors)``.
    """
    messages: List[str] = []
    if not bam_file or not os.path.exists(bam_file):
        messages.append(f"BAM file not found for {sample_id}: {bam_file}")
        return sample_id, None, messages

    try:
        prepared_bam = _ensure_sorted_indexed_bam(bam_file)
        stats = _analyze_bam_file_standalone(prepared_bam, sample_id=sample_id, paired=paired)

        raw_count = known_raw_reads
        if raw_count is None and raw_files:
            raw_count, errs = _count_fastq_reads_standalone(raw_files, paired=paired)
            messages.extend(errs)

        trimmed_count = known_trimmed_reads
        if trimmed_count is None and trimmed_files:
            trimmed_count, errs = _count_fastq_reads_standalone(trimmed_files, paired=paired)
            messages.extend(errs)

        bam_total = stats.aligned_reads + stats.unmapped_reads
        if raw_count and raw_count > 0:
            stats.total_reads = raw_count
        if trimmed_count and trimmed_count > 0:
            stats.trimmed_reads = trimmed_count
        elif stats.trimmed_reads <= 0:
            stats.trimmed_reads = stats.total_reads

        rate_denom = stats.trimmed_reads if stats.trimmed_reads > 0 else (bam_total if bam_total > 0 else stats.total_reads)
        if rate_denom > 0:
            stats.unmapped_reads = max(rate_denom - stats.aligned_reads, 0)
            stats.alignment_rate = (stats.aligned_reads / rate_denom) * 100.0
            stats.unique_rate = (stats.unique_mapped / rate_denom) * 100.0
            stats.multi_rate = (stats.multi_mapped / rate_denom) * 100.0

        return sample_id, stats, messages
    except Exception as exc:
        messages.append(f"Failed BAM alignment statistics for {sample_id}: {exc}")
        return sample_id, None, messages


class AlignmentStats:
    """
    Calculate alignment statistics from raw reads, trimmed reads, and aligned BAM files.
    """

    def __init__(
        self,
        sample_dict: Dict[str, List[str]],
        trimmed_dict: Dict[str, Union[str, List[str]]],
        bam_dict: Dict[str, str],
        out_dir: str,
        cpu_threads: int = 1,
        paired: bool = False,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
        trimming_stats: Optional[Dict[str, Any]] = None,
        source: str = "auto",
        alignment_tool: Optional[str] = None,
    ):
        """
        Initialize the AlignmentStats calculator.
        Args:
            sample_dict: Dictionary mapping sample names to raw FASTQ info
            trimmed_dict: Dictionary mapping sample names to trimmed FASTQ files (trimmed)
            bam_dict: Dictionary mapping sample names to BAM file paths (aligned)
            out_dir: Output directory for results
            cpu_threads: Number of CPU threads reserved for future parallel statistics work
            paired: Whether the data is paired-end (affects read counting)
            dryrun: Whether to perform a dry run
            logger: Logger instance
            dry_run_manager: Dry run manager instance
            trimming_stats: Optional dict of precomputed trimming stats
            source: Statistics source: auto, logs, or bam
            alignment_tool: Aligner used to produce BAMs/logs
        """
        # Initialize logger
        if logger is None:
            log_manager = LogManager()
            self.logger = log_manager.logger
        else:
            self.logger = logger

        # Store configuration
        self.sample_dict = sample_dict
        self.trimmed_dict = trimmed_dict
        self.bam_dict = bam_dict
        self.out_dir = Path(out_dir)
        self.cpu_threads = cpu_threads
        self.paired = paired
        self.dryrun = dryrun
        self.dry_run_manager = dry_run_manager
        self.trimming_stats = trimming_stats
        self.source = str(source or "auto").lower()
        if self.source not in {"auto", "logs", "bam"}:
            self.logger.warning("Unknown alignment statistics source '%s'; using auto", self.source)
            self.source = "auto"
        self.alignment_tool = str(alignment_tool or "").lower()
        self.resolved_source = "bam"

        # Initialize utilities
        self.file_manager = FileManager(logger=self.logger)
        self.command_executor = CommandExecutor(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)

        # Results storage
        self.sample_stats: Dict[str, SampleStats] = {}
        self.sample_sources: Dict[str, str] = {}
        self.summary_stats: Optional[pd.DataFrame] = None
        self._known_read_counts: Dict[str, Tuple[Optional[int], Optional[int]]] = self._load_known_read_counts()

        self.logger.info(f"Initialized AlignmentStats for {len(self.sample_dict)} samples")
        self.max_workers = max(1, min(len(self.sample_dict) or 1, max(1, int(self.cpu_threads or 1)), 32))
        self.logger.info(f"Using up to {self.max_workers} worker(s) for alignment statistics")
        self.logger.info("Paired-end mode: %s", self.paired)
        self.logger.info("Alignment statistics source: %s", self.source)

    def _load_known_read_counts(self) -> Dict[str, Tuple[Optional[int], Optional[int]]]:
        """
        Load precomputed ``(raw_reads, trimmed_reads)`` per sample from memory or ``trimming_statistics.csv``.

        Avoids redundant decompression of multi-gigabyte FASTQ files during resumed runs
        or BAM-fallback statistics.

        Returns:
            Dict[str, Tuple[Optional[int], Optional[int]]]: Sample ID to ``(raw_reads, trimmed_reads)``.
        """
        known: Dict[str, Tuple[Optional[int], Optional[int]]] = {}

        if isinstance(self.trimming_stats, dict):
            for sample_id, entry in self.trimming_stats.items():
                raw_val: Optional[int] = None
                trim_val: Optional[int] = None
                if hasattr(entry, "raw_reads"):
                    raw_val = int(getattr(entry, "raw_reads", 0) or 0) or None
                elif isinstance(entry, dict) and "raw_reads" in entry:
                    raw_val = int(entry.get("raw_reads") or 0) or None

                if hasattr(entry, "trimmed_reads"):
                    trim_val = int(getattr(entry, "trimmed_reads", 0) or 0) or None
                elif isinstance(entry, dict) and "trimmed_reads" in entry:
                    trim_val = int(entry.get("trimmed_reads") or 0) or None

                if raw_val is not None or trim_val is not None:
                    known[str(sample_id)] = (raw_val, trim_val)

        # Also check on-disk trimming_statistics.csv in sibling 1.Quality_and_trimming/trimming_stats
        candidate_csvs = [
            self.out_dir.parent.parent / "1.Quality_and_trimming" / "trimming_stats" / "trimming_statistics.csv",
            self.out_dir.parent / "1.Quality_and_trimming" / "trimming_stats" / "trimming_statistics.csv",
        ]
        for csv_path in candidate_csvs:
            if not csv_path.is_file():
                continue
            try:
                df_trim = pd.read_csv(csv_path)
                if "Sample_ID" not in df_trim.columns:
                    continue
                for _, row in df_trim.iterrows():
                    sid = str(row["Sample_ID"])
                    prev_raw, prev_trim = known.get(sid, (None, None))
                    csv_raw = int(row["Raw_Reads"]) if "Raw_Reads" in df_trim.columns and pd.notna(row["Raw_Reads"]) else None
                    csv_trim = (
                        int(row["Trimmed_Reads"])
                        if "Trimmed_Reads" in df_trim.columns and pd.notna(row["Trimmed_Reads"])
                        else None
                    )
                    known[sid] = (
                        prev_raw if prev_raw is not None else (csv_raw or None),
                        prev_trim if prev_trim is not None else (csv_trim or None),
                    )
                break
            except Exception as exc:
                self.logger.debug("Could not load cached trimming_statistics.csv from %s: %s", csv_path, exc)

        return known

    def _apply_known_read_counts(self, stats: SampleStats, aligner_input_reads: int) -> SampleStats:
        """
        Populate ``total_reads`` (raw) and ``trimmed_reads`` from cached trimming statistics when available.

        Keeps ``alignment_rate``, ``unique_rate``, and ``multi_rate`` normalized to
        ``aligner_input_reads`` so ``Unique_Rate + Multi_Rate == Alignment_Rate``.

        Args:
            stats: Parsed ``SampleStats`` instance.
            aligner_input_reads: Number of input reads/pairs reported by the aligner.

        Returns:
            SampleStats: Enriched ``SampleStats`` instance.
        """
        known_raw, known_trim = self._known_read_counts.get(stats.sample_id, (None, None))
        stats.trimmed_reads = known_trim if (known_trim and known_trim > 0) else aligner_input_reads
        stats.total_reads = known_raw if (known_raw and known_raw > 0) else stats.trimmed_reads
        return stats

    def _get_bam_file(self, sample_id: str) -> Optional[str]:
        """Return the BAM path for a sample from a plain or metadata-rich BAM dict."""
        bam_data = self.bam_dict.get(sample_id) if self.bam_dict else None
        if isinstance(bam_data, dict):
            bam_file = bam_data.get("bam")
        elif isinstance(bam_data, str):
            bam_file = bam_data
        else:
            bam_file = None
        return str(bam_file) if bam_file else None

    def _candidate_log_files(self, sample_id: str) -> List[Path]:
        """
        Return ordered candidate aligner log files for a sample across raw and prepared BAM layouts.

        Inspects explicit log metadata, ``original_bam`` parent directories, ``2.Alignment/*_results/``,
        and ``2.Alignment/logs/`` so log lookup succeeds both before and after ``bam_preparation``.

        Args:
            sample_id: Sample identifier.

        Returns:
            List[Path]: Ordered unique candidate log paths.
        """
        candidates: List[Path] = []
        bam_data = self.bam_dict.get(sample_id) if self.bam_dict else None
        bam_paths_to_probe: List[Path] = []

        if isinstance(bam_data, dict):
            for key in ("log", "summary", "stderr", "err"):
                path = bam_data.get(key)
                if path:
                    candidates.append(Path(path))
            for bam_key in ("original_bam", "bam"):
                bpath = bam_data.get(bam_key)
                if bpath:
                    bam_paths_to_probe.append(Path(str(bpath)))
        else:
            bam_file = self._get_bam_file(sample_id)
            if bam_file:
                bam_paths_to_probe.append(Path(bam_file))

        alignment_dirs: List[Path] = []
        result_dirs: List[Path] = []
        for bam_path in bam_paths_to_probe:
            parent_dir = bam_path.parent
            if parent_dir not in result_dirs:
                result_dirs.append(parent_dir)
            align_dir = parent_dir.parent
            if align_dir not in alignment_dirs:
                alignment_dirs.append(align_dir)

        # Also include self.out_dir.parent when out_dir is .../2.Alignment/alignment_stats
        if self.out_dir.parent not in alignment_dirs:
            alignment_dirs.append(self.out_dir.parent)

        tool_names = [self.alignment_tool] if self.alignment_tool else []
        tool_names.extend([name for name in ("star", "hisat2", "bowtie2") if name not in tool_names])

        for align_dir in alignment_dirs:
            for tool in tool_names:
                tool_res_dir = align_dir / f"{tool}_results"
                if tool_res_dir not in result_dirs:
                    result_dirs.append(tool_res_dir)

        for res_dir in result_dirs:
            candidates.append(res_dir / f"{sample_id}_Log.final.out")
            candidates.append(res_dir / f"{sample_id}_alignment.log")
            for tool in tool_names:
                if tool != "star":
                    candidates.append(res_dir / f"{sample_id}_{tool}_alignment.log")

        for align_dir in alignment_dirs:
            logs_dir = align_dir / "logs"
            for tool in tool_names:
                candidates.extend(
                    [
                        logs_dir / f"{sample_id}_{tool}_alignment.err",
                        logs_dir / f"{sample_id}_{tool}_alignment.slurm.err",
                        logs_dir / f"{sample_id}_{tool}_alignment.out",
                        logs_dir / f"{sample_id}_{tool}_alignment.slurm.out",
                    ]
                )

        unique: List[Path] = []
        seen = set()
        for path in candidates:
            if path and str(path) not in seen:
                unique.append(path)
                seen.add(str(path))
        return unique

    def _parse_star_log(self, log_file: Path, sample_id: str) -> Optional[SampleStats]:
        """
        Parse STAR ``Log.final.out`` into a ``SampleStats`` object.

        Args:
            log_file: Path to ``{sample_id}_Log.final.out``.
            sample_id: Sample identifier.

        Returns:
            Optional[SampleStats]: Parsed statistics, or ``None`` if not a valid STAR summary.
        """
        try:
            values = {}
            with open(log_file, "r", encoding="utf-8", errors="replace") as handle:
                for line in handle:
                    if "|" not in line:
                        continue
                    key, value = line.split("|", 1)
                    values[key.strip()] = value.strip().replace("%", "")

            def as_int(key: str) -> int:
                """Parse an integer metric value from STAR's key-value table."""
                raw = values.get(key, "0").replace(",", "")
                try:
                    return int(float(raw))
                except ValueError:
                    return 0

            total = as_int("Number of input reads")
            unique = as_int("Uniquely mapped reads number")
            multi = as_int("Number of reads mapped to multiple loci")
            aligned = unique + multi
            unmapped = max(total - aligned, 0)
            if total <= 0:
                return None

            stats = SampleStats(sample_id=sample_id)
            stats.aligned_reads = aligned
            stats.unique_mapped = unique
            stats.multi_mapped = multi
            stats.unmapped_reads = unmapped
            stats.alignment_rate = (aligned / total) * 100.0
            stats.unique_rate = (unique / total) * 100.0
            stats.multi_rate = (multi / total) * 100.0
            return self._apply_known_read_counts(stats, aligner_input_reads=total)
        except Exception as exc:
            self.logger.debug("Could not parse STAR alignment log %s: %s", log_file, exc)
            return None

    def _parse_generic_alignment_log(self, log_file: Path, sample_id: str) -> Optional[SampleStats]:
        """
        Parse HISAT2 or Bowtie2 summary stderr logs into ``SampleStats``.

        Extracts concordant, discordant, and single-mate unique/multi-mapped read counts
        when present, falling back to overall alignment rate otherwise.

        Args:
            log_file: Path to the HISAT2 or Bowtie2 stderr/log file.
            sample_id: Sample identifier.

        Returns:
            Optional[SampleStats]: Parsed statistics, or ``None`` if unrecognized.
        """
        try:
            text = log_file.read_text(encoding="utf-8", errors="replace")
            total_match = re.search(r"^\s*(\d+)\s+(?:reads|pairs);\s+of these:", text, flags=re.MULTILINE)
            if not total_match:
                total_match = re.search(r"^\s*(\d+)\s+(?:reads|pairs);", text, flags=re.MULTILINE)
            rate_match = re.search(r"([\d.]+)%\s+overall alignment rate", text)
            if not total_match or not rate_match:
                return None

            total = int(total_match.group(1))
            if total <= 0:
                return None
            rate = float(rate_match.group(1))

            conc_uniq = sum(int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned concordantly exactly 1 time", text, flags=re.MULTILINE))
            conc_multi = sum(int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned concordantly >1 times", text, flags=re.MULTILINE))
            disc_uniq = sum(int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned discordantly 1 time", text, flags=re.MULTILINE))
            mate_uniq = sum(int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned exactly 1 time", text, flags=re.MULTILINE))
            mate_multi = sum(int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned >1 times", text, flags=re.MULTILINE))

            aligned_from_rate = int(round(total * rate / 100.0))
            if conc_uniq or conc_multi or disc_uniq:
                # Paired-end HISAT2/Bowtie2 summary: mate_uniq/mate_multi are individual mates from unaligned pairs
                rescued_unique_pairs = mate_uniq // 2
                rescued_multi_pairs = mate_multi // 2
                unique = conc_uniq + disc_uniq + rescued_unique_pairs
                multi = conc_multi + rescued_multi_pairs
                aligned = max(aligned_from_rate, unique + multi)
                if unique + multi > aligned:
                    scale = aligned / float(unique + multi)
                    unique = int(round(unique * scale))
                    multi = max(aligned - unique, 0)
            elif mate_uniq or mate_multi:
                # Single-end HISAT2/Bowtie2 summary
                unique = mate_uniq
                multi = mate_multi
                aligned = unique + multi
                rate = (aligned / total) * 100.0
            else:
                aligned = aligned_from_rate
                unique = aligned
                multi = 0

            unmapped = max(total - aligned, 0)
            stats = SampleStats(sample_id=sample_id)
            stats.aligned_reads = aligned
            stats.unique_mapped = unique
            stats.multi_mapped = multi
            stats.unmapped_reads = unmapped
            stats.alignment_rate = (aligned / total) * 100.0 if (conc_uniq or conc_multi or mate_uniq or mate_multi) else rate
            stats.unique_rate = (unique / total) * 100.0
            stats.multi_rate = (multi / total) * 100.0
            return self._apply_known_read_counts(stats, aligner_input_reads=total)
        except Exception as exc:
            self.logger.debug("Could not parse alignment log %s: %s", log_file, exc)
            return None

    def _parse_alignment_log(self, log_file: Path, sample_id: str) -> Optional[SampleStats]:
        """
        Parse the best supported alignment log format (STAR, HISAT2, or Bowtie2) for one sample.

        Args:
            log_file: Candidate aligner log file path.
            sample_id: Sample identifier.

        Returns:
            Optional[SampleStats]: Parsed statistics if ``log_file`` exists and matches a supported format.
        """
        if not log_file.is_file() or log_file.stat().st_size == 0:
            return None
        if log_file.name.endswith("Log.final.out") or self.alignment_tool == "star":
            stats = self._parse_star_log(log_file, sample_id)
            if stats:
                return stats
            if log_file.name.endswith("Log.final.out"):
                return None
        return self._parse_generic_alignment_log(log_file, sample_id)

    def _calculate_statistics_from_logs(self) -> Tuple[Dict[str, SampleStats], List[str]]:
        """
        Attempt to populate alignment statistics from aligner logs per sample.

        Returns:
            Tuple[Dict[str, SampleStats], List[str]]: ``(parsed_stats_by_sample, missing_sample_ids)``.
        """
        completed: Dict[str, SampleStats] = {}
        missing: List[str] = []

        for sample_id in self.sample_dict:
            stats = None
            for log_file in self._candidate_log_files(sample_id):
                stats = self._parse_alignment_log(log_file, sample_id)
                if stats:
                    self.logger.info(
                        "Loaded alignment statistics for %s from %s",
                        sample_id,
                        log_file,
                    )
                    break
            if stats:
                completed[sample_id] = stats
            else:
                missing.append(sample_id)

        if missing:
            self.logger.info(
                "Alignment log statistics were unavailable for %d/%d sample(s): %s",
                len(missing),
                len(self.sample_dict),
                ", ".join(missing[:8]) + ("..." if len(missing) > 8 else ""),
            )
        else:
            self.logger.info("Loaded alignment statistics from aligner logs for all %d samples", len(completed))

        return completed, missing

    def _count_fastq_reads(self, file_paths: Union[str, List[str], Tuple[str, ...]]) -> int:
        """
        Count reads in FASTQ file(s), handling both single-end and paired-end data.

        Args:
            file_paths: Path to FASTQ file or sequence of paths for paired-end.

        Returns:
            int: Total number of read units (for paired-end, each pair is one read unit).
        """
        total_reads, errors = _count_fastq_reads_standalone(file_paths, paired=self.paired)
        for err in errors:
            safe_err = str(err).replace("\n", " ").replace("\r", " ")
            self.logger.error(safe_err)
        return total_reads

    def _analyze_bam_file(self, bam_file: str, sample_id: str) -> SampleStats:
        """
        Analyze a single BAM file to obtain alignment statistics.

        Args:
            bam_file: Path to BAM file.
            sample_id: Sample identifier.

        Returns:
            SampleStats: Populated alignment statistics for ``sample_id``.
        """
        self.logger.info(f"Analyzing BAM file for sample {sample_id}: {bam_file}")
        if not os.path.exists(bam_file):
            self.logger.error(f"BAM file not found: {bam_file}")
            return SampleStats(sample_id=sample_id)

        try:
            stats = _analyze_bam_file_standalone(bam_file, sample_id=sample_id, paired=self.paired)
            safe_sample_id = str(sample_id).replace("\n", "_").replace("\r", "_")
            self.logger.info(
                "Sample %s: %d/%d reads aligned (%.1f%%)",
                safe_sample_id,
                stats.aligned_reads,
                stats.total_reads,
                stats.alignment_rate,
            )
            self.logger.info(
                "Sample %s: %d unique, %d multi-mapped",
                safe_sample_id,
                stats.unique_mapped,
                stats.multi_mapped,
            )
            return stats
        except Exception as exc:
            self.logger.error(f"Error analyzing BAM file {bam_file}: {exc}")
            return SampleStats(sample_id=sample_id)

    def _extract_sample_fastq_lists(self, sample_id: str, sample_info: List[str]) -> Tuple[List[str], List[str]]:
        """
        Extract raw and trimmed FASTQ file path lists for one sample.

        Args:
            sample_id: Sample identifier.
            sample_info: Sample metadata list from ``sample_dict``.

        Returns:
            Tuple[List[str], List[str]]: ``(raw_files, trimmed_files)``.
        """
        raw_files: List[str] = []
        if len(sample_info) >= 3:
            if self.paired and len(sample_info) >= 4:
                raw_files = [sample_info[2], sample_info[3]]
            else:
                raw_files = [sample_info[2]]

        trimmed_files: List[str] = []
        raw_trimmed = self.trimmed_dict.get(sample_id) if self.trimmed_dict else None
        if isinstance(raw_trimmed, (list, tuple)):
            trimmed_files = [str(p) for p in raw_trimmed if p]
        elif isinstance(raw_trimmed, str) and raw_trimmed:
            trimmed_files = [raw_trimmed]

        return raw_files, trimmed_files

    def _calculate_sample_statistics(self, sample_id: str, sample_info: List[str]) -> Optional[SampleStats]:
        """
        Calculate BAM-based alignment statistics for a single sample in-process.

        Args:
            sample_id: Sample identifier.
            sample_info: Sample metadata list from ``sample_dict``.

        Returns:
            Optional[SampleStats]: Calculated ``SampleStats`` or ``None`` if BAM is invalid/missing.
        """
        if sample_id not in self.bam_dict:
            self.logger.warning(f"No BAM file found for sample {sample_id}")
            return None

        bam_file = self._get_bam_file(sample_id)
        if not bam_file:
            self.logger.error(f"Invalid BAM data format for {sample_id}: {self.bam_dict.get(sample_id)}")
            return None

        raw_files, trimmed_files = self._extract_sample_fastq_lists(sample_id, sample_info)
        known_raw, known_trim = self._known_read_counts.get(sample_id, (None, None))
        _sid, stats, messages = _calculate_bam_sample_stats_worker(
            sample_id=sample_id,
            bam_file=bam_file,
            paired=self.paired,
            raw_files=raw_files,
            trimmed_files=trimmed_files,
            known_raw_reads=known_raw,
            known_trimmed_reads=known_trim,
        )
        for msg in messages:
            self.logger.error(msg)
        if stats is not None:
            safe_sid = str(sample_id).replace("\n", "_").replace("\r", "_")
            self.logger.info(
                "Sample %s: %d/%d aligned (%.1f%%; %d unique, %d multi)",
                safe_sid,
                stats.aligned_reads,
                stats.trimmed_reads or stats.total_reads,
                stats.alignment_rate,
                stats.unique_mapped,
                stats.multi_mapped,
            )
        return stats

    def calculate_statistics(self) -> Dict[str, SampleStats]:
        """
        Calculate alignment statistics for all samples using logs first and multi-process BAM fallback.

        Returns:
            Dict[str, SampleStats]: Dictionary mapping sample IDs to their statistics.

        Raises:
            AlignmentStatsError: If ``source='logs'`` is requested and any sample lacks logs.
        """
        self.logger.info("Starting alignment statistics calculation")
        self.sample_stats = {}
        self.sample_sources = {}
        self._known_read_counts = self._load_known_read_counts()

        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)
            self.logger.info(f"Created main output directory: {self.out_dir}")
        else:
            self.logger.info(f"DRYRUN: Would create main output directory: {self.out_dir}")
            for sample_id, sample_info in self.sample_dict.items():
                stats = SampleStats(sample_id=sample_id)
                known_raw, known_trim = self._known_read_counts.get(sample_id, (None, None))
                if known_raw:
                    stats.total_reads = known_raw
                    stats.trimmed_reads = known_trim or known_raw
                elif len(sample_info) >= 3:
                    if self.paired and len(sample_info) >= 4:
                        stats.total_reads = self._count_fastq_reads([sample_info[2], sample_info[3]])
                    else:
                        stats.total_reads = self._count_fastq_reads(sample_info[2])
                self.sample_stats[sample_id] = stats
                self.sample_sources[sample_id] = "dryrun"
            self.logger.info(f"DRYRUN: Simulated alignment statistics for {len(self.sample_stats)} samples")
            return self.sample_stats

        completed_stats: Dict[str, SampleStats] = {}
        samples_needing_bam: List[str] = list(self.sample_dict.keys())

        if self.source in {"auto", "logs"}:
            log_stats, missing_samples = self._calculate_statistics_from_logs()
            completed_stats.update(log_stats)
            for sid in log_stats:
                self.sample_sources[sid] = "logs"

            if not missing_samples:
                self.sample_stats = {sid: completed_stats[sid] for sid in self.sample_dict if sid in completed_stats}
                self.resolved_source = "logs"
                self.logger.info(f"Completed alignment statistics for {len(self.sample_stats)} samples (source=logs)")
                return self.sample_stats

            if self.source == "logs":
                raise AlignmentStatsError(
                    "alignment_stats_source='logs' was requested, but complete aligner logs were not found"
                )

            samples_needing_bam = missing_samples
            self.logger.info(
                "Falling back to multi-process BAM alignment statistics for %d sample(s)",
                len(samples_needing_bam),
            )

        bam_workers = max(1, min(len(samples_needing_bam), self.max_workers))
        use_multiprocess = (
            bam_workers > 1
            and not _is_mocked_callable(self._calculate_sample_statistics)
            and not _is_mocked_callable(self._analyze_bam_file)
        )

        if use_multiprocess:
            self.logger.info(
                f"Calculating BAM alignment statistics in parallel across {bam_workers} worker process(es)"
            )
            worker_tasks = []
            for sample_id in samples_needing_bam:
                sample_info = self.sample_dict[sample_id]
                bam_file = self._get_bam_file(sample_id) or ""
                raw_files, trimmed_files = self._extract_sample_fastq_lists(sample_id, sample_info)
                known_raw, known_trim = self._known_read_counts.get(sample_id, (None, None))
                worker_tasks.append((sample_id, bam_file, self.paired, raw_files, trimmed_files, known_raw, known_trim))

            try:
                mp_ctx = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(max_workers=bam_workers, mp_context=mp_ctx) as executor:
                    future_to_sample = {
                        executor.submit(_calculate_bam_sample_stats_worker, *task): task[0] for task in worker_tasks
                    }
                    for future in as_completed(future_to_sample):
                        sample_id = future_to_sample[future]
                        try:
                            _sid, stats, messages = future.result()
                            for msg in messages:
                                self.logger.error(msg)
                            if stats is not None:
                                completed_stats[sample_id] = stats
                                self.sample_sources[sample_id] = "bam"
                                self.logger.info(
                                    "Sample %s: %d/%d aligned (%.1f%%; %d unique, %d multi)",
                                    sample_id,
                                    stats.aligned_reads,
                                    stats.trimmed_reads or stats.total_reads,
                                    stats.alignment_rate,
                                    stats.unique_mapped,
                                    stats.multi_mapped,
                                )
                        except Exception as exc:
                            self.logger.error(f"Failed to calculate alignment statistics for {sample_id}: {exc}")
            except (PermissionError, OSError) as exc:
                self.logger.warning(
                    f"ProcessPoolExecutor unavailable in current environment ({exc}); falling back to ThreadPoolExecutor"
                )
                with ThreadPoolExecutor(max_workers=bam_workers) as executor:
                    future_to_sample = {
                        executor.submit(self._calculate_sample_statistics, sid, self.sample_dict[sid]): sid
                        for sid in samples_needing_bam
                    }
                    for future in as_completed(future_to_sample):
                        sample_id = future_to_sample[future]
                        try:
                            stats = future.result()
                            if stats is not None:
                                completed_stats[sample_id] = stats
                                self.sample_sources[sample_id] = "bam"
                        except Exception as inner_exc:
                            self.logger.error(f"Failed to calculate alignment statistics for {sample_id}: {inner_exc}")
        else:
            self.logger.info(f"Calculating BAM alignment statistics sequentially for {len(samples_needing_bam)} sample(s)")
            for sample_id in samples_needing_bam:
                stats = self._calculate_sample_statistics(sample_id, self.sample_dict[sample_id])
                if stats is not None:
                    completed_stats[sample_id] = stats
                    self.sample_sources[sample_id] = "bam"

        for sample_id in self.sample_dict:
            if sample_id in completed_stats:
                self.sample_stats[sample_id] = completed_stats[sample_id]

        unique_sources = set(self.sample_sources.values())
        if unique_sources == {"logs"}:
            self.resolved_source = "logs"
        elif unique_sources == {"bam"}:
            self.resolved_source = "bam"
        elif unique_sources:
            self.resolved_source = "mixed"
        else:
            self.resolved_source = "bam"

        self.logger.info(
            f"Completed alignment statistics for {len(self.sample_stats)} samples (source={self.resolved_source})"
        )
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
                    "Total_Reads": stats.total_reads,
                    "Aligned_Reads": stats.aligned_reads,
                    "Unique_Mapped": stats.unique_mapped,
                    "Multi_Mapped": stats.multi_mapped,
                    "Unmapped_Reads": stats.unmapped_reads,
                    "Alignment_Rate": stats.alignment_rate,
                    "Unique_Rate": stats.unique_rate,
                    "Multi_Rate": stats.multi_rate,
                    "Trimmed_Reads": stats.trimmed_reads,
                    "Stats_Source": self.sample_sources.get(sample_id, self.resolved_source),
                }
            )

        self.summary_stats = pd.DataFrame(data)
        return self.summary_stats

    def save_results(self) -> bool:
        """
        Save the alignment statistics results to files.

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
            excel_file = self.out_dir / "alignment_statistics.xlsx"
            df.to_excel(excel_file, index=False, sheet_name="Alignment_Stats")
            self.logger.info(f"Saved Excel report: {excel_file}")

            # Save as CSV
            csv_file = self.out_dir / "alignment_statistics.csv"
            df.to_csv(csv_file, index=False)
            self.logger.info(f"Saved CSV file: {csv_file}")

            return True

        except Exception as e:
            self.logger.error(f"Error saving results: {str(e)}")
            return False

    def create_visualizations(self) -> bool:
        """
        Create publication-ready visualizations of alignment statistics.

        Returns:
            True if successful, False otherwise
        """
        if not HAS_PLOTTING:
            self.logger.warning("Matplotlib/seaborn not available, skipping visualizations")
            return False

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
            if df.empty:
                self.logger.warning("No statistics available for plotting")
                return False

            # Colorblind-safe Okabe-Ito inspired palette for publication-style QC figures.
            palette = {
                "raw": "#56B4E9",
                "trimmed": "#0072B2",
                "aligned": "#009E73",
                "multi": "#E69F00",
                "unmapped": "#999999",
                "accent": "#D55E00",
                "text": "#222222",
            }
            style_context = {
                "font.family": "sans-serif",
                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                "font.size": 9,
                "axes.labelsize": 10,
                "axes.titlesize": 11,
                "xtick.labelsize": 8,
                "ytick.labelsize": 8,
                "axes.spines.top": False,
                "axes.spines.right": False,
                "figure.dpi": 120,
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
            }

            sample_labels = df["Sample_ID"].astype(str).tolist()
            x = list(range(len(df)))
            unique_pct = df["Unique_Rate"].clip(lower=0, upper=100)
            multi_pct = df["Multi_Rate"].clip(lower=0, upper=100)
            unmapped_pct = (100 - df["Alignment_Rate"]).clip(lower=0, upper=100)
            count_cols = ["Total_Reads", "Trimmed_Reads", "Aligned_Reads"]
            counts_millions = df[count_cols].fillna(0) / 1_000_000

            with plt.rc_context(style_context):
                sns.set_theme(style="ticks", context="paper")
                fig_width = min(max(11.0, len(df) * 0.55), 18.0)
                fig = plt.figure(figsize=(fig_width, 9.0))
                grid = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.24)
                axes = [
                    fig.add_subplot(grid[0, 0]),
                    fig.add_subplot(grid[0, 1]),
                    fig.add_subplot(grid[1, 0]),
                    fig.add_subplot(grid[1, 1]),
                ]

                # A. Overall alignment rate with cohort median.
                ax = axes[0]
                bars = ax.bar(
                    x,
                    df["Alignment_Rate"],
                    color=palette["aligned"],
                    edgecolor="white",
                    linewidth=0.8,
                )
                median_rate = float(df["Alignment_Rate"].median())
                ax.axhline(
                    median_rate,
                    color=palette["accent"],
                    linestyle="--",
                    linewidth=1.2,
                    label=f"Median {median_rate:.1f}%",
                )
                ax.set_title("Alignment rate by sample")
                ax.set_ylabel("Aligned reads (%)")
                ax.set_ylim(0, 100)
                ax.set_xticks(x)
                ax.set_xticklabels(sample_labels, rotation=45, ha="right")
                ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
                ax.legend(frameon=False, loc="lower right")
                if len(df) <= 24:
                    for bar, value in zip(bars, df["Alignment_Rate"]):
                        ax.text(
                            bar.get_x() + bar.get_width() / 2,
                            min(value + 2, 98),
                            f"{value:.1f}",
                            ha="center",
                            va="bottom",
                            fontsize=7,
                            color=palette["text"],
                        )

                # B. Mapping composition.
                ax = axes[1]
                ax.bar(
                    x,
                    unique_pct,
                    color=palette["aligned"],
                    edgecolor="white",
                    linewidth=0.5,
                    label="Unique",
                )
                ax.bar(
                    x,
                    multi_pct,
                    bottom=unique_pct,
                    color=palette["multi"],
                    edgecolor="white",
                    linewidth=0.5,
                    label="Multi",
                )
                ax.bar(
                    x,
                    unmapped_pct,
                    bottom=unique_pct + multi_pct,
                    color=palette["unmapped"],
                    edgecolor="white",
                    linewidth=0.5,
                    label="Unmapped",
                )
                ax.set_title("Mapping composition")
                ax.set_ylabel("Reads (%)")
                ax.set_ylim(0, 100)
                ax.set_xticks(x)
                ax.set_xticklabels(sample_labels, rotation=45, ha="right")
                ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
                ax.legend(
                    frameon=False,
                    ncol=3,
                    loc="upper center",
                    bbox_to_anchor=(0.5, 1.13),
                )

                # C. Read-count retention from raw to aligned.
                ax = axes[2]
                width = 0.25
                offsets = [-width, 0, width]
                count_series = [
                    ("Raw", "Total_Reads", palette["raw"]),
                    ("Trimmed", "Trimmed_Reads", palette["trimmed"]),
                    ("Aligned", "Aligned_Reads", palette["aligned"]),
                ]
                for offset, (label, col, color) in zip(offsets, count_series):
                    ax.bar(
                        [i + offset for i in x],
                        counts_millions[col],
                        width,
                        label=label,
                        color=color,
                        edgecolor="white",
                    )
                ax.set_title("Read counts retained")
                ax.set_ylabel("Read pairs (millions)" if self.paired else "Reads (millions)")
                ax.set_xticks(x)
                ax.set_xticklabels(sample_labels, rotation=45, ha="right")
                ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
                ax.legend(frameon=False, ncol=3)

                # D. Compact rate heatmap.
                ax = axes[3]
                rate_cols = ["Alignment_Rate", "Unique_Rate", "Multi_Rate"]
                heatmap_data = df[["Sample_ID"] + rate_cols].set_index("Sample_ID").T
                heatmap_data.index = ["Aligned", "Unique", "Multi"]
                annot = len(df) <= 24
                sns.heatmap(
                    heatmap_data,
                    ax=ax,
                    cmap="cividis",
                    vmin=0,
                    vmax=100,
                    annot=annot,
                    fmt=".1f",
                    cbar_kws={"label": "Reads (%)"},
                    linewidths=0.35,
                    linecolor="white",
                )
                ax.set_title("Rate matrix")
                ax.set_xlabel("Sample ID")
                ax.set_ylabel("")

                for label, ax in zip(["A", "B", "C", "D"], axes):
                    ax.text(
                        -0.12,
                        1.08,
                        label,
                        transform=ax.transAxes,
                        fontsize=12,
                        fontweight="bold",
                        va="top",
                        ha="left",
                    )
                    sns.despine(ax=ax, left=False, bottom=False)

                fig.suptitle(
                    "Alignment statistics quality control",
                    fontsize=14,
                    fontweight="bold",
                    y=0.995,
                )
                fig.savefig(
                    plots_dir / "alignment_stats_overview.png",
                    dpi=300,
                    bbox_inches="tight",
                )
                fig.savefig(plots_dir / "alignment_stats_overview.pdf", bbox_inches="tight")
                plt.close(fig)

                # Separate report-ready plots make the QC figures readable in HTML/PDF reports.
                rate_fig_width = min(max(8.0, len(df) * 0.38), 14.0)
                fig, ax = plt.subplots(figsize=(rate_fig_width, 5.2))
                bars = ax.bar(
                    x,
                    df["Alignment_Rate"],
                    color=palette["aligned"],
                    edgecolor="white",
                    linewidth=0.8,
                )
                median_rate = float(df["Alignment_Rate"].median())
                ax.axhline(
                    median_rate,
                    color=palette["accent"],
                    linestyle="--",
                    linewidth=1.2,
                    label=f"Median {median_rate:.1f}%",
                )
                ax.set_title("Alignment rate by sample", fontsize=13, fontweight="bold", pad=14)
                ax.set_ylabel("Aligned reads (%)")
                ax.set_ylim(0, 105)
                ax.set_xticks(x)
                ax.set_xticklabels(sample_labels, rotation=45, ha="right")
                ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
                ax.legend(frameon=False, loc="lower right")
                if len(df) <= 24:
                    for bar, value in zip(bars, df["Alignment_Rate"]):
                        ax.text(
                            bar.get_x() + bar.get_width() / 2,
                            min(value + 1.8, 102),
                            f"{value:.1f}",
                            ha="center",
                            va="bottom",
                            fontsize=7.5,
                            color=palette["text"],
                        )
                sns.despine(ax=ax, left=False, bottom=False)
                fig.tight_layout()
                fig.savefig(
                    plots_dir / "alignment_rate_by_sample.png",
                    dpi=300,
                    bbox_inches="tight",
                )
                fig.savefig(plots_dir / "alignment_rate_by_sample.pdf", bbox_inches="tight")
                plt.close(fig)

                comp_height = min(max(5.0, len(df) * 0.30), 10.0)
                fig, ax = plt.subplots(figsize=(9.0, comp_height))
                y = list(range(len(df)))
                ax.barh(
                    y,
                    unique_pct,
                    color=palette["aligned"],
                    edgecolor="white",
                    linewidth=0.5,
                    label="Unique",
                )
                ax.barh(
                    y,
                    multi_pct,
                    left=unique_pct,
                    color=palette["multi"],
                    edgecolor="white",
                    linewidth=0.5,
                    label="Multi",
                )
                ax.barh(
                    y,
                    unmapped_pct,
                    left=unique_pct + multi_pct,
                    color=palette["unmapped"],
                    edgecolor="white",
                    linewidth=0.5,
                    label="Unmapped",
                )
                ax.set_title("Mapping composition", fontsize=13, fontweight="bold", pad=14)
                ax.set_xlabel("Reads (%)")
                ax.set_xlim(0, 100)
                ax.set_yticks(y)
                ax.set_yticklabels(sample_labels)
                ax.invert_yaxis()
                ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)
                ax.legend(
                    frameon=False,
                    ncol=3,
                    loc="upper center",
                    bbox_to_anchor=(0.5, -0.13),
                )
                sns.despine(ax=ax, left=False, bottom=False)
                fig.tight_layout()
                fig.savefig(plots_dir / "mapping_composition.png", dpi=300, bbox_inches="tight")
                fig.savefig(plots_dir / "mapping_composition.pdf", bbox_inches="tight")
                plt.close(fig)

                count_height = min(max(5.5, len(df) * 0.34), 11.0)
                fig, ax = plt.subplots(figsize=(9.5, count_height))
                bar_height = 0.24
                y_positions = [i for i in range(len(df))]
                count_series = [
                    ("Raw", "Total_Reads", palette["raw"]),
                    ("Trimmed", "Trimmed_Reads", palette["trimmed"]),
                    ("Aligned", "Aligned_Reads", palette["aligned"]),
                ]
                for offset, (label, col, color) in zip([-bar_height, 0, bar_height], count_series):
                    ax.barh(
                        [i + offset for i in y_positions],
                        counts_millions[col],
                        bar_height,
                        label=label,
                        color=color,
                        edgecolor="white",
                    )
                ax.set_title("Read-count retention", fontsize=13, fontweight="bold", pad=14)
                ax.set_xlabel("Read pairs (millions)" if self.paired else "Reads (millions)")
                ax.set_yticks(y_positions)
                ax.set_yticklabels(sample_labels)
                ax.invert_yaxis()
                ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)
                ax.legend(
                    frameon=False,
                    ncol=3,
                    loc="upper center",
                    bbox_to_anchor=(0.5, -0.13),
                )
                sns.despine(ax=ax, left=False, bottom=False)
                fig.tight_layout()
                fig.savefig(plots_dir / "read_count_retention.png", dpi=300, bbox_inches="tight")
                fig.savefig(plots_dir / "read_count_retention.pdf", bbox_inches="tight")
                plt.close(fig)

                matrix_fig_width = min(max(8.5, len(df) * 0.42), 16.0)
                matrix_fig_height = 3.4 if len(df) <= 24 else 3.8
                fig, ax = plt.subplots(figsize=(matrix_fig_width, matrix_fig_height))
                matrix_annot = len(df) <= 18
                sns.heatmap(
                    heatmap_data,
                    ax=ax,
                    cmap="cividis",
                    vmin=0,
                    vmax=100,
                    annot=matrix_annot,
                    fmt=".1f",
                    cbar_kws={"label": "Reads (%)"},
                    linewidths=0.35,
                    linecolor="white",
                )
                ax.set_title("Alignment rate matrix", fontsize=13, fontweight="bold", pad=14)
                ax.set_xlabel("Sample ID")
                ax.set_ylabel("")
                ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
                fig.tight_layout()
                fig.savefig(
                    plots_dir / "alignment_rate_matrix.png",
                    dpi=300,
                    bbox_inches="tight",
                )
                fig.savefig(plots_dir / "alignment_rate_matrix.pdf", bbox_inches="tight")
                plt.close(fig)

            self.logger.info(f"Created visualizations in {plots_dir}")
            return True

        except Exception as e:
            self.logger.error(f"Error creating visualizations: {str(e)}")
            return False

    def summarize_results(self, results) -> str:
        """
        Generate a text summary of the alignment statistics results.

        Args:
            results: Results from the run() method (boolean or DataFrame)

        Returns:
            str: Text summary of results
        """
        if not self.sample_stats:
            return "No alignment statistics results available."

        # Calculate averages
        total_samples = len(self.sample_stats)
        avg_alignment_rate = sum(stats.alignment_rate for stats in self.sample_stats.values()) / total_samples
        avg_unique_rate = sum(stats.unique_rate for stats in self.sample_stats.values()) / total_samples
        avg_multi_rate = sum(stats.multi_rate for stats in self.sample_stats.values()) / total_samples

        # Find best and worst samples
        best_sample = max(self.sample_stats.values(), key=lambda x: x.alignment_rate)
        worst_sample = min(self.sample_stats.values(), key=lambda x: x.alignment_rate)

        # Build summary text
        summary = [
            "Alignment Statistics Summary",
            "-------------------------",
            f"Number of samples: {total_samples}",
            f"Average alignment rate: {avg_alignment_rate:.2f}%",
            f"Average unique mapping rate: {avg_unique_rate:.2f}%",
            f"Average multi-mapping rate: {avg_multi_rate:.2f}%",
            "",
            f"Best aligned sample: {best_sample.sample_id} ({best_sample.alignment_rate:.2f}%)",
            f"Worst aligned sample: {worst_sample.sample_id} ({worst_sample.alignment_rate:.2f}%)",
        ]

        return "\n".join(summary)

    def run(self) -> bool:
        """
        Run the complete alignment statistics analysis.

        Returns:
            True if successful, False otherwise
        """
        try:
            self.logger.info("Starting alignment statistics analysis")

            # Calculate statistics
            self.calculate_statistics()

            # Save results
            if not self.save_results():
                return False

            # Create visualizations
            if not self.create_visualizations():
                self.logger.warning("Failed to create visualizations, but continuing")

            self.logger.info("Alignment statistics analysis completed successfully")
            return True

        except Exception as e:
            self.logger.error(f"Alignment statistics analysis failed: {str(e)}")
            return False


__author__ = "Naveen Duhan"
