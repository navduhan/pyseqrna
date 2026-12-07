#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
BAM Fallback Worker and Fast FASTQ Counting Utilities

Provides standalone, top-level picklable functions for ``ProcessPoolExecutor`` BAM alignment
statistics calculation, coordinate-sorting/indexing verification via ``pysam``, C-accelerated
FASTQ read counting via ``pyfastx``, and multi-process worker pool dispatch.

Features:
    - Top-level ``_calculate_bam_sample_stats_worker`` compatible with ``spawn`` multiprocessing
    - Multi-process ``execute_bam_worker_pool`` with automatic ``ThreadPoolExecutor`` sandbox fallback
    - C-accelerated ``pyfastx.Fastq(..., build_index=False)`` single-pass FASTQ read counting
    - Paired-end R1 shortcut counting read pairs in half the I/O time when R1 is available
    - Automatic coordinate-sort check, ``pysam.sort`` fallback, and ``.bai`` index generation

Configuration:
    Stateless worker functions accepting primitive/path arguments for clean cross-process pickling.

Dependencies:
    - pysam: Required at runtime for BAM sorting, indexing, and record iteration
    - pyfastx: Optional C-extension for accelerated FASTQ read counting

Classes / Functions / Exceptions:
    - _count_single_fastq_reads_fast: Count reads in one FASTQ/``.fastq.gz`` file.
    - _count_fastq_reads_standalone: Count single-end or paired-end FASTQ read units.
    - _ensure_sorted_indexed_bam: Ensure BAM coordinate sorting and current ``.bai`` index.
    - _analyze_bam_file_standalone: Compute aligned, unique, multi-mapped, and unmapped counts from a BAM.
    - extract_sample_fastq_lists: Extract raw and trimmed FASTQ path lists for a sample.
    - _calculate_bam_sample_stats_worker: Top-level picklable ``ProcessPoolExecutor`` BAM fallback worker.
    - execute_bam_worker_pool: Dispatch BAM fallback tasks across ``ProcessPoolExecutor`` or threads.

:Created: February 18, 2025
:Updated: October 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import gzip
import multiprocessing
import os
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Callable, Dict, List, Mapping, Optional, Tuple, Union

from .models import AlignmentStatsError, SampleStats

pysam: Any = None
try:
    import pysam as _pysam  # type: ignore[import-not-found]

    pysam = _pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False

pyfastx: Any = None
try:
    import pyfastx as _pyfastx  # type: ignore[import-not-found]

    pyfastx = _pyfastx
    HAS_PYFASTX = True
except ImportError:
    HAS_PYFASTX = False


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
        AlignmentStatsError: If ``pysam`` is unavailable or sorting/indexing fails.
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
    alt_bai_path = Path(target_bam).with_suffix(".bai")
    bam_path = Path(target_bam)
    has_current_index = (
        (bai_path.exists() and bai_path.stat().st_mtime >= bam_path.stat().st_mtime)
        or (alt_bai_path.exists() and alt_bai_path.stat().st_mtime >= bam_path.stat().st_mtime)
    )
    if not has_current_index:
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


def extract_sample_fastq_lists(
    sample_id: str,
    sample_info: List[str],
    trimmed_dict: Optional[Mapping[str, Any]],
    paired: bool = False,
) -> Tuple[List[str], List[str]]:
    """
    Extract raw and trimmed FASTQ file path lists for one sample.

    Args:
        sample_id: Sample identifier.
        sample_info: Sample metadata list from ``sample_dict``.
        trimmed_dict: Optional mapping of sample IDs to trimmed FASTQ paths.
        paired: Whether paired-end FASTQ paths are expected.

    Returns:
        Tuple[List[str], List[str]]: ``(raw_files, trimmed_files)``.
    """
    raw_files: List[str] = []
    if len(sample_info) >= 3:
        raw_files = [sample_info[2], sample_info[3]] if (paired and len(sample_info) >= 4) else [sample_info[2]]
    elif paired and len(sample_info) == 2:
        raw_files = [sample_info[0], sample_info[1]]
    elif not paired and len(sample_info) == 1:
        raw_files = [sample_info[0]]

    trimmed_files: List[str] = []
    raw_trimmed = trimmed_dict.get(sample_id) if trimmed_dict else None
    if isinstance(raw_trimmed, (list, tuple)):
        trimmed_files = [str(p) for p in raw_trimmed if p]
    elif isinstance(raw_trimmed, str) and raw_trimmed:
        trimmed_files = [raw_trimmed]

    return raw_files, trimmed_files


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


def execute_bam_worker_pool(
    samples_needing_bam: List[str],
    sample_dict: Mapping[str, List[str]],
    bam_workers: int,
    paired: bool,
    get_bam_fn: Callable[[str], Optional[str]],
    extract_fastqs_fn: Callable[[str, List[str]], Tuple[List[str], List[str]]],
    known_read_counts: Dict[str, Tuple[Optional[int], Optional[int]]],
    inprocess_sample_fn: Callable[[str, List[str]], Optional[SampleStats]],
    logger: Any,
) -> Dict[str, SampleStats]:
    """
    Execute BAM alignment statistics in parallel across ``ProcessPoolExecutor`` with thread fallback.

    Args:
        samples_needing_bam: Sample IDs requiring BAM scanning.
        sample_dict: Full sample metadata dictionary.
        bam_workers: Number of parallel workers to spawn.
        paired: Whether libraries are paired-end.
        get_bam_fn: Callable resolving BAM path for a sample ID.
        extract_fastqs_fn: Callable returning ``(raw_files, trimmed_files)`` for a sample.
        known_read_counts: Cached ``(raw_reads, trimmed_reads)`` per sample.
        inprocess_sample_fn: Fallback callable for ``ThreadPoolExecutor`` execution.
        logger: Logger instance.

    Returns:
        Dict[str, SampleStats]: Mapping of completed sample IDs to ``SampleStats`` records.
    """
    completed: Dict[str, SampleStats] = {}
    logger.info(f"Calculating BAM alignment statistics in parallel across {bam_workers} worker process(es)")
    worker_tasks = []
    for sample_id in samples_needing_bam:
        sample_info = sample_dict[sample_id]
        bam_file = get_bam_fn(sample_id) or ""
        raw_files, trimmed_files = extract_fastqs_fn(sample_id, sample_info)
        known_raw, known_trim = known_read_counts.get(sample_id, (None, None))
        worker_tasks.append((sample_id, bam_file, paired, raw_files, trimmed_files, known_raw, known_trim))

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
                        logger.error(msg)
                    if stats is not None:
                        completed[sample_id] = stats
                        logger.info(
                            "Sample %s: %d/%d aligned (%.1f%%; %d unique, %d multi)",
                            sample_id,
                            stats.aligned_reads,
                            stats.trimmed_reads or stats.total_reads,
                            stats.alignment_rate,
                            stats.unique_mapped,
                            stats.multi_mapped,
                        )
                except Exception as exc:
                    logger.error(f"Failed to calculate alignment statistics for {sample_id}: {exc}")
    except (PermissionError, OSError) as exc:
        logger.warning(f"ProcessPoolExecutor unavailable in current environment ({exc}); falling back to ThreadPoolExecutor")
        with ThreadPoolExecutor(max_workers=bam_workers) as executor:
            future_to_sample = {
                executor.submit(inprocess_sample_fn, sid, sample_dict[sid]): sid for sid in samples_needing_bam
            }
            for future in as_completed(future_to_sample):
                sample_id = future_to_sample[future]
                try:
                    stats = future.result()
                    if stats is not None:
                        completed[sample_id] = stats
                except Exception as inner_exc:
                    logger.error(f"Failed to calculate alignment statistics for {sample_id}: {inner_exc}")

    return completed


__author__ = "Naveen Duhan"
