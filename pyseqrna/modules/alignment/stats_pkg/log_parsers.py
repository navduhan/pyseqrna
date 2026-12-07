#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Aligner Summary Log Discovery and Parsers

Discovers and parses aligner summary logs (STAR ``Log.final.out``, HISAT2 stderr summaries,
and Bowtie2 stderr summaries) across raw alignment directories, ``bam_preparation`` checkpoints,
``*_results/`` directories, and SLURM/local ``logs/`` directories.

Features:
    - Resilient log file discovery before and after ``bam_preparation`` coordinate sorting
    - Exact STAR ``Log.final.out`` parsing for input, uniquely mapped, and multi-mapped reads
    - Paired-end and single-end HISAT2/Bowtie2 summary log parsing (concordant, discordant, rescued mates)
    - Cohort-level log collection with per-sample missing-log tracking for BAM fallback

Configuration:
    Configured per call via sample identifiers, BAM metadata dictionaries, output paths, and aligner hints.

Dependencies:
    - Standard library only (``pathlib``, ``re``, ``typing``) plus internal ``models`` helpers.

Classes / Functions / Exceptions:
    - extract_bam_path: Resolve BAM file path from plain string or metadata-rich BAM dictionary entry.
    - discover_candidate_log_files: Build ordered unique candidate log paths for a sample.
    - parse_star_log: Parse STAR ``Log.final.out`` into ``SampleStats``.
    - parse_generic_alignment_log: Parse HISAT2 or Bowtie2 summary stderr log into ``SampleStats``.
    - parse_alignment_log: Dispatch a candidate log file to STAR or generic log parsing.
    - collect_statistics_from_logs: Gather log-derived ``SampleStats`` across a sample cohort.

:Created: February 3, 2025
:Updated: September 17, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import re
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Mapping, Optional, Tuple

from .models import SampleStats, apply_known_read_counts


def extract_bam_path(bam_dict: Optional[Mapping[str, Any]], sample_id: str) -> Optional[str]:
    """
    Resolve the BAM path for a sample from either a plain string map or a metadata-rich BAM dict.

    Args:
        bam_dict: Mapping of sample IDs to BAM paths or metadata dictionaries containing ``'bam'``.
        sample_id: Sample identifier to look up.

    Returns:
        Optional[str]: Resolved BAM file path string, or ``None`` if absent or invalid.
    """
    bam_data = bam_dict.get(sample_id) if bam_dict else None
    if isinstance(bam_data, dict):
        bam_file = bam_data.get("bam")
    elif isinstance(bam_data, str):
        bam_file = bam_data
    else:
        bam_file = None
    return str(bam_file) if bam_file else None


def discover_candidate_log_files(
    sample_id: str,
    bam_dict: Optional[Mapping[str, Any]],
    out_dir: Path,
    alignment_tool: str = "",
) -> List[Path]:
    """
    Return ordered candidate aligner log files for a sample across raw and prepared BAM layouts.

    Inspects explicit log metadata keys (``log``, ``summary``, ``stderr``, ``err``),
    ``original_bam`` and ``bam`` parent directories, ``2.Alignment/*_results/``, and
    ``2.Alignment/logs/`` so log lookup succeeds both before and after ``bam_preparation``.

    Args:
        sample_id: Sample identifier.
        bam_dict: Mapping of sample IDs to BAM file paths or metadata dicts.
        out_dir: Alignment statistics output directory (typically ``.../2.Alignment/alignment_stats``).
        alignment_tool: Lowercase aligner tool hint (e.g. ``'star'``, ``'hisat2'``, ``'bowtie2'``).

    Returns:
        List[Path]: Ordered deduplicated list of candidate log file paths.
    """
    candidates: List[Path] = []
    bam_data = bam_dict.get(sample_id) if bam_dict else None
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
        bam_file = extract_bam_path(bam_dict, sample_id)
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

    if out_dir.parent not in alignment_dirs:
        alignment_dirs.append(out_dir.parent)

    tool_names = [alignment_tool] if alignment_tool else []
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


def parse_star_log(
    log_file: Path,
    sample_id: str,
    known_read_counts: Optional[Dict[str, Tuple[Optional[int], Optional[int]]]] = None,
    logger: Optional[Any] = None,
) -> Optional[SampleStats]:
    """
    Parse a STAR ``Log.final.out`` summary file into a ``SampleStats`` object.

    Args:
        log_file: Path to ``{sample_id}_Log.final.out``.
        sample_id: Sample identifier.
        known_read_counts: Optional cached ``(raw_reads, trimmed_reads)`` mapping per sample.
        logger: Optional logger instance for debug diagnostics.

    Returns:
        Optional[SampleStats]: Parsed statistics, or ``None`` if ``log_file`` is not a valid STAR summary.
    """
    try:
        values: Dict[str, str] = {}
        with open(log_file, "r", encoding="utf-8", errors="replace") as handle:
            for line in handle:
                if "|" not in line:
                    continue
                key, value = line.split("|", 1)
                values[key.strip()] = value.strip().replace("%", "")

        def as_int(key: str) -> int:
            """Parse an integer metric value from STAR's pipe-delimited summary table."""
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
        return apply_known_read_counts(stats, aligner_input_reads=total, known_read_counts=known_read_counts or {})
    except Exception as exc:
        if logger is not None:
            logger.debug("Could not parse STAR alignment log %s: %s", log_file, exc)
        return None


def parse_generic_alignment_log(
    log_file: Path,
    sample_id: str,
    known_read_counts: Optional[Dict[str, Tuple[Optional[int], Optional[int]]]] = None,
    logger: Optional[Any] = None,
) -> Optional[SampleStats]:
    """
    Parse HISAT2 or Bowtie2 summary stderr logs into a ``SampleStats`` object.

    Extracts concordant, discordant, and rescued single-mate unique/multi-mapped read counts
    when present, falling back to overall alignment rate otherwise.

    Args:
        log_file: Path to the HISAT2 or Bowtie2 stderr/log file.
        sample_id: Sample identifier.
        known_read_counts: Optional cached ``(raw_reads, trimmed_reads)`` mapping per sample.
        logger: Optional logger instance for debug diagnostics.

    Returns:
        Optional[SampleStats]: Parsed statistics, or ``None`` if the file format is unrecognized.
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

        conc_uniq = sum(
            int(m)
            for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned concordantly exactly 1 time", text, flags=re.MULTILINE)
        )
        conc_multi = sum(
            int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned concordantly >1 times", text, flags=re.MULTILINE)
        )
        disc_uniq = sum(
            int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned discordantly 1 time", text, flags=re.MULTILINE)
        )
        mate_uniq = sum(
            int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned exactly 1 time", text, flags=re.MULTILINE)
        )
        mate_multi = sum(
            int(m) for m in re.findall(r"^\s*(\d+)\s+\([\d.]+%\)\s+aligned >1 times", text, flags=re.MULTILINE)
        )

        aligned_from_rate = int(round(total * rate / 100.0))
        if conc_uniq or conc_multi or disc_uniq:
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
        return apply_known_read_counts(stats, aligner_input_reads=total, known_read_counts=known_read_counts or {})
    except Exception as exc:
        if logger is not None:
            logger.debug("Could not parse alignment log %s: %s", log_file, exc)
        return None


def parse_alignment_log(
    log_file: Path,
    sample_id: str,
    alignment_tool: str = "",
    known_read_counts: Optional[Dict[str, Tuple[Optional[int], Optional[int]]]] = None,
    logger: Optional[Any] = None,
) -> Optional[SampleStats]:
    """
    Parse the best supported alignment log format (STAR, HISAT2, or Bowtie2) for one sample.

    Args:
        log_file: Candidate aligner log file path.
        sample_id: Sample identifier.
        alignment_tool: Lowercase aligner tool hint (e.g. ``'star'``).
        known_read_counts: Optional cached ``(raw_reads, trimmed_reads)`` mapping per sample.
        logger: Optional logger instance.

    Returns:
        Optional[SampleStats]: Parsed statistics if ``log_file`` exists and matches a supported format.
    """
    if not log_file.is_file() or log_file.stat().st_size == 0:
        return None
    if log_file.name.endswith("Log.final.out") or alignment_tool == "star":
        stats = parse_star_log(log_file, sample_id, known_read_counts=known_read_counts, logger=logger)
        if stats:
            return stats
        if log_file.name.endswith("Log.final.out"):
            return None
    return parse_generic_alignment_log(log_file, sample_id, known_read_counts=known_read_counts, logger=logger)


def collect_statistics_from_logs(
    sample_ids: Iterable[str],
    candidate_files_fn: Callable[[str], List[Path]],
    parse_log_fn: Callable[[Path, str], Optional[SampleStats]],
    logger: Optional[Any] = None,
) -> Tuple[Dict[str, SampleStats], List[str]]:
    """
    Populate alignment statistics from aligner summary logs across a cohort of samples.

    Args:
        sample_ids: Ordered iterable of sample IDs to inspect.
        candidate_files_fn: Callable returning ordered candidate log ``Path`` objects for a sample ID.
        parse_log_fn: Callable parsing ``(log_path, sample_id)`` into ``Optional[SampleStats]``.
        logger: Optional logger instance for progress messages.

    Returns:
        Tuple[Dict[str, SampleStats], List[str]]: ``(parsed_stats_by_sample, missing_sample_ids)``.
    """
    sample_list = list(sample_ids)
    completed: Dict[str, SampleStats] = {}
    missing: List[str] = []

    for sample_id in sample_list:
        stats = None
        for log_file in candidate_files_fn(sample_id):
            stats = parse_log_fn(log_file, sample_id)
            if stats:
                if logger is not None:
                    logger.info("Loaded alignment statistics for %s from %s", sample_id, log_file)
                break
        if stats:
            completed[sample_id] = stats
        else:
            missing.append(sample_id)

    if logger is not None:
        if missing:
            logger.info(
                "Alignment log statistics were unavailable for %d/%d sample(s): %s",
                len(missing),
                len(sample_list),
                ", ".join(missing[:8]) + ("..." if len(missing) > 8 else ""),
            )
        else:
            logger.info("Loaded alignment statistics from aligner logs for all %d samples", len(completed))

    return completed, missing


__author__ = "Naveen Duhan"
