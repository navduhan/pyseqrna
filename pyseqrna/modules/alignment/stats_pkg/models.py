#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Alignment Statistics Data Models and Report Helpers

Defines the core data structures, custom exception hierarchy, cached trimming-count
resolution utilities, and tabular/text summary builders used across the alignment
statistics package.

Features:
    - ``SampleStats`` dataclass encapsulating per-sample read counts and mapping rates
    - ``AlignmentStatsError`` exception for recoverable and fatal alignment statistics errors
    - Precomputed raw/trimmed read count loading from in-memory objects or ``trimming_statistics.csv``
    - Standardized Excel/CSV summary DataFrame construction and human-readable cohort summary text

Configuration:
     stateless helper functions and lightweight data containers configured by caller arguments.

Dependencies:
    - pandas: For reading cached ``trimming_statistics.csv`` and exporting Excel/CSV summaries

Classes / Functions / Exceptions:
    - AlignmentStatsError: Custom exception for alignment statistics-related errors.
    - SampleStats: Dataclass storing alignment statistics for a single sample.
    - _is_mocked_callable: Detect ``unittest.mock`` callables for safe in-process fallback.
    - load_known_read_counts: Load cached ``(raw_reads, trimmed_reads)`` per sample.
    - apply_known_read_counts: Populate raw/trimmed counts while preserving aligner mapping rates.
    - build_summary_dataframe: Construct the standardized summary ``pd.DataFrame``.
    - save_summary_tables: Persist summary statistics to ``alignment_statistics.xlsx`` and ``.csv``.
    - format_results_summary: Format a text summary of cohort-wide alignment rates.

:Created: January 20, 2025
:Updated: May 14, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Dict, Optional, Tuple

import pandas as pd


class AlignmentStatsError(Exception):
    """Custom exception raised for alignment statistics calculation and validation errors."""

    pass


@dataclass
class SampleStats:
    """
    Data container storing alignment statistics for a single RNA-seq sample.

    Attributes:
        sample_id: Unique sample identifier.
        total_reads: Raw input read units (single-end reads or paired-end read pairs).
        aligned_reads: Total aligned read units (unique + multi-mapped).
        unique_mapped: Read units aligned to a single genomic locus.
        multi_mapped: Read units aligned to multiple genomic loci.
        unmapped_reads: Read units failing to align.
        alignment_rate: Percentage of aligner input reads that aligned (0-100).
        unique_rate: Percentage of aligner input reads uniquely aligned (0-100).
        multi_rate: Percentage of aligner input reads multi-mapped (0-100).
        trimmed_reads: Trimmed read units supplied to the aligner.
    """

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


def load_known_read_counts(
    trimming_stats: Optional[Any],
    out_dir: Path,
    logger: Optional[Any] = None,
) -> Dict[str, Tuple[Optional[int], Optional[int]]]:
    """
    Load precomputed ``(raw_reads, trimmed_reads)`` per sample from memory or ``trimming_statistics.csv``.

    Avoids redundant decompression of multi-gigabyte FASTQ files during resumed pipeline runs
    or BAM-fallback alignment statistics calculation.

    Args:
        trimming_stats: Optional in-memory dictionary mapping sample IDs to trimming stats objects or dicts.
        out_dir: Alignment statistics output directory used to locate sibling ``1.Quality_and_trimming`` outputs.
        logger: Optional logger instance for debug diagnostics.

    Returns:
        Dict[str, Tuple[Optional[int], Optional[int]]]: Mapping of sample ID to ``(raw_reads, trimmed_reads)``.
    """
    known: Dict[str, Tuple[Optional[int], Optional[int]]] = {}

    if isinstance(trimming_stats, dict):
        for sample_id, entry in trimming_stats.items():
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

    candidate_csvs = [
        out_dir.parent.parent / "1.Quality_and_trimming" / "trimming_stats" / "trimming_statistics.csv",
        out_dir.parent / "1.Quality_and_trimming" / "trimming_stats" / "trimming_statistics.csv",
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
                raw_cell: Any = row["Raw_Reads"] if "Raw_Reads" in df_trim.columns else None
                trim_cell: Any = row["Trimmed_Reads"] if "Trimmed_Reads" in df_trim.columns else None
                csv_raw = int(float(raw_cell)) if raw_cell is not None and bool(pd.notna(raw_cell)) else None
                csv_trim = int(float(trim_cell)) if trim_cell is not None and bool(pd.notna(trim_cell)) else None
                known[sid] = (
                    prev_raw if prev_raw is not None else (csv_raw or None),
                    prev_trim if prev_trim is not None else (csv_trim or None),
                )
            break
        except Exception as exc:
            if logger is not None:
                logger.debug("Could not load cached trimming_statistics.csv from %s: %s", csv_path, exc)

    return known


def apply_known_read_counts(
    stats: SampleStats,
    aligner_input_reads: int,
    known_read_counts: Dict[str, Tuple[Optional[int], Optional[int]]],
) -> SampleStats:
    """
    Populate ``total_reads`` (raw) and ``trimmed_reads`` from cached trimming statistics when available.

    Keeps ``alignment_rate``, ``unique_rate``, and ``multi_rate`` normalized to
    ``aligner_input_reads`` so ``Unique_Rate + Multi_Rate == Alignment_Rate``.

    Args:
        stats: Parsed ``SampleStats`` instance to enrich.
        aligner_input_reads: Number of input reads or read pairs reported by the aligner.
        known_read_counts: Preloaded mapping of sample ID to ``(raw_reads, trimmed_reads)``.

    Returns:
        SampleStats: Enriched ``SampleStats`` instance.
    """
    known_raw, known_trim = known_read_counts.get(stats.sample_id, (None, None))
    stats.trimmed_reads = known_trim if (known_trim and known_trim > 0) else aligner_input_reads
    stats.total_reads = known_raw if (known_raw and known_raw > 0) else stats.trimmed_reads
    return stats


def build_summary_dataframe(
    sample_stats: Dict[str, SampleStats],
    sample_sources: Dict[str, str],
    resolved_source: str,
) -> pd.DataFrame:
    """
    Build a standardized summary DataFrame from per-sample ``SampleStats`` records.

    Args:
        sample_stats: Ordered dictionary mapping sample IDs to ``SampleStats`` instances.
        sample_sources: Mapping of sample IDs to data source labels (``'logs'``, ``'bam'``, ``'dryrun'``).
        resolved_source: Cohort-level fallback source label when a sample is absent from ``sample_sources``.

    Returns:
        pd.DataFrame: Summary table of alignment counts, percentages, and provenance per sample.
    """
    data = []
    for sample_id, stats in sample_stats.items():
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
                "Stats_Source": sample_sources.get(sample_id, resolved_source),
            }
        )
    return pd.DataFrame(data)


def save_summary_tables(
    df: pd.DataFrame,
    out_dir: Path,
    dryrun: bool = False,
    logger: Optional[Any] = None,
) -> bool:
    """
    Persist the alignment statistics summary DataFrame to Excel and CSV files.

    Args:
        df: Summary DataFrame produced by ``build_summary_dataframe``.
        out_dir: Target directory for ``alignment_statistics.xlsx`` and ``alignment_statistics.csv``.
        dryrun: If True, log the intended save operation without writing files.
        logger: Optional logger instance.

    Returns:
        bool: True if saving (or dry-run simulation) succeeded.
    """
    if dryrun:
        if logger is not None:
            logger.info(f"DRYRUN: Would save results to {out_dir}")
        return True

    excel_file = out_dir / "alignment_statistics.xlsx"
    df.to_excel(excel_file, index=False, sheet_name="Alignment_Stats")
    if logger is not None:
        logger.info(f"Saved Excel report: {excel_file}")

    csv_file = out_dir / "alignment_statistics.csv"
    df.to_csv(csv_file, index=False)
    if logger is not None:
        logger.info(f"Saved CSV file: {csv_file}")

    return True


def format_results_summary(sample_stats: Dict[str, SampleStats]) -> str:
    """
    Format a human-readable text summary of cohort alignment statistics.

    Args:
        sample_stats: Mapping of sample IDs to calculated ``SampleStats`` records.

    Returns:
        str: Multi-line summary reporting sample count, mean rates, and best/worst samples.
    """
    if not sample_stats:
        return "No alignment statistics results available."

    total_samples = len(sample_stats)
    avg_alignment_rate = sum(s.alignment_rate for s in sample_stats.values()) / total_samples
    avg_unique_rate = sum(s.unique_rate for s in sample_stats.values()) / total_samples
    avg_multi_rate = sum(s.multi_rate for s in sample_stats.values()) / total_samples

    best_sample = max(sample_stats.values(), key=lambda x: x.alignment_rate)
    worst_sample = min(sample_stats.values(), key=lambda x: x.alignment_rate)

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


__author__ = "Naveen Duhan"
