#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Alignment Statistics Package (``pyseqrna.modules.alignment.stats_pkg``)

Modular implementation of PySeqRNA's alignment statistics engine, separating data models,
aligner summary log parsers, top-level ``ProcessPoolExecutor`` BAM fallback workers,
publication-ready QC plots, and the ``AlignmentStats`` orchestrator.

Features:
    - Single-responsibility submodules for models, log parsing, BAM workers, plotting, and orchestration
    - Full re-export surface for backwards-compatible public and unit-test imports

Configuration:
    Import ``AlignmentStats``, ``AlignmentStatsError``, and ``SampleStats`` directly from this
    package or via the ``pyseqrna.modules.alignment.stats`` compatibility facade.

Dependencies:
    - pandas, pysam (optional), pyfastx (optional), matplotlib (optional), seaborn (optional)

Classes / Functions / Exceptions:
    - AlignmentStats: Main alignment statistics orchestrator class.
    - AlignmentStatsError: Custom exception for alignment statistics errors.
    - SampleStats: Per-sample alignment statistics dataclass.
    - _calculate_bam_sample_stats_worker: Picklable top-level worker for ``ProcessPoolExecutor``.
    - _analyze_bam_file_standalone, _ensure_sorted_indexed_bam, _count_fastq_reads_standalone,
      _count_single_fastq_reads_fast, _is_mocked_callable

:Created: January 20, 2025
:Updated: October 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .analyzer import AlignmentStats
from .bam_worker import (
    HAS_PYFASTX,
    HAS_PYSAM,
    _analyze_bam_file_standalone,
    _calculate_bam_sample_stats_worker,
    _count_fastq_reads_standalone,
    _count_single_fastq_reads_fast,
    _ensure_sorted_indexed_bam,
    execute_bam_worker_pool,
    extract_sample_fastq_lists,
)
from .log_parsers import (
    collect_statistics_from_logs,
    discover_candidate_log_files,
    extract_bam_path,
    parse_alignment_log,
    parse_generic_alignment_log,
    parse_star_log,
)
from .models import (
    AlignmentStatsError,
    SampleStats,
    _is_mocked_callable,
    apply_known_read_counts,
    build_summary_dataframe,
    format_results_summary,
    load_known_read_counts,
    save_summary_tables,
)
from .plots import (
    HAS_PLOTTING,
    OKABE_ITO_PALETTE,
    PUBLICATION_RC_STYLE,
    render_alignment_visualizations,
)

__all__ = [
    "AlignmentStats",
    "AlignmentStatsError",
    "SampleStats",
    "HAS_PYSAM",
    "HAS_PYFASTX",
    "HAS_PLOTTING",
    "OKABE_ITO_PALETTE",
    "PUBLICATION_RC_STYLE",
    "_is_mocked_callable",
    "_count_single_fastq_reads_fast",
    "_count_fastq_reads_standalone",
    "_ensure_sorted_indexed_bam",
    "_analyze_bam_file_standalone",
    "_calculate_bam_sample_stats_worker",
    "execute_bam_worker_pool",
    "extract_sample_fastq_lists",
    "extract_bam_path",
    "discover_candidate_log_files",
    "parse_star_log",
    "parse_generic_alignment_log",
    "parse_alignment_log",
    "collect_statistics_from_logs",
    "load_known_read_counts",
    "apply_known_read_counts",
    "build_summary_dataframe",
    "save_summary_tables",
    "format_results_summary",
    "render_alignment_visualizations",
]

__author__ = "Naveen Duhan"
