#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Alignment Statistics Compatibility Facade

Slim public facade re-exporting ``AlignmentStats``, ``AlignmentStatsError``, ``SampleStats``,
feature availability flags, and standalone BAM/FASTQ worker helpers from the modular
``pyseqrna.modules.alignment.stats_pkg`` package.

Features:
    - Preserves 100% backwards compatibility for ``pyseqrna.modules.alignment.stats`` imports
    - Re-exports top-level picklable ``ProcessPoolExecutor`` worker helpers from ``stats_pkg.bam_worker``

Configuration:
    See ``pyseqrna.modules.alignment.stats_pkg.analyzer.AlignmentStats`` for constructor options.

Dependencies:
    - ``pyseqrna.modules.alignment.stats_pkg`` submodules (``models``, ``log_parsers``, ``bam_worker``,
      ``plots``, ``analyzer``)

Classes / Functions / Exceptions:
    - AlignmentStats: Core class to calculate alignment statistics, export reports, and generate plots.
    - AlignmentStatsError: Custom exception for alignment statistics-related errors.
    - SampleStats: Dataclass storing alignment statistics for a single sample.
    - _is_mocked_callable: Detect unit-test mocked callables for safe in-process fallback.
    - _count_single_fastq_reads_fast: Count reads in one FASTQ/``.fastq.gz`` file.
    - _count_fastq_reads_standalone: Count single-end or paired-end FASTQ read units.
    - _ensure_sorted_indexed_bam: Ensure BAM coordinate sort and ``.bai`` index inside a worker.
    - _analyze_bam_file_standalone: Compute alignment, unique, and multi-mapped counts from a BAM file.
    - _calculate_bam_sample_stats_worker: Top-level picklable worker for ``ProcessPoolExecutor`` BAM fallback.

:Created: January 20, 2025
:Updated: October 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .stats_pkg import (
    HAS_PLOTTING,
    HAS_PYFASTX,
    HAS_PYSAM,
    AlignmentStats,
    AlignmentStatsError,
    SampleStats,
    _analyze_bam_file_standalone,
    _calculate_bam_sample_stats_worker,
    _count_fastq_reads_standalone,
    _count_single_fastq_reads_fast,
    _ensure_sorted_indexed_bam,
    _is_mocked_callable,
)

__all__ = [
    "AlignmentStats",
    "AlignmentStatsError",
    "SampleStats",
    "HAS_PYSAM",
    "HAS_PYFASTX",
    "HAS_PLOTTING",
    "_is_mocked_callable",
    "_count_single_fastq_reads_fast",
    "_count_fastq_reads_standalone",
    "_ensure_sorted_indexed_bam",
    "_analyze_bam_file_standalone",
    "_calculate_bam_sample_stats_worker",
]

__author__ = "Naveen Duhan"
