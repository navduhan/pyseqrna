#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Multimapped Groups Module for PySeqRNA

This module provides factory and helper entry points for Multimapped Gene Groups (MMG)
quantification, paralog/cis-overlap classification, and FASTA/BED sequence extraction.

Features:
    - Factory creation of ``MultimappedGroupsAnalyzer`` instances
    - Differential-expression MMG FASTA subsetting via ``filter_mmg_fasta_by_ids``

Configuration:
    Configured via ``create_multimapped_groups_analyzer`` arguments (``bam_files``,
    ``gff_file``, ``reference_genome``, ``out_dir``, ``feature``, ``min_count``,
    ``percent_sample``, ``stranded``, and ``export_fasta``).

Dependencies:
    - ``pyseqrna.modules.multimapped_groups.analyzer``

Classes / Functions / Exceptions:
    - MultimappedGroupsAnalyzer: Core analyzer for multimapped gene groups and FASTA generation.
    - MultimappedGroupsError: Custom exception for multimapped groups analysis errors.
    - create_multimapped_groups_analyzer: Factory function to construct ``MultimappedGroupsAnalyzer``.
    - filter_mmg_fasta_by_ids: Subset MMG FASTA files to differentially expressed MMG IDs.

:Created: May 20, 2021
:Updated: December 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import Any, Dict

from .analyzer import (
    MultimappedGroupsAnalyzer,
    MultimappedGroupsError,
    filter_mmg_fasta_by_ids,
)


def create_multimapped_groups_analyzer(
    bam_files: Dict[str, str],
    gff_file: str,
    out_dir: str = ".",
    feature: str = "exon",
    min_count: int = 100,
    percent_sample: float = 0.5,
    logger=None,
    dryrun: bool = False,
    dry_run_manager=None,
    **kwargs: Any,
) -> MultimappedGroupsAnalyzer:
    """
    Factory function to create ``MultimappedGroupsAnalyzer`` instances.

    Args:
        bam_files: Dictionary mapping sample names to BAM file paths.
        gff_file: Path to GFF3/GTF annotation file.
        out_dir: Output directory for results.
        feature: Feature interval mode from GFF/GTF (default: ``'exon'``).
        min_count: Minimum number of reads per sample for filtering.
        percent_sample: Minimum fraction of samples that must meet ``min_count``.
        logger: Optional logger instance.
        dryrun: Whether to perform a dry run.
        dry_run_manager: Optional dry-run manager instance.
        **kwargs: Additional keyword arguments (e.g., ``reference_genome``, ``stranded``, ``export_fasta``).

    Returns:
        MultimappedGroupsAnalyzer: Configured analyzer instance.
    """
    return MultimappedGroupsAnalyzer(
        bam_files=bam_files,
        gff_file=gff_file,
        out_dir=out_dir,
        feature=feature,
        min_count=min_count,
        percent_sample=percent_sample,
        logger=logger,
        dryrun=dryrun,
        dry_run_manager=dry_run_manager,
        **kwargs,
    )


__all__ = [
    "MultimappedGroupsAnalyzer",
    "MultimappedGroupsError",
    "create_multimapped_groups_analyzer",
    "filter_mmg_fasta_by_ids",
]

__author__ = "Naveen Duhan"
