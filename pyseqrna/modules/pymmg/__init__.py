#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Modular Pure-Python Multimapped Gene Group Subpackage.

Provides paralog/homeolog and cis-overlap MMG quantification, support-gated inverted-index
subgroup collapsing, structural locus classification, spliced transcript/footprint FASTA/BED
export, and diagnostic plotting.

:Created: May 20, 2021
:Updated: November 26, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from .analyzer import PyMMGAnalyzer, create_pymmg_analyzer
from .annotation_bins import genes_overlapping_read_binned, load_mmg_gene_intervals
from .collapsing import collapse_mmg_subgroups, filter_mmg_by_sample_support
from .exceptions import PyMMGError
from .sequences import (
    GenomeSequenceAccessor,
    classify_mmg_locus_structure,
    estimate_pairwise_identity_pct,
    filter_mmg_fasta_by_ids,
    reverse_complement,
)

__author__ = "Naveen Duhan"
__all__ = [
    "PyMMGAnalyzer",
    "PyMMGError",
    "create_pymmg_analyzer",
    "filter_mmg_fasta_by_ids",
    "GenomeSequenceAccessor",
    "reverse_complement",
    "estimate_pairwise_identity_pct",
    "classify_mmg_locus_structure",
    "load_mmg_gene_intervals",
    "genes_overlapping_read_binned",
    "collapse_mmg_subgroups",
    "filter_mmg_by_sample_support",
]
