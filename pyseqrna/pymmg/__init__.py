#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Top-level convenience export for the built-in ``PyMMG`` multimapped gene group engine.

:Created: May 6, 2026
:Updated: November 26, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from ..modules.pymmg import (
    GenomeSequenceAccessor,
    PyMMGAnalyzer,
    PyMMGError,
    classify_mmg_locus_structure,
    create_pymmg_analyzer,
    filter_mmg_fasta_by_ids,
)

__author__ = "Naveen Duhan"
__all__ = [
    "PyMMGAnalyzer",
    "PyMMGError",
    "create_pymmg_analyzer",
    "filter_mmg_fasta_by_ids",
    "GenomeSequenceAccessor",
    "classify_mmg_locus_structure",
]
