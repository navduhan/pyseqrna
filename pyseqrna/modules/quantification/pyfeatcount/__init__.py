#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyFeatCount`` Modular Pure-Python RNA-Seq Feature & Exon Quantification Subpackage.

Organizes single-pass CIGAR-aware read and paired-end fragment quantification into focused
single-responsibility modules (``models``, ``annotation``, ``overlap_engine``,
``multimap_em``, and ``quantifier``).

:Created: May 20, 2021
:Updated: November 24, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from .models import (
    BIN_SIZE,
    SUMMARY_KEYS,
    Gene,
    GenomicInterval,
    OverlapMode,
    ReadAlignment,
    Transcript,
)
from .quantifier import PyFeatCountQuantifier, main

__author__ = "Naveen Duhan"
__all__ = [
    "PyFeatCountQuantifier",
    "OverlapMode",
    "GenomicInterval",
    "Transcript",
    "Gene",
    "ReadAlignment",
    "BIN_SIZE",
    "SUMMARY_KEYS",
    "main",
]
