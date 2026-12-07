#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Top-level convenience export for the built-in PyFeatCount RNA-seq quantifier.

:Created: April 9, 2026
:Updated: November 24, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from ..modules.quantification.pyfeatcount import (
    Gene,
    GenomicInterval,
    OverlapMode,
    PyFeatCountQuantifier,
    ReadAlignment,
    Transcript,
)

__author__ = "Naveen Duhan"
__all__ = [
    "PyFeatCountQuantifier",
    "OverlapMode",
    "GenomicInterval",
    "Gene",
    "Transcript",
    "ReadAlignment",
]
