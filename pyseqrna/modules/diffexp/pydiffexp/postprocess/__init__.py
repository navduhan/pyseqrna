#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Post-processing subpackage: fold-change shrinkage, multiple testing, and count transformations.

Features:
    - Exposes `shrink_contrast_lfc`, `shrink_lfc_summary`, `adjust_pvalues`,
      `independent_filtering`, `vst`, `rlog`, and `moderated_log_cpm`.

Configuration:
    - Integrated into `DiffExpModel` and usable standalone on `DiffExpDataset` / `ContrastTestResult`.

Dependencies:
    - numpy, scipy, pandas.

Classes / Functions / Exceptions:
    - shrink_contrast_lfc, shrink_lfc_summary
    - adjust_pvalues, independent_filtering
    - vst, rlog, moderated_log_cpm

:Created: December 4, 2025
:Updated: November 9, 2026
:Author: Naveen Duhan
:Version: 0.6.0
"""

from .multiple_testing import adjust_pvalues, independent_filtering
from .shrinkage import shrink_contrast_lfc, shrink_lfc_summary
from .transforms import moderated_log_cpm, rlog, vst

__author__ = "Naveen Duhan"

__all__ = [
    "shrink_contrast_lfc",
    "shrink_lfc_summary",
    "adjust_pvalues",
    "independent_filtering",
    "vst",
    "rlog",
    "moderated_log_cpm",
]
