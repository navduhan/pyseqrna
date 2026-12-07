#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Top-level convenience export for the built-in PyDiffExp statistical engine.

Allows count-matrix users to run ``from pyseqrna.pydiffexp import CountDataset, DiffExpModel``
directly without importing BAM alignment or visualization modules.

:Created: March 14, 2026
:Updated: November 19, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from ..modules.diffexp.pydiffexp import *  # noqa: F403
from ..modules.diffexp.pydiffexp import __all__, __version__

__author__ = "Naveen Duhan"
