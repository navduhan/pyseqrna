#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Visualization Compatibility Module
===========================================

Re-exports the modularized visualization engine (``Visualization``, ``Visualizer``,
``VisualizationError``, and all plot mixin classes) to preserve 100% backward
compatibility for callers importing ``pyseqrna.modules.visualization.visualization``.

Classes:
    Visualization - Unified RNA-seq visualization class.
    Visualizer - Public alias for ``Visualization``.
    BaseVisualizer - Base styling, file output, and data loading helper class.
    SamplePlotsMixin - Sample PCA, t-SNE, QC panel, and RLE plotting mixin.
    DEGPlotsMixin - Volcano, MA, heatmap, and p-value histogram plotting mixin.
    OverlapPlotsMixin - Multi-way Venn and UpSet intersection plotting mixin.
    AssemblyPlotsMixin - StringTie transcript assembly summary plotting mixin.

Exceptions:
    VisualizationError - Custom exception for visualization errors.

:Created: May 20, 2021
:Updated: September 7, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .assembly_plots import AssemblyPlotsMixin
from .base import BaseVisualizer, VisualizationError, adjust_text
from .deg_plots import DEGPlotsMixin
from .overlap_plots import OverlapPlotsMixin
from .sample_plots import SamplePlotsMixin
from .visualizer import Visualization, Visualizer

__all__ = [
    "AssemblyPlotsMixin",
    "BaseVisualizer",
    "DEGPlotsMixin",
    "OverlapPlotsMixin",
    "SamplePlotsMixin",
    "Visualization",
    "VisualizationError",
    "Visualizer",
    "adjust_text",
]

__author__ = "Naveen Duhan"
