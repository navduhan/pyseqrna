#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Visualization Package for PySeqRNA
==================================

Provides modular, publication-grade visualization utilities for RNA-seq analysis
results including PCA, t-SNE, sample QC panels, RLE diagnostics, Volcano plots,
MA plots, clustered heatmaps, p-value histograms, Venn diagrams, UpSet intersection
summaries, and StringTie transcript assembly summaries.

Classes:
    Visualization - Unified RNA-seq visualization orchestrator.
    Visualizer - Public alias for ``Visualization``.
    BaseVisualizer - Shared styling and file I/O base class.
    SamplePlotsMixin - Sample ordination and normalization QC mixin.
    DEGPlotsMixin - Differential expression plotting mixin.
    OverlapPlotsMixin - Venn and UpSet set-overlap plotting mixin.
    AssemblyPlotsMixin - Transcript assembly summary plotting mixin.

Exceptions:
    VisualizationError - Custom exception for visualization failures.

Functions:
    create_visualization - Factory function creating configured ``Visualization`` instances.

:Created: May 20, 2021
:Updated: September 7, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import Any, Optional

from pyseqrna.__version__ import __version__

from .assembly_plots import AssemblyPlotsMixin
from .base import BaseVisualizer, VisualizationError
from .deg_plots import DEGPlotsMixin
from .overlap_plots import OverlapPlotsMixin
from .sample_plots import SamplePlotsMixin
from .visualizer import Visualization, Visualizer


def create_visualization(
    outdir: str = ".",
    logger: Optional[Any] = None,
    dryrun: bool = False,
    dry_run_manager: Optional[Any] = None,
    **kwargs: Any,
) -> Visualization:
    """
    Factory function to create configured ``Visualization`` instances.

    Args:
        outdir: Output directory for saving plots.
        logger: Logger instance.
        dryrun: Whether to perform a dry run.
        dry_run_manager: Dry-run manager instance.
        **kwargs: Additional keyword arguments forwarded to ``Visualization``.

    Returns:
        Configured ``Visualization`` instance.
    """
    return Visualization(
        outdir=outdir,
        logger=logger,
        dryrun=dryrun,
        dry_run_manager=dry_run_manager,
        **kwargs,
    )


__all__ = [
    "AssemblyPlotsMixin",
    "BaseVisualizer",
    "DEGPlotsMixin",
    "OverlapPlotsMixin",
    "SamplePlotsMixin",
    "Visualization",
    "VisualizationError",
    "Visualizer",
    "__version__",
    "create_visualization",
]

__author__ = "Naveen Duhan"
