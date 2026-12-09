#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Base Visualization Infrastructure for PySeqRNA
==============================================

Provides core configuration, publication-grade matplotlib/seaborn styling,
dual-format (PNG and vector PDF) figure export, identifier detection, and
tabular data loading shared across all PySeqRNA visualization mixins.

Classes:
    VisualizationError - Custom exception raised for visualization failures.
    BaseVisualizer - Shared state, theme configuration, and file I/O helpers.

Functions:
    adjust_text - Imported label repulsion helper or safe no-op fallback.

:Created: May 20, 2021
:Updated: July 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import importlib
import os
from pathlib import Path
import re
from typing import Any, Callable, Optional, Union

from matplotlib.axes import Axes
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
import pandas as pd
import seaborn as sns

from pyseqrna.utils import DryRunManager, FileManager, LogManager
from pyseqrna.utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style


def _fallback_adjust_text(*_args: Any, **_kwargs: Any) -> list[Any]:
    """Fallback no-op label adjustment when adjustText is not installed."""
    return []


try:
    _adjust_text_module = importlib.import_module("adjustText")
    adjust_text: Callable[..., Any] = getattr(_adjust_text_module, "adjust_text", _fallback_adjust_text)
except ImportError:
    adjust_text = _fallback_adjust_text


class VisualizationError(Exception):
    """Custom exception raised when visualization inputs or parameters are invalid."""


class BaseVisualizer:
    """Base visualization state, publication styling, path management, and data loading."""

    def __init__(
        self,
        outdir: str = ".",
        logger: Optional[Any] = None,
        dryrun: bool = False,
        dry_run_manager: Optional[DryRunManager] = None,
    ) -> None:
        """
        Initialize shared visualization state, palettes, and output directory.

        Args:
            outdir: Root output directory for saving generated plot subdirectories.
            logger: Logger instance for status and diagnostic messages.
            dryrun: Whether to log planned plot outputs without writing files.
            dry_run_manager: Optional manager tracking dry-run operations.
        """
        if logger is None:
            log_manager = LogManager()
            self.logger = log_manager.get_logger(__name__)
        else:
            self.logger = logger

        self.outdir = outdir
        self.dryrun = dryrun
        self.dry_run_manager = dry_run_manager
        self.file_manager = FileManager(logger=self.logger)

        self.defaultColors = [
            [92 / 255.0, 192 / 255.0, 98 / 255.0, 0.5],
            [90 / 255.0, 155 / 255.0, 212 / 255.0, 0.5],
            [241 / 255.0, 90 / 255.0, 96 / 255.0, 0.4],
            [255 / 255.0, 255 / 255.0, 102 / 255.0, 0.3],
            [255 / 255.0, 117 / 255.0, 0 / 255.0, 0.3],
        ]
        self.signal_colors = {
            "down": "#CC3311",
            "neutral": "#B3B3B3",
            "up": "#009988",
        }
        self.condition_colors = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00"]

        if not self.dryrun:
            os.makedirs(self.outdir, exist_ok=True)

    def _apply_publication_style(self) -> None:
        """Apply a consistent, colorblind-safe publication plotting theme."""
        sns.set_theme(
            style="whitegrid",
            context="paper",
            palette="colorblind",
            rc={
                **SCIENTIFIC_PUBLICATION_RC,
                "figure.dpi": 300,
                "savefig.dpi": 300,
                "axes.edgecolor": "#333333",
                "axes.labelweight": "bold",
                "axes.titleweight": "bold",
                "grid.color": "#D9D9D9",
                "grid.linestyle": "--",
                "grid.linewidth": 0.7,
                "grid.alpha": 0.5,
                "font.size": 10,
                "axes.labelsize": 11,
                "xtick.labelsize": 9,
                "ytick.labelsize": 9,
            },
        )

    def _style_axis(self, ax: Axes) -> None:
        """Standardize spine visibility, outward axis gap, tick padding, and background."""
        apply_scientific_axis_style(
            ax,
            spine_offset=8.0,
            x_pad=4.0,
            y_pad=5.0,
            spine_color="#4A4A4A",
            tick_color="#333333",
        )
        ax.set_facecolor("white")

    def _save_figure(self, fig: Figure, output_file: str, tight_layout: bool = True) -> None:
        """Save a matplotlib figure as both 300-DPI PNG and vector PDF, then close it."""
        try:
            os.makedirs(os.path.dirname(output_file) or self.outdir, exist_ok=True)
            if tight_layout:
                fig.tight_layout()
            fig.savefig(output_file, dpi=300, bbox_inches="tight")
            fig.savefig(os.path.splitext(output_file)[0] + ".pdf", bbox_inches="tight")
        finally:
            plt.close(fig)

    def _safe_plot_name(self, value: str) -> str:
        """Return a filesystem-safe plot stem while keeping comparison names readable."""
        cleaned = re.sub(r"[^A-Za-z0-9._-]+", "_", str(value)).strip("_")
        return cleaned or "plot"

    def _identifier_column(self, df: pd.DataFrame) -> Optional[str]:
        """Prefer MMG identifiers when present, falling back to Gene identifiers."""
        if "MMG" in df.columns:
            return "MMG"
        if "Gene" in df.columns:
            return "Gene"
        return None

    def _plot_output_file(self, subdir: str, filename: str) -> str:
        """Build a categorized plot output path and create its subdirectory unless in dry-run mode."""
        plot_dir = os.path.join(self.outdir, subdir)
        if not self.dryrun:
            os.makedirs(plot_dir, exist_ok=True)
        return os.path.join(plot_dir, filename)

    def _prepare_gene_index(self, df: pd.DataFrame) -> pd.DataFrame:
        """Return a DataFrame copy indexed by MMG or Gene identifiers when available."""
        prepared = df.copy()
        if "MMG" in prepared.columns:
            prepared = prepared.set_index("MMG")
        elif "Gene" in prepared.columns:
            prepared = prepared.set_index("Gene")
        return prepared

    def load_data(self, data: Union[str, Path, pd.DataFrame]) -> Optional[pd.DataFrame]:
        """
        Load tabular data from an Excel/CSV/TSV path or pass through an existing DataFrame.

        Args:
            data: DataFrame instance or path to an ``.xlsx``, ``.xls``, ``.csv``, ``.tsv``,
                or ``.txt`` file (including ``.gz``-compressed text tables).

        Returns:
            Loaded pandas DataFrame, or None if loading fails.
        """
        if data is None:
            if self.logger:
                self.logger.error("Data input is None.")
            return None

        if isinstance(data, Path):
            data = str(data)

        if isinstance(data, str):
            try:
                if not os.path.exists(data):
                    if self.logger:
                        self.logger.error(f"File not found: {data}")
                    return None

                lower_path = data.lower()
                base_path = lower_path[:-3] if lower_path.endswith(".gz") else lower_path
                file_ext = os.path.splitext(base_path)[1].lower()
                if file_ext in [".xlsx", ".xls"]:
                    return pd.read_excel(data)
                if file_ext == ".csv":
                    return pd.read_csv(data, low_memory=False)
                if file_ext in [".tsv", ".txt"]:
                    return pd.read_csv(data, sep="\t", low_memory=False)
                if self.logger:
                    self.logger.error("Unsupported file format. Please provide a .xlsx, .csv, .tsv, or .txt file.")
                return None
            except Exception as exc:
                if self.logger:
                    self.logger.error(f"Error reading file {data}: {exc}")
                return None
        if isinstance(data, pd.DataFrame):
            return data

        if self.logger:
            self.logger.error("Input should be a pandas DataFrame or a file path string.")
        return None


__all__ = [
    "BaseVisualizer",
    "VisualizationError",
    "adjust_text",
]

__author__ = "Naveen Duhan"
