#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Publication-Quality Diagnostic Plots.

Generates 4-panel QC figures (top MMGs bar chart, sample log1p heatmap, cohort recurrence,
and per-sample MMG read burden) using thread-safe ``Figure`` + ``FigureCanvasAgg`` rendering.

:Created: July 23, 2025
:Updated: September 15, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

import logging
from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

try:
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure
    import matplotlib.pyplot as plt
    import seaborn as sns

    HAS_PLOTTING = True
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    logging.getLogger("fontTools").setLevel(logging.WARNING)
except ImportError:
    FigureCanvasAgg = None  # type: ignore[assignment,misc]
    Figure = None  # type: ignore[assignment,misc]
    plt = None  # type: ignore[assignment]
    sns = None  # type: ignore[assignment]
    HAS_PLOTTING = False


def create_mmg_visualizations(
    results_df: pd.DataFrame,
    out_dir: Path,
    logger: Optional[Any] = None,
) -> List[str]:
    """Render 4-panel MMG overview PNG and PDF diagnostic plots into ``out_dir / 'plots'``."""
    if not HAS_PLOTTING:
        if logger is not None:
            logger.warning("Matplotlib/seaborn not available, skipping PyMMG visualizations")
        return []
    assert plt is not None and sns is not None and Figure is not None and FigureCanvasAgg is not None
    if results_df.empty:
        return []

    sample_cols = [col for col in results_df.columns if col not in ("MMG", "Gene", "Total_Counts", "Samples_Detected")]
    if not sample_cols:
        return []

    plot_df = results_df.copy()
    numeric_samples = pd.DataFrame(plot_df[sample_cols]).apply(pd.to_numeric, errors="coerce").fillna(0.0)
    plot_df[sample_cols] = numeric_samples
    if "Total_Counts" not in plot_df.columns:
        plot_df["Total_Counts"] = numeric_samples.sum(axis=1)
    if "Samples_Detected" not in plot_df.columns:
        plot_df["Samples_Detected"] = (numeric_samples > 0).sum(axis=1)

    top_df = plot_df.nlargest(min(30, len(plot_df)), "Total_Counts").copy()
    if top_df.empty:
        return []

    plots_dir = out_dir / "plots"
    plots_dir.mkdir(parents=True, exist_ok=True)

    top_numeric = pd.DataFrame(top_df[sample_cols]).apply(pd.to_numeric, errors="coerce").fillna(0.0).clip(lower=0.0)
    heatmap_data = pd.DataFrame(
        np.log1p(top_numeric.to_numpy(dtype=float)),
        index=pd.Index(top_df["MMG"].astype(str), name="MMG"),
        columns=sample_cols,
    )
    sample_totals = numeric_samples.sum(axis=0).sort_values(ascending=False)

    palette = {
        "counts": "#0072B2",
        "samples": "#009E73",
        "sample_total": "#E69F00",
    }
    style_context: Dict[Any, Any] = {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 9,
        "axes.labelsize": 10,
        "axes.titlesize": 11,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "figure.dpi": 120,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
    }

    output_files: List[str] = []
    with plt.rc_context(style_context):
        fig_width = min(max(11.0, len(sample_cols) * 0.7), 18.0)
        fig = Figure(figsize=(fig_width, 9.0))
        FigureCanvasAgg(fig)
        grid = fig.add_gridspec(2, 2, hspace=0.4, wspace=0.35)
        axes = [
            fig.add_subplot(grid[0, 0]),
            fig.add_subplot(grid[0, 1]),
            fig.add_subplot(grid[1, 0]),
            fig.add_subplot(grid[1, 1]),
        ]

        ax = axes[0]
        bar_df = top_df.sort_values("Total_Counts", ascending=True)
        ax.barh(bar_df["MMG"], bar_df["Total_Counts"], color=palette["counts"])
        ax.set_title("Top multimapped groups")
        ax.set_xlabel("Total grouped reads")
        ax.set_ylabel("")
        ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)

        ax = axes[1]
        sns.heatmap(
            heatmap_data,
            ax=ax,
            cmap="cividis",
            linewidths=0.25,
            linecolor="white",
            cbar_kws={"label": "log1p(count)"},
        )
        ax.set_title("Top group counts by sample")
        ax.set_xlabel("Sample")
        ax.set_ylabel("MMG")

        ax = axes[2]
        detected_counts = plot_df["Samples_Detected"].value_counts().sort_index()
        detected_x = list(range(len(detected_counts)))
        ax.bar(detected_x, detected_counts.to_numpy(dtype=float), color=palette["samples"])
        ax.set_title("Sample recurrence")
        ax.set_xlabel("Samples with count > 0")
        ax.set_ylabel("Number of MMGs")
        ax.set_xticks(detected_x)
        ax.set_xticklabels(detected_counts.index.astype(str))
        ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)

        ax = axes[3]
        sample_x = list(range(len(sample_totals)))
        ax.bar(sample_x, sample_totals.to_numpy(dtype=float), color=palette["sample_total"])
        ax.set_title("MMG burden by sample")
        ax.set_xlabel("Sample")
        ax.set_ylabel("Grouped reads")
        ax.set_xticks(sample_x)
        ax.set_xticklabels(sample_totals.index.astype(str), rotation=45, ha="right")
        ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)

        for label, panel_ax in zip(["A", "B", "C", "D"], axes):
            panel_ax.text(-0.12, 1.08, label, transform=panel_ax.transAxes, fontsize=12, fontweight="bold", va="top", ha="left")
            sns.despine(ax=panel_ax, left=False, bottom=False)

        fig.suptitle("Multimapped group quality control", fontsize=14, fontweight="bold", y=0.995)
        png_file = plots_dir / "multimapped_groups_overview.png"
        pdf_file = plots_dir / "multimapped_groups_overview.pdf"
        fig.savefig(png_file, dpi=300, bbox_inches="tight")
        fig.savefig(pdf_file, bbox_inches="tight")
        output_files.extend([str(png_file), str(pdf_file)])

    if logger is not None:
        logger.info("Created PyMMG visualizations in %s", plots_dir)
    return output_files


__author__ = "Naveen Duhan"
