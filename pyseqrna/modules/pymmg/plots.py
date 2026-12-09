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

from ...utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style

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

    top_df = plot_df.nlargest(min(20, len(plot_df)), "Total_Counts").copy()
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
        **SCIENTIFIC_PUBLICATION_RC,
        "font.size": 10.5,
        "axes.labelsize": 11.5,
        "axes.labelweight": "bold",
        "axes.titlesize": 12.5,
        "axes.titleweight": "bold",
        "xtick.labelsize": 9.5,
        "ytick.labelsize": 9.5,
        "figure.dpi": 120,
    }

    output_files: List[str] = []
    with plt.rc_context(style_context):
        fig_width = min(max(14.5, len(sample_cols) * 0.80), 19.0)
        fig = Figure(figsize=(fig_width, 10.6))
        FigureCanvasAgg(fig)
        grid = fig.add_gridspec(2, 2, hspace=0.44, wspace=0.34)
        axes = [
            fig.add_subplot(grid[0, 0]),
            fig.add_subplot(grid[0, 1]),
            fig.add_subplot(grid[1, 0]),
            fig.add_subplot(grid[1, 1]),
        ]

        max_total = float(np.max(top_df["Total_Counts"].to_numpy(dtype=float)))
        use_millions_top = max_total >= 100_000.0
        scale_top = 1_000_000.0 if use_millions_top else 1.0

        ax = axes[0]
        bar_df = top_df.sort_values("Total_Counts", ascending=True)
        ax.barh(
            bar_df["MMG"].astype(str),
            bar_df["Total_Counts"].to_numpy(dtype=float) / scale_top,
            height=0.72,
            color=palette["counts"],
            edgecolor="white",
            linewidth=0.5,
        )
        ax.set_title(f"Top {len(top_df)} multimapped groups", pad=12)
        ax.set_xlabel("Total grouped reads (millions)" if use_millions_top else "Total grouped reads")
        ax.set_ylabel("")
        ax.set_ylim(-0.6, len(bar_df) - 0.4)
        ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)

        ax = axes[1]
        sns.heatmap(
            heatmap_data,
            ax=ax,
            cmap="cividis",
            linewidths=0.3,
            linecolor="white",
            yticklabels=True,
            xticklabels=True,
            cbar_kws={"label": "log1p(count)", "pad": 0.02},
        )
        ax.set_title("Top group counts by sample", pad=12)
        ax.set_xlabel("Sample")
        ax.set_ylabel("MMG")
        ax.tick_params(axis="y", rotation=0, labelsize=9)
        ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right", fontsize=9)

        ax = axes[2]
        detected_counts = plot_df["Samples_Detected"].value_counts().sort_index()
        detected_x = list(range(len(detected_counts)))
        detected_vals = detected_counts.to_numpy(dtype=float)
        bar_w = 0.44 if len(detected_counts) <= 4 else 0.68
        rec_bars = ax.bar(detected_x, detected_vals, width=bar_w, color=palette["samples"], edgecolor="white")
        ax.set_title("Sample recurrence", pad=12)
        ax.set_xlabel("Samples with count > 0")
        ax.set_ylabel("Number of MMGs")
        ax.set_xticks(detected_x)
        ax.set_xticklabels(detected_counts.index.astype(str))
        ax.set_xlim(-0.65, max(len(detected_counts) - 0.35, 0.65))
        max_rec = max(float(detected_vals.max()), 1.0)
        ax.set_ylim(0.0, max_rec * 1.14)
        if len(detected_counts) <= 18:
            for bar, val in zip(rec_bars, detected_vals):
                ax.text(
                    bar.get_x() + bar.get_width() / 2.0,
                    float(val) + max_rec * 0.02,
                    f"{int(round(float(val))):,}",
                    ha="center",
                    va="bottom",
                    fontsize=9,
                    color="#222222",
                )
        ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)

        ax = axes[3]
        sample_x = list(range(len(sample_totals)))
        max_burden = float(np.max(sample_totals.to_numpy(dtype=float))) if len(sample_totals) else 0.0
        use_millions_burden = max_burden >= 100_000.0
        scale_burden = 1_000_000.0 if use_millions_burden else 1.0
        ax.bar(
            sample_x,
            sample_totals.to_numpy(dtype=float) / scale_burden,
            color=palette["sample_total"],
            edgecolor="white",
            linewidth=0.5,
        )
        ax.set_title("MMG burden by sample", pad=12)
        ax.set_xlabel("Sample")
        ax.set_ylabel("Grouped reads (millions)" if use_millions_burden else "Grouped reads")
        ax.set_xticks(sample_x)
        ax.set_xticklabels(sample_totals.index.astype(str), rotation=45, ha="right")
        ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)

        for label, panel_ax in zip(["A", "B", "C", "D"], axes):
            panel_ax.text(
                -0.11,
                1.09,
                label,
                transform=panel_ax.transAxes,
                fontsize=13,
                fontweight="bold",
                va="top",
                ha="left",
            )
            sns.despine(ax=panel_ax, left=False, bottom=False)
            if label != "B":
                apply_scientific_axis_style(panel_ax)

        fig.suptitle("Multimapped group quality control", fontsize=15, fontweight="bold", y=0.985)
        png_file = plots_dir / "multimapped_groups_overview.png"
        pdf_file = plots_dir / "multimapped_groups_overview.pdf"
        fig.savefig(png_file, dpi=300, bbox_inches="tight")
        fig.savefig(pdf_file, bbox_inches="tight")
        output_files.extend([str(png_file), str(pdf_file)])

    if logger is not None:
        logger.info("Created PyMMG visualizations in %s", plots_dir)
    return output_files


__author__ = "Naveen Duhan"
