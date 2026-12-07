#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Alignment Statistics Publication-Ready QC Visualizations

Generates publication-grade multi-panel overview figures and standalone HTML/PDF-reportable
quality control plots (PNG at 300 DPI and editable TrueType-embedded PDF) using an
Okabe-Ito colorblind-safe palette.

Features:
    - 2x2 multi-panel QC overview figure (alignment rate, mapping composition, retention, rate heatmap)
    - Standalone alignment rate bar chart with cohort median reference line and per-bar annotations
    - Standalone horizontal stacked mapping composition chart (Unique / Multi / Unmapped)
    - Standalone horizontal grouped read-count retention chart (Raw / Trimmed / Aligned in millions)
    - Standalone ``cividis`` alignment rate matrix heatmap

Configuration:
    Controlled via summary ``pd.DataFrame``, output directory, and ``paired`` read-unit flag.

Dependencies:
    - pandas: Summary metrics DataFrame input
    - matplotlib: Optional figure rendering and PNG/PDF export
    - seaborn: Optional publication-style theme, despine, and heatmap rendering

Classes / Functions / Exceptions:
    - _save_overview_figure: Render and save the 2x2 ``alignment_stats_overview`` figure.
    - _save_alignment_rate_figure: Render and save ``alignment_rate_by_sample``.
    - _save_mapping_composition_figure: Render and save ``mapping_composition``.
    - _save_read_count_retention_figure: Render and save ``read_count_retention``.
    - _save_alignment_rate_matrix_figure: Render and save ``alignment_rate_matrix``.
    - render_alignment_visualizations: Top-level entry point orchestrating all QC visualizations.

:Created: March 6, 2025
:Updated: July 29, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from typing import Any, Dict, List, Optional

import pandas as pd

try:
    import matplotlib.pyplot as plt
    import seaborn as sns

    HAS_PLOTTING = True
except ImportError:
    plt = None  # type: ignore[assignment]
    sns = None  # type: ignore[assignment]
    HAS_PLOTTING = False

OKABE_ITO_PALETTE: Dict[str, str] = {
    "raw": "#56B4E9",
    "trimmed": "#0072B2",
    "aligned": "#009E73",
    "multi": "#E69F00",
    "unmapped": "#999999",
    "accent": "#D55E00",
    "text": "#222222",
}

PUBLICATION_RC_STYLE: Dict[Any, Any] = {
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


def _save_overview_figure(
    df: pd.DataFrame,
    plots_dir: Path,
    sample_labels: List[str],
    x: List[int],
    unique_pct: pd.Series,
    multi_pct: pd.Series,
    unmapped_pct: pd.Series,
    counts_millions: pd.DataFrame,
    heatmap_data: pd.DataFrame,
    paired: bool,
    palette: Dict[str, str],
) -> None:
    """Render and export the 2x2 multi-panel ``alignment_stats_overview`` PNG and PDF figures."""
    assert plt is not None and sns is not None
    fig_width = min(max(11.0, len(df) * 0.55), 18.0)
    fig = plt.figure(figsize=(fig_width, 9.0))
    grid = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.24)
    axes = [fig.add_subplot(grid[r, c]) for r in range(2) for c in range(2)]

    # Panel A: Overall alignment rate with cohort median
    ax = axes[0]
    bars = ax.bar(x, df["Alignment_Rate"], color=palette["aligned"], edgecolor="white", linewidth=0.8)
    median_val: Any = df["Alignment_Rate"].median()
    median_rate = float(median_val) if bool(pd.notna(median_val)) else 0.0
    ax.axhline(median_rate, color=palette["accent"], linestyle="--", linewidth=1.2, label=f"Median {median_rate:.1f}%")
    ax.set_title("Alignment rate by sample")
    ax.set_ylabel("Aligned reads (%)")
    ax.set_ylim(0, 100)
    ax.set_xticks(x)
    ax.set_xticklabels(sample_labels, rotation=45, ha="right")
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.legend(frameon=False, loc="lower right")
    if len(df) <= 24:
        for bar, value in zip(bars, df["Alignment_Rate"]):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                min(value + 2, 98),
                f"{value:.1f}",
                ha="center",
                va="bottom",
                fontsize=7,
                color=palette["text"],
            )

    # Panel B: Mapping composition
    ax = axes[1]
    ax.bar(x, unique_pct, color=palette["aligned"], edgecolor="white", linewidth=0.5, label="Unique")
    ax.bar(x, multi_pct, bottom=unique_pct, color=palette["multi"], edgecolor="white", linewidth=0.5, label="Multi")
    ax.bar(
        x,
        unmapped_pct,
        bottom=unique_pct + multi_pct,
        color=palette["unmapped"],
        edgecolor="white",
        linewidth=0.5,
        label="Unmapped",
    )
    ax.set_title("Mapping composition")
    ax.set_ylabel("Reads (%)")
    ax.set_ylim(0, 100)
    ax.set_xticks(x)
    ax.set_xticklabels(sample_labels, rotation=45, ha="right")
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, 1.13))

    # Panel C: Read-count retention from raw to aligned
    ax = axes[2]
    width = 0.25
    count_series = [
        ("Raw", "Total_Reads", palette["raw"]),
        ("Trimmed", "Trimmed_Reads", palette["trimmed"]),
        ("Aligned", "Aligned_Reads", palette["aligned"]),
    ]
    for offset, (label, col, color) in zip([-width, 0.0, width], count_series):
        ax.bar([i + offset for i in x], counts_millions[col], width, label=label, color=color, edgecolor="white")
    ax.set_title("Read counts retained")
    ax.set_ylabel("Read pairs (millions)" if paired else "Reads (millions)")
    ax.set_xticks(x)
    ax.set_xticklabels(sample_labels, rotation=45, ha="right")
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.legend(frameon=False, ncol=3)

    # Panel D: Compact rate heatmap
    ax = axes[3]
    sns.heatmap(
        heatmap_data,
        ax=ax,
        cmap="cividis",
        vmin=0,
        vmax=100,
        annot=len(df) <= 24,
        fmt=".1f",
        cbar_kws={"label": "Reads (%)"},
        linewidths=0.35,
        linecolor="white",
    )
    ax.set_title("Rate matrix")
    ax.set_xlabel("Sample ID")
    ax.set_ylabel("")

    for panel_label, panel_ax in zip(["A", "B", "C", "D"], axes):
        panel_ax.text(
            -0.12, 1.08, panel_label, transform=panel_ax.transAxes, fontsize=12, fontweight="bold", va="top", ha="left"
        )
        sns.despine(ax=panel_ax, left=False, bottom=False)

    fig.suptitle("Alignment statistics quality control", fontsize=14, fontweight="bold", y=0.995)
    fig.savefig(plots_dir / "alignment_stats_overview.png", dpi=300, bbox_inches="tight")
    fig.savefig(plots_dir / "alignment_stats_overview.pdf", bbox_inches="tight")
    plt.close(fig)


def _save_alignment_rate_figure(
    df: pd.DataFrame,
    plots_dir: Path,
    sample_labels: List[str],
    x: List[int],
    palette: Dict[str, str],
) -> None:
    """Render and export the standalone ``alignment_rate_by_sample`` bar plot in PNG and PDF formats."""
    assert plt is not None and sns is not None
    rate_fig_width = min(max(8.0, len(df) * 0.38), 14.0)
    fig, ax = plt.subplots(figsize=(rate_fig_width, 5.2))
    bars = ax.bar(x, df["Alignment_Rate"], color=palette["aligned"], edgecolor="white", linewidth=0.8)
    median_val: Any = df["Alignment_Rate"].median()
    median_rate = float(median_val) if bool(pd.notna(median_val)) else 0.0
    ax.axhline(median_rate, color=palette["accent"], linestyle="--", linewidth=1.2, label=f"Median {median_rate:.1f}%")
    ax.set_title("Alignment rate by sample", fontsize=13, fontweight="bold", pad=14)
    ax.set_ylabel("Aligned reads (%)")
    ax.set_ylim(0, 105)
    ax.set_xticks(x)
    ax.set_xticklabels(sample_labels, rotation=45, ha="right")
    ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.legend(frameon=False, loc="lower right")
    if len(df) <= 24:
        for bar, value in zip(bars, df["Alignment_Rate"]):
            ax.text(
                bar.get_x() + bar.get_width() / 2,
                min(value + 1.8, 102),
                f"{value:.1f}",
                ha="center",
                va="bottom",
                fontsize=7.5,
                color=palette["text"],
            )
    sns.despine(ax=ax, left=False, bottom=False)
    fig.tight_layout()
    fig.savefig(plots_dir / "alignment_rate_by_sample.png", dpi=300, bbox_inches="tight")
    fig.savefig(plots_dir / "alignment_rate_by_sample.pdf", bbox_inches="tight")
    plt.close(fig)


def _save_mapping_composition_figure(
    df: pd.DataFrame,
    plots_dir: Path,
    sample_labels: List[str],
    unique_pct: pd.Series,
    multi_pct: pd.Series,
    unmapped_pct: pd.Series,
    palette: Dict[str, str],
) -> None:
    """Render and export the standalone horizontal stacked ``mapping_composition`` plot in PNG and PDF formats."""
    assert plt is not None and sns is not None
    comp_height = min(max(5.0, len(df) * 0.30), 10.0)
    fig, ax = plt.subplots(figsize=(9.0, comp_height))
    y = list(range(len(df)))
    ax.barh(y, unique_pct, color=palette["aligned"], edgecolor="white", linewidth=0.5, label="Unique")
    ax.barh(y, multi_pct, left=unique_pct, color=palette["multi"], edgecolor="white", linewidth=0.5, label="Multi")
    ax.barh(
        y,
        unmapped_pct,
        left=unique_pct + multi_pct,
        color=palette["unmapped"],
        edgecolor="white",
        linewidth=0.5,
        label="Unmapped",
    )
    ax.set_title("Mapping composition", fontsize=13, fontweight="bold", pad=14)
    ax.set_xlabel("Reads (%)")
    ax.set_xlim(0, 100)
    ax.set_yticks(y)
    ax.set_yticklabels(sample_labels)
    ax.invert_yaxis()
    ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.13))
    sns.despine(ax=ax, left=False, bottom=False)
    fig.tight_layout()
    fig.savefig(plots_dir / "mapping_composition.png", dpi=300, bbox_inches="tight")
    fig.savefig(plots_dir / "mapping_composition.pdf", bbox_inches="tight")
    plt.close(fig)


def _save_read_count_retention_figure(
    df: pd.DataFrame,
    plots_dir: Path,
    sample_labels: List[str],
    counts_millions: pd.DataFrame,
    paired: bool,
    palette: Dict[str, str],
) -> None:
    """Render and export the standalone horizontal ``read_count_retention`` plot in PNG and PDF formats."""
    assert plt is not None and sns is not None
    count_height = min(max(5.5, len(df) * 0.34), 11.0)
    fig, ax = plt.subplots(figsize=(9.5, count_height))
    bar_height = 0.24
    y_positions = list(range(len(df)))
    count_series = [
        ("Raw", "Total_Reads", palette["raw"]),
        ("Trimmed", "Trimmed_Reads", palette["trimmed"]),
        ("Aligned", "Aligned_Reads", palette["aligned"]),
    ]
    for offset, (label, col, color) in zip([-bar_height, 0.0, bar_height], count_series):
        ax.barh(
            [i + offset for i in y_positions],
            counts_millions[col],
            bar_height,
            label=label,
            color=color,
            edgecolor="white",
        )
    ax.set_title("Read-count retention", fontsize=13, fontweight="bold", pad=14)
    ax.set_xlabel("Read pairs (millions)" if paired else "Reads (millions)")
    ax.set_yticks(y_positions)
    ax.set_yticklabels(sample_labels)
    ax.invert_yaxis()
    ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)
    ax.legend(frameon=False, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.13))
    sns.despine(ax=ax, left=False, bottom=False)
    fig.tight_layout()
    fig.savefig(plots_dir / "read_count_retention.png", dpi=300, bbox_inches="tight")
    fig.savefig(plots_dir / "read_count_retention.pdf", bbox_inches="tight")
    plt.close(fig)


def _save_alignment_rate_matrix_figure(
    df: pd.DataFrame,
    plots_dir: Path,
    heatmap_data: pd.DataFrame,
) -> None:
    """Render and export the standalone ``alignment_rate_matrix`` heatmap in PNG and PDF formats."""
    assert plt is not None and sns is not None
    matrix_fig_width = min(max(8.5, len(df) * 0.42), 16.0)
    matrix_fig_height = 3.4 if len(df) <= 24 else 3.8
    fig, ax = plt.subplots(figsize=(matrix_fig_width, matrix_fig_height))
    sns.heatmap(
        heatmap_data,
        ax=ax,
        cmap="cividis",
        vmin=0,
        vmax=100,
        annot=len(df) <= 18,
        fmt=".1f",
        cbar_kws={"label": "Reads (%)"},
        linewidths=0.35,
        linecolor="white",
    )
    ax.set_title("Alignment rate matrix", fontsize=13, fontweight="bold", pad=14)
    ax.set_xlabel("Sample ID")
    ax.set_ylabel("")
    ax.set_xticklabels(ax.get_xticklabels(), rotation=45, ha="right")
    fig.tight_layout()
    fig.savefig(plots_dir / "alignment_rate_matrix.png", dpi=300, bbox_inches="tight")
    fig.savefig(plots_dir / "alignment_rate_matrix.pdf", bbox_inches="tight")
    plt.close(fig)


def render_alignment_visualizations(
    df: pd.DataFrame,
    out_dir: Path,
    paired: bool = False,
    logger: Optional[Any] = None,
) -> bool:
    """
    Generate the complete suite of alignment statistics QC visualizations under ``out_dir / 'plots'``.

    Args:
        df: Non-empty summary alignment statistics DataFrame.
        out_dir: Alignment statistics base output directory.
        paired: Whether counts represent paired-end read pairs.
        logger: Optional logger instance.

    Returns:
        bool: True if all visualizations were rendered and saved, False otherwise.
    """
    if not HAS_PLOTTING:
        if logger is not None:
            logger.warning("Matplotlib/seaborn not available, skipping visualizations")
        return False
    assert plt is not None and sns is not None

    if df.empty:
        if logger is not None:
            logger.warning("No statistics available for plotting")
        return False

    try:
        plots_dir = out_dir / "plots"
        plots_dir.mkdir(exist_ok=True)

        sample_labels = df["Sample_ID"].astype(str).tolist()
        x = list(range(len(df)))
        unique_pct: pd.Series = pd.Series(df["Unique_Rate"], dtype=float).clip(lower=0.0, upper=100.0)
        multi_pct: pd.Series = pd.Series(df["Multi_Rate"], dtype=float).clip(lower=0.0, upper=100.0)
        unmapped_pct: pd.Series = pd.Series(100.0 - (unique_pct + multi_pct), dtype=float).clip(
            lower=0.0, upper=100.0
        )
        counts_millions: pd.DataFrame = (
            pd.DataFrame(df[["Total_Reads", "Trimmed_Reads", "Aligned_Reads"]]).fillna(0) / 1_000_000.0
        )
        heatmap_data: pd.DataFrame = (
            pd.DataFrame(df[["Sample_ID", "Alignment_Rate", "Unique_Rate", "Multi_Rate"]]).set_index("Sample_ID").T
        )
        heatmap_data.index = pd.Index(["Aligned", "Unique", "Multi"])

        with plt.rc_context(PUBLICATION_RC_STYLE):
            sns.set_theme(style="ticks", context="paper")
            _save_overview_figure(
                df, plots_dir, sample_labels, x, unique_pct, multi_pct, unmapped_pct, counts_millions, heatmap_data, paired,
                OKABE_ITO_PALETTE,
            )
            _save_alignment_rate_figure(df, plots_dir, sample_labels, x, OKABE_ITO_PALETTE)
            _save_mapping_composition_figure(
                df, plots_dir, sample_labels, unique_pct, multi_pct, unmapped_pct, OKABE_ITO_PALETTE
            )
            _save_read_count_retention_figure(df, plots_dir, sample_labels, counts_millions, paired, OKABE_ITO_PALETTE)
            _save_alignment_rate_matrix_figure(df, plots_dir, heatmap_data)

        if logger is not None:
            logger.info(f"Created visualizations in {plots_dir}")
        return True
    except Exception as exc:
        if logger is not None:
            logger.error(f"Error creating visualizations: {str(exc)}")
        return False


__author__ = "Naveen Duhan"
