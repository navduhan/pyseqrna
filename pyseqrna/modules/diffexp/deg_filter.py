#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
DEG Filter Module

This module provides functionality to filter differential expression results
based on statistical significance (FDR/p-value) and fold change thresholds.
It supports grouping of results and exports publication-ready DEG summary plots
representing up-regulated and down-regulated genes.

Features:
    - Filters wide-format differential expression dataframes based on FDR and fold change
    - Supports experimental designs with or without biological replicates
    - Generates up-regulated and down-regulated gene subsets for multiple comparisons
    - Exports publication-quality horizontal bar charts of DEG distributions
    - Computes summary tables of DEG counts across comparisons
    - Handles standard genes as well as Multimapped Gene Groups (MMGs)

Configuration:
    Configured via constructor arguments:
    - fdr_threshold: Statistical significance cutoff (FDR/padj)
    - fold_threshold: Fold change threshold (internally converted to log2)
    - has_replicates: Boolean indicating if biological replicates are present
    - mmg: Boolean indicating if the input data represents Multimapped Gene Groups
    - extra_columns: Boolean indicating if annotation columns (Name/Description) are present
    - logger: Optional custom logger instance

Dependencies:
    - pandas
    - numpy
    - matplotlib
    - seaborn
    - pyseqrna.modules.diffexp.base.DifferentialExpressionError

Classes / Functions / Exceptions:
    - DEGFilter (Class): Filter differential expression results based on FDR and fold change thresholds and generate summary plots.

:Created: May 20, 2021
:Updated: March 28, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import Any, Dict, List, Optional, Tuple

import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.ticker import FuncFormatter
import numpy as np
import pandas as pd
import seaborn as sns

from .base import DifferentialExpressionError


class DEGFilter:
    """
    Filter differential expression results based on FDR and fold change thresholds.

    The filter operates on the wide result table produced by the supported
    differential-expression analyzers.
    """

    def __init__(
        self,
        fdr_threshold: float = 0.05,
        fold_threshold: float = 2.0,
        has_replicates: bool = True,
        mmg: bool = False,
        extra_columns: bool = False,
        logger=None,
    ):
        """
        Initialize DEGFilter.

        Args:
            fdr_threshold: False Discovery Rate threshold for filtering
            fold_threshold: Fold change threshold (will be log2 transformed)
            has_replicates: Whether the data has biological replicates
            mmg: Whether data is from multimapped gene groups
            extra_columns: Whether to expect extra annotation columns
            logger: Logger instance
        """
        self.fdr_threshold = fdr_threshold
        self.fold_threshold = fold_threshold
        self.log2_fold_threshold = np.log2(fold_threshold)
        self.has_replicates = has_replicates
        self.mmg = mmg
        self.extra_columns = extra_columns
        self.logger = logger

        if self.logger:
            self.logger.info(f"DEGFilter initialized: FDR={fdr_threshold}, Fold={fold_threshold}, Replicates={has_replicates}")

    def filter_degs(
        self,
        deg_df: pd.DataFrame,
        compare_list: List[str],
        create_plot: bool = True,
        plot_figsize: Tuple[int, int] = (10, 6),
        plot_text_size: int = 14,
        save_plot_path: Optional[str] = None,
    ) -> Dict[str, Any]:
        """
        Filter differential expression results based on FDR and fold change thresholds.

        Args:
            deg_df: Wide DataFrame containing all differential expression results
            compare_list: List of comparisons to filter
            create_plot: Whether to create a summary plot
            plot_figsize: Figure size for the plot
            plot_text_size: Text size for plot labels
            save_plot_path: Path to save the plot (if None, plot won't be saved)

        Returns:
            Dictionary containing filtered results, summary, and plot
        """
        try:
            summary_records = []
            DEGs = {}
            Ups = {}
            Downs = {}

            deg_df_indexed = deg_df.copy()

            candidate_meta_cols = [
                c
                for c in (
                    "Name",
                    "Description",
                    "Biotype",
                    "Locus",
                    "Exon_Length_bp",
                    "Isoform_Count",
                    "Entrez_ID",
                    "UniProt_SwissProt",
                )
                if c in deg_df_indexed.columns
            ]

            index_cols: List[str] = []
            if self.mmg and "MMG" in deg_df_indexed.columns:
                index_cols.append("MMG")
            if "Gene" in deg_df_indexed.columns:
                index_cols.append("Gene")
            else:
                non_metric = [
                    str(col)
                    for col in deg_df_indexed.columns
                    if "(" not in str(col)
                    and str(col) not in set(candidate_meta_cols)
                    and str(col)
                    not in {
                        "MMG",
                        "baseMean",
                        "AveLogCPM",
                        "logCPM",
                        "logFC",
                        "log2FC",
                        "log2FoldChange",
                        "unshrunk_logFC",
                        "unshrunk_log2FC",
                        "lfcSE",
                        "stat",
                        "LR",
                        "F",
                        "pvalue",
                        "FDR",
                        "padj",
                        "svalue",
                        "cooks_outlier",
                    }
                ]
                if not non_metric:
                    raise DifferentialExpressionError("Could not locate 'Gene' identifier column in DEG table")
                index_cols.append(non_metric[0])

            if self.extra_columns and candidate_meta_cols:
                for mc in candidate_meta_cols:
                    deg_df_indexed[mc] = deg_df_indexed[mc].fillna("")
                index_cols.extend(candidate_meta_cols)

            deg_df_indexed = deg_df_indexed.set_index(index_cols)
            has_any_suffixed_col = any(
                "(" in str(col) and str(col).endswith(")") for col in deg_df_indexed.columns
            )

            for c in compare_list:
                if self.logger:
                    self.logger.info(f"Filtering DEGs for comparison: {c}")

                suffix = f"({c})"
                matching_cols = [col for col in deg_df_indexed.columns if str(col).endswith(suffix)]

                # Support single-comparison unsuffixed result tables when no suffixed columns exist
                if not matching_cols and len(compare_list) == 1 and not has_any_suffixed_col:
                    dk = pd.DataFrame(deg_df_indexed.copy())
                    fdr_candidates = [col for col in dk.columns if str(col).strip() in {"FDR", "padj"}]
                    lfc_candidates = [
                        col for col in dk.columns if str(col).strip() in {"logFC", "log2FC", "log2FoldChange"}
                    ]
                else:
                    dk = pd.DataFrame(deg_df_indexed.loc[:, matching_cols])
                    fdr_candidates = [
                        col
                        for col in matching_cols
                        if str(col)[: -len(suffix)].strip() in {"FDR", "padj"}
                    ]
                    lfc_candidates = [
                        col
                        for col in matching_cols
                        if str(col)[: -len(suffix)].strip() in {"logFC", "log2FC", "log2FoldChange"}
                    ]

                # Define column names based on exact metric prefix (never matching unshrunk_logFC)
                if f"FDR({c})" in dk.columns and f"logFC({c})" in dk.columns:
                    fdr_col: Optional[str] = f"FDR({c})"
                    lfc_col: Optional[str] = f"logFC({c})"
                elif f"padj({c})" in dk.columns and f"log2FoldChange({c})" in dk.columns:
                    fdr_col = f"padj({c})"
                    lfc_col = f"log2FoldChange({c})"
                elif fdr_candidates and lfc_candidates:
                    fdr_col = str(fdr_candidates[0])
                    lfc_col = str(lfc_candidates[0])
                else:
                    fdr_col = None
                    lfc_col = None

                if fdr_col is None or lfc_col is None:
                    if self.logger:
                        self.logger.warning(f"Could not find FDR/logFC columns for comparison {c}")
                    empty = deg_df_indexed.iloc[0:0].reset_index()
                    DEGs[c] = empty
                    Ups[c] = empty
                    Downs[c] = empty
                    summary_records.append(
                        {
                            "Comparisons": c,
                            "Total_DEGs": 0,
                            "Up_DEGs": 0,
                            "Down_DEGs": 0,
                        }
                    )
                    continue

                lfc_vals = pd.Series(pd.to_numeric(dk[lfc_col], errors="coerce"), index=dk.index)
                if self.has_replicates:
                    fdr_vals = pd.Series(pd.to_numeric(dk[fdr_col], errors="coerce"), index=dk.index)
                    sig_mask = fdr_vals.notna() & lfc_vals.notna() & (fdr_vals <= self.fdr_threshold)
                    up_mask = sig_mask & (lfc_vals >= self.log2_fold_threshold)
                    down_mask = sig_mask & (lfc_vals <= -self.log2_fold_threshold)
                else:
                    up_mask = lfc_vals.notna() & (lfc_vals >= self.log2_fold_threshold)
                    down_mask = lfc_vals.notna() & (lfc_vals <= -self.log2_fold_threshold)

                upDF = pd.DataFrame(dk.loc[up_mask]).reset_index()
                downDF = pd.DataFrame(dk.loc[down_mask]).reset_index()
                final = pd.concat([upDF, downDF], axis=0)
                DEGs[c] = final
                Ups[c] = upDF
                Downs[c] = downDF
                summary_records.append(
                    {
                        "Comparisons": c,
                        "Total_DEGs": len(final),
                        "Up_DEGs": len(upDF),
                        "Down_DEGs": len(downDF),
                    }
                )

                if self.logger:
                    self.logger.info(f"  {c}: {len(upDF)} up, {len(downDF)} down, {len(final)} total DEGs")

            summary = pd.DataFrame(
                summary_records,
                columns=["Comparisons", "Total_DEGs", "Up_DEGs", "Down_DEGs"],
            )

            fig = None
            if create_plot:
                fig = self._create_deg_plot(summary, plot_figsize, plot_text_size, save_plot_path)

            return {
                "summary": summary,
                "filtered": DEGs,
                "filteredup": Ups,
                "filtereddown": Downs,
                "plot": fig,
            }

        except Exception as e:
            if self.logger:
                self.logger.error(f"DEG filtering failed: {str(e)}")
            raise DifferentialExpressionError(f"DEG filtering failed: {str(e)}")

    def _create_deg_plot(
        self,
        summary: pd.DataFrame,
        figsize: Tuple[int, int],
        text_size: int,
        save_path: Optional[str] = None,
    ) -> Figure:
        """
        Create a publication-ready DEG summary plot.

        Args:
            summary: Summary DataFrame with comparison counts
            figsize: Figure size
            text_size: Text size for labels
            save_path: Path to save plot

        Returns:
            matplotlib Figure object
        """
        try:
            style_context: Dict[Any, Any] = {
                "font.family": "sans-serif",
                "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
                "font.size": 9,
                "axes.labelsize": 10,
                "axes.titlesize": 12,
                "xtick.labelsize": 8,
                "ytick.labelsize": 8,
                "axes.spines.top": False,
                "axes.spines.right": False,
                "figure.dpi": 120,
                "savefig.dpi": 300,
                "pdf.fonttype": 42,
                "ps.fonttype": 42,
            }
            palette = {
                "up": "#0072B2",
                "down": "#D55E00",
                "zero": "#666666",
                "grid": "#D9D9D9",
                "text": "#222222",
            }

            plot_df = summary.copy()
            if plot_df.empty:
                plot_df = pd.DataFrame(
                    [
                        {
                            "Comparisons": "No comparisons",
                            "Total_DEGs": 0,
                            "Up_DEGs": 0,
                            "Down_DEGs": 0,
                        }
                    ]
                )

            for col_name in ("Total_DEGs", "Up_DEGs", "Down_DEGs"):
                plot_df[col_name] = (
                    pd.Series(pd.to_numeric(plot_df[col_name], errors="coerce"), index=plot_df.index)
                    .fillna(0)
                    .astype(int)
                )
            plot_df = plot_df.sort_values(by=["Total_DEGs", "Comparisons"], ascending=[True, True])
            plot_df["Down_plot"] = -plot_df["Down_DEGs"]
            labels = plot_df["Comparisons"].astype(str).to_numpy().tolist()

            fig_height = max(5.5, min(24.0, len(labels) * 0.55 + 3.0))
            fig_width = max(float(figsize[0]), 10.5)
            text_size = max(8, min(int(text_size), 12))

            up_arr = plot_df["Up_DEGs"].to_numpy(dtype=int)
            down_arr = plot_df["Down_DEGs"].to_numpy(dtype=int)
            tot_arr = plot_df["Total_DEGs"].to_numpy(dtype=int)
            updata = up_arr.tolist()
            downdata = (-down_arr).tolist()
            y_positions = np.arange(len(plot_df))

            with plt.rc_context(style_context):
                fig, ax = plt.subplots(figsize=(fig_width, fig_height), dpi=300)
                ax.barh(
                    y_positions,
                    updata,
                    height=0.68,
                    color=palette["up"],
                    label="Up-regulated",
                    edgecolor="white",
                    linewidth=0.6,
                )
                ax.barh(
                    y_positions,
                    downdata,
                    height=0.68,
                    color=palette["down"],
                    label="Down-regulated",
                    edgecolor="white",
                    linewidth=0.6,
                )
                ax.axvline(0, color=palette["zero"], linewidth=1.1)
                ax.grid(
                    axis="x",
                    color=palette["grid"],
                    linestyle="--",
                    linewidth=0.6,
                    alpha=0.75,
                )

                max_count = max(int(np.max(up_arr)), int(np.max(down_arr)), 1)
                x_limit = max(max_count * 1.38, 1)
                ax.set_xlim(-x_limit, x_limit)
                ax.set_yticks(y_positions)
                ax.set_yticklabels(labels, fontsize=text_size)
                ax.set_ylim(-0.7, len(plot_df) - 0.3)
                ax.xaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{abs(int(x)):,}" if x else "0"))

                xlabel = "Number of MMGs" if self.mmg else "Number of genes"
                ax.set_xlabel(xlabel, fontsize=text_size, fontweight="bold", labelpad=12)
                ax.set_ylabel("Comparison", fontsize=text_size, fontweight="bold", labelpad=12)
                ax.tick_params(axis="x", labelsize=text_size)

                label_offset = max(x_limit * 0.035, 0.25)
                if len(plot_df) <= 60:
                    for y, up_count, down_count in zip(y_positions, up_arr.tolist(), down_arr.tolist()):
                        if up_count > 0:
                            ax.text(
                                up_count + label_offset,
                                y,
                                f"{up_count:,}",
                                va="center",
                                ha="left",
                                fontsize=8,
                                color=palette["text"],
                            )
                        if down_count > 0:
                            ax.text(
                                -(down_count + label_offset),
                                y,
                                f"{down_count:,}",
                                va="center",
                                ha="right",
                                fontsize=8,
                                color=palette["text"],
                            )

                if int(np.sum(tot_arr)) == 0:
                    ax.text(
                        0.5,
                        0.5,
                        "No filtered DEGs at the selected thresholds",
                        transform=ax.transAxes,
                        ha="center",
                        va="center",
                        fontsize=11,
                        color=palette["zero"],
                        bbox={
                            "boxstyle": "round,pad=0.35",
                            "facecolor": "white",
                            "edgecolor": "#CCCCCC",
                        },
                    )

                threshold_label = (
                    f"Fold >= {self.fold_threshold:g}, FDR <= {self.fdr_threshold:g}"
                    if self.has_replicates
                    else f"Fold >= {self.fold_threshold:g}"
                )
                ax.set_title(
                    "Differential expression summary",
                    fontsize=13,
                    fontweight="bold",
                    pad=28,
                )
                ax.text(
                    0.5,
                    1.015,
                    threshold_label,
                    transform=ax.transAxes,
                    ha="center",
                    va="bottom",
                    fontsize=9,
                    color=palette["zero"],
                )
                ax.legend(
                    ncol=2,
                    loc="lower center",
                    bbox_to_anchor=(0.5, 1.06),
                    frameon=False,
                    fontsize=9,
                    handlelength=1.6,
                    columnspacing=1.6,
                )
                sns.despine(ax=ax, left=False, bottom=False)
                fig.tight_layout(rect=(0, 0, 1, 0.94))

            # Save plot if path provided
            if save_path:
                fig.savefig(save_path, dpi=300, bbox_inches="tight")
                pdf_path = str(save_path)
                if not pdf_path.lower().endswith(".pdf"):
                    pdf_path = pdf_path.rsplit(".", 1)[0] + ".pdf" if "." in pdf_path else pdf_path + ".pdf"
                fig.savefig(pdf_path, bbox_inches="tight")
                if self.logger:
                    self.logger.info(f"DEG plot saved to: {save_path}")

            return fig

        except Exception as e:
            if self.logger:
                self.logger.error(f"Failed to create DEG plot: {str(e)}")
            raise DifferentialExpressionError(f"Failed to create DEG plot: {str(e)}")


__author__ = "Naveen Duhan"
