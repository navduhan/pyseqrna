#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Differential Expression Plot Mixin
==================================

Provides differential expression visualization methods including Volcano plots
with top-feature callout labels, MA (mean-difference) plots, clustered and
unclustered multi-contrast logFC heatmaps, and raw p-value calibration histograms.

Classes:
    DEGPlotsMixin - Mixin providing Volcano, MA, heatmap, and p-value histogram plots.

:Created: August 14, 2024
:Updated: September 7, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import os
import re
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple, Union

from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from .base import adjust_text

if TYPE_CHECKING:
    from .base import BaseVisualizer

    _MixinBase = BaseVisualizer
else:
    _MixinBase = object


class DEGPlotsMixin(_MixinBase):
    """Mixin providing Volcano, MA, heatmap, and p-value calibration plots for DE results."""

    def plot_volcano(
        self,
        degDF: Union[str, pd.DataFrame],
        comp: str,
        FOLD: float = 2,
        pValue: float = 0.05,
        color: Tuple[str, str, str] = ("red", "grey", "green"),
        dim: Tuple[float, float] = (7.6, 5.2),
        font: int = 11,
        dotsize: int = 10,
        markerType: str = "o",
        alpha: float = 0.5,
        label_top_n: int = 10,
        prefix: str = "",
    ) -> None:
        """
        Generate a Volcano plot for a single differential expression comparison.

        Args:
            degDF: Differential expression DataFrame or path to a results table.
            comp: Pairwise comparison label (e.g., ``"CondA-CondB"``).
            FOLD: Linear fold-change cutoff for highlighting up/down features.
            pValue: Significance threshold applied to FDR (or fallback raw p-value).
            color: Legacy three-color tuple parameter preserved for API compatibility.
            dim: Figure dimensions ``(width, height)`` in inches.
            font: Font size for axis titles.
            dotsize: Marker area for scatter points.
            markerType: Matplotlib marker style string.
            alpha: Marker opacity in ``[0, 1]``.
            label_top_n: Number of top significant features to annotate with text callouts.
            prefix: Optional filename prefix for the saved figure.
        """
        _ = color
        if self.logger:
            self.logger.info(f"Starting Volcano plot generation for {comp}.")

        output_file = self._plot_output_file("Volcano_Plots", f"{prefix}{self._safe_plot_name(comp)}_volcano.png")

        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate Volcano plot for {comp} and save to {output_file}")
            return

        deg_data = self.load_data(degDF)
        if deg_data is None:
            return

        lfc_col = f"logFC({comp})"
        if lfc_col not in deg_data.columns and f"log2FoldChange({comp})" in deg_data.columns:
            lfc_col = f"log2FoldChange({comp})"
        fdr_col = f"FDR({comp})"
        if fdr_col not in deg_data.columns and f"padj({comp})" in deg_data.columns:
            fdr_col = f"padj({comp})"
        pval_col = fdr_col if fdr_col in deg_data.columns else f"pvalue({comp})"

        if pval_col not in deg_data.columns or lfc_col not in deg_data.columns:
            if self.logger:
                self.logger.warning(
                    f"Columns {pval_col} or {lfc_col} not found in DataFrame. Skipping Volcano plot for {comp}."
                )
            return
        if pval_col != fdr_col and self.logger:
            self.logger.warning(f"Column {fdr_col} not found; Volcano plot for {comp} uses raw p-values")

        x_label = r"$\log_2$ fold change"
        y_label = r"$-\log_{10}$(FDR)" if pval_col == fdr_col else r"$-\log_{10}$(p-value)"
        dk = deg_data.copy()

        fig = None
        try:
            self._apply_publication_style()
            pvals_num = np.asarray(pd.to_numeric(dk[pval_col], errors="coerce"), dtype=float)
            lfcs_num = np.asarray(pd.to_numeric(dk[lfc_col], errors="coerce"), dtype=float)
            valid_mask = np.isfinite(pvals_num) & np.isfinite(lfcs_num) & (pvals_num >= 0.0) & (pvals_num <= 1.0)
            final = dk.iloc[np.flatnonzero(valid_mask)].copy()
            valid_pvals = pvals_num[valid_mask]
            valid_lfcs = lfcs_num[valid_mask]

            lfc_cutoff = float(np.log2(max(float(FOLD), 1e-12)))
            pval_cutoff = max(float(pValue), 1e-300)

            plot_colors = (self.signal_colors["down"], self.signal_colors["neutral"], self.signal_colors["up"])
            up_mask = (valid_lfcs >= lfc_cutoff) & (valid_pvals <= pval_cutoff)
            down_mask = (valid_lfcs <= -lfc_cutoff) & (valid_pvals <= pval_cutoff)

            color_nums = np.ones(len(final), dtype=int)
            color_nums[down_mask] = 0
            color_nums[up_mask] = 2

            pos_pvals = valid_pvals[valid_pvals > 0.0]
            floor_pval = max(float(pos_pvals.min()) * 0.1, 1e-300) if pos_pvals.size > 0 else 1e-300
            safe_pvals = np.where(valid_pvals > 0.0, valid_pvals, floor_pval)
            neg_log10_pvals = -np.log10(safe_pvals)

            final[lfc_col] = valid_lfcs
            final[pval_col] = valid_pvals
            final["log(10)_pvalue"] = neg_log10_pvals

            cmap = ListedColormap([plot_colors[0], plot_colors[1], plot_colors[2]])

            fig, ax = plt.subplots(figsize=dim, dpi=300)
            ax.scatter(
                valid_lfcs,
                neg_log10_pvals,
                c=color_nums,
                cmap=cmap,
                alpha=alpha,
                s=dotsize,
                marker=markerType,
                vmin=0,
                vmax=2,
                edgecolors="none",
                rasterized=True,
            )
            n_down = int(np.sum(color_nums == 0))
            n_neutral = int(np.sum(color_nums == 1))
            n_up = int(np.sum(color_nums == 2))
            legend_labels = [
                f"Down-regulated ({n_down})",
                f"Not significant ({n_neutral})",
                f"Up-regulated ({n_up})",
            ]
            legend_handles = [
                Line2D([0], [0], marker=markerType, color="w", label=lbl, markerfacecolor=col, markersize=8)
                for lbl, col in zip(legend_labels, plot_colors)
            ]
            ax.legend(
                legend_handles,
                legend_labels,
                loc="lower center",
                bbox_to_anchor=(0.5, 1.01),
                ncol=len(legend_labels),
                frameon=False,
                fontsize=9.5,
                columnspacing=1.3,
                handletextpad=0.4,
            )

            ax.set_xlabel(x_label, fontsize=font, fontweight="bold")
            ax.set_ylabel(y_label, fontsize=font, fontweight="bold")
            ax.axvline(lfc_cutoff, color="#7A7A7A", linestyle=":", linewidth=1)
            ax.axvline(-lfc_cutoff, color="#7A7A7A", linestyle=":", linewidth=1)
            ax.axhline(-np.log10(pval_cutoff), color="#7A7A7A", linestyle=":", linewidth=1)

            sig_indices = np.flatnonzero(color_nums != 1)
            top_n = max(0, int(label_top_n))
            identifier = self._identifier_column(final)
            if identifier and sig_indices.size > 0 and top_n > 0:
                order = np.lexsort((-np.abs(valid_lfcs[sig_indices]), valid_pvals[sig_indices]))[:top_n]
                chosen = sig_indices[order]
                id_values = final[identifier].astype(str).to_numpy()
                labels = [
                    ax.text(float(valid_lfcs[idx]), float(neg_log10_pvals[idx]), str(id_values[idx]), fontsize=7.5)
                    for idx in chosen
                ]
                adjust_text(labels, ax=ax, arrowprops=dict(arrowstyle="-", color="#777777", lw=0.45))

            ax.set_title(str(comp), fontsize=12.5, fontweight="bold", pad=26)
            self._style_axis(ax)
            self._save_figure(fig, output_file)
            fig = None
            if self.logger:
                self.logger.info(f"Volcano plot saved to {output_file}")

        except Exception as exc:
            if fig is not None:
                plt.close(fig)
            if self.logger:
                self.logger.error(f"An error occurred during Volcano plot generation: {exc}")

    def plot_ma(
        self,
        degDF: Union[str, pd.DataFrame],
        countDF: Union[str, pd.DataFrame],
        comp: str,
        FOLD: float = 2,
        FDR: float = 0.05,
        color: Tuple[str, str, str] = ("red", "grey", "green"),
        font: int = 11,
        dim: Tuple[float, float] = (7.6, 5.2),
        dotsize: int = 8,
        markerType: str = "o",
        alpha: float = 0.5,
        prefix: str = "",
        sample_dict: Optional[Dict[Any, Any]] = None,
    ) -> None:
        """
        Generate an MA (log2 mean expression vs. log2 fold-change) plot for one comparison.

        Args:
            degDF: Differential expression DataFrame or path to a results table.
            countDF: Count matrix DataFrame or path to a counts file.
            comp: Pairwise comparison label (e.g., ``"CondA-CondB"``).
            FOLD: Linear fold-change cutoff for highlighting significant features.
            FDR: False discovery rate significance threshold.
            color: Three-color tuple ``(down, neutral, up)``; default uses publication signal colors.
            font: Font size for axis titles.
            dim: Figure dimensions ``(width, height)`` in inches.
            dotsize: Marker area for scatter points.
            markerType: Matplotlib marker style string.
            alpha: Marker opacity in ``[0, 1]``.
            prefix: Optional filename prefix for the saved figure.
        """
        if self.logger:
            self.logger.info(f"Starting MA plot generation for {comp}.")

        output_file = self._plot_output_file("MA_Plots", f"{prefix}{self._safe_plot_name(comp)}_ma.png")

        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate MA plot for {comp} and save to {output_file}")
            return

        deg_df = self.load_data(degDF)
        count_df = self.load_data(countDF)
        if deg_df is None or count_df is None:
            return

        lfc_col = f"logFC({comp})"
        if lfc_col not in deg_df.columns and f"log2FoldChange({comp})" in deg_df.columns:
            lfc_col = f"log2FoldChange({comp})"
        pval_col = f"FDR({comp})"
        if pval_col not in deg_df.columns and f"padj({comp})" in deg_df.columns:
            pval_col = f"padj({comp})"
        if lfc_col not in deg_df.columns or pval_col not in deg_df.columns:
            if self.logger:
                self.logger.warning(f"Columns {lfc_col} or {pval_col} not found. Skipping MA plot.")
            return

        x_label = r"$\log_2$ mean count"
        y_label = r"$\log_2$ fold change"

        fig = None
        try:
            self._apply_publication_style()
            if color == ("red", "grey", "green"):
                color = (self.signal_colors["down"], self.signal_colors["neutral"], self.signal_colors["up"])

            deg_indexed = deg_df.copy()
            count_indexed = count_df.copy()
            id_col = "MMG" if "MMG" in deg_indexed.columns and "MMG" in count_indexed.columns else "Gene"
            if id_col in deg_indexed.columns:
                deg_indexed = deg_indexed.set_index(id_col)
            if id_col in count_indexed.columns:
                count_indexed = count_indexed.set_index(id_col)

            deg_indexed = deg_indexed[~deg_indexed.index.duplicated(keep="first")]
            count_indexed = count_indexed[~count_indexed.index.duplicated(keep="first")]
            num_cols = [
                np.asarray(pd.to_numeric(count_indexed.iloc[:, idx], errors="coerce"), dtype=float)
                for idx in range(count_indexed.shape[1])
            ]
            num_arr = np.column_stack(num_cols) if num_cols else np.empty((len(count_indexed), 0), dtype=float)
            numeric_counts = pd.DataFrame(num_arr, index=count_indexed.index, columns=count_indexed.columns)

            conditions = comp.split("-")
            if len(conditions) != 2:
                if self.logger:
                    self.logger.warning(
                        f"Comparison format '{comp}' not supported for MA plot mean count calculation. Expected 'CondA-CondB'."
                    )
                mean_series = numeric_counts.mean(axis=1, numeric_only=True)
            else:
                sample_cond_map: Dict[str, str] = {}
                if sample_dict:
                    for sample_key, info in sample_dict.items():
                        if isinstance(info, dict) and "condition" in info:
                            sample_cond_map[str(sample_key)] = str(info["condition"])
                        elif isinstance(info, (list, tuple)) and len(info) > 1:
                            sample_cond_map[str(sample_key)] = str(info[1])
                        elif isinstance(info, (list, tuple)) and len(info) == 1:
                            sample_cond_map[str(sample_key)] = str(info[0])

                cols1 = [c for c in numeric_counts.columns if sample_cond_map.get(str(c)) == conditions[0]]
                cols2 = [c for c in numeric_counts.columns if sample_cond_map.get(str(c)) == conditions[1]]
                if cols1 and cols2:
                    cdf1 = numeric_counts.loc[:, cols1]
                    cdf2 = numeric_counts.loc[:, cols2]
                else:
                    cdf1 = numeric_counts.filter(regex=f"^{re.escape(conditions[0])}(?:$|[^0-9])", axis=1)
                    cdf2 = numeric_counts.filter(regex=f"^{re.escape(conditions[1])}(?:$|[^0-9])", axis=1)
                if cdf1.empty or cdf2.empty:
                    if self.logger:
                        self.logger.warning(
                            f"Could not find columns for conditions {conditions} in count matrix. Using overall mean."
                        )
                    mean_series = numeric_counts.mean(axis=1, numeric_only=True)
                else:
                    cdf_mean1 = cdf1.mean(axis=1, numeric_only=True)
                    cdf_mean2 = cdf2.mean(axis=1, numeric_only=True)
                    mean_series = (cdf_mean1 + cdf_mean2) / 2.0

            counts = pd.DataFrame({"mean": mean_series}, index=numeric_counts.index)

            common_genes = deg_indexed.index.intersection(counts.index)
            if len(common_genes) == 0:
                if self.logger:
                    self.logger.warning("No common genes found for MA plot.")
                return
            sub_deg = deg_indexed.loc[common_genes]
            sub_mean = np.asarray(counts.loc[common_genes, "mean"], dtype=float)
            lfcs_num = np.asarray(pd.to_numeric(sub_deg[lfc_col], errors="coerce"), dtype=float)
            pvals_num = np.asarray(pd.to_numeric(sub_deg[pval_col], errors="coerce"), dtype=float)

            valid_mask = np.isfinite(sub_mean) & (sub_mean > 0.0) & np.isfinite(lfcs_num)
            valid_mean = sub_mean[valid_mask]
            valid_lfcs = lfcs_num[valid_mask]
            valid_pvals = pvals_num[valid_mask]
            log2_mean = np.log2(valid_mean)

            lfc_cutoff = float(np.log2(max(float(FOLD), 1e-12)))
            fdr_cutoff = float(FDR)
            pval_ok = np.isfinite(valid_pvals) & (valid_pvals <= fdr_cutoff)
            up_mask = (valid_lfcs >= lfc_cutoff) & pval_ok
            down_mask = (valid_lfcs <= -lfc_cutoff) & pval_ok

            color_nums = np.ones(valid_mean.size, dtype=int)
            color_nums[down_mask] = 0
            color_nums[up_mask] = 2
            cmap = ListedColormap([color[0], color[1], color[2]])

            fig, ax = plt.subplots(figsize=dim, dpi=300)
            ax.scatter(
                log2_mean,
                valid_lfcs,
                c=color_nums,
                cmap=cmap,
                alpha=alpha,
                s=dotsize,
                marker=markerType,
                vmin=0,
                vmax=2,
                edgecolors="none",
                rasterized=True,
            )
            legend_labels = [
                f"Significant down ({int(np.sum(color_nums == 0))})",
                f"Not significant ({int(np.sum(color_nums == 1))})",
                f"Significant up ({int(np.sum(color_nums == 2))})",
            ]
            legend_handles = [
                Line2D([0], [0], marker=markerType, color="w", label=lbl, markerfacecolor=col, markersize=10)
                for lbl, col in zip(legend_labels, color)
            ]
            ax.legend(
                legend_handles,
                legend_labels,
                loc="lower center",
                bbox_to_anchor=(0.5, 1.01),
                ncol=len(legend_labels),
                frameon=False,
                fontsize=9.5,
                columnspacing=1.3,
                handletextpad=0.4,
            )

            ax.axhline(y=0, color="#7d7d7d", linestyle="--")
            ax.set_xlabel(x_label, fontsize=font, fontweight="bold")
            ax.set_ylabel(y_label, fontsize=font, fontweight="bold")
            ax.axhline(lfc_cutoff, color="#7A7A7A", linestyle=":", linewidth=1)
            ax.axhline(-lfc_cutoff, color="#7A7A7A", linestyle=":", linewidth=1)
            ax.set_title(f"MA plot: {comp}", fontsize=12.5, fontweight="bold", pad=26)
            self._style_axis(ax)

            self._save_figure(fig, output_file)
            fig = None
            if self.logger:
                self.logger.info(f"MA plot saved to {output_file}")

        except Exception as exc:
            if fig is not None:
                plt.close(fig)
            if self.logger:
                self.logger.error(f"An error occurred during MA plot generation: {exc}")

    def plot_heatmap(
        self,
        degDF: Union[str, pd.DataFrame],
        combinations: List[str],
        num: int = 50,
        figdim: Tuple[int, int] = (15, 10),
        color_map: str = "tab20",
        annot: bool = False,
        scale: bool = True,
        rowclus: bool = True,
        colclus: bool = True,
        zscore: Optional[int] = None,
        xlabel: bool = True,
        ylabel: bool = True,
        tickfont: Tuple[int, int] = (10, 10),
        theme: Optional[str] = None,
        prefix: str = "",
    ) -> None:
        """
        Plot a clustered or unclustered logFC heatmap for top features across comparisons.

        Args:
            degDF: Differential expression DataFrame or path to a results table.
            combinations: List of pairwise comparison names to include as columns.
            num: Maximum number of top-magnitude features to plot.
            figdim: Initial figure dimensions ``(width, height)`` in inches.
            color_map: Colormap name (defaults to diverging ``"vlag"`` when ``"tab20"``).
            annot: Whether to annotate numeric values inside heatmap cells.
            scale: Whether to Z-score rows (when ``zscore`` is None) and show a colorbar.
            rowclus: Whether to hierarchically cluster feature rows.
            colclus: Whether to hierarchically cluster comparison columns.
            zscore: Axis passed to ``seaborn.clustermap`` ``z_score`` when set.
            xlabel: Whether to display comparison labels on the x-axis.
            ylabel: Whether to display feature labels on the y-axis.
            tickfont: Preserved tick font size tuple parameter for API compatibility.
            theme: Optional legacy theme parameter preserved for API compatibility.
            prefix: Optional filename prefix for the saved figure.
        """
        _ = (tickfont, theme)
        if self.logger:
            self.logger.info("Starting heatmap generation.")

        output_file_clustered = self._plot_output_file("Heatmaps", f"{prefix}Top_{num}_genes_heatmap_clustered.png")
        output_file_normal = self._plot_output_file("Heatmaps", f"{prefix}Top_{num}_genes_heatmap.png")

        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate Heatmap and save to {output_file_clustered} or {output_file_normal}")
            return

        deg_df = self.load_data(degDF)
        if deg_df is None or not combinations:
            return

        _ = figdim
        fig = None
        try:
            self._apply_publication_style()
            feature_label = "MMGs" if "MMG" in deg_df.columns else "Genes"
            deg_indexed = self._prepare_gene_index(deg_df)
            logfc_cols_dict = {}

            for combination in combinations:
                col_name = f"logFC({combination})"
                if col_name not in deg_indexed.columns and f"log2FoldChange({combination})" in deg_indexed.columns:
                    col_name = f"log2FoldChange({combination})"
                if col_name in deg_indexed.columns:
                    logfc_cols_dict[combination] = np.asarray(
                        pd.to_numeric(deg_indexed[col_name], errors="coerce"), dtype=float
                    )
                elif self.logger:
                    self.logger.warning(f"Column {col_name} not found.")

            if not logfc_cols_dict or len(deg_indexed) == 0:
                if self.logger:
                    self.logger.warning("No genes found for heatmap.")
                return

            logfc_data = pd.DataFrame(logfc_cols_dict, index=deg_indexed.index)
            finite_mask = np.isfinite(logfc_data.to_numpy(dtype=float))
            has_any_finite = finite_mask.any(axis=1)
            if not np.any(has_any_finite):
                if self.logger:
                    self.logger.warning("No finite values found for heatmap.")
                return

            logfc_data = logfc_data.iloc[np.flatnonzero(has_any_finite)].copy()
            clean_arr = np.where(np.isfinite(logfc_data.to_numpy(dtype=float)), logfc_data.to_numpy(dtype=float), 0.0)
            gene_scores = np.abs(clean_arr).max(axis=1)
            top_indices = np.argsort(-gene_scores, kind="mergesort")[: max(1, int(num))]
            top_arr = clean_arr[top_indices]
            top_index = logfc_data.index[top_indices]
            valid_combinations = [str(c) for c in logfc_data.columns.tolist()]

            use_row_zscore = bool(zscore is None and scale and top_arr.shape[1] >= 2)
            if use_row_zscore:
                row_mean = top_arr.mean(axis=1, keepdims=True)
                row_std = top_arr.std(axis=1, ddof=1, keepdims=True)
                safe_std = np.where(row_std > 1e-12, row_std, 1.0)
                top_arr = np.where(row_std > 1e-12, (top_arr - row_mean) / safe_std, 0.0)

            heatmap_data = pd.DataFrame(top_arr, index=top_index, columns=valid_combinations)

            if heatmap_data.empty or heatmap_data.shape[0] < 2:
                if self.logger:
                    self.logger.warning("Not enough genes for heatmap clustering.")
                return

            if float(np.nanmax(np.abs(top_arr))) == 0.0:
                if self.logger:
                    self.logger.warning("Heatmap values are all zero; skipping DEG heatmap.")
                return

            longest_label = max((len(str(c)) for c in valid_combinations), default=8)
            fig_width = float(min(30.0, max(12.0, len(valid_combinations) * 0.65 + longest_label * 0.08)))
            fig_height = float(min(22.0, max(8.0, heatmap_data.shape[0] * 0.18 + 3.0)))
            plot_figsize: Tuple[float, float] = (fig_width, fig_height)
            cmap = color_map if color_map != "tab20" else "vlag"
            row_cluster = bool(rowclus and heatmap_data.shape[0] > 1)
            col_cluster = bool(colclus and heatmap_data.shape[1] > 1)
            effective_zscore = None if (zscore == 0 and heatmap_data.shape[1] < 2) else zscore
            cbar_label = "Z-scored logFC" if (use_row_zscore or effective_zscore is not None) else "logFC"

            if row_cluster or col_cluster:
                dendro_ratio = (0.13 if row_cluster else 0.02, 0.12 if col_cluster else 0.02)
                if scale:
                    cbar_pos = (0.012, 0.915, 0.098, 0.022) if (row_cluster and col_cluster) else (0.35, 1.02, 0.28, 0.022)
                else:
                    cbar_pos = None
                grid = sns.clustermap(
                    heatmap_data,
                    row_cluster=row_cluster,
                    col_cluster=col_cluster,
                    cmap=cmap,
                    annot=annot,
                    cbar=scale,
                    cbar_pos=cbar_pos,
                    z_score=effective_zscore,
                    xticklabels=xlabel,
                    yticklabels=ylabel,
                    figsize=plot_figsize,
                    linewidths=0.5,
                    linecolor="white",
                    center=0,
                    dendrogram_ratio=dendro_ratio,
                    cbar_kws={"label": cbar_label, "orientation": "horizontal"},
                )
                try:
                    grid.ax_heatmap.set_xlabel("Comparison", fontsize=11, fontweight="bold")
                    grid.ax_heatmap.set_ylabel(feature_label, fontsize=11, fontweight="bold")
                    grid.ax_heatmap.tick_params(axis="x", labelrotation=50, labelsize=8.5)
                    for label in grid.ax_heatmap.get_xticklabels():
                        label.set_horizontalalignment("right")
                    grid.ax_heatmap.tick_params(axis="y", labelsize=8)
                    if grid.ax_cbar is not None:
                        grid.ax_cbar.tick_params(labelsize=8)
                        grid.ax_cbar.set_xlabel(cbar_label, fontsize=9, fontweight="bold")
                    grid.fig.suptitle(
                        f"Top differentially expressed {feature_label} (n = {len(heatmap_data)})",
                        fontsize=13.5,
                        fontweight="bold",
                        y=1.02,
                    )
                    grid.savefig(output_file_clustered, dpi=300, bbox_inches="tight")
                    grid.savefig(os.path.splitext(output_file_clustered)[0] + ".pdf", bbox_inches="tight")
                finally:
                    plt.close(grid.fig)
                if self.logger:
                    self.logger.info(f"Heatmap saved to {output_file_clustered}")
            else:
                fig, ax = plt.subplots(figsize=plot_figsize, dpi=300)
                sns.heatmap(
                    heatmap_data,
                    cmap=cmap,
                    annot=annot,
                    cbar=scale,
                    linewidths=0.5,
                    linecolor="white",
                    center=0,
                    cbar_kws={"label": cbar_label},
                    ax=ax,
                )
                ax.set_xlabel("Comparisons")
                ax.set_ylabel(feature_label)
                ax.tick_params(axis="x", labelrotation=60, labelsize=8)
                for label in ax.get_xticklabels():
                    label.set_horizontalalignment("right")
                ax.tick_params(axis="y", labelsize=7)
                ax.set_title(f"Top Differentially Expressed {feature_label} (n={len(heatmap_data)})", pad=16)
                self._save_figure(fig, output_file_normal)
                fig = None
                if self.logger:
                    self.logger.info(f"Heatmap saved to {output_file_normal}")

        except Exception as exc:
            if fig is not None:
                plt.close(fig)
            if self.logger:
                self.logger.error(f"Error generating heatmap: {exc}")

    def plot_pvalue_histogram(
        self,
        degDF: Union[str, pd.DataFrame],
        comp: str,
        prefix: str = "",
    ) -> Optional[str]:
        """
        Plot the raw p-value distribution histogram for one differential-expression contrast.

        Args:
            degDF: Differential expression DataFrame or path to a results table.
            comp: Pairwise comparison label (e.g., ``"CondA-CondB"``).
            prefix: Optional filename prefix for the saved figure.

        Returns:
            Output PNG path when created, otherwise None.
        """
        output_file = self._plot_output_file("DE_Diagnostics", f"{prefix}{self._safe_plot_name(comp)}_pvalue_histogram.png")
        if self.dryrun:
            self.logger.info("DRY RUN: Would generate p-value histogram for %s", comp)
            return None
        deg_df = self.load_data(degDF)
        pvalue_column = f"pvalue({comp})"
        if deg_df is None or pvalue_column not in deg_df.columns:
            return None
        numeric_vals = np.asarray(pd.to_numeric(deg_df[pvalue_column], errors="coerce"), dtype=float)
        valid_vals = numeric_vals[np.isfinite(numeric_vals) & (numeric_vals >= 0.0) & (numeric_vals <= 1.0)]
        if valid_vals.size == 0:
            return None
        self._apply_publication_style()
        fig, ax = plt.subplots(figsize=(5.4, 3.8), dpi=300)
        try:
            bins_list = np.linspace(0.0, 1.0, 21).tolist()
            ax.hist(valid_vals, bins=bins_list, color="#0072B2", edgecolor="white")
            ax.set_xlabel("Raw p-value")
            ax.set_ylabel("Number of features")
            ax.set_title(str(comp), pad=10)
            self._style_axis(ax)
            self._save_figure(fig, output_file)
        except Exception:
            plt.close(fig)
            raise
        return output_file


__all__ = ["DEGPlotsMixin"]

__author__ = "Naveen Duhan"
