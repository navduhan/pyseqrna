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
from typing import List, Optional, Tuple, Union

from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

from .base import adjust_text


class DEGPlotsMixin:
    """Mixin providing Volcano, MA, heatmap, and p-value calibration plots for DE results."""

    def plot_volcano(
        self,
        degDF: Union[str, pd.DataFrame],
        comp: str,
        FOLD: float = 2,
        pValue: float = 0.05,
        color: Tuple[str, str, str] = ("red", "grey", "green"),
        dim: Tuple[int, int] = (8, 5),
        font: int = 14,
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

        degDF = self.load_data(degDF)
        if degDF is None:
            return

        lfc_col = f"logFC({comp})"
        fdr_col = f"FDR({comp})"
        pval_col = fdr_col if fdr_col in degDF.columns else f"pvalue({comp})"

        if pval_col not in degDF.columns or lfc_col not in degDF.columns:
            if self.logger:
                self.logger.warning(f"Columns {pval_col} or {lfc_col} not found in DataFrame. Skipping Volcano plot for {comp}.")
            return
        if pval_col != fdr_col and self.logger:
            self.logger.warning(f"Column {fdr_col} not found; Volcano plot for {comp} uses raw p-values")

        x_label = r"$ log_{2}(Fold Change)$"
        y_label = r"$ -log_{10}(FDR)$" if pval_col == fdr_col else r"$ -log_{10}(P-value)$"
        dk = degDF.copy()

        try:
            self._apply_publication_style()
            dk[pval_col] = pd.to_numeric(dk[pval_col], errors="coerce")
            final = dk[(dk[pval_col] <= 1.0) & (dk[pval_col] > 0)].copy()

            plot_colors = (self.signal_colors["down"], self.signal_colors["neutral"], self.signal_colors["up"])
            final["colorADD"] = plot_colors[1]
            final.loc[(final[lfc_col] >= np.log2(FOLD)) & (final[pval_col] <= pValue), "colorADD"] = plot_colors[2]
            final.loc[(final[lfc_col] <= -np.log2(FOLD)) & (final[pval_col] <= pValue), "colorADD"] = plot_colors[0]
            final["log(10)_pvalue"] = -np.log10(final[pval_col])

            color_map_dict = {plot_colors[0]: 0, plot_colors[1]: 1, plot_colors[2]: 2}
            final["color_num"] = final["colorADD"].map(color_map_dict)
            cmap = ListedColormap([plot_colors[0], plot_colors[1], plot_colors[2]])

            fig, ax = plt.subplots(figsize=dim, dpi=300)
            ax.scatter(
                final[lfc_col],
                final["log(10)_pvalue"],
                c=final["color_num"],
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
                f"Down-regulated ({(final['colorADD'] == plot_colors[0]).sum()})",
                f"Not significant ({(final['colorADD'] == plot_colors[1]).sum()})",
                f"Up-regulated ({(final['colorADD'] == plot_colors[2]).sum()})",
            ]
            legend_handles = [
                Line2D([0], [0], marker=markerType, color="w", label=lbl, markerfacecolor=col, markersize=8)
                for lbl, col in zip(legend_labels, plot_colors)
            ]
            ax.legend(
                legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 1.24),
                ncol=len(legend_labels), frameon=False, columnspacing=1.4, handletextpad=0.5,
            )

            ax.set_xlabel(x_label, fontsize=font, fontweight="bold")
            ax.set_ylabel(y_label, fontsize=font, fontweight="bold")
            ax.axvline(np.log2(FOLD), color="#7A7A7A", linestyle=":", linewidth=1)
            ax.axvline(-np.log2(FOLD), color="#7A7A7A", linestyle=":", linewidth=1)
            ax.axhline(-np.log10(pValue), color="#7A7A7A", linestyle=":", linewidth=1)

            label_candidates = final[final["colorADD"] != plot_colors[1]].copy()
            label_candidates["abs_logfc"] = label_candidates[lfc_col].abs()
            label_candidates = label_candidates.sort_values([pval_col, "abs_logfc"], ascending=[True, False]).head(
                max(0, int(label_top_n))
            )
            identifier = self._identifier_column(label_candidates)
            if identifier and not label_candidates.empty:
                labels = [
                    ax.text(row[lfc_col], row["log(10)_pvalue"], str(row[identifier]), fontsize=7)
                    for _, row in label_candidates.iterrows()
                ]
                adjust_text(labels, ax=ax, arrowprops=dict(arrowstyle="-", color="#777777", lw=0.45))

            ax.set_title(str(comp), pad=22)
            self._style_axis(ax)
            self._save_figure(fig, output_file)
            if self.logger:
                self.logger.info(f"Volcano plot saved to {output_file}")

        except Exception as exc:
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
        font: int = 14,
        dim: Tuple[int, int] = (8, 5),
        dotsize: int = 8,
        markerType: str = "o",
        alpha: float = 0.5,
        prefix: str = "",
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

        degDF = self.load_data(degDF)
        countDF = self.load_data(countDF)
        if degDF is None or countDF is None:
            return

        lfc_col = f"logFC({comp})"
        pval_col = f"FDR({comp})"
        if lfc_col not in degDF.columns or pval_col not in degDF.columns:
            if self.logger:
                self.logger.warning(f"Columns {lfc_col} or {pval_col} not found. Skipping MA plot.")
            return

        x_label = r"$ log_{2}(Mean Count)$"
        y_label = r"$ log_{2}(Fold Change)$"

        try:
            self._apply_publication_style()
            if color == ("red", "grey", "green"):
                color = (self.signal_colors["down"], self.signal_colors["neutral"], self.signal_colors["up"])

            id_col = "MMG" if "MMG" in degDF.columns and "MMG" in countDF.columns else "Gene"
            if id_col in degDF.columns:
                degDF = degDF.set_index(id_col)
            if id_col in countDF.columns:
                countDF = countDF.set_index(id_col)

            countDF = countDF.apply(pd.to_numeric, errors="coerce")

            conditions = comp.split("-")
            if len(conditions) != 2:
                if self.logger:
                    self.logger.warning(
                        f"Comparison format '{comp}' not supported for MA plot mean count calculation. Expected 'CondA-CondB'."
                    )
                counts = pd.DataFrame({"mean": countDF.mean(axis=1, numeric_only=True)})
            else:
                cdf1 = countDF.filter(regex=conditions[0], axis=1)
                cdf2 = countDF.filter(regex=conditions[1], axis=1)
                if cdf1.empty or cdf2.empty:
                    if self.logger:
                        self.logger.warning(
                            f"Could not find columns for conditions {conditions} in count matrix. Using overall mean."
                        )
                    counts = pd.DataFrame({"mean": countDF.mean(axis=1, numeric_only=True)})
                else:
                    cdf_mean1 = cdf1.mean(axis=1, numeric_only=True)
                    cdf_mean2 = cdf2.mean(axis=1, numeric_only=True)
                    counts = pd.concat([cdf_mean1, cdf_mean2], axis=1)
                    counts.columns = ["first", "second"]
                    counts["mean"] = counts.mean(axis=1, numeric_only=True)

            common_genes = degDF.index.intersection(counts.index)
            if len(common_genes) == 0:
                if self.logger:
                    self.logger.warning("No common genes found for MA plot.")
                return
            final = pd.concat([degDF.loc[common_genes], counts.loc[common_genes]], axis=1)

            final["colorADD"] = color[1]
            final.loc[(final[lfc_col] >= np.log2(FOLD)) & (final[pval_col] <= FDR), "colorADD"] = color[2]
            final.loc[(final[lfc_col] <= -np.log2(FOLD)) & (final[pval_col] <= FDR), "colorADD"] = color[0]

            final = final[final["mean"] > 0].copy()
            final["log2_Mean"] = np.log2(final["mean"])

            color_map_dict = {color[0]: 0, color[1]: 1, color[2]: 2}
            final["color_num"] = final["colorADD"].map(color_map_dict)
            cmap = ListedColormap([color[0], color[1], color[2]])

            fig, ax = plt.subplots(figsize=dim, dpi=300)
            ax.scatter(
                final["log2_Mean"], final[lfc_col], c=final["color_num"], cmap=cmap, alpha=alpha,
                s=dotsize, marker=markerType, vmin=0, vmax=2, edgecolors="none", rasterized=True,
            )
            legend_labels = [
                f"Significant down ({(final['colorADD'] == color[0]).sum()})",
                f"Not significant ({(final['colorADD'] == color[1]).sum()})",
                f"Significant up ({(final['colorADD'] == color[2]).sum()})",
            ]
            legend_handles = [
                Line2D([0], [0], marker=markerType, color="w", label=lbl, markerfacecolor=col, markersize=10)
                for lbl, col in zip(legend_labels, color)
            ]
            ax.legend(
                legend_handles, legend_labels, loc="upper center", bbox_to_anchor=(0.5, 1.24),
                ncol=len(legend_labels), frameon=False, columnspacing=1.4, handletextpad=0.5,
            )

            plt.axhline(y=0, color="#7d7d7d", linestyle="--")
            ax.set_xlabel(x_label, fontsize=font, fontweight="bold")
            ax.set_ylabel(y_label, fontsize=font, fontweight="bold")
            ax.axhline(np.log2(FOLD), color="#7A7A7A", linestyle=":", linewidth=1)
            ax.axhline(-np.log2(FOLD), color="#7A7A7A", linestyle=":", linewidth=1)
            ax.set_title(f"MA Plot: {comp}", pad=28)
            self._style_axis(ax)

            self._save_figure(fig, output_file)
            if self.logger:
                self.logger.info(f"MA plot saved to {output_file}")

        except Exception as exc:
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

        degDF = self.load_data(degDF)
        if degDF is None or not combinations:
            return

        try:
            self._apply_publication_style()
            feature_label = "MMGs" if "MMG" in degDF.columns else "Genes"
            deg_indexed = self._prepare_gene_index(degDF)
            logfc_data = pd.DataFrame(index=deg_indexed.index)

            for combination in combinations:
                col_name = f"logFC({combination})"
                if col_name in deg_indexed.columns:
                    logfc_data[combination] = pd.to_numeric(deg_indexed[col_name], errors="coerce")
                elif self.logger:
                    self.logger.warning(f"Column {col_name} not found.")

            if logfc_data.empty:
                if self.logger:
                    self.logger.warning("No genes found for heatmap.")
                return

            logfc_data = logfc_data.dropna(how="all")
            if logfc_data.empty:
                if self.logger:
                    self.logger.warning("No finite values found for heatmap.")
                return

            gene_scores = logfc_data.abs().max(axis=1).sort_values(ascending=False)
            heatmap_data = logfc_data.loc[gene_scores.head(max(1, int(num))).index]
            valid_combinations = heatmap_data.columns.tolist()

            if zscore is None and scale:
                row_std = heatmap_data.std(axis=1).replace(0, np.nan)
                heatmap_data = heatmap_data.sub(heatmap_data.mean(axis=1), axis=0).div(row_std, axis=0).fillna(0)

            if heatmap_data.empty or heatmap_data.shape[0] < 2:
                if self.logger:
                    self.logger.warning("Not enough genes for heatmap clustering.")
                return

            if np.nanmax(np.abs(heatmap_data.to_numpy(dtype=float))) == 0:
                if self.logger:
                    self.logger.warning("Heatmap values are all zero; skipping DEG heatmap.")
                return

            longest_label = max((len(str(c)) for c in valid_combinations), default=8)
            fig_width = min(30, max(12, len(valid_combinations) * 0.65 + longest_label * 0.08))
            fig_height = min(22, max(8, heatmap_data.shape[0] * 0.18 + 3))
            figdim = (fig_width, fig_height)
            cmap = color_map if color_map != "tab20" else "vlag"
            row_cluster = rowclus and heatmap_data.shape[0] > 1
            col_cluster = colclus and heatmap_data.shape[1] > 1

            if row_cluster or col_cluster:
                grid = sns.clustermap(
                    heatmap_data, row_cluster=row_cluster, col_cluster=col_cluster, cmap=cmap, annot=annot,
                    cbar=scale, z_score=zscore, xticklabels=xlabel, yticklabels=ylabel, figsize=figdim,
                    linewidths=0.5, linecolor="white", center=0, dendrogram_ratio=(0.15, 0.08),
                    cbar_kws={"label": "Z-scored logFC" if scale else "logFC"},
                )
                grid.ax_heatmap.set_xlabel("Comparisons")
                grid.ax_heatmap.set_ylabel(feature_label)
                grid.ax_heatmap.tick_params(axis="x", labelrotation=60, labelsize=8)
                for label in grid.ax_heatmap.get_xticklabels():
                    label.set_ha("right")
                grid.ax_heatmap.tick_params(axis="y", labelsize=7)
                grid.fig.suptitle(f"Top Differentially Expressed {feature_label} (n={len(heatmap_data)})", y=1.02)
                grid.savefig(output_file_clustered, dpi=300, bbox_inches="tight")
                grid.savefig(os.path.splitext(output_file_clustered)[0] + ".pdf", bbox_inches="tight")
                plt.close(grid.fig)
                if self.logger:
                    self.logger.info(f"Heatmap saved to {output_file_clustered}")
            else:
                fig, ax = plt.subplots(figsize=figdim, dpi=300)
                sns.heatmap(
                    heatmap_data, cmap=cmap, annot=annot, cbar=scale, linewidths=0.5, linecolor="white",
                    center=0, cbar_kws={"label": "Z-scored logFC" if scale else "logFC"}, ax=ax,
                )
                ax.set_xlabel("Comparisons")
                ax.set_ylabel(feature_label)
                ax.tick_params(axis="x", labelrotation=60, labelsize=8)
                for label in ax.get_xticklabels():
                    label.set_ha("right")
                ax.tick_params(axis="y", labelsize=7)
                ax.set_title(f"Top Differentially Expressed {feature_label} (n={len(heatmap_data)})", pad=16)
                self._save_figure(fig, output_file_normal)
                if self.logger:
                    self.logger.info(f"Heatmap saved to {output_file_normal}")

        except Exception as exc:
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
        values = pd.to_numeric(deg_df[pvalue_column], errors="coerce").dropna()
        values = values[(values >= 0) & (values <= 1)]
        if values.empty:
            return None
        self._apply_publication_style()
        fig, ax = plt.subplots(figsize=(5.4, 3.8), dpi=300)
        ax.hist(values, bins=np.linspace(0, 1, 21), color="#0072B2", edgecolor="white")
        ax.set_xlabel("Raw p-value")
        ax.set_ylabel("Number of features")
        ax.set_title(str(comp), pad=10)
        self._style_axis(ax)
        self._save_figure(fig, output_file)
        return output_file


__all__ = ["DEGPlotsMixin"]

__author__ = "Naveen Duhan"
