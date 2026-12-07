#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Sample Ordination and Library QC Visualization Mixin
====================================================

Implements sample-level quality control and dimensionality reduction plots for
normalized RNA-seq count matrices, including Principal Component Analysis (PCA),
t-SNE embeddings, three-panel sample correlation/library-size summaries, and
Relative Log Expression (RLE) boxplots.

Classes:
    SamplePlotsMixin - Mixin providing PCA, t-SNE, sample QC, and RLE plotting methods.

:Created: August 1, 2024
:Updated: August 22, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import List, Optional, Tuple, Union

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler

from .base import VisualizationError, adjust_text


class SamplePlotsMixin:
    """Mixin providing sample-level ordination and normalization QC plots."""

    def _build_sample_annotations(
        self,
        sample_names: List[str],
        targets: Optional[pd.DataFrame] = None,
    ) -> pd.DataFrame:
        """
        Infer per-sample condition labels for ordination and QC plots.

        Args:
            sample_names: Ordered list of sample column identifiers.
            targets: Optional metadata DataFrame mapping samples to conditions.

        Returns:
            DataFrame with ``Sample`` and ``Condition`` columns.
        """
        annotations = pd.DataFrame({"Sample": sample_names})
        annotations["Condition"] = annotations["Sample"].str.split(r"[_\-.]", n=1).str[0]

        if targets is None or targets.empty:
            return annotations

        target_df = targets.copy()
        sample_column = None
        for column in ("sample", "Sample", "samples", "sample_id"):
            if column in target_df.columns:
                sample_column = column
                break

        if sample_column and "condition" in target_df.columns:
            condition_map = dict(zip(target_df[sample_column], target_df["condition"]))
            mapped = annotations["Sample"].map(condition_map)
            annotations["Condition"] = mapped.fillna(annotations["Condition"])
        elif "condition" in target_df.columns and len(target_df) == len(annotations):
            annotations["Condition"] = target_df["condition"].astype(str).values

        return annotations

    def pca_plot(
        self,
        ncountdf: Union[str, pd.DataFrame],
        legends: bool = False,
        fontsize: int = 14,
        figsize: Tuple[int, int] = (12, 12),
        dpi: int = 300,
        color_palette: str = "colorblind",
        prefix: str = "",
    ) -> None:
        """
        Generate a 2D Principal Component Analysis (PCA) scatter plot from normalized counts.

        Args:
            ncountdf: Normalized count DataFrame or path to a count file.
            legends: Whether to display a condition legend beside the plot.
            fontsize: Base font size for axis labels.
            figsize: Figure width and height in inches.
            dpi: Rendering resolution in dots per inch.
            color_palette: Seaborn color palette name for condition groups.
            prefix: Optional filename prefix for the saved figure.
        """
        if self.logger:
            self.logger.info("Starting PCA plot.")

        output_file = self._plot_output_file("Sample_Plots", f"{prefix}PCA_plot.png")

        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate PCA plot and save to {output_file}")
            return

        ncountdf = self.load_data(ncountdf)
        if ncountdf is None:
            return

        if "Gene" in ncountdf.columns:
            ncountdf = ncountdf.set_index("Gene")

        ndf = ncountdf.T

        try:
            self._apply_publication_style()
            pca = PCA(n_components=2)
            pca_result = pca.fit_transform(StandardScaler().fit_transform(ndf))

            pca_df = pd.DataFrame(data=pca_result, columns=["PC1", "PC2"], index=ndf.index)
            pca_df = pca_df.join(self._build_sample_annotations(pca_df.index.tolist()).set_index("Sample"))

            explained_variance = pca.explained_variance_ratio_
            pc1_var = round(explained_variance[0] * 100, 2)
            pc2_var = round(explained_variance[1] * 100, 2)

            fig, ax = plt.subplots(figsize=figsize, dpi=dpi)

            unique_conditions = pca_df["Condition"].unique().tolist()
            palette = dict(
                zip(unique_conditions, sns.color_palette(color_palette, n_colors=len(unique_conditions)))
            )

            for sample, row in pca_df.iterrows():
                ax.scatter(
                    row["PC1"],
                    row["PC2"],
                    color=palette[row["Condition"]],
                    label=row["Condition"] if legends else sample,
                    s=110,
                    edgecolors="white",
                    linewidths=0.6,
                )

            if len(pca_df) <= 20:
                texts = [
                    ax.text(row["PC1"], row["PC2"], sample, fontsize=max(fontsize - 3, 8))
                    for sample, row in pca_df.iterrows()
                ]
                adjust_text(texts, arrowprops=dict(arrowstyle="-", color="#666666", lw=0.5))

            if legends:
                handles = [
                    Line2D(
                        [0],
                        [0],
                        marker="o",
                        color="w",
                        label=condition,
                        markerfacecolor=palette[condition],
                        markersize=8,
                    )
                    for condition in unique_conditions
                ]
                ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1, 0.5), title="Condition")

            ax.set_xlabel(f"Principal Component 1 ({pc1_var}%)", fontsize=fontsize)
            ax.set_ylabel(f"Principal Component 2 ({pc2_var}%)", fontsize=fontsize)
            ax.set_title("Principal Component Analysis", pad=16)
            self._style_axis(ax)

            self._save_figure(fig, output_file)
            if self.logger:
                self.logger.info(f"PCA plot saved to {output_file}")

        except Exception as exc:
            if self.logger:
                self.logger.error(f"Failed to perform PCA: {exc}")

    def plot_tsne(
        self,
        count_file: Union[str, pd.DataFrame],
        targets: Optional[pd.DataFrame] = None,
        prefix: str = "",
    ) -> None:
        """
        Generate a 2D t-SNE embedding plot of samples from log1p-transformed counts.

        Args:
            count_file: Normalized count DataFrame or file path.
            targets: Optional sample metadata DataFrame containing condition labels.
            prefix: Optional filename prefix for the saved figure.
        """
        if self.logger:
            self.logger.info("Starting t-SNE plot.")

        output_file = self._plot_output_file("Sample_Plots", f"{prefix}t-SNE_plot.png")

        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate t-SNE plot and save to {output_file}")
            return

        count_df = self.load_data(count_file)
        if count_df is None:
            return

        if "Gene" in count_df.columns:
            count_df = count_df.set_index("Gene")

        try:
            self._apply_publication_style()
            normalized_counts = np.log1p(count_df)
            sample_count = normalized_counts.shape[1]
            if sample_count < 3:
                raise VisualizationError("t-SNE requires at least three samples.")

            perplexity = max(2, min(30, sample_count - 1))
            if perplexity >= sample_count:
                perplexity = sample_count - 1
            tsne = TSNE(n_components=2, random_state=42, perplexity=perplexity)
            tsne_results = tsne.fit_transform(normalized_counts.T)

            tsne_df = pd.DataFrame(tsne_results, columns=["t-SNE1", "t-SNE2"])
            tsne_df["Sample"] = count_df.columns

            annotations = self._build_sample_annotations(tsne_df["Sample"].tolist(), targets)
            tsne_df = tsne_df.merge(annotations, on="Sample", how="left", suffixes=("", "_ann"))
            if "Condition_ann" in tsne_df.columns:
                tsne_df["Condition"] = tsne_df["Condition_ann"]
                tsne_df = tsne_df.drop(columns=["Condition_ann"])

            fig, ax = plt.subplots(figsize=(8, 6), dpi=300)
            sns.scatterplot(
                x="t-SNE1",
                y="t-SNE2",
                hue="Condition",
                style="Condition",
                data=tsne_df,
                palette="colorblind",
                s=120,
                ax=ax,
            )
            if len(tsne_df) <= 20:
                texts = [ax.text(row["t-SNE1"], row["t-SNE2"], row["Sample"], fontsize=8) for _, row in tsne_df.iterrows()]
                adjust_text(texts, arrowprops=dict(arrowstyle="-", color="#666666", lw=0.5))
            ax.legend(bbox_to_anchor=(1.02, 1), loc="upper left", title="Condition")
            ax.set_title("t-SNE of Samples", pad=16)
            self._style_axis(ax)

            self._save_figure(fig, output_file)
            if self.logger:
                self.logger.info(f"t-SNE plot saved to {output_file}")

        except Exception as exc:
            if self.logger:
                self.logger.error(f"Error in t-SNE plot: {exc}")

    def plot_sample_qc(self, count_file: Union[str, pd.DataFrame], prefix: str = "") -> Optional[str]:
        """
        Create a compact three-panel PCA, correlation, and library-size QC figure.

        Args:
            count_file: Normalized count DataFrame or file path.
            prefix: Optional filename prefix for the saved figure.

        Returns:
            Output PNG path when created, otherwise None.
        """
        output_file = self._plot_output_file("Sample_Plots", f"{prefix}sample_qc.png")
        if self.dryrun:
            self.logger.info("DRY RUN: Would generate sample QC panel at %s", output_file)
            return None

        counts = self.load_data(count_file)
        if counts is None:
            return None
        identifier = self._identifier_column(counts)
        if identifier:
            counts = counts.set_index(identifier)
        counts = counts.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").fillna(0)
        if counts.shape[0] < 2 or counts.shape[1] < 2:
            return None

        try:
            self._apply_publication_style()
            transformed = np.log2(counts.clip(lower=0) + 1)
            pca = PCA(n_components=2)
            coords = pca.fit_transform(StandardScaler().fit_transform(transformed.T))
            annotations = self._build_sample_annotations(counts.columns.tolist()).set_index("Sample")
            conditions = annotations.reindex(counts.columns).get("Condition", pd.Series("Sample", index=counts.columns))
            condition_order = list(dict.fromkeys(conditions.fillna("Sample").astype(str)))
            palette = dict(zip(condition_order, self.condition_colors))

            fig, axes = plt.subplots(1, 3, figsize=(13, 4.2), dpi=300, gridspec_kw={"wspace": 0.42})
            explained = pca.explained_variance_ratio_ * 100
            for index, sample in enumerate(counts.columns):
                condition = str(conditions.loc[sample]) if pd.notna(conditions.loc[sample]) else "Sample"
                axes[0].scatter(
                    coords[index, 0],
                    coords[index, 1],
                    color=palette.get(condition, self.condition_colors[0]),
                    s=56,
                    edgecolor="white",
                )
            axes[0].set_xlabel(f"PC1 ({explained[0]:.1f}%)")
            axes[0].set_ylabel(f"PC2 ({explained[1]:.1f}%)")
            axes[0].set_title("PCA", pad=10)
            self._style_axis(axes[0])

            correlation = transformed.corr()
            sns.heatmap(
                correlation,
                cmap="RdBu_r",
                center=0,
                vmin=-1,
                vmax=1,
                square=True,
                linewidths=0.3,
                linecolor="white",
                cbar_kws={"label": "Pearson r", "shrink": 0.75},
                ax=axes[1],
            )
            axes[1].set_title("Sample correlation", pad=10)
            axes[1].set_xticklabels(axes[1].get_xticklabels(), rotation=45, ha="right", fontsize=7)
            axes[1].set_yticklabels(axes[1].get_yticklabels(), fontsize=7)

            library_sizes = counts.sum(axis=0).sort_values()
            axes[2].barh(np.arange(len(library_sizes)), library_sizes / 1_000_000, color="#56B4E9", edgecolor="white")
            axes[2].set_yticks(np.arange(len(library_sizes)))
            axes[2].set_yticklabels(library_sizes.index, fontsize=7)
            axes[2].set_xlabel("Normalized count total (millions)")
            axes[2].set_title("Library-size check", pad=10)
            axes[2].grid(axis="x", alpha=0.3)
            self._style_axis(axes[2])

            fig.subplots_adjust(left=0.06, right=0.98, bottom=0.2, top=0.88, wspace=0.42)
            self._save_figure(fig, output_file, tight_layout=False)
            return output_file
        except Exception as exc:
            self.logger.warning("Could not generate sample QC panel: %s", exc)
            return None

    def plot_rle(self, count_file: Union[str, pd.DataFrame], prefix: str = "") -> Optional[str]:
        """
        Plot Relative Log Expression (RLE) boxplots to diagnose sample-wise normalization bias.

        Args:
            count_file: Normalized count DataFrame or file path.
            prefix: Optional filename prefix for the saved figure.

        Returns:
            Output PNG path when created, otherwise None.
        """
        output_file = self._plot_output_file("Sample_Plots", f"{prefix}rle.png")
        if self.dryrun:
            self.logger.info("DRY RUN: Would generate RLE plot at %s", output_file)
            return None
        counts = self.load_data(count_file)
        if counts is None:
            return None
        identifier = self._identifier_column(counts)
        if identifier:
            counts = counts.set_index(identifier)
        counts = counts.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").fillna(0)
        if counts.shape[1] < 2:
            return None
        try:
            self._apply_publication_style()
            log_counts = np.log2(counts.clip(lower=0) + 1)
            rle = log_counts.sub(log_counts.median(axis=1), axis=0)
            fig_width = min(16, max(7, counts.shape[1] * 0.5))
            fig, ax = plt.subplots(figsize=(fig_width, 4.2), dpi=300)
            ax.boxplot(
                [rle[column].dropna().values for column in rle.columns],
                tick_labels=rle.columns,
                showfliers=False,
                medianprops={"color": "#CC3311", "linewidth": 1.1},
            )
            ax.axhline(0, color="#555555", linewidth=0.8, linestyle="--")
            ax.set_ylabel("Relative log expression")
            ax.set_title("Normalization diagnostic", pad=10)
            ax.tick_params(axis="x", rotation=45, labelsize=7)
            self._style_axis(ax)
            self._save_figure(fig, output_file)
            return output_file
        except Exception as exc:
            self.logger.warning("Could not generate RLE plot: %s", exc)
            return None


__all__ = ["SamplePlotsMixin"]

__author__ = "Naveen Duhan"
