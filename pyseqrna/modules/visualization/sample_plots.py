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

from typing import TYPE_CHECKING, List, Optional, Tuple, Union

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import seaborn as sns
from sklearn.decomposition import PCA
from sklearn.manifold import TSNE
from sklearn.preprocessing import StandardScaler

from .base import adjust_text

if TYPE_CHECKING:
    from .base import BaseVisualizer

    _MixinBase = BaseVisualizer
else:
    _MixinBase = object


class SamplePlotsMixin(_MixinBase):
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
        str_samples = [str(s) for s in sample_names]
        annotations = pd.DataFrame({"Sample": str_samples})
        annotations["Condition"] = annotations["Sample"].str.split(r"[_\-.]", n=1).str[0]

        if targets is None or targets.empty:
            return annotations

        target_df = targets.copy()
        sample_column: Optional[str] = None
        for column in ("sample", "Sample", "samples", "sample_id"):
            if column in target_df.columns:
                sample_column = column
                break

        if sample_column and "condition" in target_df.columns:
            condition_map = {
                str(k): str(v) for k, v in zip(target_df[sample_column], target_df["condition"]) if pd.notna(k) and pd.notna(v)
            }
            mapped = annotations["Sample"].map(lambda s: condition_map.get(str(s)))
            annotations["Condition"] = mapped.fillna(annotations["Condition"]).astype(str)
        elif "condition" in target_df.columns and len(target_df) == len(annotations):
            annotations["Condition"] = target_df["condition"].astype(str).to_numpy()

        return annotations

    def pca_plot(
        self,
        ncountdf: Union[str, pd.DataFrame],
        legends: bool = False,
        fontsize: int = 11,
        figsize: Tuple[float, float] = (8.2, 6.4),
        dpi: int = 300,
        color_palette: str = "colorblind",
        prefix: str = "",
        targets: Optional[pd.DataFrame] = None,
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

        loaded_df = self.load_data(ncountdf)
        if loaded_df is None:
            return

        identifier = self._identifier_column(loaded_df)
        if identifier:
            loaded_df = loaded_df.set_index(identifier)

        numeric_df = loaded_df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").dropna(axis=0, how="all")
        if numeric_df.shape[1] < 2 or numeric_df.shape[0] < 1:
            if self.logger:
                self.logger.warning("PCA requires at least 2 samples and 1 expressed feature; skipping PCA plot.")
            return

        values = numeric_df.to_numpy(dtype=float)
        values = np.where(np.isfinite(values), values, 0.0)
        ndf_values = values.T
        sample_names = [str(col) for col in numeric_df.columns]

        fig = None
        try:
            self._apply_publication_style()
            n_comp = min(2, ndf_values.shape[0], ndf_values.shape[1])
            pca = PCA(n_components=n_comp)
            scaled = StandardScaler().fit_transform(ndf_values)
            scaled = np.nan_to_num(scaled, nan=0.0, posinf=0.0, neginf=0.0)
            raw_coords = pca.fit_transform(scaled)
            if n_comp == 1:
                pca_result = np.column_stack([raw_coords[:, 0], np.zeros(raw_coords.shape[0], dtype=float)])
                pc1_var = round(float(pca.explained_variance_ratio_[0]) * 100.0, 2)
                pc2_var = 0.0
            else:
                pca_result = raw_coords[:, :2]
                explained_variance = pca.explained_variance_ratio_
                pc1_var = round(float(explained_variance[0]) * 100.0, 2)
                pc2_var = round(float(explained_variance[1]) * 100.0, 2)

            pca_df = pd.DataFrame(data=pca_result, columns=["PC1", "PC2"], index=pd.Index(sample_names))
            ann_df = (
                self._build_sample_annotations(sample_names, targets=targets)
                .drop_duplicates(subset=["Sample"])
                .set_index("Sample")
            )
            pca_df["Condition"] = ann_df["Condition"].reindex(pca_df.index).fillna("Sample").astype(str)

            fig, ax = plt.subplots(figsize=figsize, dpi=dpi)

            pca_conditions = [str(c) for c in pca_df["Condition"].tolist()]
            unique_conditions = list(dict.fromkeys(pca_conditions))
            palette = dict(zip(unique_conditions, sns.color_palette(color_palette, n_colors=max(1, len(unique_conditions)))))
            markers = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h"]
            marker_map = {cond: markers[idx % len(markers)] for idx, cond in enumerate(unique_conditions)}

            pc1_coords = [float(x) for x in pca_result[:, 0].tolist()]
            pc2_coords = [float(y) for y in pca_result[:, 1].tolist()]

            for sample, x_val, y_val, cond_name in zip(sample_names, pc1_coords, pc2_coords, pca_conditions):
                ax.scatter(
                    x_val,
                    y_val,
                    color=palette[cond_name],
                    marker=marker_map[cond_name],
                    label=cond_name if legends else sample,
                    s=95,
                    edgecolors="white",
                    linewidths=0.7,
                )

            if len(sample_names) <= 24:
                texts = [
                    ax.text(x_val, y_val, sample, fontsize=max(fontsize - 2, 8.5))
                    for sample, x_val, y_val in zip(sample_names, pc1_coords, pc2_coords)
                ]
                adjust_text(texts, arrowprops=dict(arrowstyle="-", color="#666666", lw=0.5))

            if legends:
                handles = [
                    Line2D(
                        [0],
                        [0],
                        marker=marker_map[condition],
                        color="w",
                        label=condition,
                        markerfacecolor=palette[condition],
                        markersize=8,
                    )
                    for condition in unique_conditions
                ]
                ax.legend(
                    handles=handles,
                    loc="center left",
                    bbox_to_anchor=(1.02, 0.5),
                    title="Condition",
                    frameon=False,
                    fontsize=9.5,
                    title_fontsize=10,
                )

            ax.set_xlabel(f"Principal component 1 ({pc1_var}%)", fontsize=fontsize, fontweight="bold")
            ax.set_ylabel(f"Principal component 2 ({pc2_var}%)", fontsize=fontsize, fontweight="bold")
            ax.set_title("Principal component analysis", fontsize=13, fontweight="bold", pad=14)
            self._style_axis(ax)

            self._save_figure(fig, output_file)
            fig = None
            if self.logger:
                self.logger.info(f"PCA plot saved to {output_file}")

        except Exception as exc:
            if fig is not None:
                plt.close(fig)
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

        identifier = self._identifier_column(count_df)
        if identifier:
            count_df = count_df.set_index(identifier)

        numeric_df = count_df.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").dropna(axis=0, how="all")
        sample_count = numeric_df.shape[1]
        if sample_count < 3 or numeric_df.shape[0] < 1:
            if self.logger:
                self.logger.warning("t-SNE requires at least three samples and one feature; skipping t-SNE plot.")
            return

        fig = None
        try:
            self._apply_publication_style()
            values = numeric_df.to_numpy(dtype=float)
            values = np.where(np.isfinite(values), values, 0.0)
            normalized_counts = np.log1p(np.clip(values, a_min=0.0, a_max=None))

            perplexity = float(max(1, min(30, sample_count - 1)))
            tsne = TSNE(n_components=2, random_state=42, perplexity=perplexity)
            tsne_results = tsne.fit_transform(normalized_counts.T)

            sample_names = [str(c) for c in numeric_df.columns]
            tsne_df = pd.DataFrame(tsne_results, columns=["t-SNE1", "t-SNE2"])
            tsne_df["Sample"] = sample_names

            annotations = self._build_sample_annotations(sample_names, targets).drop_duplicates(subset=["Sample"])
            tsne_df = tsne_df.merge(annotations, on="Sample", how="left", suffixes=("", "_ann"))
            if "Condition_ann" in tsne_df.columns:
                tsne_df["Condition"] = tsne_df["Condition_ann"]
                tsne_df = tsne_df.drop(columns=["Condition_ann"])
            tsne_df["Condition"] = tsne_df["Condition"].fillna("Sample").astype(str)

            fig, ax = plt.subplots(figsize=(8.2, 6.4), dpi=300)
            sns.scatterplot(
                x="t-SNE1",
                y="t-SNE2",
                hue="Condition",
                style="Condition",
                data=tsne_df,
                palette="colorblind",
                s=105,
                ax=ax,
            )
            if len(sample_names) <= 24:
                tsne_x = [float(x) for x in tsne_results[:, 0].tolist()]
                tsne_y = [float(y) for y in tsne_results[:, 1].tolist()]
                texts = [
                    ax.text(x_val, y_val, sample, fontsize=8.5) for sample, x_val, y_val in zip(sample_names, tsne_x, tsne_y)
                ]
                adjust_text(texts, arrowprops=dict(arrowstyle="-", color="#666666", lw=0.5))
            ax.legend(
                bbox_to_anchor=(1.02, 0.5),
                loc="center left",
                title="Condition",
                frameon=False,
                fontsize=9.5,
                title_fontsize=10,
            )
            ax.set_xlabel("t-SNE 1", fontsize=11, fontweight="bold")
            ax.set_ylabel("t-SNE 2", fontsize=11, fontweight="bold")
            ax.set_title("t-SNE of samples", fontsize=13, fontweight="bold", pad=14)
            self._style_axis(ax)

            self._save_figure(fig, output_file)
            fig = None
            if self.logger:
                self.logger.info(f"t-SNE plot saved to {output_file}")

        except Exception as exc:
            if fig is not None:
                plt.close(fig)
            if self.logger:
                self.logger.error(f"Error in t-SNE plot: {exc}")

    def plot_sample_qc(
        self,
        count_file: Union[str, pd.DataFrame],
        prefix: str = "",
        targets: Optional[pd.DataFrame] = None,
    ) -> Optional[str]:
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
        counts = counts.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").fillna(0.0)
        if counts.shape[0] < 2 or counts.shape[1] < 2:
            return None

        fig = None
        try:
            self._apply_publication_style()
            counts_arr = counts.to_numpy(dtype=float)
            counts_arr = np.where(np.isfinite(counts_arr), counts_arr, 0.0)
            counts = pd.DataFrame(counts_arr, index=counts.index, columns=[str(c) for c in counts.columns])

            transformed_arr = np.log2(np.clip(counts_arr, a_min=0.0, a_max=None) + 1.0)
            transformed = pd.DataFrame(transformed_arr, index=counts.index, columns=counts.columns)

            scaled_t = StandardScaler().fit_transform(transformed_arr.T)
            scaled_t = np.nan_to_num(scaled_t, nan=0.0, posinf=0.0, neginf=0.0)
            pca = PCA(n_components=2)
            coords = pca.fit_transform(scaled_t)

            sample_names = [str(c) for c in counts.columns]
            annotations = (
                self._build_sample_annotations(sample_names, targets=targets)
                .drop_duplicates(subset=["Sample"])
                .set_index("Sample")
            )
            conditions = annotations["Condition"].reindex(counts.columns).fillna("Sample").astype(str)
            condition_list = [str(val) for val in conditions.tolist()]
            condition_order = list(dict.fromkeys(condition_list))
            cb_colors = sns.color_palette("colorblind", n_colors=max(1, len(condition_order)))
            palette = {cond: cb_colors[idx] for idx, cond in enumerate(condition_order)}
            markers = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h"]
            marker_map = {cond: markers[idx % len(markers)] for idx, cond in enumerate(condition_order)}

            fig, axes = plt.subplots(1, 3, figsize=(15.2, 5.0), dpi=300, gridspec_kw={"wspace": 0.42})
            explained = pca.explained_variance_ratio_ * 100.0
            for index, condition in enumerate(condition_list):
                axes[0].scatter(
                    float(coords[index, 0]),
                    float(coords[index, 1]),
                    color=palette.get(condition, self.condition_colors[0]),
                    marker=marker_map.get(condition, "o"),
                    s=64,
                    edgecolor="white",
                    linewidth=0.6,
                )
            if len(condition_order) <= 12:
                n_leg_cols = min(5, max(1, len(condition_order)))
                n_leg_rows = (len(condition_order) + n_leg_cols - 1) // n_leg_cols
                pca_handles = [
                    Line2D(
                        [0],
                        [0],
                        marker=marker_map[cond],
                        color="w",
                        label=cond,
                        markerfacecolor=palette[cond],
                        markersize=6.5,
                    )
                    for cond in condition_order
                ]
                axes[0].legend(
                    handles=pca_handles,
                    ncol=n_leg_cols,
                    loc="lower center",
                    bbox_to_anchor=(0.5, 1.01),
                    frameon=False,
                    fontsize=7.5,
                    columnspacing=0.8,
                    handletextpad=0.25,
                )
                pca_title_pad = 12 + 15 * n_leg_rows
            else:
                pca_title_pad = 12
            axes[0].set_xlabel(f"PC1 ({float(explained[0]):.1f}%)", fontsize=10.5, fontweight="bold")
            axes[0].set_ylabel(f"PC2 ({float(explained[1]):.1f}%)", fontsize=10.5, fontweight="bold")
            axes[0].set_title("PCA", fontsize=12, fontweight="bold", pad=pca_title_pad)
            self._style_axis(axes[0])

            corr_arr = transformed.corr().fillna(0.0).to_numpy(dtype=float, copy=True)
            np.fill_diagonal(corr_arr, 1.0)
            corr_min = float(np.nanmin(corr_arr)) if corr_arr.size else -1.0
            use_seq_corr = corr_min >= 0.45
            corr_vmin = max(0.45, float(np.floor(corr_min * 20.0) / 20.0) - 0.02) if use_seq_corr else -1.0
            correlation = pd.DataFrame(corr_arr, index=transformed.columns, columns=transformed.columns)
            show_all_ticks = len(sample_names) <= 24
            sns.heatmap(
                correlation,
                cmap="YlGnBu" if use_seq_corr else "RdBu_r",
                center=None if use_seq_corr else 0.0,
                vmin=corr_vmin,
                vmax=1.0,
                square=True,
                xticklabels=True if show_all_ticks else "auto",
                yticklabels=True if show_all_ticks else "auto",
                linewidths=0.3,
                linecolor="white",
                cbar_kws={"label": "Pearson r", "shrink": 0.78},
                ax=axes[1],
            )
            axes[1].set_title("Sample correlation", fontsize=12, fontweight="bold", pad=12)
            axes[1].set_xticklabels(axes[1].get_xticklabels(), rotation=45, ha="right", fontsize=7.5)
            axes[1].set_yticklabels(axes[1].get_yticklabels(), rotation=0, fontsize=7.5)

            col_totals = counts_arr.sum(axis=0)
            sort_idx = np.argsort(col_totals, kind="mergesort")
            sorted_totals = col_totals[sort_idx] / 1_000_000.0
            sorted_names = [sample_names[i] for i in sort_idx]
            axes[2].barh(np.arange(len(sorted_names)), sorted_totals, color="#56B4E9", edgecolor="white")
            axes[2].set_yticks(np.arange(len(sorted_names)))
            axes[2].set_yticklabels(sorted_names, fontsize=8)
            axes[2].set_xlabel("Normalized count total (millions)", fontsize=10.5, fontweight="bold")
            axes[2].set_title("Library-size check", fontsize=12, fontweight="bold", pad=12)
            axes[2].grid(axis="x", alpha=0.3)
            self._style_axis(axes[2])

            fig.subplots_adjust(left=0.06, right=0.98, bottom=0.2, top=0.84, wspace=0.42)
            self._save_figure(fig, output_file, tight_layout=False)
            fig = None
            return output_file
        except Exception as exc:
            if fig is not None:
                plt.close(fig)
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
        counts = counts.apply(pd.to_numeric, errors="coerce").dropna(axis=1, how="all").fillna(0.0)
        if counts.shape[0] < 1 or counts.shape[1] < 2:
            return None
        fig = None
        try:
            self._apply_publication_style()
            counts_arr = counts.to_numpy(dtype=float)
            counts_arr = np.where(np.isfinite(counts_arr), counts_arr, 0.0)
            log_counts = np.log2(np.clip(counts_arr, a_min=0.0, a_max=None) + 1.0)
            row_medians = np.median(log_counts, axis=1, keepdims=True)
            rle_arr = log_counts - row_medians
            sample_labels = [str(col) for col in counts.columns]
            fig_width = min(15.0, max(7.5, counts.shape[1] * 0.52))
            fig, ax = plt.subplots(figsize=(fig_width, 4.4), dpi=300)
            bp = ax.boxplot(
                [rle_arr[:, col_idx] for col_idx in range(rle_arr.shape[1])],
                tick_labels=sample_labels,
                widths=0.58,
                patch_artist=True,
                showfliers=False,
                medianprops={"color": "#D55E00", "linewidth": 1.4},
                boxprops={"facecolor": "#EBF3FA", "edgecolor": "#2B4C7E", "linewidth": 0.9},
                whiskerprops={"color": "#444444", "linewidth": 0.9},
                capprops={"color": "#444444", "linewidth": 0.9},
            )
            _ = bp
            ax.axhline(0, color="#555555", linewidth=0.9, linestyle="--")
            ax.set_xlabel("Sample", fontsize=11, fontweight="bold")
            ax.set_ylabel("Relative log expression (RLE)", fontsize=11, fontweight="bold")
            ax.set_title("Normalization diagnostic (RLE)", fontsize=12.5, fontweight="bold", pad=12)
            ax.set_xticklabels(sample_labels, rotation=45, ha="right", fontsize=8.5)
            self._style_axis(ax)
            self._save_figure(fig, output_file)
            fig = None
            return output_file
        except Exception as exc:
            if fig is not None:
                plt.close(fig)
            self.logger.warning("Could not generate RLE plot: %s", exc)
            return None


__all__ = ["SamplePlotsMixin"]

__author__ = "Naveen Duhan"
