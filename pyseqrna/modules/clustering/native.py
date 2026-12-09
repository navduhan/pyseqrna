#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Native Sample Similarity Clustering Module

This module implements sample similarity clustering from a gene expression count matrix in Python.
It supports hierarchical and KMeans clustering algorithms, automatically computes sample-sample
correlation matrices, and generates cluster assignments, dendrograms, and clustered heatmaps.

Features:
    - Sample-level clustering using hierarchical clustering (via correlation) or KMeans
    - Automated sample-sample Pearson correlation matrix calculation and output
    - Comprehensive count matrix preprocessing (variance-filtering, log2-transformation, scaling)
    - Generates high-resolution sample dendrogram tree plots
    - Generates clustered expression heatmaps (using Seaborn clustermap)
    - Fully supports dry-run checking and parallel logging

Configuration:
    Configured via parameters passed to the constructor (such as matrix_file, out_dir,
    gene_column, logger, dryrun) and run method arguments.

Dependencies:
    - numpy
    - pandas
    - matplotlib
    - seaborn
    - scipy (cluster.hierarchy, spatial.distance)
    - scikit-learn (KMeans, StandardScaler)
    - pyseqrna.modules.clustering.base (BaseClustering, ClusteringError)

Classes / Functions / Exceptions:
    - ClusteringAnalyzer: Cluster samples from a gene expression count matrix.

:Created: May 20, 2021
:Updated: April 5, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from typing import Any, Dict, Optional, cast

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage
from scipy.spatial.distance import pdist
from sklearn.cluster import KMeans
from sklearn.preprocessing import StandardScaler

from .base import BaseClustering, ClusteringError
from ...utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style


class ClusteringAnalyzer(BaseClustering):
    """Cluster samples from a gene expression count matrix."""

    def __init__(
        self,
        matrix_file: str,
        out_dir: str = ".",
        gene_column: str = "Gene",
        logger: Optional[Any] = None,
        dryrun: bool = False,
        dry_run_manager: Optional[Any] = None,
    ) -> None:
        """Initialize the sample similarity clustering analyzer."""
        super().__init__(
            matrix_file=matrix_file,
            out_dir=out_dir,
            logger=logger,
            dryrun=dryrun,
            dry_run_manager=dry_run_manager,
        )
        self.gene_column = gene_column

    def load_matrix(self) -> pd.DataFrame:
        """Load expression matrix from Excel/CSV/TSV/TXT."""
        path = Path(self.matrix_file)
        if not path.exists():
            raise ClusteringError(f"Expression matrix not found: {path}")

        suffix = path.suffix.lower()
        try:
            if suffix in {".xlsx", ".xls"}:
                df = pd.read_excel(path)
            elif suffix == ".csv":
                df = pd.read_csv(path)
            elif suffix in {".tsv", ".txt"}:
                df = pd.read_csv(path, sep="\t")
            else:
                raise ClusteringError(f"Unsupported expression matrix format: {suffix}")
        except ClusteringError:
            raise
        except Exception as exc:
            raise ClusteringError(f"Failed to read expression matrix {path}: {exc}") from exc

        if df.empty:
            raise ClusteringError(f"Expression matrix is empty: {path}")

        if self.gene_column not in df.columns:
            raise ClusteringError(f"Gene column '{self.gene_column}' not found in expression matrix")

        raw_genes = df[self.gene_column].tolist()
        cleaned_genes = ["" if pd.isna(val) else str(val).strip() for val in raw_genes]
        keep_rows = [idx for idx, val in enumerate(cleaned_genes) if val]
        if not keep_rows:
            raise ClusteringError(f"No valid gene rows found in expression matrix: {path}")
        df = df.iloc[keep_rows].reset_index(drop=True)
        df[self.gene_column] = [cleaned_genes[idx] for idx in keep_rows]

        self._log(
            "info",
            "Loaded expression matrix for sample clustering: %d genes, %d samples",
            df.shape[0],
            df.shape[1] - 1,
        )
        return df

    def prepare_matrix(
        self,
        df: pd.DataFrame,
        top_variable: Optional[int] = None,
        min_mean: float = 0.0,
        log_transform: bool = True,
        scale: str = "row",
    ) -> pd.DataFrame:
        """Prepare numeric expression matrix for clustering."""
        indexed = df.set_index(self.gene_column)
        if indexed.shape[1] == 0:
            raise ClusteringError("No sample columns found in expression matrix")

        numeric_df = indexed.apply(pd.to_numeric, errors="coerce").dropna(how="all")
        if numeric_df.empty:
            raise ClusteringError("No genes left after filtering")

        values = numeric_df.to_numpy(dtype=float)
        values = np.where(np.isfinite(values), values, 0.0)
        gene_index = numeric_df.index
        sample_cols = numeric_df.columns

        if min_mean > 0:
            keep_mask = values.mean(axis=1) >= min_mean
            values = values[keep_mask]
            gene_index = gene_index[keep_mask]

        if values.shape[0] == 0:
            raise ClusteringError("No genes left after filtering")

        if log_transform:
            values = np.log2(np.clip(values, a_min=0.0, a_max=None) + 1.0)

        if top_variable and 0 < top_variable < values.shape[0]:
            ddof = 1 if values.shape[1] > 1 else 0
            row_vars = np.nan_to_num(values.var(axis=1, ddof=ddof), nan=0.0)
            top_indices = np.argsort(-row_vars, kind="mergesort")[:top_variable]
            values = values[top_indices]
            gene_index = gene_index[top_indices]

        if values.shape[0] == 0:
            raise ClusteringError("No genes left after filtering")

        if scale == "row":
            if values.shape[1] <= 1:
                values = np.zeros_like(values, dtype=float)
            else:
                row_mean = values.mean(axis=1, keepdims=True)
                row_std = values.std(axis=1, ddof=1, keepdims=True)
                safe_std = np.where(row_std > 1e-12, row_std, 1.0)
                values = np.where(row_std > 1e-12, (values - row_mean) / safe_std, 0.0)
        elif scale == "column":
            values = StandardScaler().fit_transform(values)
            values = np.nan_to_num(values, nan=0.0, posinf=0.0, neginf=0.0)
        elif scale != "none":
            raise ClusteringError(f"Unsupported scale mode: {scale}")

        expression = pd.DataFrame(values, index=gene_index, columns=sample_cols)
        self._log(
            "info",
            "Prepared clustering matrix: %d genes, %d samples",
            expression.shape[0],
            expression.shape[1],
        )
        return expression

    def run(
        self,
        cluster_target: str = "samples",
        method: str = "hierarchical",
        n_clusters: int = 6,
        metric: str = "euclidean",
        linkage_method: str = "average",
        top_variable: Optional[int] = 1000,
        min_mean: float = 0.0,
        log_transform: bool = True,
        scale: str = "row",
        heatmap: bool = True,
        color_map: str = "vlag",
        prefix: str = "clustering",
    ) -> Dict[str, Any]:
        """Run sample clustering and write cluster/dendrogram outputs."""
        if cluster_target not in {"genes", "samples", "both"}:
            raise ClusteringError(f"Unsupported cluster_target: {cluster_target}")

        if self.dryrun:
            outputs = self._expected_outputs(cluster_target, heatmap, prefix)
            for output in outputs.values():
                self._log("info", "DRYRUN: Would create clustering output: %s", output)
            return {"outputs": outputs}

        df = self.load_matrix()
        matrix = self.prepare_matrix(
            df,
            top_variable=top_variable,
            min_mean=min_mean,
            log_transform=log_transform,
            scale=scale,
        )

        outputs: Dict[str, str] = {}
        if cluster_target in {"genes", "both"}:
            outputs["gene_clusters"] = self._cluster_axis(
                matrix,
                axis="genes",
                method=method,
                n_clusters=n_clusters,
                metric=metric,
                linkage_method=linkage_method,
                prefix=prefix,
            )
        if cluster_target in {"samples", "both"}:
            outputs["sample_clusters"] = self._cluster_axis(
                matrix,
                axis="samples",
                method=method,
                n_clusters=min(n_clusters, matrix.shape[1]),
                metric=metric,
                linkage_method=linkage_method,
                prefix=prefix,
            )
            outputs["sample_correlation"] = self._save_sample_correlation(matrix, prefix)
        if heatmap:
            outputs["heatmap"] = self._plot_heatmap(
                matrix,
                row_cluster=cluster_target in {"genes", "both"},
                col_cluster=cluster_target in {"samples", "both"},
                color_map=color_map,
                prefix=prefix,
            )

        return {"matrix_shape": matrix.shape, "outputs": outputs}

    def _cluster_axis(
        self,
        matrix: pd.DataFrame,
        axis: str,
        method: str,
        n_clusters: int,
        metric: str,
        linkage_method: str,
        prefix: str,
    ) -> str:
        """Cluster rows or columns and save assignments."""
        if axis == "genes":
            data = matrix.to_numpy(dtype=float)
            labels = matrix.index.astype(str).tolist()
            label_column = "Gene"
        else:
            data = matrix.T.to_numpy(dtype=float)
            labels = matrix.columns.astype(str).tolist()
            label_column = "Sample"

        if not labels:
            raise ClusteringError(f"Cannot cluster empty {axis} axis")

        n_clusters = max(1, min(n_clusters, len(labels)))
        if method == "hierarchical":
            if len(labels) == 1:
                clusters = np.array([1], dtype=int)
            else:
                if axis == "samples" and metric in {"euclidean", "correlation", "pearson"}:
                    corr_arr = matrix.corr().fillna(0.0).to_numpy(dtype=float, copy=True)
                    dist_matrix = np.clip(1.0 - corr_arr, 0.0, 2.0)
                    np.fill_diagonal(dist_matrix, 0.0)
                    distances = dist_matrix[np.triu_indices(len(labels), k=1)]
                else:
                    distances = pdist(data, metric=cast(Any, metric))
                distances = np.nan_to_num(distances, nan=1.0, posinf=1.0, neginf=0.0)
                linkage_matrix = linkage(distances, method=linkage_method)
                clusters = fcluster(linkage_matrix, t=n_clusters, criterion="maxclust")
                self._plot_dendrogram(linkage_matrix, labels, axis, prefix)
        elif method == "kmeans":
            if len(labels) == 1:
                clusters = np.array([1], dtype=int)
            else:
                model = KMeans(n_clusters=n_clusters, random_state=42, n_init=cast(Any, 20))
                clusters = model.fit_predict(data) + 1
        else:
            raise ClusteringError(f"Unsupported clustering method: {method}")

        output_file = self.out_dir / f"{prefix}_{axis}_clusters.tsv"
        pd.DataFrame({label_column: labels, "Cluster": clusters}).to_csv(output_file, sep="\t", index=False)
        self._log("info", "Saved %s cluster assignments to: %s", axis, output_file)
        return str(output_file)

    def _plot_dendrogram(self, linkage_matrix: np.ndarray, labels: list[str], axis: str, prefix: str) -> str:
        """Create dendrogram/tree plot for hierarchical clustering."""
        output_file = self.out_dir / f"{prefix}_{axis}_dendrogram.png"
        label_count = len(labels)
        width = min(max(9.5, label_count * 0.42), 24.0) if axis == "samples" else min(max(10.0, label_count * 0.25), 40.0)
        height = 5.6 if axis == "samples" else min(max(8.0, label_count * 0.04), 40.0)
        with plt.rc_context(
            {
                **SCIENTIFIC_PUBLICATION_RC,
                "font.size": 10.5,
                "axes.labelsize": 11.5,
                "axes.labelweight": "bold",
                "axes.titlesize": 13,
                "axes.titleweight": "bold",
                "xtick.labelsize": 10,
                "ytick.labelsize": 10,
            }
        ):
            fig, ax = plt.subplots(figsize=(width, height), dpi=300)
            try:
                dendrogram(
                    linkage_matrix,
                    labels=labels if label_count <= 150 else None,
                    leaf_rotation=45 if axis == "samples" else 0,
                    leaf_font_size=10 if axis == "samples" else 8,
                    ax=ax,
                    color_threshold=None,
                )
                if axis == "samples":
                    for lbl in ax.get_xticklabels():
                        lbl.set_horizontalalignment("right")
                ax.set_title(
                    "Sample similarity dendrogram" if axis == "samples" else f"{axis.capitalize()} clustering dendrogram",
                    pad=14,
                )
                ax.set_ylabel("Correlation distance" if axis == "samples" else "Distance")
                apply_scientific_axis_style(ax)
                fig.tight_layout()
                fig.savefig(output_file, dpi=300, bbox_inches="tight")
                fig.savefig(output_file.with_suffix(".pdf"), bbox_inches="tight")
            finally:
                plt.close(fig)
        self._log("info", "Saved %s dendrogram to: %s", axis, output_file)
        return str(output_file)

    def _save_sample_correlation(self, matrix: pd.DataFrame, prefix: str) -> str:
        """Save the sample correlation matrix used for sample clustering."""
        output_file = self.out_dir / f"{prefix}_sample_correlation.tsv"
        corr_arr = matrix.corr().fillna(0.0).to_numpy(dtype=float, copy=True)
        if corr_arr.size > 0:
            np.fill_diagonal(corr_arr, 1.0)
        corr_df = pd.DataFrame(corr_arr, index=matrix.columns, columns=matrix.columns)
        corr_df.to_csv(output_file, sep="\t")
        self._log("info", "Saved sample correlation matrix to: %s", output_file)
        return str(output_file)

    def _plot_heatmap(
        self,
        matrix: pd.DataFrame,
        row_cluster: bool,
        col_cluster: bool,
        color_map: str,
        prefix: str,
    ) -> str:
        """Create clustered heatmap with right-aligned colorbar avoiding dendrogram overlap."""
        output_file = self.out_dir / f"{prefix}_cluster_heatmap.png"
        height = min(max(7.6, matrix.shape[0] * 0.012), 12.5)
        width = min(max(8.8, matrix.shape[1] * 0.56), 24.0)
        effective_row_cluster = bool(row_cluster and matrix.shape[0] >= 2)
        effective_col_cluster = bool(col_cluster and matrix.shape[1] >= 2)
        with plt.rc_context(
            {
                **SCIENTIFIC_PUBLICATION_RC,
                "font.size": 10,
                "axes.labelsize": 11,
                "axes.labelweight": "bold",
                "axes.titlesize": 13,
                "axes.titleweight": "bold",
                "xtick.labelsize": 9.5,
                "ytick.labelsize": 8.5,
            }
        ):
            grid = sns.clustermap(
                matrix,
                row_cluster=effective_row_cluster,
                col_cluster=effective_col_cluster,
                cmap=color_map,
                center=0,
                figsize=(width, height),
                xticklabels=True,
                yticklabels=matrix.shape[0] <= 120,
                dendrogram_ratio=(0.12, 0.11),
                cbar_pos=(1.02, 0.26, 0.024, 0.44),
                cbar_kws={"label": "Scaled expression (Z-score)"},
            )
            try:
                grid.ax_heatmap.set_xlabel("Sample")
                grid.ax_heatmap.set_ylabel("Genes")
                grid.ax_heatmap.tick_params(axis="x", labelrotation=45)
                for label in grid.ax_heatmap.get_xticklabels():
                    label.set_horizontalalignment("right")
                grid.fig.suptitle("Sample similarity clustering", fontsize=14, fontweight="bold", y=1.02)
                grid.savefig(output_file, dpi=300, bbox_inches="tight")
                grid.savefig(output_file.with_suffix(".pdf"), bbox_inches="tight")
            finally:
                plt.close(grid.fig)
        self._log("info", "Saved clustering heatmap to: %s", output_file)
        return str(output_file)

    def _expected_outputs(self, cluster_target: str, heatmap: bool, prefix: str) -> Dict[str, str]:
        """Return expected output paths for dry-run mode."""
        outputs: Dict[str, str] = {}
        if cluster_target in {"genes", "both"}:
            outputs["gene_clusters"] = str(self.out_dir / f"{prefix}_genes_clusters.tsv")
        if cluster_target in {"samples", "both"}:
            outputs["sample_clusters"] = str(self.out_dir / f"{prefix}_samples_clusters.tsv")
            outputs["sample_correlation"] = str(self.out_dir / f"{prefix}_sample_correlation.tsv")
        if heatmap:
            outputs["heatmap"] = str(self.out_dir / f"{prefix}_cluster_heatmap.png")
        return outputs


__author__ = "Naveen Duhan"
