#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Built-in PyCoexpression Clustering Tool

This module implements a native Python-based gene co-expression clustering algorithm that
groups genes with similar profiles across samples/conditions. It provides automatic selection
of the number of clusters (K), replicate collapsing, row Z-score normalization,
flat-profile filtering, vectorized outlier detection based on Pearson correlation and
Euclidean distance, and headless-safe profile plotting.

Features:
    - Layered parameter resolution: explicit ``run()`` overrides -> ``coexpression.ini`` -> built-in defaults
    - Automatic selection of the optimal cluster count (K) using K-Means and Silhouette scores
    - Row Z-score normalization and filtering of flat/non-responsive gene profiles
    - Flexible replicate collapsing based on prefix naming patterns
    - Vectorized outlier detection within clusters using Pearson correlation and Euclidean distance
    - Fast headless-safe ``LineCollection`` cluster profile plots with centroids
    - Exports detailed cluster membership TSV files and unclustered gene lists

Configuration:
    Configured via parameters passed to ``run()`` (tightness, k_values, outlier,
    cluster_size, replicates, preprocessing) with automatic fallback to ``coexpression.ini``.

Dependencies:
    - numpy
    - pandas
    - matplotlib
    - scikit-learn (KMeans, silhouette_score)
    - pyseqrna.modules.coexpression.base (BaseCoexpression, CoexpressionError)

Classes / Functions / Exceptions:
    - PyCoexpression: Built-in gene co-expression clustering using K-Means and Silhouette scores.

:Created: October 16, 2024
:Updated: November 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from collections import Counter
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Union, cast

from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.collections import LineCollection
from matplotlib.figure import Figure
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from sklearn.cluster import KMeans
from sklearn.metrics import silhouette_score

from .base import BaseCoexpression, CoexpressionError
from ...utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style


class PyCoexpression(BaseCoexpression):
    """Built-in gene co-expression clustering using K-Means and Silhouette scores."""

    DEFAULT_TIGHTNESS: float = 1.0
    DEFAULT_K_VALUES: str = "4"
    DEFAULT_OUTLIER: float = 3.0
    DEFAULT_CLUSTER_SIZE: int = 11
    DEFAULT_REPLICATES: bool = False
    DEFAULT_PREPROCESSING: bool = False

    def __init__(
        self,
        matrix_file: str,
        out_dir: str = ".",
        param_dir: Optional[str] = None,
        logger: Optional[Any] = None,
        dryrun: bool = False,
        dry_run_manager: Optional[Any] = None,
    ) -> None:
        """Initialize PyCoexpression and load defaults from ``coexpression.ini``."""
        super().__init__(
            matrix_file=matrix_file,
            out_dir=out_dir,
            param_dir=param_dir,
            logger=logger,
            dryrun=dryrun,
            dry_run_manager=dry_run_manager,
        )
        self.config = self.load_config("coexpression.ini")

    def _config_section(self) -> Dict[str, str]:
        """Return the ``[coexpression]`` section from loaded INI configuration, case-insensitively."""
        if not self.config:
            return {}
        for section_name, section_values in self.config.items():
            if section_name.strip().lower() == "coexpression":
                return {str(k).strip().lower(): str(v).strip() for k, v in section_values.items()}
        return {}

    @staticmethod
    def _parse_bool(value: Any, default: bool) -> bool:
        """Convert a boolean or INI string representation into a ``bool``."""
        if value is None:
            return default
        if isinstance(value, bool):
            return value
        if isinstance(value, (int, np.integer)):
            return bool(value)
        text = str(value).strip().lower()
        if text in {"1", "true", "yes", "y", "on"}:
            return True
        if text in {"0", "false", "no", "n", "off", "none", ""}:
            return False
        raise CoexpressionError(f"Invalid boolean value in co-expression settings: {value!r}")

    @staticmethod
    def _parse_float(value: Any, default: float, name: str) -> float:
        """Convert a numeric or INI string representation into a finite ``float``."""
        if value is None or str(value).strip() == "":
            return default
        try:
            parsed = float(value)
        except (TypeError, ValueError) as exc:
            raise CoexpressionError(f"Invalid float value for co-expression '{name}': {value!r}") from exc
        if not np.isfinite(parsed):
            raise CoexpressionError(f"Non-finite float value for co-expression '{name}': {value!r}")
        return parsed

    @staticmethod
    def _parse_int(value: Any, default: int, name: str) -> int:
        """Convert an integer or INI string representation into an ``int``."""
        if value is None or str(value).strip() == "":
            return default
        try:
            return int(float(str(value).strip()))
        except (TypeError, ValueError) as exc:
            raise CoexpressionError(f"Invalid integer value for co-expression '{name}': {value!r}") from exc

    @staticmethod
    def _parse_k_values(raw_k: Union[str, int, Sequence[int], None]) -> List[int]:
        """Parse single, list, comma/space-separated, or range ``k_values`` into unique integers >= 2."""
        if raw_k is None:
            return []
        if isinstance(raw_k, (int, np.integer)):
            return [int(raw_k)] if int(raw_k) >= 2 else []
        if isinstance(raw_k, (list, tuple, set)):
            parsed_seq: List[int] = []
            for item in raw_k:
                try:
                    val = int(item)
                    if val >= 2 and val not in parsed_seq:
                        parsed_seq.append(val)
                except (TypeError, ValueError):
                    continue
            return parsed_seq

        text = str(raw_k).strip()
        if not text or text.lower() == "none":
            return []

        k_list: List[int] = []
        for token in re.split(r"[\s,]+", text):
            if not token:
                continue
            range_match = re.match(r"^(\d+)-(\d+)$", token)
            if range_match:
                start_k = int(range_match.group(1))
                end_k = int(range_match.group(2))
                step = 1 if end_k >= start_k else -1
                for val in range(start_k, end_k + step, step):
                    if val >= 2 and val not in k_list:
                        k_list.append(val)
            elif token.isdigit():
                val = int(token)
                if val >= 2 and val not in k_list:
                    k_list.append(val)
        return k_list

    def _resolve_parameters(
        self,
        tightness: Optional[float],
        k_values: Optional[Union[str, int, Sequence[int]]],
        outlier: Optional[float],
        cluster_size: Optional[int],
        replicates: Optional[bool],
        preprocessing: Optional[bool],
    ) -> Dict[str, Any]:
        """Resolve effective co-expression parameters from explicit args, ``coexpression.ini``, and defaults."""
        ini = self._config_section()

        eff_tightness = (
            self._parse_float(tightness, self.DEFAULT_TIGHTNESS, "tightness")
            if tightness is not None
            else self._parse_float(ini.get("tightness"), self.DEFAULT_TIGHTNESS, "tightness")
        )
        eff_outlier = (
            self._parse_float(outlier, self.DEFAULT_OUTLIER, "outlier")
            if outlier is not None
            else self._parse_float(ini.get("outlier"), self.DEFAULT_OUTLIER, "outlier")
        )
        if eff_outlier < 0.0:
            raise CoexpressionError(f"Co-expression 'outlier' threshold must be >= 0, got {eff_outlier}")

        eff_cluster_size = (
            self._parse_int(cluster_size, self.DEFAULT_CLUSTER_SIZE, "cluster_size")
            if cluster_size is not None
            else self._parse_int(ini.get("cluster_size"), self.DEFAULT_CLUSTER_SIZE, "cluster_size")
        )
        if eff_cluster_size < 1:
            raise CoexpressionError(f"Co-expression 'cluster_size' must be >= 1, got {eff_cluster_size}")

        eff_replicates = (
            self._parse_bool(replicates, self.DEFAULT_REPLICATES)
            if replicates is not None
            else self._parse_bool(ini.get("replicates"), self.DEFAULT_REPLICATES)
        )
        eff_preprocessing = (
            self._parse_bool(preprocessing, self.DEFAULT_PREPROCESSING)
            if preprocessing is not None
            else self._parse_bool(ini.get("preprocessing"), self.DEFAULT_PREPROCESSING)
        )

        raw_k: Any = k_values if k_values is not None else ini.get("k_values", self.DEFAULT_K_VALUES)
        k_range = self._parse_k_values(raw_k)
        if not k_range:
            k_range = [2, 3, 4, 5, 6, 7, 8]

        return {
            "tightness": eff_tightness,
            "k_values": ",".join(str(k) for k in k_range),
            "k_range": k_range,
            "outlier": eff_outlier,
            "cluster_size": eff_cluster_size,
            "replicates": eff_replicates,
            "preprocessing": eff_preprocessing,
        }

    def _load_matrix(self) -> pd.DataFrame:
        """Load expression matrix from Excel, CSV, or TSV."""
        path = Path(self.matrix_file)
        if not path.exists():
            raise CoexpressionError(f"Expression matrix not found: {path}")

        suffix = path.suffix.lower()
        try:
            if suffix in {".xlsx", ".xls"}:
                df = pd.read_excel(path)
            elif suffix == ".csv":
                df = pd.read_csv(path)
            elif suffix in {".tsv", ".txt"}:
                df = pd.read_csv(path, sep="\t")
            else:
                raise CoexpressionError(f"Unsupported matrix file format: {suffix}")
        except CoexpressionError:
            raise
        except Exception as exc:
            raise CoexpressionError(f"Failed to read expression matrix {path}: {exc}") from exc

        if df.empty:
            raise CoexpressionError(f"Expression matrix is empty: {path}")

        gene_col = df.columns[0]
        df = df.rename(columns={gene_col: "Gene"})
        raw_genes = df["Gene"].tolist()
        cleaned_genes = ["" if pd.isna(val) else str(val).strip() for val in raw_genes]
        keep_rows = [idx for idx, val in enumerate(cleaned_genes) if val]
        if not keep_rows:
            raise CoexpressionError(f"Expression matrix is empty: {path}")
        df = df.iloc[keep_rows].reset_index(drop=True)
        df["Gene"] = [cleaned_genes[idx] for idx in keep_rows]
        return df

    def _collapse_replicates(self, df: pd.DataFrame) -> pd.DataFrame:
        """Collapse replicate columns by averaging them based on common prefix patterns."""
        cols = list(df.columns)
        group_map: Dict[Any, str] = {}
        for col in cols:
            col_str = str(col)
            m1 = re.match(r"^(.*?)[_-][Rr]?\d+$", col_str)
            if m1 and m1.group(1):
                group_map[col] = m1.group(1)
                continue
            m2 = re.match(r"^(.*?)[_-]\d+$", col_str)
            if m2 and m2.group(1):
                group_map[col] = m2.group(1)
                continue
            m3 = re.match(r"^(.*?)\d+$", col_str)
            if m3 and m3.group(1):
                group_map[col] = m3.group(1)
                continue
            m4 = re.match(r"^(.*?)[_-][a-zA-Z]$", col_str)
            if m4 and m4.group(1):
                group_map[col] = m4.group(1)
                continue
            m5 = re.match(r"^([a-zA-Z0-9_-]*\d)[a-zA-Z]$", col_str)
            if m5 and m5.group(1):
                group_map[col] = m5.group(1)
                continue
            group_map[col] = col_str

        self._log("info", "Collapsing replicates using grouping: %s", str(group_map))

        numeric_df = df.apply(pd.to_numeric, errors="coerce")
        unique_groups: List[str] = []
        group_to_cols: Dict[str, List[Any]] = {}
        for col in cols:
            g = group_map[col]
            if g not in group_to_cols:
                unique_groups.append(g)
                group_to_cols[g] = []
            group_to_cols[g].append(col)

        collapsed_data: Dict[str, np.ndarray] = {}
        for g in unique_groups:
            sub_df = numeric_df.loc[:, group_to_cols[g]]
            collapsed_data[g] = sub_df.mean(axis=1).to_numpy(dtype=float)

        return pd.DataFrame(collapsed_data, index=df.index)

    @staticmethod
    def _compute_cluster_metrics(cluster_matrix: np.ndarray, centroid: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Compute vectorized Pearson correlations and Euclidean distances to a cluster centroid."""
        diffs = cluster_matrix - centroid[np.newaxis, :]
        dists = np.linalg.norm(diffs, axis=1)

        centered_rows = cluster_matrix - cluster_matrix.mean(axis=1, keepdims=True)
        centered_centroid = centroid - float(centroid.mean())

        row_norms = np.linalg.norm(centered_rows, axis=1)
        centroid_norm = float(np.linalg.norm(centered_centroid))

        corrs = np.zeros(cluster_matrix.shape[0], dtype=float)
        if centroid_norm > 1e-12:
            valid = row_norms > 1e-12
            if np.any(valid):
                raw_corr = (centered_rows[valid] @ centered_centroid) / (row_norms[valid] * centroid_norm)
                corrs[valid] = np.clip(raw_corr, -1.0, 1.0)

        return corrs, dists

    def _plot_cluster_profile(
        self,
        cluster_id: int,
        cluster_matrix: np.ndarray,
        sample_labels: Sequence[str],
        centroid: np.ndarray,
        output_path: Path,
    ) -> None:
        """Plot and save a headless-safe co-expression cluster profile figure using LineCollection."""
        with plt.rc_context(
            {
                **SCIENTIFIC_PUBLICATION_RC,
                "font.size": 10,
                "axes.labelsize": 11,
                "axes.labelweight": "bold",
                "axes.titlesize": 13,
                "axes.titleweight": "bold",
                "xtick.labelsize": 9.5,
                "ytick.labelsize": 9.5,
            }
        ):
            fig = Figure(figsize=(8.4, 4.8), dpi=300)
            FigureCanvasAgg(fig)
            try:
                ax = fig.add_subplot(111)

                n_cols = len(sample_labels)
                x_coords = np.arange(n_cols, dtype=float)

                if cluster_matrix.shape[0] > 0:
                    segments = np.empty((cluster_matrix.shape[0], n_cols, 2), dtype=float)
                    segments[:, :, 0] = x_coords[np.newaxis, :]
                    segments[:, :, 1] = cluster_matrix
                    line_collection = LineCollection(list(segments), colors="#0072B2", linewidths=0.85, alpha=0.14)
                    ax.add_collection(line_collection)

                ax.plot(
                    x_coords,
                    centroid,
                    color="#D55E00",
                    linewidth=2.6,
                    label="Cluster centroid",
                )

                ax.set_xlim(-0.25, float(max(n_cols - 0.75, 0.75)))
                y_min = float(min(cluster_matrix.min(), centroid.min())) if cluster_matrix.size else -1.0
                y_max = float(max(cluster_matrix.max(), centroid.max())) if cluster_matrix.size else 1.0
                y_pad = max(0.14 * (y_max - y_min), 0.25)
                ax.set_ylim(y_min - y_pad, y_max + y_pad)

                ax.set_xticks(x_coords)
                if n_cols > 5:
                    ax.set_xticklabels([str(s) for s in sample_labels], rotation=45, ha="right")
                else:
                    ax.set_xticklabels([str(s) for s in sample_labels])

                ax.set_title(
                    f"Cluster {cluster_id} (n = {cluster_matrix.shape[0]:,} genes)",
                    pad=20,
                )
                ax.set_xlabel("Sample / condition", labelpad=8)
                ax.set_ylabel("Z-score normalized expression", labelpad=8)
                ax.legend(frameon=False, loc="lower right", bbox_to_anchor=(1.0, 1.01), fontsize=9)

                ax.grid(True, linestyle="--", alpha=0.45, color="#D9D9D9")
                apply_scientific_axis_style(ax)

                fig.tight_layout()
                fig.savefig(output_path, dpi=300, bbox_inches="tight")
                fig.savefig(output_path.with_suffix(".pdf"), bbox_inches="tight")
            finally:
                fig.clf()

    def run(
        self,
        tightness: Optional[float] = None,
        k_values: Optional[Union[str, int, Sequence[int]]] = None,
        outlier: Optional[float] = None,
        cluster_size: Optional[int] = None,
        replicates: Optional[bool] = None,
        preprocessing: Optional[bool] = None,
    ) -> Dict[str, Any]:
        """Run the built-in PyCoexpression clustering tool."""
        params = self._resolve_parameters(
            tightness=tightness,
            k_values=k_values,
            outlier=outlier,
            cluster_size=cluster_size,
            replicates=replicates,
            preprocessing=preprocessing,
        )
        eff_tightness: float = params["tightness"]
        k_range: List[int] = params["k_range"]
        eff_outlier: float = params["outlier"]
        eff_cluster_size: int = params["cluster_size"]
        eff_replicates: bool = params["replicates"]
        eff_preprocessing: bool = params["preprocessing"]

        public_params = {k: v for k, v in params.items() if k != "k_range"}

        if self.dryrun:
            self._log(
                "info",
                "DRYRUN: Running built-in PyCoexpression clustering on matrix: %s (params=%s)",
                self.matrix_file,
                public_params,
            )
            return {
                "command": "pycoexpression_native_run",
                "out_dir": str(self.out_dir),
                "parameters": public_params,
            }

        df_raw = self._load_matrix()
        genes = df_raw["Gene"].to_numpy(dtype=str)
        expression_df = df_raw.drop(columns=["Gene"])

        if expression_df.shape[1] < 2:
            raise CoexpressionError("At least 2 sample columns are required for co-expression clustering.")

        expr_arr = expression_df.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
        expr_arr = np.where(np.isfinite(expr_arr), expr_arr, 0.0)

        if eff_preprocessing:
            expr_arr = np.log2(np.clip(expr_arr, a_min=0.0, a_max=None) + 1.0)

        expression_df = pd.DataFrame(expr_arr, index=expression_df.index, columns=expression_df.columns)

        if eff_replicates:
            expression_df = self._collapse_replicates(expression_df)
            if expression_df.shape[1] < 2:
                raise CoexpressionError(
                    "Replicate collapsing reduced the matrix to fewer than 2 conditions; "
                    "disable --coexpression-replicates or supply >= 2 conditions."
                )

        sample_labels = [str(col) for col in expression_df.columns]
        expr_values = np.nan_to_num(expression_df.to_numpy(dtype=float), nan=0.0, posinf=0.0, neginf=0.0)

        row_stds = np.std(expr_values, axis=1, ddof=1)
        non_flat_mask = np.isfinite(row_stds) & (row_stds >= 0.1)
        flat_count = int(np.sum(~non_flat_mask))
        self._log("info", "Filtered out %d flat/non-responsive genes (SD < 0.1)", flat_count)

        n_non_flat = int(np.sum(non_flat_mask))
        if n_non_flat < 2:
            raise CoexpressionError("Not enough non-flat genes available for clustering.")

        filtered_values = expr_values[non_flat_mask]
        filtered_genes = genes[non_flat_mask]

        mean_profiles = np.mean(filtered_values, axis=1, keepdims=True)
        std_profiles = np.std(filtered_values, axis=1, ddof=1, keepdims=True)
        safe_stds = np.where(std_profiles > 1e-12, std_profiles, 1.0)
        scaled_values = (filtered_values - mean_profiles) / safe_stds

        valid_k_candidates = [k for k in k_range if 2 <= k < n_non_flat]
        if not valid_k_candidates:
            fallback_k = max(2, n_non_flat - 1) if n_non_flat > 2 else 1
            if fallback_k < 2:
                raise CoexpressionError(f"Need at least 3 non-flat genes for K >= 2 clustering (found {n_non_flat}).")
            valid_k_candidates = [fallback_k]

        if len(valid_k_candidates) > 1:
            best_k = valid_k_candidates[0]
            best_score = -1.0

            if n_non_flat > 2000:
                rng = np.random.default_rng(42)
                sub_indices = rng.choice(n_non_flat, size=2000, replace=False)
                sub_data = scaled_values[sub_indices]
            else:
                sub_data = scaled_values

            for k in valid_k_candidates:
                if k >= sub_data.shape[0]:
                    continue
                kmeans = KMeans(n_clusters=k, random_state=42, n_init=cast(Any, 10))
                labels = kmeans.fit_predict(sub_data)
                if len(np.unique(labels)) < 2:
                    continue
                score = float(silhouette_score(sub_data, labels))
                self._log("info", "Silhouette score for K=%d: %.4f", k, score)
                if score > best_score:
                    best_score = score
                    best_k = k
            k_opt = best_k
            self._log("info", "Selected optimal K = %d with Silhouette score %.4f", k_opt, best_score)
        else:
            k_opt = valid_k_candidates[0]
            self._log("info", "Using specified K = %d", k_opt)

        kmeans = KMeans(n_clusters=k_opt, random_state=42, n_init=cast(Any, 20))
        initial_labels = kmeans.fit_predict(scaled_values) + 1

        filtered_assignments: List[Dict[str, Any]] = []
        min_corr = 0.5 + 0.2 * eff_tightness

        for c in range(1, k_opt + 1):
            cluster_indices = np.flatnonzero(initial_labels == c)
            if cluster_indices.size == 0:
                continue

            c_values = scaled_values[cluster_indices]
            centroid = c_values.mean(axis=0)
            corrs, dists = self._compute_cluster_metrics(c_values, centroid)

            mean_d = float(dists.mean())
            std_d = float(dists.std())
            dist_threshold = mean_d + eff_outlier * std_d if std_d > 1e-5 else float("inf")

            outlier_mask = (corrs < min_corr) | (dists > dist_threshold)
            for local_i, filt_idx in enumerate(cluster_indices):
                filtered_assignments.append(
                    {
                        "filtered_idx": int(filt_idx),
                        "Gene": str(filtered_genes[filt_idx]),
                        "Cluster": -1 if bool(outlier_mask[local_i]) else c,
                        "Correlation": float(corrs[local_i]),
                        "Distance": float(dists[local_i]),
                    }
                )

        sizes = Counter(item["Cluster"] for item in filtered_assignments if item["Cluster"] != -1)
        valid_clusters = {c for c, size in sizes.items() if size >= eff_cluster_size}

        final_assignments: List[Dict[str, Any]] = []
        for item in filtered_assignments:
            c = item["Cluster"]
            if c != -1 and c not in valid_clusters:
                final_assignments.append({**item, "Cluster": -1})
            else:
                final_assignments.append(item)

        row_cluster_labels = np.full(len(genes), -1, dtype=int)
        non_flat_row_positions = np.flatnonzero(non_flat_mask)
        for item in final_assignments:
            orig_row = non_flat_row_positions[item["filtered_idx"]]
            row_cluster_labels[orig_row] = item["Cluster"]

        master_df = pd.DataFrame({"Gene": genes, "Cluster": row_cluster_labels})
        master_file = self.out_dir / "coexpression_clusters.tsv"
        master_df.to_csv(master_file, sep="\t", index=False)

        for c in sorted(valid_clusters):
            member_filt_indices = [item["filtered_idx"] for item in final_assignments if item["Cluster"] == c]
            c_genes = [str(filtered_genes[idx]) for idx in member_filt_indices]
            c_matrix = scaled_values[member_filt_indices]
            centroid = c_matrix.mean(axis=0)

            c_file = self.out_dir / f"Cluster_{c}.tsv"
            pd.DataFrame({"Gene": c_genes}).to_csv(c_file, sep="\t", index=False)

            plot_file = self.out_dir / f"Cluster_{c}.png"
            self._plot_cluster_profile(c, c_matrix, sample_labels, centroid, plot_file)

        unclustered_genes = genes[row_cluster_labels == -1].tolist()
        unclustered_file = self.out_dir / "Unclustered_genes.tsv"
        pd.DataFrame({"Gene": unclustered_genes}).to_csv(unclustered_file, sep="\t", index=False)

        n_clustered = int(np.sum(row_cluster_labels != -1))
        self._log(
            "info",
            "Finished built-in co-expression clustering: %d valid clusters, %d clustered genes, %d unclustered genes.",
            len(valid_clusters),
            n_clustered,
            len(unclustered_genes),
        )
        return {
            "command": "pycoexpression_native_run",
            "out_dir": str(self.out_dir),
            "k_selected": int(k_opt),
            "valid_clusters": len(valid_clusters),
            "clustered_genes": n_clustered,
            "unclustered_genes": len(unclustered_genes),
            "parameters": public_params,
        }


__author__ = "Naveen Duhan"
