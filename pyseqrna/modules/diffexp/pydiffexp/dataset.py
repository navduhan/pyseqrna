#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Core count dataset container and expression pre-filtering utilities for pydiffexp.

Features:
    - Lightweight, dependency-minimal count and sample metadata container (DiffExpDataset)
      requiring only NumPy and Pandas while providing optional AnnData interoperability.
    - Automatic orientation reconciliation (genes x samples vs samples x genes), strict
      non-negative count validation, sample alignment, and optional gene-level offset storage.
    - Implements CPM-based biological group pre-filtering (filter_by_expr) for removing
      uninformative low-count features prior to dispersion estimation and GLM fitting.

Configuration:
    - Instantiated directly from DataFrames, NumPy arrays, CSV/TSV/Excel files, or AnnData objects.

Dependencies:
    - numpy, pandas (core); anndata, openpyxl (optional).

Classes / Functions / Exceptions:
    - DiffExpDataset: Central validated count matrix + sample/gene metadata container.
    - filter_by_expr: Functional helper computing boolean feature-retention masks by CPM and group size.

References:
    - Chen, Y., Lun, A. T. L., & Smyth, G. K. (2016). From reads to genes to pathways:
      differential expression analysis of RNA-Seq experiments using Rsubread and the edgeR
      quasi-likelihood pipeline. F1000Research, 5, 1438.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: August 26, 2024
:Updated: September 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import importlib
from pathlib import Path
from typing import Any, Optional, Sequence, Union

import numpy as np
import pandas as pd

from .exceptions import DataValidationError

__author__ = "Naveen Duhan"


def _read_table(path: Union[str, Path]) -> pd.DataFrame:
    """Load a tabular count or metadata file from CSV, TSV, TXT, Parquet, or Excel.

    Args:
        path: Path to the input table on disk.

    Returns:
        Loaded pandas DataFrame.

    Raises:
        DataValidationError: If the path does not exist or has an unsupported extension.
    """
    file_path = Path(path)
    if not file_path.exists():
        raise DataValidationError(f"Input file does not exist: {file_path}")
    suffix = file_path.suffix.lower()
    if suffix == ".csv":
        return pd.read_csv(file_path)
    if suffix in {".tsv", ".txt", ".tab"}:
        return pd.read_csv(file_path, sep="\t")
    if suffix in {".xlsx", ".xls"}:
        return pd.read_excel(file_path)
    if suffix == ".parquet":
        return pd.read_parquet(file_path)
    raise DataValidationError(f"Unsupported file extension '{suffix}' for {file_path}")


def filter_by_expr(
    counts: np.ndarray,
    group: Optional[Union[Sequence[Any], np.ndarray]] = None,
    lib_sizes: Optional[np.ndarray] = None,
    min_count: float = 10.0,
    min_total_count: float = 15.0,
    large_n: int = 10,
    min_prop: float = 0.7,
) -> np.ndarray:
    """Identify sufficiently expressed genes across biological replicates using CPM thresholds.

    Adapts the minimum-count-in-minimum-group-size criterion of Chen, Lun & Smyth (2016):
    a feature is retained if its CPM exceeds `min_count / median_lib_size_millions` in at
    least `k` samples (where `k` is the smallest group size, tapered via `min_prop` when
    `k > large_n`) and its total count across all samples is at least `min_total_count`.

    Args:
        counts: Raw count matrix of shape (n_samples, n_genes).
        group: Optional sequence of length n_samples giving biological condition labels.
        lib_sizes: Optional 1D array of sample library sizes; defaults to row sums of counts.
        min_count: Minimum count required in a median-depth library.
        min_total_count: Minimum total count summed across all samples.
        large_n: Group-size threshold above which required expressed samples tapers linearly.
        min_prop: Proportion of extra samples above `large_n` required to pass `min_count`.

    Returns:
        Boolean 1D mask of length n_genes indicating retained features.
    """
    mat = np.asarray(counts, dtype=float)
    if mat.ndim != 2:
        raise DataValidationError("counts must be a 2D array of shape (n_samples, n_genes)")
    n_samples, n_genes = mat.shape
    if n_genes == 0:
        return np.zeros(0, dtype=bool)

    libs = np.asarray(lib_sizes, dtype=float) if lib_sizes is not None else mat.sum(axis=1)
    positive_libs = libs[libs > 0]
    median_lib = float(np.median(positive_libs)) if positive_libs.size > 0 else 1e6

    if group is not None:
        _, group_counts = np.unique(np.asarray(group, dtype=str), return_counts=True)
        positive_groups = group_counts[group_counts > 0]
        min_sample_size = float(np.min(positive_groups)) if positive_groups.size > 0 else float(n_samples)
    else:
        min_sample_size = float(n_samples)

    if min_sample_size > large_n:
        min_sample_size = large_n + (min_sample_size - large_n) * min_prop

    cpm_cutoff = (min_count / median_lib) * 1e6
    safe_libs = np.where(libs > 0, libs, 1.0)[:, None]
    cpm = (mat / safe_libs) * 1e6

    tol = 1e-14
    keep_cpm = np.sum(cpm >= (cpm_cutoff - tol), axis=0) >= (min_sample_size - tol)
    keep_total = np.sum(mat, axis=0) >= (min_total_count - tol)
    return keep_cpm & keep_total


class DiffExpDataset:
    """Validated count matrix and metadata container for differential expression modeling.

    Stores counts internally in canonical `(n_samples, n_genes)` float64 layout while accepting
    either `(genes x samples)` RNA-seq count tables (with a `Gene` column or gene index) or
    `(samples x genes)` matrices.

    Args:
        counts: Raw count DataFrame, 2D NumPy array, or file path.
        sample_metadata: Sample covariate DataFrame or file path.
        gene_metadata: Optional gene annotation DataFrame or file path.
        gene_column: Optional column name holding feature IDs when `counts` is a DataFrame.
        sample_column: Optional column name holding sample IDs in `sample_metadata`.
        sample_names: Explicit sample names when `counts` is a NumPy array.
        gene_names: Explicit feature names when `counts` is a NumPy array.
        offsets: Optional gene-specific positive scale/length matrix of shape matching counts
            (e.g., average transcript length offsets from isoform quantifiers).
    """

    def __init__(
        self,
        counts: Union[pd.DataFrame, np.ndarray, str, Path],
        sample_metadata: Union[pd.DataFrame, str, Path],
        gene_metadata: Optional[Union[pd.DataFrame, str, Path]] = None,
        gene_column: Optional[str] = "Gene",
        sample_column: Optional[str] = None,
        sample_names: Optional[Sequence[str]] = None,
        gene_names: Optional[Sequence[str]] = None,
        offsets: Optional[Union[pd.DataFrame, np.ndarray]] = None,
    ) -> None:
        """Initialize estimator configuration."""
        if isinstance(counts, (str, Path)):
            counts = _read_table(counts)
        if isinstance(sample_metadata, (str, Path)):
            sample_metadata = _read_table(sample_metadata)
        if isinstance(gene_metadata, (str, Path)):
            gene_metadata = _read_table(gene_metadata)

        if not isinstance(sample_metadata, pd.DataFrame) or sample_metadata.empty:
            raise DataValidationError("sample_metadata must be a non-empty DataFrame or path to one")

        meta_df = sample_metadata.copy()
        resolved_sample_col = sample_column
        if resolved_sample_col is None:
            for candidate in ("sample", "Sample", "sample_id", "SampleID"):
                if candidate in meta_df.columns:
                    resolved_sample_col = candidate
                    break
        if resolved_sample_col is not None:
            if resolved_sample_col not in meta_df.columns:
                raise DataValidationError(f"sample_column '{resolved_sample_col}' not found in sample_metadata")
            sample_id_series = pd.Series(meta_df[resolved_sample_col], dtype="object").astype(str)
            if bool(sample_id_series.duplicated().any()):
                dups = pd.unique(sample_id_series[sample_id_series.duplicated()]).tolist()
                raise DataValidationError(f"Duplicate sample IDs in sample_metadata: {dups}")
            meta_df = meta_df.set_index(pd.Index(sample_id_series), drop=False)
        else:
            meta_df.index = meta_df.index.astype(str)
            if bool(meta_df.index.duplicated().any()):
                raise DataValidationError("Duplicate sample index entries found in sample_metadata")
        meta_df.index.name = "sample"

        target_samples = meta_df.index.tolist()

        if isinstance(counts, pd.DataFrame):
            cdf = counts.copy()
            if gene_column and gene_column in cdf.columns:
                feature_ids = pd.Series(cdf[gene_column], dtype="object").astype(str)
                if bool(feature_ids.duplicated().any()):
                    dups = pd.unique(feature_ids[feature_ids.duplicated()])[:5].tolist()
                    raise DataValidationError(f"Duplicate feature IDs in '{gene_column}': {dups}")
                cdf = cdf.drop(columns=[gene_column])
                cdf.index = pd.Index(feature_ids)
            else:
                # Check if first non-numeric column holds gene IDs when index is RangeIndex
                non_numeric = [c for c in cdf.columns if not pd.api.types.is_numeric_dtype(cdf[c])]
                if len(non_numeric) == 1 and isinstance(cdf.index, pd.RangeIndex):
                    gcol = non_numeric[0]
                    gcol_series = pd.Series(cdf[gcol], dtype="object").astype(str)
                    cdf = cdf.set_index(pd.Index(gcol_series)).drop(columns=[gcol])

            col_str = [str(c) for c in cdf.columns]
            idx_str = [str(i) for i in cdf.index]
            col_overlap = len(set(target_samples) & set(col_str))
            idx_overlap = len(set(target_samples) & set(idx_str))

            if col_overlap >= idx_overlap and col_overlap > 0:
                # Input is (genes x samples) -> transpose to (samples x genes)
                cdf.columns = col_str
                missing = [s for s in target_samples if s not in cdf.columns]
                if missing:
                    raise DataValidationError(f"Samples from metadata missing in count columns: {missing}")
                cdf = cdf[target_samples].T
            elif idx_overlap > 0:
                # Input is already (samples x genes)
                cdf.index = idx_str
                missing = [s for s in target_samples if s not in cdf.index]
                if missing:
                    raise DataValidationError(f"Samples from metadata missing in count rows: {missing}")
                cdf = cdf.loc[target_samples]
            else:
                raise DataValidationError(
                    "Could not align sample_metadata sample IDs with either rows or columns of counts"
                )

            resolved_samples = cdf.index.astype(str).tolist()
            resolved_genes = cdf.columns.astype(str).tolist()
            count_array = cdf.to_numpy(dtype=np.float64)
        else:
            arr = np.asarray(counts, dtype=np.float64)
            if arr.ndim != 2:
                raise DataValidationError(f"counts array must be 2D, got shape {arr.shape}")
            if arr.shape[0] == len(target_samples):
                count_array = arr
            elif arr.shape[1] == len(target_samples) and sample_names is None:
                count_array = arr.T
            else:
                raise DataValidationError(
                    f"counts shape {arr.shape} does not match {len(target_samples)} samples in sample_metadata"
                )
            resolved_samples = list(sample_names) if sample_names is not None else target_samples
            resolved_genes = (
                [str(g) for g in gene_names]
                if gene_names is not None
                else [f"Gene_{i}" for i in range(count_array.shape[1])]
            )
            if len(resolved_genes) != count_array.shape[1]:
                raise DataValidationError("Length of gene_names must match gene dimension of counts")

        if len(set(resolved_genes)) != len(resolved_genes):
            seen_g: set[str] = set()
            dup_g: list[str] = []
            for g_id in resolved_genes:
                if g_id in seen_g and g_id not in dup_g:
                    dup_g.append(g_id)
                seen_g.add(g_id)
            raise DataValidationError(f"Duplicate feature IDs found in count matrix: {dup_g[:5]}")

        if not np.all(np.isfinite(count_array)):
            raise DataValidationError("counts contain NaN or infinite values")
        if np.any(count_array < 0):
            raise DataValidationError("counts must be non-negative")

        self._counts = np.ascontiguousarray(count_array, dtype=np.float64)
        self._sample_metadata = meta_df.loc[resolved_samples].copy()
        self._sample_names = resolved_samples
        self._gene_names = resolved_genes

        if gene_metadata is not None:
            gdf = gene_metadata.copy()
            if gene_column and gene_column in gdf.columns:
                gdf = gdf.set_index(gdf[gene_column].astype(str))
            else:
                gdf.index = gdf.index.astype(str)
            self._gene_metadata = gdf.reindex(resolved_genes)
        else:
            self._gene_metadata = pd.DataFrame(index=pd.Index(resolved_genes, name="Gene"))

        self._offsets: Optional[np.ndarray] = None
        if offsets is not None:
            self.set_offsets(offsets)

    @property
    def counts(self) -> np.ndarray:
        """Return the raw count matrix of shape (n_samples, n_genes)."""
        return self._counts

    @property
    def sample_metadata(self) -> pd.DataFrame:
        """Return sample metadata DataFrame indexed by sample ID."""
        return self._sample_metadata

    @property
    def gene_metadata(self) -> pd.DataFrame:
        """Return gene metadata DataFrame indexed by feature ID."""
        return self._gene_metadata

    @property
    def sample_names(self) -> list[str]:
        """Return ordered list of sample names."""
        return list(self._sample_names)

    @property
    def gene_names(self) -> list[str]:
        """Return ordered list of feature/gene names."""
        return list(self._gene_names)

    @property
    def n_samples(self) -> int:
        """Return number of samples."""
        return int(self._counts.shape[0])

    @property
    def n_genes(self) -> int:
        """Return number of features/genes."""
        return int(self._counts.shape[1])

    @property
    def shape(self) -> tuple[int, int]:
        """Return dataset shape as (n_samples, n_genes)."""
        return (int(self._counts.shape[0]), int(self._counts.shape[1]))

    @property
    def library_sizes(self) -> np.ndarray:
        """Return total raw counts per sample of shape (n_samples,)."""
        return self._counts.sum(axis=1)

    @property
    def offsets(self) -> Optional[np.ndarray]:
        """Return optional positive gene-specific scale matrix of shape (n_samples, n_genes)."""
        return self._offsets

    def set_offsets(self, offsets: Union[pd.DataFrame, np.ndarray]) -> "DiffExpDataset":
        """Attach positive gene- and sample-specific scale/length factors (e.g., transcript length offsets).

        Args:
            offsets: Positive matrix of shape (n_samples, n_genes) or DataFrame aligned by gene/sample names.

        Returns:
            Self for method chaining.
        """
        if isinstance(offsets, pd.DataFrame):
            odf = offsets.copy()
            if set(self._sample_names).issubset(set(map(str, odf.columns))) and set(self._gene_names).issubset(
                set(map(str, odf.index))
            ):
                odf.columns = odf.columns.astype(str)
                odf.index = odf.index.astype(str)
                arr = odf.loc[self._gene_names, self._sample_names].to_numpy(dtype=np.float64).T
            else:
                odf.index = odf.index.astype(str)
                odf.columns = odf.columns.astype(str)
                arr = odf.loc[self._sample_names, self._gene_names].to_numpy(dtype=np.float64)
        else:
            arr = np.asarray(offsets, dtype=np.float64)
            if arr.shape == (self.n_genes, self.n_samples) and self.n_genes != self.n_samples:
                arr = arr.T
        if arr.shape != self.shape:
            raise DataValidationError(f"offsets shape {arr.shape} must match dataset shape {self.shape}")
        if not np.all(np.isfinite(arr)) or np.any(arr <= 0):
            raise DataValidationError("offsets must be strictly positive and finite")
        self._offsets = np.ascontiguousarray(arr, dtype=np.float64)
        return self

    def subset_genes(self, mask_or_names: Union[np.ndarray, Sequence[Union[str, bool]]]) -> "DiffExpDataset":
        """Return a new DiffExpDataset restricted to the selected genes.

        Args:
            mask_or_names: Boolean mask of length n_genes or sequence of gene IDs to retain.

        Returns:
            Filtered DiffExpDataset instance.
        """
        arr = np.asarray(mask_or_names)
        if arr.dtype == bool:
            if arr.shape != (self.n_genes,):
                raise DataValidationError(f"Boolean gene mask must have length {self.n_genes}")
            idx = np.flatnonzero(arr)
        else:
            lookup = {g: i for i, g in enumerate(self._gene_names)}
            missing = [str(g) for g in mask_or_names if str(g) not in lookup]
            if missing:
                raise DataValidationError(f"Requested genes not found in dataset: {missing[:5]}")
            idx = np.array([lookup[str(g)] for g in mask_or_names], dtype=int)

        selected_genes = [self._gene_names[i] for i in idx]
        sub_offsets = self._offsets[:, idx] if self._offsets is not None else None
        return DiffExpDataset(
            counts=self._counts[:, idx].copy(),
            sample_metadata=self._sample_metadata.copy(),
            gene_metadata=self._gene_metadata.iloc[idx].copy(),
            sample_names=self._sample_names,
            gene_names=selected_genes,
            offsets=sub_offsets,
        )

    def subset_samples(self, mask_or_names: Union[np.ndarray, Sequence[Union[str, bool]]]) -> "DiffExpDataset":
        """Return a new DiffExpDataset restricted to the selected samples.

        Args:
            mask_or_names: Boolean mask of length n_samples or sequence of sample IDs to retain.

        Returns:
            Sample-subsetted DiffExpDataset instance.
        """
        arr = np.asarray(mask_or_names)
        if arr.dtype == bool:
            if arr.shape != (self.n_samples,):
                raise DataValidationError(f"Boolean sample mask must have length {self.n_samples}")
            idx = np.flatnonzero(arr)
        else:
            lookup = {s: i for i, s in enumerate(self._sample_names)}
            missing = [str(s) for s in mask_or_names if str(s) not in lookup]
            if missing:
                raise DataValidationError(f"Requested samples not found in dataset: {missing}")
            idx = np.array([lookup[str(s)] for s in mask_or_names], dtype=int)

        selected_samples = [self._sample_names[i] for i in idx]
        sub_offsets = self._offsets[idx, :] if self._offsets is not None else None
        return DiffExpDataset(
            counts=self._counts[idx, :].copy(),
            sample_metadata=self._sample_metadata.iloc[idx].copy(),
            gene_metadata=self._gene_metadata.copy(),
            sample_names=selected_samples,
            gene_names=self._gene_names,
            offsets=sub_offsets,
        )

    def filter_by_expr(
        self,
        group_column: Optional[str] = "condition",
        min_count: float = 10.0,
        min_total_count: float = 15.0,
        large_n: int = 10,
        min_prop: float = 0.7,
    ) -> "DiffExpDataset":
        """Return a new DiffExpDataset retaining only genes passing minimum CPM thresholds.

        Args:
            group_column: Column in `sample_metadata` defining biological replicate groups.
            min_count: Minimum count required in a median-depth library.
            min_total_count: Minimum total count across all samples.
            large_n: Group-size threshold above which required sample count tapers.
            min_prop: Proportion of extra samples above `large_n` required.

        Returns:
            Filtered DiffExpDataset containing expressed genes.
        """
        groups = (
            self._sample_metadata[group_column].astype(str).to_numpy()
            if group_column and group_column in self._sample_metadata.columns
            else None
        )
        keep = filter_by_expr(
            counts=self._counts,
            group=groups,
            lib_sizes=self.library_sizes,
            min_count=min_count,
            min_total_count=min_total_count,
            large_n=large_n,
            min_prop=min_prop,
        )
        return self.subset_genes(keep)

    def to_counts_dataframe(self, genes_as_rows: bool = True, gene_column: Optional[str] = "Gene") -> pd.DataFrame:
        """Export raw counts as a labeled pandas DataFrame.

        Args:
            genes_as_rows: If True, return `(n_genes, n_samples)` layout; else `(n_samples, n_genes)`.
            gene_column: Optional column name to insert for gene IDs when `genes_as_rows=True`.

        Returns:
            DataFrame of raw counts.
        """
        if genes_as_rows:
            df = pd.DataFrame(self._counts.T, index=self._gene_names, columns=self._sample_names)
            if gene_column:
                df = df.reset_index(names=gene_column)
            return df
        return pd.DataFrame(self._counts, index=self._sample_names, columns=self._gene_names)

    @classmethod
    def from_anndata(cls, adata: Any, layer: Optional[str] = None) -> "DiffExpDataset":
        """Construct a DiffExpDataset from an `anndata.AnnData` instance.

        Args:
            adata: AnnData object with samples in `.obs` and genes in `.var`.
            layer: Optional `.layers` key holding raw counts (defaults to `.X`).

        Returns:
            Initialized DiffExpDataset.
        """
        mat = adata.layers[layer] if layer is not None else adata.X
        if hasattr(mat, "toarray"):
            mat = mat.toarray()
        return cls(
            counts=np.asarray(mat, dtype=np.float64),
            sample_metadata=adata.obs.copy(),
            gene_metadata=adata.var.copy(),
            gene_column=None,
            sample_names=adata.obs_names.astype(str).tolist(),
            gene_names=adata.var_names.astype(str).tolist(),
        )

    def to_anndata(self) -> Any:
        """Convert this dataset into an `anndata.AnnData` instance (requires `anndata`).

        Returns:
            AnnData object with `.X` holding raw counts, `.obs` sample metadata, and `.var` gene metadata.
        """
        try:
            anndata_mod = importlib.import_module("anndata")
            ann_cls = anndata_mod.AnnData
        except ImportError as exc:
            raise ImportError("Optional dependency 'anndata' is required for to_anndata()") from exc
        adata = ann_cls(
            X=self._counts.copy(),
            obs=self._sample_metadata.copy(),
            var=self._gene_metadata.copy(),
        )
        if self._offsets is not None:
            adata.layers["offsets"] = self._offsets.copy()
        return adata

    def copy(self) -> "DiffExpDataset":
        """Return a deep copy of this dataset."""
        return DiffExpDataset(
            counts=self._counts.copy(),
            sample_metadata=self._sample_metadata.copy(),
            gene_metadata=self._gene_metadata.copy(),
            gene_column=None,
            sample_names=self._sample_names,
            gene_names=self._gene_names,
            offsets=self._offsets.copy() if self._offsets is not None else None,
        )

    def __repr__(self) -> str:
        """Return concise developer string summary."""
        covs = ", ".join(map(str, self._sample_metadata.columns.tolist()))
        return f"DiffExpDataset(n_samples={self.n_samples}, n_genes={self.n_genes}, covariates=[{covs}])"
