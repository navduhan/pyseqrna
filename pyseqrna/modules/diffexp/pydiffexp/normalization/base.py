#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified normalization result contract and vectorized abundance summaries for pydiffexp.

Features:
    - Defines NormalizationResult, unifying ratio-based size factors and library-composition
      scaling factors under a single canonical log-offset matrix $O_{ij} = \\log S_{ij}$ so every
      normalizer is mathematically interchangeable with any downstream dispersion or GLM test.
    - Provides fast vectorized Newton-Raphson estimation of moderated average log2-CPM
      (`compute_ave_log_cpm`) and library-scaled log2-CPM (`compute_cpm`).
    - Combines sample-level size factors seamlessly with optional gene-level transcript-length
      or GC-bias offset matrices stored on DiffExpDataset.

Configuration:
    - Subclassed by all concrete normalizers in `ratio.py` and `compositional.py`.

Dependencies:
    - numpy, pandas.

Classes / Functions / Exceptions:
    - NormalizationResult: Complete output bundle of sample/gene scale factors, offsets, and abundances.
    - BaseNormalizer: Abstract base class enforcing the unified offset contract.
    - compute_cpm: Compute linear or library-scaled prior-adjusted log2-CPM.
    - compute_ave_log_cpm: Vectorized one-group Negative Binomial average log2-CPM solver.

References:
    - Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data.
      Genome Biology, 11(10), R106.
    - Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential
      expression analysis of RNA-seq data. Genome Biology, 11(3), R25.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.

:Created: September 23, 2024
:Updated: May 29, 2026
:Author: Naveen Duhan
:Version: 0.2.0
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import Optional, Union

import numpy as np
import pandas as pd

from ..dataset import DiffExpDataset
from ..exceptions import DataValidationError

__author__ = "Naveen Duhan"


def compute_cpm(
    counts: np.ndarray,
    effective_lib_sizes: np.ndarray,
    log: bool = False,
    prior_count: float = 2.0,
) -> np.ndarray:
    """Compute counts-per-million (CPM) or moderated log2-CPM from effective library sizes.

    Scales `prior_count` proportionally to each sample's effective library size relative to
    the mean library size so equal-proportion samples receive identical log2-CPM baselines
    (McCarthy, Chen & Smyth, 2012).

    Args:
        counts: Raw count matrix of shape (n_samples, n_genes).
        effective_lib_sizes: Effective sample library sizes of shape (n_samples,).
        log: If True, return moderated log2-CPM; otherwise return linear CPM.
        prior_count: Average prior count added to shrink zero-count log ratios.

    Returns:
        Array of shape (n_samples, n_genes) containing CPM or log2-CPM values.
    """
    mat = np.asarray(counts, dtype=np.float64)
    libs = np.asarray(effective_lib_sizes, dtype=np.float64)
    if np.any(libs <= 0):
        raise DataValidationError("effective_lib_sizes must be strictly positive")

    lib_col = libs[:, None]
    if not log:
        return (mat / lib_col) * 1e6

    mean_lib = float(np.mean(libs))
    prior_scaled = prior_count * (lib_col / mean_lib)
    return np.log2((mat + prior_scaled) / (lib_col + 2.0 * prior_scaled) * 1e6)


def compute_ave_log_cpm(
    counts: np.ndarray,
    effective_lib_sizes: np.ndarray,
    prior_count: float = 2.0,
    dispersion: Union[float, np.ndarray] = 0.05,
    max_iter: int = 25,
    tol: float = 1e-8,
) -> np.ndarray:
    """Compute one-group Negative Binomial average log2-CPM vectorized across all genes.

    Solves the intercept-only Negative Binomial score equation across all features simultaneously
    via damped Fisher scoring (McCarthy, Chen & Smyth, 2012), avoiding per-gene scalar root loops.

    Args:
        counts: Raw count matrix of shape (n_samples, n_genes).
        effective_lib_sizes: Effective sample library sizes of shape (n_samples,).
        prior_count: Average prior count added proportionally to library sizes.
        dispersion: Scalar or per-gene dispersion parameter(s) of length n_genes.
        max_iter: Maximum Fisher scoring iterations.
        tol: Absolute step convergence tolerance on natural-log abundance.

    Returns:
        1D array of length n_genes containing moderated average log2-CPM values.
    """
    mat = np.asarray(counts, dtype=np.float64)
    libs = np.asarray(effective_lib_sizes, dtype=np.float64)
    n_samples, n_genes = mat.shape
    if n_genes == 0:
        return np.zeros(0, dtype=np.float64)
    if np.any(libs <= 0):
        raise DataValidationError("effective_lib_sizes must be strictly positive")

    mean_lib = float(np.exp(np.mean(np.log(libs))))
    scaled_prior = prior_count * (libs[:, None] / mean_lib)
    y_adj = mat + scaled_prior
    adj_lib = libs + 2.0 * scaled_prior[:, 0]
    log_adj_lib = np.log(adj_lib)[:, None]

    disp_arr = np.asarray(dispersion, dtype=np.float64)
    if disp_arr.ndim == 0:
        alpha = np.full(n_genes, max(float(disp_arr), 1e-8), dtype=np.float64)
    else:
        if disp_arr.shape != (n_genes,):
            raise DataValidationError(f"dispersion length {disp_arr.shape} must match n_genes ({n_genes})")
        alpha = np.where(np.isfinite(disp_arr) & (disp_arr > 0), disp_arr, 0.05)

    # Exact closed-form Poisson MLE initialization
    eta = np.log(np.sum(y_adj, axis=0) / np.sum(adj_lib))
    active = np.ones(n_genes, dtype=bool)

    for _ in range(max_iter):
        if not np.any(active):
            break
        eta_sub = eta[active]
        alpha_sub = alpha[active]
        mu = np.exp(eta_sub[None, :] + log_adj_lib)
        denom = 1.0 + alpha_sub[None, :] * mu
        score = np.sum((y_adj[:, active] - mu) / denom, axis=0)
        info = np.sum(mu / denom, axis=0)
        step = np.where(info > 0, score / info, 0.0)
        step = np.clip(step, -5.0, 5.0)
        eta[active] = eta_sub + step
        sub_converged = np.abs(step) < tol
        active_idx = np.flatnonzero(active)
        active[active_idx[sub_converged]] = False

    return (eta + np.log(1e6)) / np.log(2.0)


@dataclass
class NormalizationResult:
    """Standardized output of any normalization strategy in pydiffexp.

    Args:
        method: Identifier of the normalization method used.
        size_factors: Canonical sample size factors of shape (n_samples,) with geometric mean 1.
        norm_factors: Compositional library multipliers of shape (n_samples,) with geometric mean 1.
        library_sizes: Raw total counts per sample of shape (n_samples,).
        effective_library_sizes: Composition-adjusted library sizes `library_sizes * norm_factors`.
        scale_matrix: Full positive scale matrix $S_{ij}$ of shape (n_samples, n_genes) combining
            `size_factors` and any gene-specific offsets.
        log_offsets: GLM natural-log offset matrix $\\log S_{ij}$ of shape (n_samples, n_genes).
        normalized_counts: Scaled count matrix `counts / scale_matrix` of shape (n_samples, n_genes).
        base_mean: Mean normalized count per gene of shape (n_genes,).
        ave_log_cpm: Moderated one-group average log2-CPM per gene of shape (n_genes,).
    """

    method: str
    size_factors: np.ndarray
    norm_factors: np.ndarray
    library_sizes: np.ndarray
    effective_library_sizes: np.ndarray
    scale_matrix: np.ndarray
    log_offsets: np.ndarray
    normalized_counts: np.ndarray
    base_mean: np.ndarray
    ave_log_cpm: np.ndarray

    def to_sample_dataframe(self, sample_names: Optional[list[str]] = None) -> pd.DataFrame:
        """Export per-sample normalization factors as a tidy DataFrame.

        Args:
            sample_names: Optional list of sample identifiers.

        Returns:
            DataFrame with sample, library_size, norm_factor, effective_library_size, and size_factor.
        """
        idx = sample_names if sample_names is not None else [f"Sample_{i}" for i in range(len(self.size_factors))]
        return pd.DataFrame(
            {
                "sample": idx,
                "library_size": self.library_sizes,
                "norm_factor": self.norm_factors,
                "effective_library_size": self.effective_library_sizes,
                "size_factor": self.size_factors,
            }
        )


class BaseNormalizer(ABC):
    """Abstract base class for all sample- and offset-based count normalizers.

    Subclasses implement `_compute_factors(dataset)` returning either canonical `size_factors`
    or compositional `norm_factors`, and `_finalize_result` builds the complete
    `NormalizationResult` including optional gene-specific length/GC offsets.
    """

    method_name: str = "base"

    @abstractmethod
    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate normalization factors and construct a unified NormalizationResult.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult ready for dispersion and GLM modeling.
        """

    def _build_from_size_factors(
        self,
        dataset: DiffExpDataset,
        raw_size_factors: np.ndarray,
    ) -> NormalizationResult:
        """Construct a canonical NormalizationResult starting from ratio-style size factors.

        Args:
            dataset: Input DiffExpDataset.
            raw_size_factors: Positive 1D array of length n_samples.

        Returns:
            Complete NormalizationResult with centered size factors and derived effective library sizes.
        """
        sf = np.asarray(raw_size_factors, dtype=np.float64)
        if sf.shape != (dataset.n_samples,) or not np.all(np.isfinite(sf)) or np.any(sf <= 0):
            raise DataValidationError(f"Invalid size factors estimated by '{self.method_name}': {sf}")

        geom_sf = float(np.exp(np.mean(np.log(sf))))
        sf = sf / geom_sf

        libs = dataset.library_sizes.astype(np.float64)
        safe_libs = np.where(libs > 0, libs, 1.0)
        geom_lib = float(np.exp(np.mean(np.log(safe_libs))))
        eff_libs = sf * geom_lib
        nf = eff_libs / safe_libs
        nf = nf / float(np.exp(np.mean(np.log(nf))))
        eff_libs = safe_libs * nf

        return self._assemble_result(
            dataset=dataset,
            size_factors=sf,
            norm_factors=nf,
            library_sizes=libs,
            effective_library_sizes=eff_libs,
        )

    def _build_from_norm_factors(
        self,
        dataset: DiffExpDataset,
        raw_norm_factors: np.ndarray,
    ) -> NormalizationResult:
        """Construct a canonical NormalizationResult starting from compositional norm.factors.

        Multiplies raw library sizes $L_i$ by compositional multipliers $f_i$ and normalizes
        by the geometric mean of $L_i f_i$ so `size_factors` include both library depth and
        compositional scaling.

        Args:
            dataset: Input DiffExpDataset.
            raw_norm_factors: Positive 1D array of compositional multipliers of length n_samples.

        Returns:
            Complete NormalizationResult.
        """
        nf = np.asarray(raw_norm_factors, dtype=np.float64)
        if nf.shape != (dataset.n_samples,) or not np.all(np.isfinite(nf)) or np.any(nf <= 0):
            raise DataValidationError(f"Invalid norm_factors estimated by '{self.method_name}': {nf}")

        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            zero_idx = [dataset.sample_names[i] for i in np.flatnonzero(libs <= 0)]
            raise DataValidationError(f"Samples with zero total counts cannot be library-normalized: {zero_idx}")

        nf = nf / float(np.exp(np.mean(np.log(nf))))
        eff_libs = libs * nf
        geom_eff = float(np.exp(np.mean(np.log(eff_libs))))
        sf = eff_libs / geom_eff

        return self._assemble_result(
            dataset=dataset,
            size_factors=sf,
            norm_factors=nf,
            library_sizes=libs,
            effective_library_sizes=eff_libs,
        )

    def _assemble_result(
        self,
        dataset: DiffExpDataset,
        size_factors: np.ndarray,
        norm_factors: np.ndarray,
        library_sizes: np.ndarray,
        effective_library_sizes: np.ndarray,
    ) -> NormalizationResult:
        """Combine sample size factors with optional gene-level offsets and compute abundances."""
        if dataset.offsets is not None:
            # Center gene-level offsets per gene to geometric mean 1 across samples, then multiply by size_factors
            gene_geom = np.exp(np.mean(np.log(dataset.offsets), axis=0, keepdims=True))
            centered_gene_offsets = dataset.offsets / gene_geom
            scale_matrix = size_factors[:, None] * centered_gene_offsets
            # Normalize each sample's geometric mean across genes or overall geometric mean for stability
            scale_matrix = np.ascontiguousarray(scale_matrix, dtype=np.float64)
        else:
            scale_matrix = np.broadcast_to(size_factors[:, None], dataset.shape).copy()

        log_offsets = np.log(scale_matrix)
        norm_counts = dataset.counts / scale_matrix
        base_mean = np.mean(norm_counts, axis=0)
        ave_lcpm = compute_ave_log_cpm(dataset.counts, effective_library_sizes, prior_count=2.0, dispersion=0.05)

        return NormalizationResult(
            method=self.method_name,
            size_factors=size_factors,
            norm_factors=norm_factors,
            library_sizes=library_sizes,
            effective_library_sizes=effective_library_sizes,
            scale_matrix=scale_matrix,
            log_offsets=log_offsets,
            normalized_counts=norm_counts,
            base_mean=base_mean,
            ave_log_cpm=ave_lcpm,
        )
