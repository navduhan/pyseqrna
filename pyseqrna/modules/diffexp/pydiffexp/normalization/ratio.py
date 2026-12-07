#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Pseudo-reference ratio and likelihood-iterative size-factor normalizers for pydiffexp.

Features:
    - MedianRatioNormalizer: Classical median-of-ratios relative to per-gene geometric means
      across samples, with optional control-gene subsetting.
    - PosCountsNormalizer: Zero-tolerant positive-count geometric mean ratio estimator for
      sparse, single-cell pseudobulk, or multimapped group count tables.
    - IterativeNormalizer: Alternating Negative Binomial likelihood optimizer that refits
      intercept dispersions and maximizes trimmed sample log-likelihoods via L-BFGS-B.

Configuration:
    - Instantiated directly or via `create_normalizer('median_ratio' | 'poscounts' | 'iterative')`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - MedianRatioNormalizer: Geometric-mean median-of-ratios normalizer.
    - PosCountsNormalizer: Positive-counts ratio normalizer.
    - IterativeNormalizer: Alternating NB profile-likelihood size-factor normalizer.

References:
    - Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data.
      Genome Biology, 11(10), R106.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: October 7, 2024
:Updated: July 15, 2026
:Author: Naveen Duhan
:Version: 0.2.0
"""

from __future__ import annotations

from typing import Optional, Sequence

import numpy as np
from scipy.optimize import minimize
from scipy.special import gammaln

from ..dataset import DiffExpDataset
from ..exceptions import DataValidationError
from .base import BaseNormalizer, NormalizationResult

__author__ = "Naveen Duhan"


def _resolve_control_mask(dataset: DiffExpDataset, control_genes: Optional[Sequence[str | int | bool]]) -> np.ndarray:
    """Resolve optional control-gene subset into a boolean mask of length n_genes."""
    if control_genes is None:
        return np.ones(dataset.n_genes, dtype=bool)
    arr = np.asarray(control_genes)
    if arr.dtype == bool:
        if arr.shape != (dataset.n_genes,):
            raise DataValidationError(f"Boolean control_genes mask must have length {dataset.n_genes}")
        return arr
    gene_to_idx = {g: i for i, g in enumerate(dataset.gene_names)}
    mask = np.zeros(dataset.n_genes, dtype=bool)
    for item in control_genes:
        if isinstance(item, (int, np.integer)):
            mask[int(item)] = True
        elif str(item) in gene_to_idx:
            mask[gene_to_idx[str(item)]] = True
        else:
            raise DataValidationError(f"Control gene '{item}' not found in dataset")
    if not np.any(mask):
        raise DataValidationError("control_genes resolved to zero features")
    return mask


class MedianRatioNormalizer(BaseNormalizer):
    """Estimate sample size factors via median count-to-geometric-mean ratios.

    Computes the per-gene geometric mean across all samples for genes with strictly positive
    counts in every sample, then takes each sample's median ratio against that pseudo-reference
    (Anders & Huber, 2010; Love, Huber & Anders, 2014).

    Args:
        control_genes: Optional sequence of housekeeping/spike-in gene names, indices, or mask.
        min_geometric_mean: Optional minimum geometric mean cutoff for reference genes.
    """

    method_name = "median_ratio"

    def __init__(
        self,
        control_genes: Optional[Sequence[str | int | bool]] = None,
        min_geometric_mean: float = 0.0,
    ) -> None:
        """Initialize estimator configuration."""
        self.control_genes = control_genes
        self.min_geometric_mean = float(min_geometric_mean)

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate median-of-ratios size factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.

        Raises:
            DataValidationError: If every gene contains at least one zero across samples.
        """
        counts = dataset.counts
        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            zero_samples = [dataset.sample_names[i] for i in np.flatnonzero(libs <= 0)]
            raise DataValidationError(f"Samples with zero total counts cannot be normalized: {zero_samples}")
        ctrl_mask = _resolve_control_mask(dataset, self.control_genes)
        sub_counts = counts[:, ctrl_mask]

        all_positive = np.all(sub_counts > 0, axis=0)
        if not np.any(all_positive):
            raise DataValidationError(
                "Every gene contains at least one zero across samples; use normalization='poscounts', "
                "'tmmwsp', or 'iterative' for zero-inflated count matrices."
            )

        pos_counts = sub_counts[:, all_positive]
        log_counts = np.log(pos_counts)
        log_geom_means = np.mean(log_counts, axis=0)

        if self.min_geometric_mean > 0.0:
            keep = np.exp(log_geom_means) >= self.min_geometric_mean
            if not np.any(keep):
                raise DataValidationError("No reference genes passed min_geometric_mean threshold")
            log_counts = log_counts[:, keep]
            log_geom_means = log_geom_means[keep]

        log_ratios = log_counts - log_geom_means[None, :]
        size_factors = np.exp(np.median(log_ratios, axis=1))
        return self._build_from_size_factors(dataset, size_factors)


class PosCountsNormalizer(BaseNormalizer):
    """Estimate sample size factors using positive-count geometric means for sparse matrices.

    Computes modified log geometric means by averaging `log(count)` with zero entries replaced
    by zero in the log sum (equivalent to the $N$-th root of the product of positive counts;
    Love, Huber & Anders, 2014), then takes each sample's median ratio over its positive counts.

    Args:
        control_genes: Optional sequence of control gene names, indices, or boolean mask.
        min_geometric_mean: Optional lower bound on pseudo-geometric mean.
    """

    method_name = "poscounts"

    def __init__(
        self,
        control_genes: Optional[Sequence[str | int | bool]] = None,
        min_geometric_mean: float = 0.0,
    ) -> None:
        """Initialize estimator configuration."""
        self.control_genes = control_genes
        self.min_geometric_mean = float(min_geometric_mean)

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate positive-count ratio size factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.
        """
        counts = dataset.counts
        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            zero_samples = [dataset.sample_names[i] for i in np.flatnonzero(libs <= 0)]
            raise DataValidationError(f"Samples with zero total counts cannot be normalized: {zero_samples}")
        ctrl_mask = _resolve_control_mask(dataset, self.control_genes)
        sub_counts = counts[:, ctrl_mask]

        non_zero_genes = np.sum(sub_counts > 0, axis=0) > 0
        if not np.any(non_zero_genes):
            raise DataValidationError("Count matrix contains no positive counts in reference genes")

        sub_nz = sub_counts[:, non_zero_genes]
        with np.errstate(divide="ignore"):
            lc = np.where(sub_nz > 0, np.log(np.maximum(sub_nz, 1e-300)), 0.0)
        log_geom_means = np.mean(lc, axis=0)

        if self.min_geometric_mean > 0.0:
            keep = np.exp(log_geom_means) >= self.min_geometric_mean
            if not np.any(keep):
                raise DataValidationError("No reference genes passed min_geometric_mean in poscounts")
            sub_nz = sub_nz[:, keep]
            log_geom_means = log_geom_means[keep]

        size_factors = np.empty(dataset.n_samples, dtype=np.float64)
        for i in range(dataset.n_samples):
            pos_idx = sub_nz[i, :] > 0
            if not np.any(pos_idx):
                raise DataValidationError(f"Sample '{dataset.sample_names[i]}' has zero positive reference counts")
            ratios = np.log(sub_nz[i, pos_idx]) - log_geom_means[pos_idx]
            size_factors[i] = float(np.exp(np.median(ratios)))

        return self._build_from_size_factors(dataset, size_factors)


class IterativeNormalizer(BaseNormalizer):
    """Estimate sample size factors by alternating NB dispersion updates and likelihood optimization.

    Alternates between updating intercept-only Negative Binomial method-of-moments/trimmed
    dispersions and maximizing the upper `(1 - trim_quantile)` fraction of gene log-likelihoods
    with respect to sample log-size factors via L-BFGS-B (Love, Huber & Anders, 2014).

    Args:
        max_iter: Maximum outer alternating iterations.
        tol: Sum-of-squared log-size-factor change convergence threshold.
        trim_quantile: Lower tail fraction of gene log-likelihoods excluded to resist DE genes.
        min_mu: Minimum fitted mean bound for numerical stability.
        min_disp: Minimum dispersion bound.
    """

    method_name = "iterative"

    def __init__(
        self,
        max_iter: int = 10,
        tol: float = 1e-5,
        trim_quantile: float = 0.05,
        min_mu: float = 0.5,
        min_disp: float = 1e-8,
    ) -> None:
        """Initialize estimator configuration."""
        self.max_iter = int(max_iter)
        self.tol = float(tol)
        self.trim_quantile = float(trim_quantile)
        self.min_mu = float(min_mu)
        self.min_disp = float(min_disp)
        self.n_iter_run_: int = 0

    @staticmethod
    def _nb_gene_loglik(counts: np.ndarray, mu: np.ndarray, alpha: np.ndarray) -> np.ndarray:
        """Compute per-gene Negative Binomial log-likelihood summed across samples."""
        r = (1.0 / alpha)[None, :]
        ll = (
            gammaln(counts + r)
            - gammaln(r)
            - gammaln(counts + 1.0)
            + r * (np.log(r) - np.log(r + mu))
            + counts * (np.log(mu) - np.log(r + mu))
        )
        return np.sum(ll, axis=0)

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate iterative likelihood-based size factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.
        """
        counts = dataset.counts
        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            zero_samples = [dataset.sample_names[i] for i in np.flatnonzero(libs <= 0)]
            raise DataValidationError(f"Samples with zero total counts cannot be normalized: {zero_samples}")
        nz_mask = np.sum(counts > 0, axis=0) > 0
        if not np.any(nz_mask):
            raise DataValidationError("Iterative normalization requires at least one non-zero gene")
        counts_nz = counts[:, nz_mask]
        n_samples = dataset.n_samples

        try:
            sf = PosCountsNormalizer().fit(dataset).size_factors.copy()
        except DataValidationError:
            libs = np.maximum(dataset.library_sizes, 1.0)
            sf = libs / np.exp(np.mean(np.log(libs)))

        for it in range(self.max_iter):
            old_sf = sf.copy()
            norm_c = counts_nz / old_sf[:, None]
            base_means = np.maximum(np.mean(norm_c, axis=0), self.min_mu)
            base_vars = np.var(norm_c, axis=0, ddof=1) if n_samples > 1 else base_means
            inv_sf_mean = float(np.mean(1.0 / old_sf))
            alpha_mom = (base_vars - inv_sf_mean * base_means) / np.maximum(base_means**2, 1e-12)
            pos_alpha = alpha_mom[alpha_mom > self.min_disp]
            med_alpha = float(np.median(pos_alpha)) if pos_alpha.size > 0 else 0.1
            alpha = np.clip(0.5 * np.maximum(alpha_mom, self.min_disp) + 0.5 * med_alpha, self.min_disp, 10.0)

            def _objective(log_s: np.ndarray) -> float:
                """Compute negative trimmed sum of Negative Binomial gene log-likelihoods."""
                cand_sf = np.exp(log_s - np.mean(log_s))
                mu = np.maximum(cand_sf[:, None] * base_means[None, :], self.min_mu)
                ll = self._nb_gene_loglik(counts_nz, mu, alpha)
                cutoff = np.quantile(ll, self.trim_quantile)
                return -float(np.sum(ll[ll >= cutoff]))

            res = minimize(_objective, np.log(old_sf), method="L-BFGS-B")
            if res.success and np.all(np.isfinite(res.x)):
                sf = np.exp(res.x - np.mean(res.x))
            else:
                sf = old_sf
                self.n_iter_run_ = it + 1
                break

            self.n_iter_run_ = it + 1
            if it >= 1 and float(np.sum((np.log(sf) - np.log(old_sf)) ** 2)) < self.tol:
                break

        return self._build_from_size_factors(dataset, sf)
