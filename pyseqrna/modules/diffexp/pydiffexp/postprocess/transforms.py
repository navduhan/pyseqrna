#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Variance-stabilizing and regularized log count transformations (`vst`, `rlog`, `moderated_log_cpm`).

Features:
    - `vst`: Exact closed-form variance-stabilizing transformation integrating the mean-dispersion
      relationship $\\alpha(\\mu) = a_0 + a_1 / \\mu$ so transformed values have homoscedastic variance
      across low and high expression while converging to $\\log_2(K_{ij} / s_i)$ at high counts.
    - `rlog`: Empirical Bayes regularized $\\log_2$ transformation shrinking noisy low-count sample
      deviations toward each gene's baseline intercept under a zero-centered Normal prior.
    - `moderated_log_cpm`: Library-size-proportional prior-count moderated $\\log_2$-CPM matrix
      for exploratory PCA, clustering, and co-expression analysis.

Configuration:
    - Can operate either `blind=True` (estimating an intercept-only dispersion trend unsupervised
      so experimental design labels cannot leak into PCA/clustering) or `blind=False` (reusing a
      pre-fitted `DispersionResult`).

Dependencies:
    - numpy, pandas.

Classes / Functions / Exceptions:
    - vst: Closed-form Negative Binomial variance-stabilizing transformation.
    - rlog: Empirical Bayes regularized log2 transformation.
    - moderated_log_cpm: Library-scaled prior-adjusted log2-CPM transformation.

References:
    - Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data.
      Genome Biology, 11(10), R106.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.

:Created: February 2, 2026
:Updated: October 4, 2026
:Author: Naveen Duhan
:Version: 0.6.0
"""

from __future__ import annotations

from typing import Literal, Optional, overload

import numpy as np
import pandas as pd

from ..dataset import DiffExpDataset
from ..design import build_design_matrix
from ..dispersion import DispersionResult, estimate_dispersions
from ..normalization import NormalizationResult, compute_cpm, normalize_counts

__author__ = "Naveen Duhan"


def _ensure_norm_and_disp(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult],
    dispersion: Optional[DispersionResult],
    blind: bool,
    norm_method: str = "poscounts",
) -> tuple[NormalizationResult, DispersionResult]:
    """Ensure NormalizationResult and DispersionResult exist, fitting blind (`~ 1`) if requested."""
    if normalization is not None:
        norm = normalization
    else:
        try:
            norm = normalize_counts(dataset, method=norm_method)
        except Exception:
            norm = normalize_counts(dataset, method="poscounts")
    if dispersion is not None and not blind:
        return norm, dispersion
    blind_design = build_design_matrix(dataset.sample_metadata, "~ 1")
    if blind_design.df_residual >= 1:
        disp = estimate_dispersions(dataset, blind_design, norm, method="map", trend_type="parametric")
    else:
        disp = estimate_dispersions(dataset, blind_design, norm, method="fixed_bcv", bcv=0.2)
    return norm, disp


@overload
def vst(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    dispersion: Optional[DispersionResult] = ...,
    blind: bool = ...,
    as_dataframe: Literal[True] = ...,
) -> pd.DataFrame:
    ...


@overload
def vst(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    dispersion: Optional[DispersionResult] = ...,
    blind: bool = ...,
    *,
    as_dataframe: Literal[False],
) -> np.ndarray:
    ...


@overload
def vst(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    dispersion: Optional[DispersionResult] = ...,
    blind: bool = ...,
    as_dataframe: bool = ...,
) -> pd.DataFrame | np.ndarray:
    ...


def vst(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = None,
    dispersion: Optional[DispersionResult] = None,
    blind: bool = True,
    as_dataframe: bool = True,
) -> pd.DataFrame | np.ndarray:
    """Apply the closed-form Negative Binomial Variance-Stabilizing Transformation (`vst`).

    Uses the exact analytical variance-stabilizing integral for $\\alpha(\\mu) = a_0 + a_1 / \\mu$:
    $$\\text{VST}(q) = \\log_2\\!\\left(\\frac{b + 2 a_0 q + 2 \\sqrt{a_0 q (b + a_0 q)}}{4 a_0}\\right)$$
    where $q = K_{ij} / S_{ij}$ and $b = \\overline{S^{-1}} + a_1$ (Anders & Huber, 2010;
    Love, Huber & Anders, 2014).

    Args:
        dataset: Validated DiffExpDataset.
        normalization: Optional pre-computed NormalizationResult (defaults to `'poscounts'`).
        dispersion: Optional pre-computed DispersionResult (reused when `blind=False`).
        blind: If True, fit an unsupervised intercept-only (`~ 1`) dispersion trend so group labels
            do not influence downstream PCA/clustering.
        as_dataframe: If True, return a `(genes x samples)` DataFrame; else `(n_samples, n_genes)` ndarray.

    Returns:
        Variance-stabilized expression matrix on the $\\log_2$ scale.
    """
    norm, disp = _ensure_norm_and_disp(dataset, normalization, dispersion, blind=blind, norm_method="median_ratio")
    q = norm.normalized_counts
    inv_s_bar = float(np.mean(1.0 / norm.scale_matrix))

    fit_kind = str(disp.trend_params.get("fit_type", "parametric"))
    if fit_kind != "parametric" and disp.trend_dispersions is not None:
        # Numerical quadrature of exact variance-stabilizing integral anchored to log2(q) at high expression
        from scipy.integrate import cumulative_trapezoid

        valid_t = np.isfinite(disp.trend_dispersions) & (disp.trend_dispersions > 0) & (norm.base_mean > 0)
        if np.sum(valid_t) >= 10:
            order = np.argsort(norm.base_mean[valid_t])
            bm_sorted = norm.base_mean[valid_t][order]
            dt_sorted = disp.trend_dispersions[valid_t][order]
            q_max = max(float(np.max(q)), float(bm_sorted[-1]), 1000.0) * 1.05
            u_grid = np.concatenate([[0.0], np.geomspace(1e-3, np.sqrt(q_max), 4096)])
            q_grid = u_grid**2
            alpha_grid = np.interp(q_grid, bm_sorted, dt_sorted, left=float(dt_sorted[0]), right=float(dt_sorted[-1]))
            top_cut = np.quantile(bm_sorted, 0.90)
            a_inf = max(float(np.median(dt_sorted[bm_sorted >= top_cut])), 1e-5)
            integrand = (2.0 * np.sqrt(a_inf)) / (np.log(2.0) * np.sqrt(inv_s_bar + (u_grid**2) * alpha_grid))
            prim = np.concatenate([[0.0], cumulative_trapezoid(integrand, u_grid)])
            q_anchor = max(float(np.quantile(bm_sorted, 0.99)), 100.0)
            prim_anchor = float(np.interp(np.sqrt(q_anchor), u_grid, prim))
            offset_c = np.log2(q_anchor) - prim_anchor
            vst_grid = prim + offset_c
            mat = np.interp(np.sqrt(q), u_grid, vst_grid)
            if as_dataframe:
                df = pd.DataFrame(mat.T, index=dataset.gene_names, columns=dataset.sample_names)
                df.index.name = "Gene"
                return df
            return mat

    cand_a0 = [
        disp.trend_params.get("a0"),
        disp.common_dispersion,
        float(np.nanmedian(disp.dispersions)) if np.any(np.isfinite(disp.dispersions)) else None,
    ]
    a0 = next(
        (float(val) for val in cand_a0 if val is not None and np.isfinite(float(val)) and float(val) > 0.0),
        0.05,
    )
    a0 = max(a0, 1e-5)
    raw_a1 = disp.trend_params.get("a1", 0.0)
    a1_val = float(raw_a1) if raw_a1 is not None else 0.0
    a1 = a1_val if (np.isfinite(a1_val) and a1_val > 0.0) else 0.0
    b = inv_s_bar + a1

    numer = b + 2.0 * a0 * q + 2.0 * np.sqrt(a0 * q * (b + a0 * q))
    mat = np.log2(numer / (4.0 * a0))

    if as_dataframe:
        df = pd.DataFrame(mat.T, index=dataset.gene_names, columns=dataset.sample_names)
        df.index.name = "Gene"
        return df
    return mat


@overload
def rlog(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    dispersion: Optional[DispersionResult] = ...,
    blind: bool = ...,
    as_dataframe: Literal[True] = ...,
    max_iter: int = ...,
    tol: float = ...,
) -> pd.DataFrame:
    ...


@overload
def rlog(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    dispersion: Optional[DispersionResult] = ...,
    blind: bool = ...,
    *,
    as_dataframe: Literal[False],
    max_iter: int = ...,
    tol: float = ...,
) -> np.ndarray:
    ...


@overload
def rlog(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    dispersion: Optional[DispersionResult] = ...,
    blind: bool = ...,
    as_dataframe: bool = ...,
    max_iter: int = ...,
    tol: float = ...,
) -> pd.DataFrame | np.ndarray:
    ...


def rlog(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = None,
    dispersion: Optional[DispersionResult] = None,
    blind: bool = True,
    as_dataframe: bool = True,
    max_iter: int = 25,
    tol: float = 1e-5,
) -> pd.DataFrame | np.ndarray:
    """Apply the Empirical Bayes Regularized Log2 Transformation (`rlog`).

    Fits $\\log_2 \\mu_{ij} = \\log_2 S_{ij} + \\beta_{j0} + \\beta_{ji}$ where sample-specific
    deviations $\\beta_{ji}$ are shrunk toward zero under an Empirical Bayes Normal prior
    $\\beta_{ji} \\sim \\mathcal{N}(0, \\sigma_r^2)$ estimated from upper-quantile count log-ratios
    (Love, Huber & Anders, 2014).

    Args:
        dataset: Validated DiffExpDataset.
        normalization: Optional pre-computed NormalizationResult.
        dispersion: Optional pre-computed DispersionResult.
        blind: If True, estimate dispersions without group knowledge (`~ 1`).
        as_dataframe: If True, return a `(genes x samples)` DataFrame; else `(n_samples, n_genes)` ndarray.
        max_iter: Maximum vectorized ridge-IRLS iterations.
        tol: Convergence tolerance on natural-log sample deviations.

    Returns:
        Regularized $\\log_2$ expression matrix.
    """
    norm, disp = _ensure_norm_and_disp(dataset, normalization, dispersion, blind=blind)
    counts = dataset.counts
    n_samples, n_genes = counts.shape
    off = norm.log_offsets
    norm_c = norm.normalized_counts
    bmean = np.maximum(norm.base_mean, 1e-4)

    alpha = np.where(np.isfinite(disp.dispersions) & (disp.dispersions > 0), disp.dispersions, 0.05)

    # Estimate Empirical Bayes prior variance on sample log-fold deviations around gene baseMean
    expressed = bmean >= 5.0
    if np.any(expressed):
        pseudo_lr = np.log((norm_c[:, expressed] + 0.5) / (bmean[None, expressed] + 0.5))
        # Subtract expected Poisson + NB variance
        expected_v = (1.0 / (bmean[None, expressed] + 0.5)) + alpha[None, expressed]
        excess_v = np.maximum(pseudo_lr**2 - expected_v, 0.0)
        sigma2_prior = float(np.clip(np.quantile(excess_v, 0.90), 0.02, 2.0))
    else:
        sigma2_prior = 0.25

    lam_prior = 1.0 / sigma2_prior
    beta0 = np.log(np.maximum(norm.base_mean, 0.125))  # (n_genes,)
    delta = np.zeros((n_samples, n_genes), dtype=np.float64)  # shrunk sample deviations

    all_zero = np.sum(counts, axis=0) == 0.0
    nz_idx = np.flatnonzero(~all_zero)

    if nz_idx.size > 0:
        y_nz = counts[:, nz_idx]
        off_nz = off[:, nz_idx]
        b0_nz = beta0[nz_idx]
        al_nz = alpha[nz_idx]
        d_nz = delta[:, nz_idx]

        for _ in range(max_iter):
            eta = off_nz + b0_nz[None, :] + d_nz
            mu = np.maximum(np.exp(np.clip(eta, -30.0, 30.0)), 1e-4)
            w = mu / (1.0 + al_nz[None, :] * mu)
            score_d = (y_nz - mu) / (1.0 + al_nz[None, :] * mu) - lam_prior * d_nz
            hess_d = w + lam_prior
            step_d = np.clip(score_d / hess_d, -3.0, 3.0)
            d_new = d_nz + step_d
            # Recenter sample deviations so mean_i(d_ij) == 0 and absorb shift into beta0
            mean_shift = np.mean(d_new, axis=0)
            d_new = d_new - mean_shift[None, :]
            b0_nz = b0_nz + mean_shift
            max_chg = float(np.max(np.abs(d_new - d_nz)))
            d_nz = d_new
            if max_chg < tol:
                break

        beta0[nz_idx] = b0_nz
        delta[:, nz_idx] = d_nz

    rlog_mat = (beta0[None, :] + delta) / np.log(2.0)
    if np.any(all_zero):
        min_baseline = float(np.min(rlog_mat[:, ~all_zero])) if np.any(~all_zero) else 0.0
        rlog_mat[:, all_zero] = min_baseline

    if as_dataframe:
        df = pd.DataFrame(rlog_mat.T, index=dataset.gene_names, columns=dataset.sample_names)
        df.index.name = "Gene"
        return df
    return rlog_mat


@overload
def moderated_log_cpm(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    norm_method: str = ...,
    prior_count: float = ...,
    as_dataframe: Literal[True] = ...,
) -> pd.DataFrame:
    ...


@overload
def moderated_log_cpm(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    norm_method: str = ...,
    prior_count: float = ...,
    *,
    as_dataframe: Literal[False],
) -> np.ndarray:
    ...


@overload
def moderated_log_cpm(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = ...,
    norm_method: str = ...,
    prior_count: float = ...,
    as_dataframe: bool = ...,
) -> pd.DataFrame | np.ndarray:
    ...


def moderated_log_cpm(
    dataset: DiffExpDataset,
    normalization: Optional[NormalizationResult] = None,
    norm_method: str = "tmm",
    prior_count: float = 2.0,
    as_dataframe: bool = True,
) -> pd.DataFrame | np.ndarray:
    """Compute library-scaled prior-adjusted $\\log_2$-CPM matrix for exploratory visualization.

    Args:
        dataset: Validated DiffExpDataset.
        normalization: Optional pre-computed NormalizationResult.
        norm_method: Normalization strategy used when `normalization` is None (default `'tmm'`).
        prior_count: Average prior count added proportionally to effective library sizes (default 2.0).
        as_dataframe: If True, return `(genes x samples)` DataFrame; else `(n_samples, n_genes)` ndarray.

    Returns:
        Moderated $\\log_2$-CPM matrix.
    """
    if normalization is not None:
        norm = normalization
    else:
        try:
            norm = normalize_counts(dataset, method=norm_method)
        except Exception:
            norm = normalize_counts(dataset, method="poscounts")
    lcpm = compute_cpm(dataset.counts, norm.effective_library_sizes, log=True, prior_count=prior_count)
    if as_dataframe:
        df = pd.DataFrame(lcpm.T, index=dataset.gene_names, columns=dataset.sample_names)
        df.index.name = "Gene"
        return df
    return lcpm
