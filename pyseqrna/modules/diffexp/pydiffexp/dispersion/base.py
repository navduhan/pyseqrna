#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Base dispersion result contract and estimator interface for pydiffexp.

Features:
    - Defines `DispersionResult`, a unified container storing primary Negative Binomial
      dispersions alongside gene-wise MLEs, abundance trends, common dispersion, outlier masks,
      asymptotic trend parameters (for closed-form VST), and Empirical Bayes squeezed
      quasi-likelihood variance parameters (`ql_s2_post`, `ql_df_prior`).

Configuration:
    - Returned by all concrete dispersion estimators and consumed interchangeably by
      Wald, LRT, QLF, TREAT, fold-change shrinkage, and variance-stabilizing transforms.

Dependencies:
    - numpy, pandas.

Classes / Functions / Exceptions:
    - DispersionResult: Standardized dispersion and quasi-dispersion result bundle.
    - BaseDispersionEstimator: Abstract base class for dispersion estimation strategies.
    - fit_parametric_trend: Gamma-family IRLS fit of $\\alpha(\\mu) = a_0 + a_1 / \\mu$.
    - fit_local_lowess_trend: Tricube-weighted local linear regression in $(\\log \\mu, \\log \\alpha)$.

References:
    - Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data.
      Genome Biology, 11(10), R106.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: March 4, 2025
:Updated: June 19, 2026
:Author: Naveen Duhan
:Version: 0.4.0
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator

from ..dataset import DiffExpDataset
from ..design import DesignSpec
from ..normalization.base import NormalizationResult

__author__ = "Naveen Duhan"


@dataclass
class DispersionResult:
    """Unified dispersion and quasi-likelihood variance bundle across all estimators.

    Args:
        method: Identifier of the dispersion method ('map', 'tagwise', 'trended', 'common', 'ql', 'fixed_bcv').
        dispersions: Primary Negative Binomial dispersion $\\alpha_j$ of shape (n_genes,).
        gene_wise_dispersions: Optional unshrunk gene-wise dispersion estimates of shape (n_genes,).
        trend_dispersions: Optional abundance-trend fitted dispersions of shape (n_genes,).
        common_dispersion: Optional global scalar dispersion $\\hat{\\alpha}_{\\text{common}}$.
        prior_var: Optional Gaussian log-dispersion prior variance $\\sigma_0^2$ (for 'map').
        prior_df: Optional Empirical Bayes prior degrees of freedom (for 'tagwise').
        outliers: Optional boolean outlier indicator of shape (n_genes,).
        ql_s2_raw: Optional raw residual deviance quasi-dispersion $s_j^2$ of shape (n_genes,).
        ql_s2_prior: Optional prior quasi-dispersion $s_{0j}^2$ of shape (n_genes,).
        ql_s2_post: Optional Empirical Bayes squeezed posterior quasi-dispersion $\\tilde{s}_j^2$.
        ql_df_prior: Optional Empirical Bayes quasi-likelihood prior degrees of freedom $d_0$.
        ql_df_residual: Optional residual degrees of freedom $N - K$.
        trend_params: Dictionary storing fitted trend coefficients (`'a0'`, `'a1'`) for closed-form VST.
    """

    method: str
    dispersions: np.ndarray
    gene_wise_dispersions: Optional[np.ndarray] = None
    trend_dispersions: Optional[np.ndarray] = None
    common_dispersion: Optional[float] = None
    prior_var: Optional[float] = None
    prior_df: Optional[float] = None
    outliers: Optional[np.ndarray] = None
    ql_s2_raw: Optional[np.ndarray] = None
    ql_s2_prior: Optional[np.ndarray] = None
    ql_s2_post: Optional[np.ndarray] = None
    ql_df_prior: Optional[float] = None
    ql_df_residual: Optional[int] = None
    ql_df_residual_vec: Optional[np.ndarray] = None
    trend_params: Dict[str, Any] = field(default_factory=dict)

    def to_gene_dataframe(self, gene_names: Optional[list[str]] = None) -> pd.DataFrame:
        """Export per-gene dispersion diagnostics as a tidy DataFrame.

        Args:
            gene_names: Optional ordered list of gene IDs.

        Returns:
            DataFrame containing dispersion estimates and available diagnostic columns.
        """
        idx = gene_names if gene_names is not None else [f"Gene_{i}" for i in range(len(self.dispersions))]
        cols: dict[str, Any] = {"Gene": idx, "dispersion": self.dispersions}
        if self.gene_wise_dispersions is not None:
            cols["gene_wise_dispersion"] = self.gene_wise_dispersions
        if self.trend_dispersions is not None:
            cols["trend_dispersion"] = self.trend_dispersions
        if self.outliers is not None:
            cols["dispersion_outlier"] = self.outliers
        if self.ql_s2_raw is not None:
            cols["ql_s2_raw"] = self.ql_s2_raw
        if self.ql_s2_post is not None:
            cols["ql_s2_post"] = self.ql_s2_post
        return pd.DataFrame(cols)


def fit_parametric_trend(
    means: np.ndarray,
    dispersions: np.ndarray,
    max_iter: int = 11,
    tol: float = 1e-6,
) -> Tuple[Callable[[np.ndarray], np.ndarray], Dict[str, Any]]:
    """Fit parametric Gamma-family dispersion trend $\\alpha(\\mu) = a_0 + a_1 / \\mu$ via IRLS.

    Iteratively fits an identity-link Gamma GLM (`Var(y) = mu^2`, so IRLS weights are $1 / \\hat{\\alpha}^2$)
    with step-halving feasibility protection while excluding extreme residual outliers
    ($\\alpha / \\hat{\\alpha} \\notin (10^{-4}, 15)$) prior to each outer step (Love, Huber & Anders, 2014).

    Args:
        means: Positive mean expression values of shape (n_valid,).
        dispersions: Positive gene-wise dispersion estimates of shape (n_valid,).
        max_iter: Maximum outlier-trimmed IRLS outer iterations (default 11, matching `iter <= 10`).
        tol: Sum-of-squared log-parameter change convergence threshold.

    Returns:
        Tuple `(trend_fn, {'fit_type': 'parametric', 'a0': asympt_disp, 'a1': extra_pois})`.

    Raises:
        RuntimeError: If Gamma IRLS fails to converge or yields non-positive coefficients.
    """
    m = np.maximum(np.asarray(means, dtype=np.float64), 1e-8)
    y = np.asarray(dispersions, dtype=np.float64)
    coefs = np.array([0.1, 1.0], dtype=np.float64)
    outer_converged = False

    for _ in range(max_iter):
        pred_all = coefs[0] + coefs[1] / m
        ratios = y / np.maximum(pred_all, 1e-15)
        keep = (ratios > 1e-4) & (ratios < 15.0)
        if int(np.sum(keep)) < 4:
            raise RuntimeError("Insufficient inlier genes for parametric dispersion trend")

        x_sub = np.column_stack([np.ones(int(np.sum(keep)), dtype=np.float64), 1.0 / m[keep]])
        y_sub = np.maximum(y[keep], 1e-15)
        old_coefs = coefs.copy()

        # Inner Gamma(link="identity") IRLS with glm.fit step-halving and deviance convergence
        beta_in = coefs.copy()
        eta = x_sub @ beta_in
        if np.any(eta <= 0.0):
            beta_in = np.array([max(float(np.median(y_sub)), 1e-4), 1e-3], dtype=np.float64)
            eta = x_sub @ beta_in
        dev_prev = float(2.0 * np.sum((y_sub - eta) / eta - np.log(y_sub / eta)))
        inner_converged = False

        for _inner in range(25):
            w = 1.0 / (eta**2)
            xtwx = x_sub.T @ (x_sub * w[:, None])
            xtwy = x_sub.T @ (w * y_sub)
            try:
                beta_cand = np.linalg.solve(xtwx, xtwy)
            except np.linalg.LinAlgError:
                beta_cand = np.linalg.lstsq(xtwx, xtwy, rcond=None)[0]

            eta_cand = x_sub @ beta_cand
            halvings = 0
            while np.any(eta_cand <= 0.0) and halvings < 20:
                beta_cand = 0.5 * (beta_cand + beta_in)
                eta_cand = x_sub @ beta_cand
                halvings += 1
            if np.any(eta_cand <= 0.0):
                raise RuntimeError("Non-positive fitted values in parametric Gamma trend")

            dev_new = float(2.0 * np.sum((y_sub - eta_cand) / eta_cand - np.log(y_sub / eta_cand)))
            beta_in = beta_cand
            eta = eta_cand
            if abs(dev_new - dev_prev) / (0.1 + abs(dev_new)) < 1e-8:
                inner_converged = True
                break
            dev_prev = dev_new

        coefs = beta_in
        if not np.all(np.isfinite(coefs)) or np.any(coefs <= 0.0):
            raise RuntimeError("Parametric dispersion coefficients became non-positive")
        if inner_converged and float(np.sum(np.log(coefs / old_coefs) ** 2)) < tol:
            outer_converged = True
            break

    if not outer_converged:
        raise RuntimeError("Parametric dispersion trend did not converge")

    a0, a1 = float(coefs[0]), float(coefs[1])

    def _predict(mu_vals: np.ndarray) -> np.ndarray:
        """Evaluate parametric Gamma dispersion curve at `mu_vals`."""
        arr = np.maximum(np.asarray(mu_vals, dtype=np.float64), 1e-8)
        return a0 + a1 / arr

    return _predict, {"fit_type": "parametric", "a0": a0, "a1": a1}


def fit_local_lowess_trend(
    means: np.ndarray,
    dispersions: np.ndarray,
    span: float = 0.35,
    n_knots: int = 64,
) -> Tuple[Callable[[np.ndarray], np.ndarray], Dict[str, Any]]:
    """Fit tricube-weighted local linear regression (LOWESS) of $\\log \\alpha$ on $\\log \\mu$.

    Evaluates local weighted linear regressions at `n_knots` quantile-spaced evaluation points in
    $\\log \\mu$ with one Huber/bisquare robustness pass, then constructs a monotone-preserving
    `PchipInterpolator` for fast vectorized prediction (Anders & Huber, 2010; Loader, 1999).

    Args:
        means: Positive mean expression values of shape (n_valid,).
        dispersions: Positive gene-wise dispersion values of shape (n_valid,).
        span: Fraction of nearest neighbors included in each local tricube window.
        n_knots: Number of quantile evaluation knots.

    Returns:
        Tuple `(trend_fn, params_dict)` including approximate asymptotic `a0` and `a1`.
    """
    lx = np.log(np.maximum(np.asarray(means, dtype=np.float64), 1e-8))
    ly = np.log(np.maximum(np.asarray(dispersions, dtype=np.float64), 1e-10))
    n = lx.size
    if n < 6:
        med = float(np.exp(np.median(ly)))
        return (lambda mu_vals: np.full_like(np.asarray(mu_vals, dtype=np.float64), med)), {
            "fit_type": "local",
            "a0": med,
            "a1": 0.0,
        }

    k_nn = max(4, min(n, int(np.ceil(span * n))))
    quantiles = np.linspace(0.0, 1.0, min(n_knots, n))
    knots = np.unique(np.quantile(lx, quantiles))
    if knots.size < 2:
        med = float(np.exp(np.median(ly)))
        return (lambda mu_vals: np.full_like(np.asarray(mu_vals, dtype=np.float64), med)), {
            "fit_type": "local",
            "a0": med,
            "a1": 0.0,
        }

    def _eval_knots(rob_weights: np.ndarray) -> np.ndarray:
        """Evaluate tricube-weighted local linear fits across quantile knots."""
        y_hat = np.empty(knots.size, dtype=np.float64)
        for idx, x0 in enumerate(knots):
            dists = np.abs(lx - x0)
            part_idx = np.argpartition(dists, k_nn - 1)[:k_nn]
            h = float(np.max(dists[part_idx]))
            if h <= 1e-12:
                y_hat[idx] = float(np.mean(ly[part_idx]))
                continue
            u = np.clip(dists[part_idx] / h, 0.0, 1.0)
            w = ((1.0 - u**3) ** 3) * rob_weights[part_idx]
            if np.sum(w) <= 1e-12:
                y_hat[idx] = float(np.mean(ly[part_idx]))
                continue
            dx = lx[part_idx] - x0
            sw = np.sum(w)
            swx = np.sum(w * dx)
            swx2 = np.sum(w * dx * dx)
            swy = np.sum(w * ly[part_idx])
            swxy = np.sum(w * dx * ly[part_idx])
            det = sw * swx2 - swx * swx
            if det > 1e-12:
                y_hat[idx] = float((swx2 * swy - swx * swxy) / det)
            else:
                y_hat[idx] = float(swy / sw)
        return y_hat

    knot_vals = _eval_knots(np.ones(n, dtype=np.float64))
    interp_init = PchipInterpolator(knots, knot_vals, extrapolate=True)
    resid = np.abs(ly - np.clip(interp_init(lx), np.min(knot_vals) - 2.0, np.max(knot_vals) + 2.0))
    mad6 = 6.0 * max(float(np.median(resid)), 1e-4)
    bisquare = np.where(resid < mad6, (1.0 - (resid / mad6) ** 2) ** 2, 0.0)
    knot_vals = _eval_knots(bisquare)

    pchip = PchipInterpolator(knots, knot_vals, extrapolate=True)
    lo_x, hi_x = float(knots[0]), float(knots[-1])

    def _predict(mu_vals: np.ndarray) -> np.ndarray:
        """Evaluate PCHIP-interpolated local LOWESS dispersion curve at `mu_vals`."""
        lmu = np.clip(np.log(np.maximum(np.asarray(mu_vals, dtype=np.float64), 1e-8)), lo_x, hi_x)
        return np.exp(pchip(lmu))

    high_tail = float(np.exp(knot_vals[-1]))
    low_val = float(np.exp(knot_vals[0]))
    a1_approx = max(0.0, (low_val - high_tail) * float(np.exp(lo_x)))
    return _predict, {"fit_type": "local", "a0": high_tail, "a1": a1_approx}


class BaseDispersionEstimator(ABC):
    """Abstract base class for all dispersion estimation strategies."""

    method_name: str = "base"

    @abstractmethod
    def fit(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
    ) -> DispersionResult:
        """Estimate gene dispersions given normalized offsets and experimental design.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled full-rank DesignSpec.
            normalization: Unified NormalizationResult providing `log_offsets`, `base_mean`, and `ave_log_cpm`.

        Returns:
            Populated DispersionResult.
        """
