#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Quasi-Likelihood Empirical Bayes F-squeezed and Fixed-BCV dispersion estimators for pydiffexp.

Features:
    - QuasiLikelihoodDispersionEstimator: Fits Negative Binomial trended dispersions via Cox-Reid
      APL, computes gene-level residual NB unit deviances, and shrinks residual quasi-dispersions
      $s_j^2 = D_j / \\text{df}_{\\text{resid}}$ via exact Smyth (2004) trigamma moment matching
      (`squeeze_var`) around a robust abundance trend.
    - FixedBCVDispersionEstimator: Assigns constant $\\alpha = \\text{BCV}^2$ for unreplicated
      experimental designs where $N = K$.

Configuration:
    - Instantiated via `create_dispersion_estimator('ql')` or `create_dispersion_estimator('fixed_bcv', bcv=0.4)`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - squeeze_var: Smyth (2004) Empirical Bayes inverse-chi-square variance shrinkage via trigamma inversion.
    - QuasiLikelihoodDispersionEstimator: Trended NB + Empirical Bayes squeezed quasi-dispersion estimator.
    - FixedBCVDispersionEstimator: Constant biological-coefficient-of-variation dispersion estimator.

References:
    - Smyth, G. K. (2004). Linear models and empirical bayes methods for assessing differential
      expression in microarray experiments. Statistical Applications in Genetics and Molecular
      Biology, 3(1), Article 3.
    - Lun, A. T. L., Chen, Y., & Smyth, G. K. (2016). It's DE-licious: A recipe for differential
      expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR.
      Methods in Molecular Biology, 1418, 391-416.
    - Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K. (2025). edgeR v4:
      powerful differential analysis of sequencing data with expanded functionality and
      improved support for small counts and larger datasets. Nucleic Acids Research, 53(2), gkaf018.

:Created: May 14, 2025
:Updated: October 11, 2026
:Author: Naveen Duhan
:Version: 0.4.0
"""

from __future__ import annotations

from typing import Tuple

import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, polygamma
from scipy.stats import median_abs_deviation

from ..dataset import DiffExpDataset
from ..design import DesignSpec
from ..exceptions import DataValidationError, DesignMatrixError
from ..glm import fit_nb_glm
from ..normalization.base import NormalizationResult
from .base import BaseDispersionEstimator, DispersionResult, fit_local_lowess_trend
from .profile_apl import ProfileAPLDispersionEstimator

__author__ = "Naveen Duhan"

_NORMAL_MAD_SCALE = 0.6744897501960817  # norm.ppf(0.75), equivalent to scale='normal'


def _invert_trigamma(target: float) -> float:
    """Solve $\\psi_1(x) = \\text{target}$ for $x > 0$ via asymptotic init + Brent bracketing.

    Args:
        target: Positive target trigamma value.

    Returns:
        Solution $x > 0$ such that `polygamma(1, x) == target` (or `np.inf` if `target <= 1e-7`).
    """
    if not np.isfinite(target) or target <= 1e-7:
        return float("inf")
    if target > 1e6:
        return 1.0 / np.sqrt(target)

    # Smyth (2004) accurate asymptotic starting point: psi_1(x) ~ 1/x + 1/(2x^2) => x ~ 0.5 + 1/target
    x_guess = 0.5 + 1.0 / target
    lo = max(1e-6, 0.1 * x_guess)
    hi = max(10.0, 10.0 * x_guess)
    while float(polygamma(1, lo)) <= target:
        lo *= 0.1
    while float(polygamma(1, hi)) >= target:
        hi *= 10.0
    root = brentq(lambda x: float(polygamma(1, x)) - target, lo, hi, xtol=1e-10, full_output=False)
    return float(root[0]) if isinstance(root, tuple) else float(root)


def squeeze_var(
    s2: np.ndarray,
    df_residual: int,
    covariate: np.ndarray | None = None,
    robust_winsor_tail: Tuple[float, float] = (0.05, 0.10),
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Shrink gene-level residual variances $s_j^2$ via Smyth (2004) Empirical Bayes F-moderation.

    Models $s_j^2 \\mid \\sigma_j^2 \\sim \\sigma_j^2 \\chi^2_d / d$ with scaled inverse-$\\chi^2$ prior
    on $\\sigma_j^2$, estimating prior degrees of freedom $d_0$ and bias-corrected prior scale
    $s_{0j}^2$ from log-variance residuals via exact digamma/trigamma moment equations.

    Args:
        s2: Non-negative residual variance / quasi-dispersion estimates of shape `(n_valid,)`.
        df_residual: Residual degrees of freedom $d = N - K \\ge 1$.
        covariate: Optional abundance covariate (e.g., `ave_log_cpm`) for trended prior scale $s_{0j}^2$.
        robust_winsor_tail: Lower and upper tail quantiles Winsorized when estimating excess log-variance.

    Returns:
        Tuple `(s2_post, s2_prior, df_prior)`.
    """
    d = float(max(1, df_residual))
    s2_floored = np.maximum(np.asarray(s2, dtype=np.float64), 1e-8)
    z = np.log(s2_floored)

    # Expected mean and variance of log(chi^2_d / d)
    e_log_chisq = float(digamma(d / 2.0) - np.log(d / 2.0))
    v_log_chisq = float(polygamma(1, d / 2.0))

    if covariate is not None and s2_floored.size >= 12:
        # Fit smooth LOWESS trend on exp(z) vs shifted positive covariate
        cov_arr = np.asarray(covariate, dtype=np.float64)
        shifted_cov = np.exp(cov_arr - np.min(cov_arr)) + 1.0
        trend_fn, _ = fit_local_lowess_trend(shifted_cov, np.exp(z), span=0.45, n_knots=48)
        z_trend = np.log(np.maximum(trend_fn(shifted_cov), 1e-8))
    else:
        z_trend = np.full_like(z, float(np.median(z)))

    resid = z - z_trend
    lo_q, hi_q = np.quantile(resid, [robust_winsor_tail[0], 1.0 - robust_winsor_tail[1]])
    resid_win = np.clip(resid, lo_q, hi_q)
    mad_sd = float(median_abs_deviation(resid, scale=_NORMAL_MAD_SCALE, nan_policy="omit"))
    emp_var = max(float(np.var(resid_win, ddof=1)) if resid.size > 1 else 0.0, 0.5 * (mad_sd**2))

    excess_trigamma = emp_var - v_log_chisq
    if excess_trigamma <= 1e-6:
        # Essentially homogeneous quasi-dispersions: strong shrinkage (d0 = 1e4 finite cap for F-dist stability)
        d0 = 1e4
    else:
        d0 = min(1e4, 2.0 * _invert_trigamma(excess_trigamma))

    # Digamma bias correction for log(s0^2): E[z] = log(s0^2) + e_log_chisq - (digamma(d0/2) - log(d0/2))
    e_prior_term = float(digamma(d0 / 2.0) - np.log(d0 / 2.0))
    mean_shift = float(np.mean(resid_win)) - e_log_chisq + e_prior_term
    s2_prior = np.exp(z_trend + mean_shift)

    s2_post = (d0 * s2_prior + d * s2_floored) / (d0 + d)
    return s2_post, s2_prior, float(d0)


class QuasiLikelihoodDispersionEstimator(BaseDispersionEstimator):
    """Quasi-Likelihood Empirical Bayes dispersion estimator (`ql`).

    Combines abundance-trended Negative Binomial Cox-Reid dispersion estimation with Smyth (2004)
    Empirical Bayes F-squeezed residual deviance quasi-dispersions $\\tilde{s}_j^2$ (Lun, Chen &
    Smyth, 2016; Chen et al., 2025).

    Args:
        abundance_trend: Whether to fit an abundance-dependent prior trend $s_{0j}^2$ across `ave_log_cpm`.
        n_grid: Number of spline grid points for the underlying NB trended APL fit.
        min_disp: Floor on Negative Binomial trended dispersions.
        max_disp: Ceiling on Negative Binomial trended dispersions.
    """

    method_name = "ql"

    def __init__(
        self,
        abundance_trend: bool = True,
        n_grid: int = 24,
        min_disp: float = 1e-4,
        max_disp: float = 4.0,
    ) -> None:
        """Initialize estimator configuration."""
        self.abundance_trend = bool(abundance_trend)
        self.n_grid = int(n_grid)
        self.min_disp = float(min_disp)
        self.max_disp = float(max_disp)

    def fit(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
    ) -> DispersionResult:
        """Estimate NB trended dispersions and Empirical Bayes squeezed quasi-dispersions.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled DesignSpec (`df_residual >= 1`).
            normalization: Unified NormalizationResult.

        Returns:
            Populated DispersionResult containing `dispersions`, `ql_s2_raw`, `ql_s2_prior`,
            `ql_s2_post`, `ql_df_prior`, and `ql_df_residual`.
        """
        if design.df_residual < 1:
            raise DesignMatrixError(
                "Quasi-likelihood dispersion estimation requires biological replicates (df_residual >= 1)"
            )

        nb_trend_res = ProfileAPLDispersionEstimator(
            mode="trended",
            n_grid=self.n_grid,
            min_disp=self.min_disp,
            max_disp=self.max_disp,
        ).fit(dataset, design, normalization)

        counts = dataset.counts
        n_genes = dataset.n_genes
        all_zero = np.sum(counts, axis=0) == 0
        valid_mask = (~all_zero) & np.isfinite(nb_trend_res.dispersions) & (nb_trend_res.dispersions > 0)
        v_idx = np.flatnonzero(valid_mask)

        s2_raw_full = np.full(n_genes, np.nan, dtype=np.float64)
        s2_prior_full = np.full(n_genes, np.nan, dtype=np.float64)
        s2_post_full = np.full(n_genes, np.nan, dtype=np.float64)

        if v_idx.size == 0:
            return DispersionResult(
                method="ql",
                dispersions=nb_trend_res.dispersions,
                trend_dispersions=nb_trend_res.trend_dispersions,
                common_dispersion=nb_trend_res.common_dispersion,
                ql_s2_raw=s2_raw_full,
                ql_s2_prior=s2_prior_full,
                ql_s2_post=s2_post_full,
                ql_df_prior=0.0,
                ql_df_residual=design.df_residual,
                trend_params=nb_trend_res.trend_params,
            )

        glm_fit = fit_nb_glm(
            counts=counts[:, v_idx],
            design=design.matrix,
            log_offsets=normalization.log_offsets[:, v_idx],
            dispersions=nb_trend_res.dispersions[v_idx],
            ridge_lambda=np.full(design.n_params, 1e-10, dtype=np.float64),
            min_mu=1e-4,
            compute_diagnostics=False,
        )
        # Adjust per-gene residual degrees of freedom for structural all-zero fitted groups
        # (Lun & Smyth, 2017, Nucleic Acids Research, 45(15), e139).
        df_eff = np.full(v_idx.size, float(design.df_residual), dtype=np.float64)
        has_dead = np.any(glm_fit.mu <= 2e-4, axis=0)
        if np.any(has_dead):
            for local_g in np.flatnonzero(has_dead):
                alive = glm_fit.mu[:, local_g] > 2e-4
                n_alive = int(np.sum(alive))
                if n_alive > 0:
                    rk = int(np.linalg.matrix_rank(design.matrix[alive, :]))
                    df_eff[local_g] = float(max(1, n_alive - rk))
        s2_raw = glm_fit.deviance / df_eff
        cov_vec = normalization.ave_log_cpm[v_idx] if self.abundance_trend else None
        s2_post, s2_prior, df_prior = squeeze_var(s2_raw, design.df_residual, covariate=cov_vec)

        s2_raw_full[v_idx] = s2_raw
        s2_prior_full[v_idx] = s2_prior
        s2_post_full[v_idx] = s2_post

        return DispersionResult(
            method="ql",
            dispersions=nb_trend_res.dispersions,
            gene_wise_dispersions=nb_trend_res.gene_wise_dispersions,
            trend_dispersions=nb_trend_res.trend_dispersions,
            common_dispersion=nb_trend_res.common_dispersion,
            ql_s2_raw=s2_raw_full,
            ql_s2_prior=s2_prior_full,
            ql_s2_post=s2_post_full,
            ql_df_prior=df_prior,
            ql_df_residual=design.df_residual,
            trend_params=nb_trend_res.trend_params,
        )


class FixedBCVDispersionEstimator(BaseDispersionEstimator):
    """Fixed Biological Coefficient of Variation dispersion assignment (`alpha = bcv**2`).

    Designed for exploratory differential expression in unreplicated experiments (`df_residual == 0`)
    where biological overdispersion cannot be estimated from data (Robinson, McCarthy & Smyth, 2010).

    Args:
        bcv: Assumed biological coefficient of variation (e.g., 0.4 for outbred cohorts, 0.2 for cell lines,
            0.1 for genetically identical technical/inbred cohorts; default 0.4).
    """

    method_name = "fixed_bcv"

    def __init__(self, bcv: float = 0.4) -> None:
        """Initialize estimator configuration."""
        if bcv <= 0 or not np.isfinite(bcv):
            raise DataValidationError("bcv must be a strictly positive finite float")
        self.bcv = float(bcv)

    def fit(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
    ) -> DispersionResult:
        """Assign constant $\\alpha = \\text{bcv}^2$ to all non-zero genes.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled DesignSpec.
            normalization: Unified NormalizationResult.

        Returns:
            Populated DispersionResult.
        """
        del design, normalization
        alpha_val = self.bcv**2
        all_zero = np.sum(dataset.counts, axis=0) == 0
        disp = np.where(all_zero, np.nan, alpha_val)
        return DispersionResult(
            method="fixed_bcv",
            dispersions=disp,
            trend_dispersions=disp.copy(),
            common_dispersion=alpha_val,
            trend_params={"fit_type": "fixed_bcv", "a0": alpha_val, "a1": 0.0},
        )
