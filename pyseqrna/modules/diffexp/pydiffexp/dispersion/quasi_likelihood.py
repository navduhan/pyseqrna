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

from typing import Tuple, Union

import numpy as np
from scipy.optimize import brentq
from scipy.special import digamma, polygamma

from ..dataset import DiffExpDataset
from ..design import DesignSpec
from ..exceptions import DataValidationError, DesignMatrixError
from ..glm import fit_nb_glm
from ..normalization.base import NormalizationResult
from .base import BaseDispersionEstimator, DispersionResult
from .profile_apl import ProfileAPLDispersionEstimator

__author__ = "Naveen Duhan"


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


def _natural_cubic_spline_basis(x: np.ndarray, knots_all: np.ndarray) -> np.ndarray:
    """Construct natural cubic regression spline basis with intercept matching R `splines::ns`.

    Uses the Hastie, Tibshirani & Friedman (2009, Eq. 5.4-5.5) truncated-power natural spline
    representation over ordered boundary and interior knots `knots_all` (`K >= 2` knots yields
    `1 + (K - 1) = K` basis columns including the constant intercept, linear beyond boundary knots).
    """
    xv = np.asarray(x, dtype=np.float64)
    k = len(knots_all)
    if k < 2:
        return np.column_stack([np.ones_like(xv), xv])
    cols = [np.ones_like(xv), xv]
    xi_km1 = knots_all[-2]
    xi_k = knots_all[-1]
    denom_last = max(xi_k - xi_km1, 1e-12)

    def _d_func(knot_j: float) -> np.ndarray:
        t1 = np.maximum(0.0, xv - knot_j) ** 3
        t2 = np.maximum(0.0, xv - xi_k) ** 3
        return (t1 - t2) / max(xi_k - knot_j, 1e-12)

    if k > 2:
        d_km1 = (np.maximum(0.0, xv - xi_km1) ** 3 - np.maximum(0.0, xv - xi_k) ** 3) / denom_last
        for j in range(k - 2):
            cols.append(_d_func(float(knots_all[j])) - d_km1)
    return np.column_stack(cols)


def squeeze_var(
    s2: np.ndarray,
    df_residual: Union[int, float, np.ndarray],
    covariate: np.ndarray | None = None,
    robust_winsor_tail: Tuple[float, float] = (0.05, 0.10),
) -> Tuple[np.ndarray, np.ndarray, float]:
    """Shrink gene-level residual variances $s_j^2$ via Smyth (2004) Empirical Bayes F-moderation.

    Implements the exact `limma::fitFDist` / `squeezeVar` log-F moment matching algorithm
    (Smyth, 2004; Lun, Chen & Smyth, 2016; Lun & Smyth, 2017), supporting per-gene residual
    degrees of freedom `df_residual` (including zero-df genes from structural all-zero groups)
    and natural cubic regression spline trend estimation across `covariate`.

    Args:
        s2: Non-negative residual variance / quasi-dispersion estimates of shape `(n_valid,)`.
        df_residual: Scalar or per-gene array of residual degrees of freedom $d_j \\ge 0$.
        covariate: Optional abundance covariate (e.g., `ave_log_cpm`) for trended prior scale $s_{0j}^2$.
        robust_winsor_tail: Retained for API compatibility.

    Returns:
        Tuple `(s2_post, s2_prior, df_prior)`.
    """
    del robust_winsor_tail
    s2_arr = np.asarray(s2, dtype=np.float64)
    n = s2_arr.size
    if n == 0:
        return np.empty(0, dtype=np.float64), np.empty(0, dtype=np.float64), 0.0

    df_arr = np.broadcast_to(np.asarray(df_residual, dtype=np.float64), s2_arr.shape).copy()
    ok = np.isfinite(s2_arr) & (s2_arr > -1e-15) & np.isfinite(df_arr) & (df_arr > 1e-15)
    nok = int(np.sum(ok))
    if nok <= 1:
        s2_clean = np.maximum(np.where(np.isfinite(s2_arr), s2_arr, 1.0), 1e-8)
        return s2_clean.copy(), s2_clean.copy(), 0.0

    x_ok = np.maximum(s2_arr[ok], 0.0)
    med_x = float(np.median(x_ok))
    if med_x <= 0.0:
        med_x = 1.0
    x_ok = np.maximum(x_ok, 1e-5 * med_x)
    df_ok = df_arr[ok]

    z_ok = np.log(x_ok)
    e_ok = z_ok + (np.log(df_ok / 2.0) - digamma(df_ok / 2.0))

    use_cov = False
    cov_clean = np.empty(0, dtype=np.float64)
    if covariate is not None:
        cov_raw = np.asarray(covariate, dtype=np.float64)
        fin_c = np.isfinite(cov_raw)
        cov_clean = cov_raw.copy()
        if not np.all(fin_c) and np.any(fin_c):
            c_min, c_max = float(np.min(cov_raw[fin_c])), float(np.max(cov_raw[fin_c]))
            cov_clean[cov_raw == -np.inf] = c_min - 1.0
            cov_clean[cov_raw == np.inf] = c_max + 1.0
        splinedf = 1 + int(nok >= 3) + int(nok >= 6) + int(nok >= 30)
        splinedf = min(splinedf, int(np.unique(cov_clean[ok]).size))
        use_cov = splinedf >= 2

    if use_cov:
        cov_ok = cov_clean[ok]
        # splinedf degrees of freedom (excluding intercept) -> splinedf + 1 knots total
        probs = np.linspace(0.0, 1.0, splinedf + 1)
        knots = np.unique(np.quantile(cov_ok, probs))
        if knots.size >= 2:
            b_ok = _natural_cubic_spline_basis(cov_ok, knots)
            coef, _, rank, _ = np.linalg.lstsq(b_ok, e_ok, rcond=None)
            b_all = _natural_cubic_spline_basis(cov_clean, knots)
            emean_all = b_all @ coef
            resid_ok = e_ok - (b_ok @ coef)
            evar = float(np.sum(resid_ok**2)) / float(max(1, nok - int(rank)))
        else:
            emean_all = np.full(n, float(np.mean(e_ok)), dtype=np.float64)
            evar = float(np.sum((e_ok - np.mean(e_ok)) ** 2)) / float(max(1, nok - 1))
    else:
        mean_e = float(np.mean(e_ok))
        emean_all = np.full(n, mean_e, dtype=np.float64)
        evar = float(np.sum((e_ok - mean_e) ** 2)) / float(max(1, nok - 1))

    excess_trigamma = evar - float(np.mean(polygamma(1, df_ok / 2.0)))
    if excess_trigamma > 1e-7:
        d0 = min(1e6, 2.0 * _invert_trigamma(excess_trigamma))
        s2_prior = np.exp(emean_all + (digamma(d0 / 2.0) - np.log(d0 / 2.0)))
    else:
        d0 = 1e6
        s2_prior = np.exp(emean_all) if use_cov else np.full(n, float(np.mean(x_ok)), dtype=np.float64)

    df_nonneg = np.where(np.isfinite(df_arr) & (df_arr > 0.0), df_arr, 0.0)
    s2_nonneg = np.where(np.isfinite(s2_arr) & (s2_arr > 0.0), s2_arr, 0.0)
    s2_post = (d0 * s2_prior + df_nonneg * s2_nonneg) / np.maximum(d0 + df_nonneg, 1e-12)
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
            raise DesignMatrixError("Quasi-likelihood dispersion estimation requires biological replicates (df_residual >= 1)")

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
        zerofit = (glm_fit.mu <= 2e-4) & (counts[:, v_idx] < 1e-4)
        has_dead = np.any(zerofit, axis=0)
        if np.any(has_dead):
            for local_g in np.flatnonzero(has_dead):
                alive = ~zerofit[:, local_g]
                n_alive = int(np.sum(alive))
                if n_alive == 0:
                    df_eff[local_g] = 0.0
                else:
                    rk = int(np.linalg.matrix_rank(design.matrix[alive, :]))
                    df_eff[local_g] = float(max(0, n_alive - rk))
        s2_raw = np.where(df_eff > 0.0, glm_fit.deviance / np.maximum(df_eff, 1.0), 0.0)
        cov_vec = normalization.ave_log_cpm[v_idx] if self.abundance_trend else None
        s2_post, s2_prior, df_prior = squeeze_var(s2_raw, df_eff, covariate=cov_vec)

        df_res_full = np.full(n_genes, float(design.df_residual), dtype=np.float64)
        df_res_full[v_idx] = df_eff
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
            ql_df_residual_vec=df_res_full,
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
