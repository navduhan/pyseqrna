#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Empirical Bayes Maximum A Posteriori (MAP) dispersion estimator for pydiffexp.

Features:
    - Estimates unshrunk gene-wise dispersions via vectorized Cox-Reid Adjusted Profile
      Likelihood optimization (`optimize_apl_linesearch`) alternating with full-design
      NB-GLM mean updates (`fit_nb_glm`).
    - Supports three mean-dispersion trend models: `'parametric'` ($a_0 + a_1 / \\bar{\\mu}$),
      `'local'` (tricube-weighted LOWESS spline), and `'mean'` (trimmed constant).
    - Estimates log-dispersion prior variance via trigamma-corrected Median Absolute Deviation
      (MAD) and shrinks gene-wise estimates toward the trend via Empirical Bayes MAP while
      preserving true high-dispersion biological outliers.

Configuration:
    - Instantiated directly or via `create_dispersion_estimator('map', trend_type=...)`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - MAPDispersionEstimator: Three-stage Cox-Reid gene-wise + trend + Empirical Bayes MAP estimator.

References:
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: March 25, 2025
:Updated: October 6, 2026
:Author: Naveen Duhan
:Version: 0.4.0
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.special import polygamma
from scipy.stats import median_abs_deviation, trim_mean

from ..dataset import DiffExpDataset
from ..design import DesignSpec
from ..exceptions import DesignMatrixError
from ..glm import fit_nb_glm, optimize_apl_linesearch
from ..normalization.base import NormalizationResult
from .base import (
    BaseDispersionEstimator,
    DispersionResult,
    fit_local_lowess_trend,
    fit_parametric_trend,
)

__author__ = "Naveen Duhan"

_NORMAL_MAD_SCALE = 0.6744897501960817  # norm.ppf(0.75), equivalent to scale='normal'


class MAPDispersionEstimator(BaseDispersionEstimator):
    """Empirical Bayes MAP dispersion estimator with parametric, local, or mean trend prior.

    Implements the three-step shrinkage hierarchy of Love, Huber & Anders (2014):
    (1) Cox-Reid gene-wise MLE, (2) mean-dispersion trend fit (`parametric`, `local`, or `mean`),
    and (3) log-normal MAP optimization with MAD/trigamma prior variance and outlier protection.

    Args:
        trend_type: Trend model (`'parametric'`, `'local'`, or `'mean'`).
        min_disp: Floor on dispersion estimates (default 1e-8).
        n_iter: Number of alternating mean-dispersion outer iterations during gene-wise MLE.
        outlier_sd: Number of log-residual MAD standard deviations above trend defining dispersion outliers.
        prior_var: Optional fixed log-dispersion prior variance (estimated automatically if None).
        min_mu: Lower bound on fitted expected counts (default 0.5).
        max_iter: Maximum optimization steps per APL line search.
        tol: Log-dispersion convergence tolerance.
    """

    method_name = "map"

    def __init__(
        self,
        trend_type: str = "parametric",
        min_disp: float = 1e-8,
        n_iter: int = 2,
        outlier_sd: float = 2.0,
        prior_var: Optional[float] = None,
        min_mu: float = 0.5,
        max_iter: int = 100,
        tol: float = 1e-6,
    ) -> None:
        """Initialize estimator configuration."""
        t_clean = str(trend_type).strip().lower()
        if t_clean not in {"parametric", "local", "mean"}:
            raise ValueError("trend_type must be one of {'parametric', 'local', 'mean'}")
        self.trend_type = t_clean
        self.min_disp = float(min_disp)
        self.n_iter = max(1, int(n_iter))
        self.outlier_sd = float(outlier_sd)
        self.prior_var = float(prior_var) if prior_var is not None else None
        self.min_mu = float(min_mu)
        self.max_iter = int(max_iter)
        self.tol = float(tol)

    @staticmethod
    def _initial_rough_dispersions(
        counts: np.ndarray,
        norm_counts: np.ndarray,
        scale_matrix: np.ndarray,
        design_matrix: np.ndarray,
        min_disp: float,
        max_disp: float,
    ) -> np.ndarray:
        """Compute robust method-of-moments and QR-residual initial dispersions."""
        n_samples, n_params = design_matrix.shape
        df_resid = max(1, n_samples - n_params)

        # QR linear fit on normalized counts to remove design effects from initial variance
        q_mat, r_mat = np.linalg.qr(design_matrix)
        mu_norm = np.maximum((design_matrix @ np.linalg.solve(r_mat, q_mat.T @ norm_counts)), 1.0)
        rss = np.sum(((norm_counts - mu_norm) ** 2) / (mu_norm**2), axis=0)
        inv_s_mean = np.mean(1.0 / scale_matrix, axis=0)
        base_m = np.maximum(np.mean(norm_counts, axis=0), 1e-8)

        alpha_rough = (rss / float(df_resid)) - (inv_s_mean / base_m)
        base_v = np.var(norm_counts, axis=0, ddof=1) if n_samples > 1 else base_m
        alpha_mom = (base_v - inv_s_mean * base_m) / (base_m**2)
        alpha_init = np.minimum(np.maximum(alpha_rough, min_disp), np.maximum(alpha_mom, min_disp))
        return np.clip(alpha_init, min_disp, max_disp)

    def fit(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
    ) -> DispersionResult:
        """Estimate gene-wise, trend, and Empirical Bayes MAP dispersions.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled DesignSpec with `df_residual >= 1`.
            normalization: Unified NormalizationResult.

        Returns:
            Populated DispersionResult.

        Raises:
            DesignMatrixError: If `design.df_residual < 1` (no biological replicates).
        """
        if design.df_residual < 1:
            raise DesignMatrixError(
                "Empirical Bayes dispersion estimation requires biological replicates (df_residual >= 1); "
                "use dispersion='fixed_bcv' for unreplicated experiments."
            )

        counts = dataset.counts
        n_samples, n_genes = counts.shape
        max_disp = max(10.0, float(n_samples))
        min_log_alpha = float(np.log(self.min_disp / 10.0))
        max_log_alpha = float(np.log(max_disp))

        all_zero = np.sum(counts, axis=0) == 0
        nz_idx = np.flatnonzero(~all_zero)

        gw_full = np.full(n_genes, np.nan, dtype=np.float64)
        trend_full = np.full(n_genes, np.nan, dtype=np.float64)
        map_full = np.full(n_genes, np.nan, dtype=np.float64)
        outlier_full = np.zeros(n_genes, dtype=bool)

        if nz_idx.size == 0:
            return DispersionResult(
                method="map",
                dispersions=map_full,
                gene_wise_dispersions=gw_full,
                trend_dispersions=trend_full,
                outliers=outlier_full,
            )

        y_nz = counts[:, nz_idx]
        off_nz = normalization.log_offsets[:, nz_idx]
        norm_nz = normalization.normalized_counts[:, nz_idx]
        scale_nz = normalization.scale_matrix[:, nz_idx]
        bmean_nz = normalization.base_mean[nz_idx]

        alpha_gw = self._initial_rough_dispersions(y_nz, norm_nz, scale_nz, design.matrix, self.min_disp, max_disp)

        # Step 1: Alternating NB-GLM mean fit + Cox-Reid APL gene-wise optimization
        mu_nz = np.maximum(norm_nz * scale_nz, self.min_mu)
        active = np.ones(nz_idx.size, dtype=bool)
        for it in range(self.n_iter):
            act_pos = np.flatnonzero(active)
            if act_pos.size == 0:
                break
            glm_fit = fit_nb_glm(
                counts=y_nz[:, act_pos],
                design=design.matrix,
                log_offsets=off_nz[:, act_pos],
                dispersions=alpha_gw[act_pos],
                min_mu=self.min_mu,
                compute_diagnostics=False,
            )
            mu_sub = np.where(np.isfinite(glm_fit.mu), np.maximum(glm_fit.mu, self.min_mu), mu_nz[:, act_pos])
            mu_nz[:, act_pos] = mu_sub

            opt = optimize_apl_linesearch(
                init_log_alpha=np.log(alpha_gw[act_pos]),
                counts=y_nz[:, act_pos],
                mu=mu_sub,
                design=design.matrix,
                use_prior=False,
                use_cox_reid=True,
                min_log_alpha=min_log_alpha,
                max_log_alpha=max_log_alpha,
                tol=self.tol,
                max_iter=self.max_iter,
            )
            alpha_new = np.clip(np.exp(opt["log_alpha"]), self.min_disp, max_disp)
            still_moving = np.abs(np.log(alpha_new) - np.log(alpha_gw[act_pos])) > 0.25
            alpha_gw[act_pos] = alpha_new
            if it < self.n_iter - 1:
                active_new = np.zeros(nz_idx.size, dtype=bool)
                active_new[act_pos[still_moving]] = True
                active = active_new

        # Step 2: Fit mean-dispersion trend
        above_floor = alpha_gw > (100.0 * self.min_disp)
        if np.sum(above_floor) < 4:
            mean_val = max(float(np.median(alpha_gw)), self.min_disp)

            def _fallback_mean_trend(m: np.ndarray) -> np.ndarray:
                """Return constant fallback dispersion across means."""
                return np.full_like(np.asarray(m, dtype=np.float64), mean_val)

            trend_fn = _fallback_mean_trend
            trend_params = {"fit_type": "mean", "a0": mean_val, "a1": 0.0}
        elif self.trend_type == "parametric":
            try:
                trend_fn, trend_params = fit_parametric_trend(bmean_nz[above_floor], alpha_gw[above_floor])
            except RuntimeError:
                trend_fn, trend_params = fit_local_lowess_trend(bmean_nz[above_floor], alpha_gw[above_floor])
        elif self.trend_type == "local":
            trend_fn, trend_params = fit_local_lowess_trend(bmean_nz[above_floor], alpha_gw[above_floor])
        else:
            m_disp = max(float(trim_mean(alpha_gw[above_floor], 0.01)), self.min_disp)

            def _mean_trend(m: np.ndarray) -> np.ndarray:
                """Return trimmed-mean constant dispersion across means."""
                return np.full_like(np.asarray(m, dtype=np.float64), m_disp)

            trend_fn = _mean_trend
            trend_params = {"fit_type": "mean", "a0": m_disp, "a1": 0.0}

        alpha_trend = np.clip(trend_fn(bmean_nz), self.min_disp, max_disp)

        # Step 3: Empirical Bayes log-dispersion prior variance & outlier detection
        log_resid = np.empty(0, dtype=np.float64)
        if np.sum(above_floor) >= 3:
            log_resid = np.log(alpha_gw[above_floor]) - np.log(alpha_trend[above_floor])
            mad_sd = float(median_abs_deviation(log_resid, scale=_NORMAL_MAD_SCALE, nan_policy="omit"))
            if not np.isfinite(mad_sd) or mad_sd <= 0:
                mad_sd = float(np.std(log_resid))
            obs_var = mad_sd**2
        else:
            mad_sd = 0.5
            obs_var = 0.25

        if self.prior_var is not None:
            prior_sigmasq = self.prior_var
        elif 1 <= design.df_residual <= 3 and log_resid.size >= 10:
            # Small-df (m - p <= 3) KL-divergence chi-squared deconvolution (Love, Huber & Anders, 2014)
            brks = np.linspace(-10.0, 10.0, 41)
            obs_in = log_resid[(log_resid > -10.0) & (log_resid < 10.0)]
            if obs_in.size >= 10:
                obs_hist, _ = np.histogram(obs_in, bins=brks, density=True)
                rng_kl = np.random.default_rng(2)
                base_chi = np.log(rng_kl.chisquare(df=float(design.df_residual), size=10000)) - np.log(
                    float(design.df_residual)
                )
                z_norm = rng_kl.standard_normal(10000)
                var_grid = np.linspace(0.0, 8.0, 200)
                kls = np.empty(var_grid.size, dtype=np.float64)
                obs_pos = obs_hist[obs_hist > 0.0]
                min_obs = float(np.min(obs_pos)) if obs_pos.size > 0 else 1e-8
                for gi, v_cand in enumerate(var_grid):
                    sim = base_chi + np.sqrt(v_cand) * z_norm
                    sim_in = sim[(sim > -10.0) & (sim < 10.0)]
                    sim_hist, _ = np.histogram(sim_in, bins=brks, density=True)
                    sim_pos = sim_hist[sim_hist > 0.0]
                    small = min(min_obs, float(np.min(sim_pos))) if sim_pos.size > 0 else min_obs
                    kls[gi] = float(np.sum(obs_hist * (np.log(obs_hist + small) - np.log(sim_hist + small))))
                # Smooth KL curve with 9-point triangular moving window before taking argmin
                kern = np.array([1, 2, 3, 4, 5, 4, 3, 2, 1], dtype=np.float64)
                kern /= np.sum(kern)
                kl_smooth = np.convolve(np.pad(kls, (4, 4), mode="edge"), kern, mode="valid")
                prior_sigmasq = max(float(var_grid[int(np.argmin(kl_smooth))]), 0.25)
            else:
                sampling_var = float(polygamma(1, max(0.5, design.df_residual / 2.0)))
                prior_sigmasq = max(obs_var - sampling_var, 0.25)
        else:
            sampling_var = float(polygamma(1, max(0.5, design.df_residual / 2.0)))
            prior_sigmasq = max(obs_var - sampling_var, 0.25)

        outlier_cutoff = np.log(alpha_trend) + self.outlier_sd * max(mad_sd, 0.5)
        outliers_nz = (np.log(alpha_gw) > outlier_cutoff) & above_floor

        init_map = np.where(alpha_gw > 0.1 * alpha_trend, alpha_gw, alpha_trend)
        map_opt = optimize_apl_linesearch(
            init_log_alpha=np.log(init_map),
            counts=y_nz,
            mu=mu_nz,
            design=design.matrix,
            prior_mean_log_alpha=np.log(alpha_trend),
            prior_var_log_alpha=prior_sigmasq,
            use_prior=True,
            use_cox_reid=True,
            min_log_alpha=min_log_alpha,
            max_log_alpha=max_log_alpha,
            tol=self.tol,
            max_iter=self.max_iter,
        )
        alpha_map = np.clip(np.exp(map_opt["log_alpha"]), self.min_disp, max_disp)
        # Preserve biological high-dispersion outliers without shrinking downward
        alpha_final = np.where(outliers_nz, alpha_gw, alpha_map)

        gw_full[nz_idx] = alpha_gw
        trend_full[nz_idx] = alpha_trend
        map_full[nz_idx] = alpha_final
        outlier_full[nz_idx] = outliers_nz

        return DispersionResult(
            method="map",
            dispersions=map_full,
            gene_wise_dispersions=gw_full,
            trend_dispersions=trend_full,
            common_dispersion=float(np.nanmedian(alpha_final)),
            prior_var=prior_sigmasq,
            outliers=outlier_full,
            trend_params=trend_params,
        )
