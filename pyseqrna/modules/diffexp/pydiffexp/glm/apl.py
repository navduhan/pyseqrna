#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vectorized Cox-Reid Adjusted Profile Likelihood (APL) evaluation and optimization for pydiffexp.

Features:
    - Evaluates the Cox-Reid adjusted profile log-likelihood and exact analytical first
      derivative wrt $\\theta = \\log \\alpha$ simultaneously across thousands of genes or
      2D `(n_grid, n_genes)` spline grids without Python loops.
    - Provides continuous Armijo backtracking + secant curvature optimization (`optimize_apl_linesearch`)
      with automatic fine-grid fallback for guaranteed convergence on boundary genes.
    - Provides 3-point parabolic sub-grid spline maximization (`maximize_interpolated_grid`)
      for ultra-fast common, trended, and weighted-likelihood tagwise dispersion estimation.

Configuration:
    - Shared mathematical engine powering `MAPDispersionEstimator`, `TagwiseAPLDispersionEstimator`,
      and `QuasiLikelihoodDispersionEstimator`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - cox_reid_apl: Evaluate Cox-Reid APL (plus optional Gaussian prior on log-dispersion).
    - cox_reid_apl_derivative: Exact analytical derivative wrt log-dispersion.
    - optimize_apl_linesearch: Continuous line-search + fine-grid optimizer.
    - maximize_interpolated_grid: Parabolic sub-grid maximizer over `(n_grid, n_genes)` APL tables.

References:
    - Cox, D. R., & Reid, N. (1987). Parameter orthogonality and approximate conditional inference.
      Journal of the Royal Statistical Society: Series B, 49(1), 1-39.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: February 11, 2025
:Updated: August 29, 2026
:Author: Naveen Duhan
:Version: 0.3.0
"""

from __future__ import annotations

from typing import Dict, Optional

import numpy as np
from scipy.special import digamma, gammaln, xlog1py, xlogy

__author__ = "Naveen Duhan"


def cox_reid_apl(
    log_alpha: np.ndarray,
    counts: np.ndarray,
    mu: np.ndarray,
    design: np.ndarray,
    prior_mean_log_alpha: Optional[np.ndarray] = None,
    prior_var_log_alpha: float = 1.0,
    use_prior: bool = False,
    use_cox_reid: bool = True,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Evaluate Cox-Reid adjusted profile log-likelihood (and optional Gaussian prior).

    Supports both 1D `log_alpha` of shape `(n_genes,)` and 2D grid `log_alpha` of shape
    `(n_grid, n_genes)`, broadcasting cleanly over the sample axis.

    Args:
        log_alpha: Natural log of dispersion parameter(s), shape `(n_genes,)` or `(n_grid, n_genes)`.
        counts: Raw count matrix of shape `(n_samples, n_genes)`.
        mu: Positive fitted expected counts of shape `(n_samples, n_genes)`.
        design: Full-rank design matrix $X$ of shape `(n_samples, n_params)`.
        prior_mean_log_alpha: Optional prior mean on $\\log \\alpha$ of shape `(n_genes,)`.
        prior_var_log_alpha: Gaussian prior variance $\\sigma_0^2$ on $\\log \\alpha$.
        use_prior: If True, add Gaussian log-prior penalty $-(\\theta - \\theta_0)^2 / (2 \\sigma_0^2)$.
        use_cox_reid: If True, include $-\\frac{1}{2} \\ln \\det(X^T W(\\alpha) X)$.
        weights: Optional observation weights of shape `(n_samples, n_genes)`.

    Returns:
        Array of APL / log-posterior values matching the shape of `log_alpha`.
    """
    theta = np.asarray(log_alpha, dtype=np.float64)
    y = np.asarray(counts, dtype=np.float64)
    m = np.maximum(np.asarray(mu, dtype=np.float64), 1e-12)
    x_mat = np.asarray(design, dtype=np.float64)

    # Bound 3D (n_grid, n_samples, chunk) working memory to <= ~32 MB across arbitrarily large cohorts
    if theta.ndim == 2 and y.ndim == 2 and theta.shape[0] * y.shape[0] * y.shape[1] > 4_000_000 and y.shape[1] > 256:
        n_grid_dim, n_genes_total = theta.shape[0], y.shape[1]
        chunk = max(256, min(2048, 4_000_000 // max(1, n_grid_dim * y.shape[0])))
        if chunk < n_genes_total:
            out = np.empty((n_grid_dim, n_genes_total), dtype=np.float64)
            p_arr = (
                np.asarray(prior_mean_log_alpha, dtype=np.float64)
                if (use_prior and prior_mean_log_alpha is not None)
                else None
            )
            w_arr = np.asarray(weights, dtype=np.float64) if weights is not None else None
            for start in range(0, n_genes_total, chunk):
                end = min(start + chunk, n_genes_total)
                th_c = theta if theta.shape[1] == 1 else theta[:, start:end]
                p_c = (
                    (p_arr if p_arr.ndim == 0 or p_arr.shape[-1] == 1 else p_arr[..., start:end])
                    if p_arr is not None
                    else None
                )
                w_c = w_arr[:, start:end] if w_arr is not None else None
                out[:, start:end] = cox_reid_apl(
                    log_alpha=th_c,
                    counts=y[:, start:end],
                    mu=m[:, start:end],
                    design=x_mat,
                    prior_mean_log_alpha=p_c,
                    prior_var_log_alpha=prior_var_log_alpha,
                    use_prior=use_prior,
                    use_cox_reid=use_cox_reid,
                    weights=w_c,
                )
            return out

    alpha = np.exp(np.clip(theta, -35.0, 20.0))
    # Expand sample axis at -2: shape (..., n_samples, n_genes)
    alpha_exp = np.expand_dims(alpha, axis=-2)
    r_exp = 1.0 / alpha_exp

    ll_terms = gammaln(y + r_exp) - gammaln(r_exp) - xlogy(y, m + r_exp) - xlog1py(r_exp, alpha_exp * m)
    if weights is not None:
        ll_terms = ll_terms * np.asarray(weights, dtype=np.float64)
    ll_part = np.sum(ll_terms, axis=-2)

    if use_cox_reid and x_mat.shape[1] > 0:
        w_diag = 1.0 / ((1.0 / m) + alpha_exp)
        if weights is not None:
            w_diag = w_diag * np.asarray(weights, dtype=np.float64)
        w_gn = np.swapaxes(w_diag, -2, -1)
        jitter = 1e-14 * np.eye(x_mat.shape[1])[None, :, :]
        # Evaluate batched X^T W X + slogdet in L3-cache-friendly gene chunks when 2D grid is large
        if w_gn.ndim == 3 and w_gn.shape[0] * w_gn.shape[1] > 16384:
            n_grid_dim, n_gene_dim, _ = w_gn.shape
            logdet = np.empty((n_grid_dim, n_gene_dim), dtype=np.float64)
            chunk = 2048
            for start in range(0, n_gene_dim, chunk):
                end = min(start + chunk, n_gene_dim)
                xtwx_c = np.einsum("ni,gmn,nj->gmij", x_mat, w_gn[:, start:end, :], x_mat)
                _, logdet[:, start:end] = np.linalg.slogdet(xtwx_c + jitter[None, :, :, :])
        else:
            xtwx = np.einsum("ni,...mn,nj->...mij", x_mat, w_gn, x_mat)
            _, logdet = np.linalg.slogdet(xtwx + jitter)
        cr_part = -0.5 * logdet
    else:
        cr_part = 0.0

    if use_prior and prior_mean_log_alpha is not None:
        p_mean = np.asarray(prior_mean_log_alpha, dtype=np.float64)
        prior_part = -0.5 * ((theta - p_mean) ** 2) / max(float(prior_var_log_alpha), 1e-12)
    else:
        prior_part = 0.0

    return ll_part + cr_part + prior_part


def cox_reid_apl_derivative(
    log_alpha: np.ndarray,
    counts: np.ndarray,
    mu: np.ndarray,
    design: np.ndarray,
    prior_mean_log_alpha: Optional[np.ndarray] = None,
    prior_var_log_alpha: float = 1.0,
    use_prior: bool = False,
    use_cox_reid: bool = True,
    weights: Optional[np.ndarray] = None,
) -> np.ndarray:
    """Compute exact analytical first derivative of `cox_reid_apl` wrt `log_alpha`.

    Uses $\\frac{\\partial}{\\partial \\theta} = -r \\frac{\\partial}{\\partial r}$ and Jacobi's formula
    $\\frac{\\partial}{\\partial \\theta}\\left[-\\frac{1}{2}\\ln\\det(X^T W X)\\right] = \\frac{1}{2}\\alpha \\operatorname{tr}((X^T W X)^{-1} X^T W^2 X)$.

    Args:
        log_alpha: Natural log of dispersion parameter(s), shape `(n_genes,)` or `(n_grid, n_genes)`.
        counts: Raw count matrix of shape `(n_samples, n_genes)`.
        mu: Positive fitted expected counts of shape `(n_samples, n_genes)`.
        design: Full-rank design matrix $X$ of shape `(n_samples, n_params)`.
        prior_mean_log_alpha: Optional prior mean on $\\log \\alpha$ of shape `(n_genes,)`.
        prior_var_log_alpha: Gaussian prior variance $\\sigma_0^2$ on $\\log \\alpha$.
        use_prior: If True, include prior derivative $-(\\theta - \\theta_0) / \\sigma_0^2$.
        use_cox_reid: If True, include exact Cox-Reid trace derivative.
        weights: Optional observation weights of shape `(n_samples, n_genes)`.

    Returns:
        Analytical derivative array matching the shape of `log_alpha`.
    """
    theta = np.asarray(log_alpha, dtype=np.float64)
    y = np.asarray(counts, dtype=np.float64)
    m = np.maximum(np.asarray(mu, dtype=np.float64), 1e-12)
    x_mat = np.asarray(design, dtype=np.float64)

    # Bound 3D (n_grid, n_samples, chunk) working memory to <= ~32 MB across arbitrarily large cohorts
    if theta.ndim == 2 and y.ndim == 2 and theta.shape[0] * y.shape[0] * y.shape[1] > 4_000_000 and y.shape[1] > 256:
        n_grid_dim, n_genes_total = theta.shape[0], y.shape[1]
        chunk = max(256, min(2048, 4_000_000 // max(1, n_grid_dim * y.shape[0])))
        if chunk < n_genes_total:
            out = np.empty((n_grid_dim, n_genes_total), dtype=np.float64)
            p_arr = (
                np.asarray(prior_mean_log_alpha, dtype=np.float64)
                if (use_prior and prior_mean_log_alpha is not None)
                else None
            )
            w_arr = np.asarray(weights, dtype=np.float64) if weights is not None else None
            for start in range(0, n_genes_total, chunk):
                end = min(start + chunk, n_genes_total)
                th_c = theta if theta.shape[1] == 1 else theta[:, start:end]
                p_c = (
                    (p_arr if p_arr.ndim == 0 or p_arr.shape[-1] == 1 else p_arr[..., start:end])
                    if p_arr is not None
                    else None
                )
                w_c = w_arr[:, start:end] if w_arr is not None else None
                out[:, start:end] = cox_reid_apl_derivative(
                    log_alpha=th_c,
                    counts=y[:, start:end],
                    mu=m[:, start:end],
                    design=x_mat,
                    prior_mean_log_alpha=p_c,
                    prior_var_log_alpha=prior_var_log_alpha,
                    use_prior=use_prior,
                    use_cox_reid=use_cox_reid,
                    weights=w_c,
                )
            return out

    alpha = np.exp(np.clip(theta, -35.0, 20.0))
    alpha_exp = np.expand_dims(alpha, axis=-2)
    r_exp = 1.0 / alpha_exp

    dl_dr_terms = digamma(y + r_exp) - digamma(r_exp) - np.log1p(alpha_exp * m) - (alpha_exp * (y - m)) / (1.0 + alpha_exp * m)
    if weights is not None:
        dl_dr_terms = dl_dr_terms * np.asarray(weights, dtype=np.float64)

    r_gene = 1.0 / alpha
    dll_dtheta = -r_gene * np.sum(dl_dr_terms, axis=-2)

    if use_cox_reid and x_mat.shape[1] > 0:
        w_diag = 1.0 / ((1.0 / m) + alpha_exp)
        w_sq = w_diag**2
        if weights is not None:
            w_obs = np.asarray(weights, dtype=np.float64)
            w_diag = w_diag * w_obs
            w_sq = (1.0 / ((1.0 / m) + alpha_exp)) ** 2 * w_obs
        w_gn = np.swapaxes(w_diag, -2, -1)
        w2_gn = np.swapaxes(w_sq, -2, -1)
        xtwx = np.einsum("ni,...mn,nj->...mij", x_mat, w_gn, x_mat)
        xtw2x = np.einsum("ni,...mn,nj->...mij", x_mat, w2_gn, x_mat)
        jitter = 1e-14 * np.eye(x_mat.shape[1])[None, :, :]
        solved = np.linalg.solve(xtwx + jitter, xtw2x)
        trace_term = np.trace(solved, axis1=-2, axis2=-1)
        dcr_dtheta = 0.5 * alpha * trace_term
    else:
        dcr_dtheta = 0.0

    if use_prior and prior_mean_log_alpha is not None:
        p_mean = np.asarray(prior_mean_log_alpha, dtype=np.float64)
        dprior_dtheta = -(theta - p_mean) / max(float(prior_var_log_alpha), 1e-12)
    else:
        dprior_dtheta = 0.0

    return dll_dtheta + dcr_dtheta + dprior_dtheta


def maximize_interpolated_grid(
    grid_points: np.ndarray,
    apl_grid: np.ndarray,
) -> np.ndarray:
    """Find the continuous sub-grid maximum for each column of `apl_grid` via 3-point parabolic fit.

    Given `grid_points` $g_0 < g_1 < \\dots < g_{G-1}$ and objective matrix `apl_grid` of shape
    `(G, n_genes)`, identifies each gene's discrete argmax $k^*$ and fits an exact local quadratic
    through $(g_{k^*-1}, g_{k^*}, g_{k^*+1})$ when $0 < k^* < G - 1$.

    Args:
        grid_points: Strictly increasing 1D grid of length $G$ (typically in $\\log \\alpha$ space).
        apl_grid: Objective matrix of shape `(G, n_genes)`.

    Returns:
        1D array of maximizing coordinates of shape `(n_genes,)` bounded within `[grid_points[0], grid_points[-1]]`.
    """
    g = np.asarray(grid_points, dtype=np.float64)
    vals = np.asarray(apl_grid, dtype=np.float64)
    n_grid, n_genes = vals.shape
    best_idx = np.argmax(vals, axis=0)
    out = g[best_idx].copy()

    interior = (best_idx > 0) & (best_idx < n_grid - 1)
    if np.any(interior):
        cols = np.flatnonzero(interior)
        k = best_idx[cols]
        x0, x1, x2 = g[k - 1], g[k], g[k + 1]
        y0 = vals[k - 1, cols]
        y1 = vals[k, cols]
        y2 = vals[k + 1, cols]

        # Lagrange 3-point quadratic vertex formula (works for both uniform and non-uniform grids)
        denom = (x0 - x1) * (x0 - x2) * (x1 - x2)
        a_coef = (x2 * (y1 - y0) + x1 * (y0 - y2) + x0 * (y2 - y1)) / denom
        b_coef = (x2**2 * (y0 - y1) + x1**2 * (y2 - y0) + x0**2 * (y1 - y2)) / denom
        concave = a_coef < -1e-14
        vertex = np.where(concave, -b_coef / np.where(concave, 2.0 * a_coef, -1.0), x1)
        out[cols] = np.clip(vertex, x0, x2)

    return out


def optimize_apl_linesearch(
    init_log_alpha: np.ndarray,
    counts: np.ndarray,
    mu: np.ndarray,
    design: np.ndarray,
    prior_mean_log_alpha: Optional[np.ndarray] = None,
    prior_var_log_alpha: float = 1.0,
    use_prior: bool = False,
    use_cox_reid: bool = True,
    weights: Optional[np.ndarray] = None,
    min_log_alpha: float = np.log(1e-8),
    max_log_alpha: float = np.log(10.0),
    kappa_0: float = 1.0,
    tol: float = 1e-6,
    max_iter: int = 100,
) -> Dict[str, np.ndarray]:
    """Maximize Cox-Reid APL / log-posterior per gene via vectorized Armijo line search + grid fallback.

    Args:
        init_log_alpha: Initial $\\log \\alpha$ vector of shape `(n_genes,)`.
        counts: Raw count matrix of shape `(n_samples, n_genes)`.
        mu: Positive fitted means of shape `(n_samples, n_genes)`.
        design: Full-rank design matrix of shape `(n_samples, n_params)`.
        prior_mean_log_alpha: Optional Gaussian prior mean on $\\log \\alpha$.
        prior_var_log_alpha: Gaussian prior variance $\\sigma_0^2$.
        use_prior: Whether to include Gaussian prior regularization.
        use_cox_reid: Whether to include Cox-Reid log-determinant adjustment.
        weights: Optional observation weights.
        min_log_alpha: Lower bound on $\\log \\alpha$.
        max_log_alpha: Upper bound on $\\log \\alpha$.
        kappa_0: Initial step-size multiplier.
        tol: Absolute $\\log \\alpha$ step convergence threshold.
        max_iter: Maximum line-search iterations before exact fine-grid fallback.

    Returns:
        Dictionary with `'log_alpha'`, `'apl'`, `'n_iter'`, and `'converged'`.
    """
    theta = np.clip(np.asarray(init_log_alpha, dtype=np.float64).copy(), min_log_alpha, max_log_alpha)
    n_genes = theta.size
    if n_genes == 0:
        return {
            "log_alpha": theta,
            "apl": np.zeros(0, dtype=np.float64),
            "n_iter": np.zeros(0, dtype=int),
            "converged": np.zeros(0, dtype=bool),
        }

    lp = cox_reid_apl(
        theta,
        counts,
        mu,
        design,
        prior_mean_log_alpha=prior_mean_log_alpha,
        prior_var_log_alpha=prior_var_log_alpha,
        use_prior=use_prior,
        use_cox_reid=use_cox_reid,
        weights=weights,
    )
    grad = cox_reid_apl_derivative(
        theta,
        counts,
        mu,
        design,
        prior_mean_log_alpha=prior_mean_log_alpha,
        prior_var_log_alpha=prior_var_log_alpha,
        use_prior=use_prior,
        use_cox_reid=use_cox_reid,
        weights=weights,
    )

    kappa = np.full(n_genes, float(kappa_0), dtype=np.float64)
    active = np.ones(n_genes, dtype=bool)
    n_iter = np.zeros(n_genes, dtype=int)
    converged = np.zeros(n_genes, dtype=bool)
    armijo_c = 1e-4

    for _ in range(max_iter):
        act_idx = np.flatnonzero(active)
        if act_idx.size == 0:
            break
        n_iter[act_idx] += 1

        th_a = theta[act_idx]
        lp_a = lp[act_idx]
        g_a = grad[act_idx]
        k_a = kappa[act_idx]
        p_mean_a = prior_mean_log_alpha[act_idx] if (use_prior and prior_mean_log_alpha is not None) else None
        w_a = weights[:, act_idx] if weights is not None else None

        # Check boundary-stationary genes (at min bound with negative slope or max bound with positive slope)
        at_lower = (th_a <= min_log_alpha + 1e-9) & (g_a <= 0.0)
        at_upper = (th_a >= max_log_alpha - 1e-9) & (g_a >= 0.0)
        small_grad = np.abs(g_a) < 1e-7
        stationary = at_lower | at_upper | small_grad
        if np.any(stationary):
            converged[act_idx[stationary]] = True
            active[act_idx[stationary]] = False
            act_idx = np.flatnonzero(active)
            if act_idx.size == 0:
                break
            th_a = theta[act_idx]
            lp_a = lp[act_idx]
            g_a = grad[act_idx]
            k_a = kappa[act_idx]
            p_mean_a = prior_mean_log_alpha[act_idx] if (use_prior and prior_mean_log_alpha is not None) else None
            w_a = weights[:, act_idx] if weights is not None else None

        # Propose bounded step
        raw_delta = np.clip(k_a * g_a, -3.0, 3.0)
        th_prop = np.clip(th_a + raw_delta, min_log_alpha, max_log_alpha)
        actual_delta = th_prop - th_a

        lp_prop = cox_reid_apl(
            th_prop,
            counts[:, act_idx],
            mu[:, act_idx],
            design,
            prior_mean_log_alpha=p_mean_a,
            prior_var_log_alpha=prior_var_log_alpha,
            use_prior=use_prior,
            use_cox_reid=use_cox_reid,
            weights=w_a,
        )

        # Backtrack where Armijo sufficient increase fails
        need_bt = lp_prop < lp_a + armijo_c * g_a * actual_delta
        for _bt in range(8):
            if not np.any(need_bt):
                break
            bt_pos = np.flatnonzero(need_bt)
            k_a[bt_pos] *= 0.5
            raw_bt = np.clip(k_a[bt_pos] * g_a[bt_pos], -3.0, 3.0)
            th_prop[bt_pos] = np.clip(th_a[bt_pos] + raw_bt, min_log_alpha, max_log_alpha)
            actual_delta[bt_pos] = th_prop[bt_pos] - th_a[bt_pos]
            p_bt = p_mean_a[bt_pos] if p_mean_a is not None else None
            w_bt = w_a[:, bt_pos] if w_a is not None else None
            lp_prop[bt_pos] = cox_reid_apl(
                th_prop[bt_pos],
                counts[:, act_idx[bt_pos]],
                mu[:, act_idx[bt_pos]],
                design,
                prior_mean_log_alpha=p_bt,
                prior_var_log_alpha=prior_var_log_alpha,
                use_prior=use_prior,
                use_cox_reid=use_cox_reid,
                weights=w_bt,
            )
            need_bt = lp_prop < lp_a + armijo_c * g_a * actual_delta

        accepted = ~need_bt
        if np.any(accepted):
            acc_pos = np.flatnonzero(accepted)
            acc_global = act_idx[acc_pos]
            g_new = cox_reid_apl_derivative(
                th_prop[acc_pos],
                counts[:, acc_global],
                mu[:, acc_global],
                design,
                prior_mean_log_alpha=p_mean_a[acc_pos] if p_mean_a is not None else None,
                prior_var_log_alpha=prior_var_log_alpha,
                use_prior=use_prior,
                use_cox_reid=use_cox_reid,
                weights=w_a[:, acc_pos] if w_a is not None else None,
            )
            # Barzilai-Borwein / secant step update where curvature is negative
            dg = g_new - g_a[acc_pos]
            dth = actual_delta[acc_pos]
            secant_ok = (dg * dth) < -1e-14
            k_upd = np.where(secant_ok, np.clip(-dth / np.where(secant_ok, dg, -1.0), 1e-4, 5.0), k_a[acc_pos] * 1.1)

            theta[acc_global] = th_prop[acc_pos]
            lp[acc_global] = lp_prop[acc_pos]
            grad[acc_global] = g_new
            kappa[acc_global] = k_upd

            done = (np.abs(dth) < tol) | (np.abs(g_new) < 1e-6)
            converged[acc_global[done]] = True
            active[acc_global[done]] = False

        if np.any(need_bt):
            # Genes stalled after 8 halvings go to exact fine-grid fallback below
            active[act_idx[need_bt]] = False

    # Guaranteed two-stage parabolic grid fallback for any gene that did not cleanly converge
    non_conv = np.flatnonzero(~converged)
    if non_conv.size > 0:
        coarse_grid = np.linspace(min_log_alpha, max_log_alpha, 60)
        p_nc = prior_mean_log_alpha[non_conv] if (use_prior and prior_mean_log_alpha is not None) else None
        w_nc = weights[:, non_conv] if weights is not None else None
        apl_mat = cox_reid_apl(
            coarse_grid[:, None],
            counts[:, non_conv],
            mu[:, non_conv],
            design,
            prior_mean_log_alpha=p_nc,
            prior_var_log_alpha=prior_var_log_alpha,
            use_prior=use_prior,
            use_cox_reid=use_cox_reid,
            weights=w_nc,
        )
        grid_best = maximize_interpolated_grid(coarse_grid, apl_mat)
        lp_grid = cox_reid_apl(
            grid_best,
            counts[:, non_conv],
            mu[:, non_conv],
            design,
            prior_mean_log_alpha=p_nc,
            prior_var_log_alpha=prior_var_log_alpha,
            use_prior=use_prior,
            use_cox_reid=use_cox_reid,
            weights=w_nc,
        )
        better = lp_grid >= lp[non_conv]
        theta[non_conv[better]] = grid_best[better]
        lp[non_conv[better]] = lp_grid[better]
        converged[non_conv] = True

    return {
        "log_alpha": theta,
        "apl": lp,
        "n_iter": n_iter,
        "converged": converged,
    }
