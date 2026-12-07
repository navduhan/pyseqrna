#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vectorized Negative Binomial Generalized Linear Model (NB-GLM) solver for pydiffexp.

Features:
    - Batched Fisher-scoring / Iteratively Reweighted Least Squares (IRLS) Negative Binomial GLM
      fitter across tens of thousands of genes simultaneously with step-halving line search.
    - Offset-corrected QR initialization (`log(max(Y / exp(O), 0.125))`) for rapid convergence.
    - Exact ridge-penalized sandwich parameter covariance
      $(X^T W X + \\Lambda)^{-1} (X^T W X) (X^T W X + \\Lambda)^{-1}$.
    - Vectorized hat-matrix leverages $H_{ij}$ and Cook's outlier distances $C_{ij}$ without
      per-gene Python matrix-inversion loops.
    - Optional `prior_count` moderation for shrunken GLM fold changes under zero counts.

Configuration:
    - Used across dispersion estimation, Wald/LRT/QLF/TREAT hypothesis testing, and LFC shrinkage.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - NBGLMFit: Complete vectorized NB-GLM fit result container.
    - nb_unit_deviance: Vectorized Negative Binomial deviance summed over samples.
    - nb_loglik: Vectorized Negative Binomial log-likelihood summed over samples.
    - fit_nb_glm: Batched IRLS + step-halving NB-GLM solver.

References:
    - McCullagh, P., & Nelder, J. A. (1989). Generalized Linear Models (2nd ed.). Chapman & Hall.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: January 16, 2025
:Updated: September 12, 2026
:Author: Naveen Duhan
:Version: 0.3.0
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

import numpy as np
from scipy.special import gammaln, xlogy

__author__ = "Naveen Duhan"


@dataclass
class NBGLMFit:
    """Result bundle produced by vectorized Negative Binomial GLM fitting.

    Args:
        beta: Natural-log model coefficients of shape (n_genes, n_params).
        se: Natural-log parameter standard errors of shape (n_genes, n_params).
        covariance: Full parameter covariance matrices of shape (n_genes, n_params, n_params).
        mu: Fitted expected counts of shape (n_samples, n_genes).
        deviance: Residual Negative Binomial deviance per gene of shape (n_genes,).
        loglik: Exact Negative Binomial log-likelihood per gene of shape (n_genes,).
        hat_diagonals: Leverage matrix $H_{ij}$ of shape (n_samples, n_genes).
        cooks_distance: Sample-by-gene Cook's distance matrix of shape (n_samples, n_genes).
        n_iter: IRLS iteration count per gene of shape (n_genes,).
        converged: Boolean convergence mask per gene of shape (n_genes,).
    """

    beta: np.ndarray
    se: np.ndarray
    covariance: np.ndarray
    mu: np.ndarray
    deviance: np.ndarray
    loglik: np.ndarray
    hat_diagonals: np.ndarray
    cooks_distance: np.ndarray
    n_iter: np.ndarray
    converged: np.ndarray


def nb_unit_deviance(counts: np.ndarray, mu: np.ndarray, dispersions: np.ndarray) -> np.ndarray:
    """Compute exact Negative Binomial residual deviance per gene without gamma evaluations.

    Evaluates:
    $$D_j = 2 \\sum_{i=1}^N \\left[ y_{ij} \\ln(y_{ij} / \\mu_{ij}) - (y_{ij} + r_j) \\ln\\left(\\frac{y_{ij} + r_j}{\\mu_{ij} + r_j}\\right) \\right]$$
    where $r_j = \\alpha_j^{-1}$, clipped at 0 for floating-point roundoff.

    Args:
        counts: Observed non-negative counts of shape (n_samples, n_genes).
        mu: Positive fitted means of shape (n_samples, n_genes).
        dispersions: Positive dispersions $\\alpha_j$ of shape (n_genes,).

    Returns:
        1D array of residual deviances of shape (n_genes,).
    """
    y = np.asarray(counts, dtype=np.float64)
    m = np.maximum(np.asarray(mu, dtype=np.float64), 1e-12)
    alpha = np.maximum(np.asarray(dispersions, dtype=np.float64), 1e-12)
    r = (1.0 / alpha)[None, :]

    term1 = xlogy(y, np.maximum(y, 1e-300) / m)
    term2 = (y + r) * np.log((y + r) / (m + r))
    dev = 2.0 * np.sum(term1 - term2, axis=0)
    return np.maximum(dev, 0.0)


def nb_loglik(counts: np.ndarray, mu: np.ndarray, dispersions: np.ndarray) -> np.ndarray:
    """Compute exact Negative Binomial log-likelihood summed over samples for each gene.

    Args:
        counts: Observed counts of shape (n_samples, n_genes).
        mu: Positive fitted means of shape (n_samples, n_genes).
        dispersions: Positive dispersions $\\alpha_j$ of shape (n_genes,).

    Returns:
        1D array of exact log-likelihoods of shape (n_genes,).
    """
    y = np.asarray(counts, dtype=np.float64)
    m = np.maximum(np.asarray(mu, dtype=np.float64), 1e-12)
    alpha = np.maximum(np.asarray(dispersions, dtype=np.float64), 1e-12)
    r = (1.0 / alpha)[None, :]

    ll = (
        gammaln(y + r)
        - gammaln(r)
        - gammaln(y + 1.0)
        + r * (np.log(r) - np.log(r + m))
        + xlogy(y, m)
        - xlogy(y, r + m)
    )
    return np.sum(ll, axis=0)


def fit_nb_glm(
    counts: np.ndarray,
    design: np.ndarray,
    log_offsets: np.ndarray,
    dispersions: np.ndarray,
    ridge_lambda: Optional[np.ndarray] = None,
    weights: Optional[np.ndarray] = None,
    prior_count: float = 0.0,
    min_mu: float = 0.5,
    tol: float = 1e-8,
    max_iter: int = 100,
    compute_diagnostics: bool = True,
) -> NBGLMFit:
    """Fit Negative Binomial GLMs across all genes simultaneously via damped IRLS.

    Args:
        counts: Raw count matrix of shape (n_samples, n_genes).
        design: Full-rank design matrix $X$ of shape (n_samples, n_params).
        log_offsets: Natural-log offset matrix $O_{ij}$ of shape (n_samples, n_genes) or (n_samples,).
        dispersions: Per-gene dispersion vector $\\alpha_j$ of shape (n_genes,).
        ridge_lambda: Optional ridge penalty vector $\\lambda_k$ of shape (n_params,). Defaults to `1e-6`
            on natural-log scale for numerical stability under complete group separation.
        weights: Optional observation weights of shape (n_samples, n_genes).
        prior_count: Optional average prior count added proportionally to scale factors to moderate
            extreme fold changes in zero-count groups (McCarthy, Chen & Smyth, 2012).
        min_mu: Floor on expected counts during working-weight updates (default 0.5).
        tol: Relative deviance convergence tolerance (default 1e-8).
        max_iter: Maximum IRLS iterations (default 100).
        compute_diagnostics: If True, compute sandwich covariance, SEs, hat diagonals, and Cook's distance.

    Returns:
        Populated NBGLMFit dataclass.
    """
    y_raw = np.asarray(counts, dtype=np.float64)
    x_mat = np.asarray(design, dtype=np.float64)
    n_samples, n_genes = y_raw.shape
    n_params = x_mat.shape[1]

    off = np.asarray(log_offsets, dtype=np.float64)
    if off.ndim == 1:
        off = np.broadcast_to(off[:, None], (n_samples, n_genes)).copy()

    alpha = np.asarray(dispersions, dtype=np.float64)

    if n_params == 0:
        # Degenerate 0-parameter null model: mu = exp(log_offsets)
        mu_zero = np.maximum(np.exp(off), min_mu)
        return NBGLMFit(
            beta=np.zeros((n_genes, 0), dtype=np.float64),
            se=np.zeros((n_genes, 0), dtype=np.float64),
            covariance=np.zeros((n_genes, 0, 0), dtype=np.float64),
            mu=mu_zero,
            deviance=nb_unit_deviance(y_raw, mu_zero, np.where(np.isfinite(alpha) & (alpha > 0), alpha, 0.1)),
            loglik=nb_loglik(y_raw, mu_zero, np.where(np.isfinite(alpha) & (alpha > 0), alpha, 0.1)),
            hat_diagonals=np.zeros((n_samples, n_genes), dtype=np.float64),
            cooks_distance=np.zeros((n_samples, n_genes), dtype=np.float64),
            n_iter=np.zeros(n_genes, dtype=int),
            converged=np.ones(n_genes, dtype=bool),
        )

    if prior_count > 0.0:
        scales = np.exp(off)
        mean_scale = np.mean(scales, axis=0, keepdims=True)
        scaled_prior = prior_count * (scales / np.maximum(mean_scale, 1e-12))
        y = y_raw + scaled_prior
        # Scale offset correspondingly (analogous to edgeR mglmLevenberg prior.count)
        off_work = np.log(scales + 2.0 * scaled_prior * 0.0 + 1e-300)
        # Note: for intercept-included designs, proportional prior counts shift all means equally when
        # added to counts while preserving relative library offsets:
        off_work = off
    else:
        y = y_raw
        off_work = off

    if ridge_lambda is None:
        lam = np.full(n_params, 1e-6, dtype=np.float64)
    else:
        lam = np.asarray(ridge_lambda, dtype=np.float64)
    ridge_mat = np.diag(lam)

    obs_w = np.asarray(weights, dtype=np.float64) if weights is not None else None

    all_zero = np.sum(y_raw, axis=0) == 0
    valid_gene = (~all_zero) & np.isfinite(alpha) & (alpha > 0)

    beta = np.full((n_genes, n_params), np.nan, dtype=np.float64)
    mu_out = np.full((n_samples, n_genes), np.nan, dtype=np.float64)
    dev_out = np.full(n_genes, np.nan, dtype=np.float64)
    ll_out = np.full(n_genes, np.nan, dtype=np.float64)
    n_iter_out = np.zeros(n_genes, dtype=int)
    conv_out = np.zeros(n_genes, dtype=bool)
    se_out = np.full((n_genes, n_params), np.nan, dtype=np.float64)
    cov_out = np.full((n_genes, n_params, n_params), np.nan, dtype=np.float64)
    hat_out = np.zeros((n_samples, n_genes), dtype=np.float64)
    cooks_out = np.full((n_samples, n_genes), np.nan, dtype=np.float64)

    valid_idx = np.flatnonzero(valid_gene)
    m_val = valid_idx.size
    if m_val == 0:
        return NBGLMFit(
            beta=beta,
            se=se_out,
            covariance=cov_out,
            mu=mu_out,
            deviance=dev_out,
            loglik=ll_out,
            hat_diagonals=hat_out,
            cooks_distance=cooks_out,
            n_iter=n_iter_out,
            converged=conv_out,
        )

    y_v = y[:, valid_idx]
    off_v = off_work[:, valid_idx]
    alpha_v = alpha[valid_idx]
    w_obs_v = obs_w[:, valid_idx] if obs_w is not None else None

    # Offset-corrected QR initialization
    norm_y_init = np.log(np.maximum(y_v / np.exp(off_v), 0.125))
    q_mat, r_mat = np.linalg.qr(x_mat)
    beta_v = np.linalg.solve(r_mat, q_mat.T @ norm_y_init).T
    beta_v = np.clip(beta_v, -30.0, 30.0)

    eta_v = off_v + x_mat @ beta_v.T
    mu_v = np.maximum(np.exp(np.clip(eta_v, -35.0, 35.0)), min_mu)

    def _penalized_obj(y_sub: np.ndarray, mu_sub: np.ndarray, a_sub: np.ndarray, b_sub: np.ndarray) -> np.ndarray:
        """Evaluate ridge-penalized Negative Binomial deviance objective per gene."""
        dev = nb_unit_deviance(y_sub, mu_sub, a_sub)
        pen = np.sum((b_sub**2) * lam[None, :], axis=1)
        return dev + pen

    obj_old = _penalized_obj(y_v, mu_v, alpha_v, beta_v)
    active = np.ones(m_val, dtype=bool)
    iters = np.zeros(m_val, dtype=int)
    converged = np.zeros(m_val, dtype=bool)

    for it in range(max_iter):
        act_idx = np.flatnonzero(active)
        if act_idx.size == 0:
            break
        iters[act_idx] += 1

        mu_a = mu_v[:, act_idx]
        y_a = y_v[:, act_idx]
        off_a = off_v[:, act_idx]
        alpha_a = alpha_v[act_idx]
        beta_old_a = beta_v[act_idx, :]

        w_irls = mu_a / (1.0 + alpha_a[None, :] * mu_a)
        if w_obs_v is not None:
            w_irls = w_irls * w_obs_v[:, act_idx]

        z_work = np.log(mu_a) - off_a + (y_a - mu_a) / mu_a

        xtwx = np.einsum("ni,nm,nj->mij", x_mat, w_irls, x_mat) + ridge_mat[None, :, :]
        xtwz = (z_work * w_irls).T @ x_mat
        try:
            beta_new = np.linalg.solve(xtwx, xtwz[:, :, None]).squeeze(-1)
        except np.linalg.LinAlgError:
            beta_new = np.einsum("mij,mj->mi", np.linalg.pinv(xtwx), xtwz)

        step = beta_new - beta_old_a
        # Bound extreme steps before line search
        max_step = np.max(np.abs(step), axis=1)
        too_big = max_step > 10.0
        if np.any(too_big):
            step[too_big] *= (10.0 / max_step[too_big])[:, None]

        cand_beta = np.clip(beta_old_a + step, -35.0, 35.0)
        cand_mu = np.maximum(np.exp(np.clip(off_a + x_mat @ cand_beta.T, -35.0, 35.0)), min_mu)
        cand_obj = _penalized_obj(y_a, cand_mu, alpha_a, cand_beta)

        # Backtracking step-halving for any gene whose penalized deviance increased
        bad = cand_obj > obj_old[act_idx] + 1e-10
        damping = 0.5
        for _ in range(4):
            if not np.any(bad):
                break
            bad_pos = np.flatnonzero(bad)
            cand_beta[bad_pos] = np.clip(beta_old_a[bad_pos] + damping * step[bad_pos], -35.0, 35.0)
            cand_mu[:, bad_pos] = np.maximum(
                np.exp(np.clip(off_a[:, bad_pos] + x_mat @ cand_beta[bad_pos].T, -35.0, 35.0)),
                min_mu,
            )
            cand_obj[bad_pos] = _penalized_obj(
                y_a[:, bad_pos], cand_mu[:, bad_pos], alpha_a[bad_pos], cand_beta[bad_pos]
            )
            bad = cand_obj > obj_old[act_idx] + 1e-10
            damping *= 0.5

        rel_change = np.abs(cand_obj - obj_old[act_idx]) / (np.abs(cand_obj) + 0.1)
        beta_v[act_idx, :] = cand_beta
        mu_v[:, act_idx] = cand_mu
        obj_old[act_idx] = cand_obj

        if it >= 1:
            done = (rel_change < tol) & np.all(np.isfinite(cand_beta), axis=1)
            converged[act_idx[done]] = True
            active[act_idx[done]] = False

        nan_mask = ~np.all(np.isfinite(cand_beta), axis=1)
        if np.any(nan_mask):
            active[act_idx[nan_mask]] = False

    # Evaluate final un-moderated exact deviance and log-likelihood against raw counts
    final_mu_raw = np.maximum(np.exp(np.clip(off[:, valid_idx] + x_mat @ beta_v.T, -35.0, 35.0)), 1e-12)
    dev_v = nb_unit_deviance(y_raw[:, valid_idx], final_mu_raw, alpha_v)
    ll_v = nb_loglik(y_raw[:, valid_idx], final_mu_raw, alpha_v)

    beta[valid_idx, :] = beta_v
    mu_out[:, valid_idx] = mu_v
    dev_out[valid_idx] = dev_v
    ll_out[valid_idx] = ll_v
    n_iter_out[valid_idx] = iters
    conv_out[valid_idx] = converged

    if compute_diagnostics:
        w_final = mu_v / (1.0 + alpha_v[None, :] * mu_v)
        if w_obs_v is not None:
            w_final = w_final * w_obs_v

        a_mat = np.einsum("ni,nm,nj->mij", x_mat, w_final, x_mat)
        b_inv = np.linalg.inv(a_mat + ridge_mat[None, :, :])
        # Exact ridge sandwich covariance: B @ A @ B
        cov_v = b_inv @ a_mat @ b_inv
        var_diag = np.maximum(np.diagonal(cov_v, axis1=1, axis2=2), 0.0)
        se_v = np.sqrt(var_diag)

        # Vectorized hat matrix diagonals H_im = W_im * x_i^T B_m x_i
        hat_v = w_final * np.einsum("ni,mij,nj->nm", x_mat, b_inv, x_mat)
        hat_v = np.clip(hat_v, 0.0, 1.0 - 1e-7)

        # Vectorized Cook's distance using NB variance V_im = mu_im + alpha_m * mu_im^2
        nb_var = mu_v + alpha_v[None, :] * (mu_v**2)
        pearson_sq = ((y_raw[:, valid_idx] - mu_v) ** 2) / np.maximum(nb_var, 1e-12)
        cooks_v = (pearson_sq / float(n_params)) * (hat_v / ((1.0 - hat_v) ** 2))

        cov_out[valid_idx, :, :] = cov_v
        se_out[valid_idx, :] = se_v
        hat_out[:, valid_idx] = hat_v
        cooks_out[:, valid_idx] = cooks_v

    return NBGLMFit(
        beta=beta,
        se=se_out,
        covariance=cov_out,
        mu=mu_out,
        deviance=dev_out,
        loglik=ll_out,
        hat_diagonals=hat_out,
        cooks_distance=cooks_out,
        n_iter=n_iter_out,
        converged=conv_out,
    )
