#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Empirical Bayes fold-change shrinkage (`cauchy` and `normal`) and local false sign rates (`svalue`).

Features:
    - Implements reparameterized Negative Binomial GLM Majorization-Minimization (MM-IRLS) MAP
      shrinkage under an adaptive heavy-tailed zero-centered Cauchy prior (`'cauchy'`, preserving
      large true biological fold changes while strongly shrinking noisy low-count estimates) and
      an Empirical Bayes zero-centered Normal prior (`'normal'`).
    - Computes Laplace posterior standard errors and local false sign rates (`svalue`) for
      calibrated ranking in volcano plots, MA plots, and pre-ranked GSEA.
    - Also provides `shrink_lfc_summary` for shrinking summary `(log2_fc, lfc_se)` vectors when
      raw count matrices are unavailable.

Configuration:
    - Invoked via `shrink_contrast_lfc(..., method='cauchy' | 'normal')` or automatically inside `DiffExpModel`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - shrink_contrast_lfc: Exact NB-GLM MM-IRLS fold-change shrinkage on a `ContrastTestResult`.
    - shrink_lfc_summary: Summary-statistic Empirical Bayes Cauchy or Normal MAP shrinkage.

References:
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.
    - Stephens, M. (2017). False discovery rates: a new deal. Biostatistics, 18(2), 275-294.
    - Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior distributions for
      sequence count data: removing the noise and preserving large differences.
      Bioinformatics, 35(12), 2084-2092.

:Created: January 12, 2026
:Updated: November 9, 2026
:Author: Naveen Duhan
:Version: 0.6.0
"""

from __future__ import annotations

from dataclasses import replace
from typing import Tuple

import numpy as np
from scipy.linalg import null_space
from scipy.optimize import minimize_scalar
from scipy.stats import norm

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec
from ..dispersion.base import DispersionResult
from ..exceptions import DataValidationError, DesignMatrixError
from ..normalization.base import NormalizationResult
from ..testing.base import ContrastTestResult

__author__ = "Naveen Duhan"


def _estimate_prior_scale(delta_nat: np.ndarray, se_nat: np.ndarray, method: str) -> float:
    """Estimate Empirical Bayes prior scale $S$ (natural-log units) from MLE effect sizes and SEs."""
    valid = np.isfinite(delta_nat) & np.isfinite(se_nat) & (se_nat > 0) & (se_nat < 10.0)
    if np.sum(valid) < 5:
        return 0.5
    d = delta_nat[valid]
    s = se_nat[valid]

    if method == "cauchy":
        # Precision-weighted fixed-point Empirical Bayes scale estimation matching Zhu, Ibrahim & Love (2019):
        # A = sum(w_j^2 * (d_j^2 - s_j^2)) / sum(w_j^2), with w_j = 1 / (A + s_j^2), so high-SE low-count
        # genes do not inflate the adaptive Cauchy scale S = sqrt(A).
        s2 = s**2
        a_val = 1.0
        a_min = 0.0025  # S_min = 0.05
        for _ in range(15):
            w2 = 1.0 / ((a_val + s2) ** 2)
            denom = float(np.sum(w2))
            if denom <= 0:
                break
            a_new = max(float(np.sum(w2 * (d**2 - s2)) / denom), a_min)
            if abs(a_new - a_val) < 1e-6:
                a_val = a_new
                break
            a_val = a_new
        return float(np.clip(np.sqrt(a_val), 0.05, 2.5))

    # Empirical Bayes Normal prior scale matching upper 90th percentile of excess variance
    excess = np.maximum(d**2 - s**2, 0.0)
    q90 = float(np.quantile(excess, 0.90))
    return float(np.clip(np.sqrt(max(q90, 0.01)), 0.05, 3.0))


def shrink_lfc_summary(
    log2_fc: np.ndarray,
    lfc_se: np.ndarray,
    method: str = "cauchy",
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Shrink summary `(log2_fc, lfc_se)` estimates under an Empirical Bayes Cauchy or Normal prior.

    Args:
        log2_fc: Unshrunk log2 fold-change estimates of shape `(n_genes,)`.
        lfc_se: Log2 fold-change standard errors of shape `(n_genes,)`.
        method: Prior family (`'cauchy'` or `'normal'`).

    Returns:
        Tuple `(shrunk_log2_fc, shrunk_lfc_se, s_value)` each of shape `(n_genes,)`.
    """
    m_key = str(method).strip().lower()
    if m_key not in {"cauchy", "normal"}:
        raise DataValidationError("Shrinkage method must be 'cauchy' or 'normal'")

    ln2 = float(np.log(2.0))
    log2_e = 1.0 / ln2
    delta = np.asarray(log2_fc, dtype=np.float64) * ln2
    se = np.asarray(lfc_se, dtype=np.float64) * ln2
    prior_s = _estimate_prior_scale(delta, se, m_key)

    n = delta.size
    shrunk_nat = np.full(n, np.nan, dtype=np.float64)
    post_se_nat = np.full(n, np.nan, dtype=np.float64)
    sval = np.full(n, np.nan, dtype=np.float64)

    valid = np.isfinite(delta) & np.isfinite(se) & (se > 0)
    if not np.any(valid):
        return shrunk_nat, post_se_nat, sval

    if m_key == "normal":
        s2_0 = prior_s**2
        s2_v = se[valid] ** 2
        w_shrink = s2_0 / (s2_0 + s2_v)
        shrunk_nat[valid] = w_shrink * delta[valid]
        post_se_nat[valid] = np.sqrt(w_shrink * s2_v)
    else:
        s2_0 = prior_s**2
        for idx in np.flatnonzero(valid):
            d_i = float(delta[idx])
            v_i = float(se[idx] ** 2)
            lo_b, hi_b = (min(0.0, d_i), max(0.0, d_i))
            if abs(hi_b - lo_b) < 1e-12:
                g_hat = 0.0
            else:
                opt = minimize_scalar(
                    lambda g: 0.5 * ((d_i - g) ** 2) / v_i + np.log(s2_0 + g * g),
                    bounds=(lo_b, hi_b),
                    method="bounded",
                )
                g_hat = float(getattr(opt, "x"))
            shrunk_nat[idx] = g_hat
            # Laplace curvature with positive-definite floor from MM weight
            curv = (1.0 / v_i) + max(0.0, 2.0 * (s2_0 - g_hat * g_hat) / ((s2_0 + g_hat * g_hat) ** 2))
            post_se_nat[idx] = float(1.0 / np.sqrt(max(curv, 1e-12)))

    z_post = np.abs(shrunk_nat[valid]) / np.maximum(post_se_nat[valid], 1e-12)
    sval[valid] = norm.cdf(-z_post)
    return shrunk_nat * log2_e, post_se_nat * log2_e, sval


def shrink_contrast_lfc(
    result: ContrastTestResult,
    dataset: DiffExpDataset,
    design: DesignSpec,
    normalization: NormalizationResult,
    dispersion: DispersionResult,
    contrast: ContrastSpec,
    method: str = "cauchy",
    max_iter: int = 40,
    tol: float = 1e-6,
) -> ContrastTestResult:
    """Moderately shrink contrast `log2FC` on the exact Negative Binomial GLM likelihood via MM-IRLS.

    Reparameterizes $X = \\tilde{X} R$ so the first transformed coefficient $\\gamma_0 = c^T \\beta$
    equals the exact target contrast, then maximizes the NB log-likelihood plus either an adaptive
    Cauchy log-prior $-\\ln(1 + \\gamma_0^2 / S^2)$ (via guaranteed-monotone Majorization-Minimization
    iteratively reweighted ridge $\\lambda_j^{(t)} = 2 / (S^2 + (\\gamma_{j0}^{(t)})^2)$; Zhu, Ibrahim &
    Love, 2019) or a zero-centered Normal log-prior $-\\gamma_0^2 / (2 S^2)$ (Love et al., 2014).

    Args:
        result: Unshrunk ContrastTestResult for a 1-df contrast.
        dataset: Validated DiffExpDataset.
        design: Compiled DesignSpec.
        normalization: Unified NormalizationResult.
        dispersion: Fitted DispersionResult.
        contrast: Resolved 1-df ContrastSpec.
        method: Prior family (`'cauchy'` or `'normal'`).
        max_iter: Maximum MM-IRLS iterations.
        tol: Parameter convergence tolerance.

    Returns:
        Updated ContrastTestResult with `shrunk_log2_fc`, `shrunk_lfc_se`, and `s_value` populated.
    """
    m_key = str(method).strip().lower()
    if m_key in {"none", ""}:
        return result
    if m_key not in {"cauchy", "normal"}:
        raise DataValidationError("lfc_shrink method must be 'cauchy', 'normal', or None")
    if contrast.is_multi_df:
        raise DesignMatrixError("Fold-change shrinkage requires a 1-df contrast vector")

    ln2 = float(np.log(2.0))
    log2_e = 1.0 / ln2
    c_vec = np.asarray(contrast.vector, dtype=np.float64)
    if np.allclose(c_vec, 0.0):
        raise DesignMatrixError("Contrast vector cannot be all zeros")

    # Estimate Empirical Bayes prior scale S from the unshrunk contrast estimates
    prior_s = _estimate_prior_scale(result.log2_fc * ln2, result.lfc_se * ln2, m_key)
    s2_0 = prior_s**2

    # Construct invertible reparameterization R_map where row 0 is c^T and rows 1..K-1 span null(c^T)
    k_params = design.n_params
    if k_params == 1:
        r_map = c_vec.reshape(1, 1)
    else:
        n_basis = null_space(c_vec[None, :])  # (K, K-1)
        r_map = np.vstack([c_vec[None, :], n_basis.T])
    x_tilde = design.matrix @ np.linalg.inv(r_map)

    counts = dataset.counts
    off = normalization.log_offsets
    alpha = dispersion.dispersions
    n_genes = dataset.n_genes

    all_zero = np.sum(counts, axis=0) == 0.0
    valid_gene = (~all_zero) & np.isfinite(alpha) & (alpha > 0) & np.isfinite(result.log2_fc)
    v_idx = np.flatnonzero(valid_gene)

    shrunk_lfc = np.full(n_genes, np.nan, dtype=np.float64)
    shrunk_se = np.full(n_genes, np.nan, dtype=np.float64)
    sval = np.full(n_genes, np.nan, dtype=np.float64)
    shrunk_lfc[all_zero] = 0.0

    if v_idx.size == 0:
        return replace(result, shrunk_log2_fc=shrunk_lfc, shrunk_lfc_se=shrunk_se, s_value=sval)

    y_v = counts[:, v_idx]
    off_v = off[:, v_idx]
    alpha_v = alpha[v_idx]
    m_val = v_idx.size

    # Initialize gamma via QR on offset-adjusted log counts, with gamma_0 seeded at the Cauchy/Normal
    # prior mode (0.0) so flat-likelihood zero-count genes remain at the global MAP peak near 0 instead
    # of stalling in the non-convex Cauchy tail (Zhu, Ibrahim & Love, 2019).
    q_mat, r_qr = np.linalg.qr(x_tilde)
    gamma = np.linalg.solve(r_qr, q_mat.T @ np.log(np.maximum(y_v / np.exp(off_v), 0.25))).T
    gamma[:, 0] = 0.0

    nuisance_ridge = np.full(k_params, 1e-6, dtype=np.float64)
    active = np.ones(m_val, dtype=bool)

    for _ in range(max_iter):
        act_pos = np.flatnonzero(active)
        if act_pos.size == 0:
            break

        g_a = gamma[act_pos]
        off_a = off_v[:, act_pos]
        y_a = y_v[:, act_pos]
        al_a = alpha_v[act_pos]

        mu_a = np.maximum(np.exp(np.clip(off_a + x_tilde @ g_a.T, -35.0, 35.0)), 0.25)
        w_a = mu_a / (1.0 + al_a[None, :] * mu_a)
        z_a = np.log(mu_a) - off_a + (y_a - mu_a) / mu_a

        # MM adaptive ridge weight on gamma_0: 2 / (S^2 + gamma_0^2) for Cauchy, 1 / S^2 for Normal
        if m_key == "cauchy":
            lam0 = 2.0 / (s2_0 + g_a[:, 0] ** 2)
        else:
            lam0 = np.full(act_pos.size, 1.0 / s2_0, dtype=np.float64)

        xtwx = np.einsum("ni,nm,nj->mij", x_tilde, w_a, x_tilde)
        xtwx += np.diag(nuisance_ridge)[None, :, :]
        xtwx[:, 0, 0] += lam0 - nuisance_ridge[0]

        xtwz = (z_a * w_a).T @ x_tilde
        g_new = np.linalg.solve(xtwx, xtwz[:, :, None]).squeeze(-1)
        g_new = np.clip(g_new, -30.0, 30.0)

        diff = np.max(np.abs(g_new - g_a), axis=1)
        gamma[act_pos] = 0.7 * g_new + 0.3 * g_a if m_key == "cauchy" else g_new
        done = diff < tol
        active[act_pos[done]] = False

    # Compute Laplace posterior variance at converged MAP estimate
    mu_final = np.maximum(np.exp(np.clip(off_v + x_tilde @ gamma.T, -35.0, 35.0)), 0.25)
    w_final = mu_final / (1.0 + alpha_v[None, :] * mu_final)
    hess = np.einsum("ni,nm,nj->mij", x_tilde, w_final, x_tilde) + np.diag(nuisance_ridge)[None, :, :]
    if m_key == "cauchy":
        g0 = gamma[:, 0]
        # Exact Cauchy negative log-prior second derivative bounded below by 0.1 * MM weight for tail stability
        exact_curv = 2.0 * (s2_0 - g0**2) / ((s2_0 + g0**2) ** 2)
        mm_floor = 0.2 / (s2_0 + g0**2)
        hess[:, 0, 0] += np.maximum(exact_curv, mm_floor)
    else:
        hess[:, 0, 0] += 1.0 / s2_0

    try:
        post_cov = np.linalg.inv(hess)
    except np.linalg.LinAlgError:
        post_cov = np.linalg.pinv(hess)
    post_sd_nat = np.sqrt(np.maximum(post_cov[:, 0, 0], 1e-12))

    shrunk_lfc[v_idx] = gamma[:, 0] * log2_e
    shrunk_se[v_idx] = post_sd_nat * log2_e
    z_post = np.abs(gamma[:, 0]) / post_sd_nat
    sval[v_idx] = norm.cdf(-z_post)

    # Preserve exact zero for contrast-silent genes
    zero_contrast = (result.p_value == 1.0) & (result.log2_fc == 0.0)
    if np.any(zero_contrast):
        shrunk_lfc[zero_contrast] = 0.0

    return replace(result, shrunk_log2_fc=shrunk_lfc, shrunk_lfc_se=shrunk_se, s_value=sval)
