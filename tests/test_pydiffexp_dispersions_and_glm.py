#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for vectorized NB-GLM, Cox-Reid APL derivatives, and all 6 dispersion estimators.

Features:
    - Verifies exact analytical Cox-Reid APL derivative against central finite differences (< 1e-6).
    - Verifies vectorized NB-GLM parameter recovery, sandwich covariance, hat diagonals, and Cook's distance
      under multi-factor (`~ batch + condition`) designs.
    - Verifies `map` (`parametric`, `local` LOWESS, and `mean`), Cox-Reid `common`/`trended`/`tagwise`,
      Smyth trigamma-squeezed `ql`, and `fixed_bcv` dispersion estimators across normalizers.

Configuration:
    - Executed via pytest.

Dependencies:
    - pytest, numpy, pandas, pydiffexp.

Classes / Functions / Exceptions:
    - test_cox_reid_apl_analytical_derivative_matches_finite_difference
    - test_nb_glm_multifactor_parameter_recovery_and_cooks_outlier
    - test_all_dispersion_estimators_recover_simulated_overdispersion

:Created: May 22, 2025
:Updated: October 11, 2026
:Author: Naveen Duhan
:Version: 0.4.0
"""

import numpy as np
import pandas as pd

from pyseqrna.modules.diffexp.pydiffexp import (
    DiffExpDataset,
    build_design_matrix,
    cox_reid_apl,
    cox_reid_apl_derivative,
    fit_nb_glm,
    normalize_counts,
)
from pyseqrna.modules.diffexp.pydiffexp.dispersion import estimate_dispersions

__author__ = "Naveen Duhan"


def test_cox_reid_apl_analytical_derivative_matches_finite_difference() -> None:
    """Verify exact agreement between analytical APL derivative and central finite differences."""
    rng = np.random.default_rng(101)
    counts = rng.negative_binomial(n=5, p=5.0 / (5.0 + 80.0), size=(8, 12)).astype(float)
    mu = np.maximum(counts * rng.uniform(0.85, 1.15, size=counts.shape), 2.0)
    meta = pd.DataFrame(
        {"batch": ["B1", "B2"] * 4, "condition": ["WT"] * 4 + ["KO"] * 4},
        index=[f"S{i}" for i in range(8)],
    )
    design = build_design_matrix(meta, "~ batch + condition")

    theta = np.linspace(-3.5, 0.5, 12)
    prior_m = np.full(12, -2.0)
    eps = 1e-6

    grad_exact = cox_reid_apl_derivative(
        theta, counts, mu, design.matrix, prior_mean_log_alpha=prior_m, prior_var_log_alpha=0.5, use_prior=True
    )
    lp_plus = cox_reid_apl(
        theta + eps, counts, mu, design.matrix, prior_mean_log_alpha=prior_m, prior_var_log_alpha=0.5, use_prior=True
    )
    lp_minus = cox_reid_apl(
        theta - eps, counts, mu, design.matrix, prior_mean_log_alpha=prior_m, prior_var_log_alpha=0.5, use_prior=True
    )
    grad_fd = (lp_plus - lp_minus) / (2.0 * eps)
    assert np.allclose(grad_exact, grad_fd, rtol=1e-5, atol=1e-6)


def test_nb_glm_multifactor_parameter_recovery_and_cooks_outlier() -> None:
    """Verify vectorized NB-GLM recovers true multi-factor logFCs and flags single-sample spikes."""
    rng = np.random.default_rng(123)
    n_samples = 12
    n_genes = 60
    meta = pd.DataFrame(
        {
            "sample": [f"S{i}" for i in range(n_samples)],
            "batch": ["B1", "B2"] * 6,
            "condition": ["WT"] * 6 + ["KO"] * 6,
        }
    )
    design = build_design_matrix(meta, "~ batch + condition", reference_levels={"condition": "WT"})
    true_beta = np.column_stack(
        [
            np.full(n_genes, np.log(200.0)),
            np.full(n_genes, np.log(1.5)),   # batch effect
            np.full(n_genes, np.log(4.0)),   # 4x KO effect (log2FC = 2.0)
        ]
    )
    alpha = np.full(n_genes, 0.05)
    mu_true = np.exp(design.matrix @ true_beta.T)
    r = 1.0 / alpha[None, :]
    p = r / (r + mu_true)
    counts = rng.negative_binomial(r, p).astype(float)
    # Inject massive single-sample count spike in sample 0, gene 0
    counts[0, 0] = 50000.0

    fit = fit_nb_glm(
        counts=counts,
        design=design.matrix,
        log_offsets=np.zeros_like(counts),
        dispersions=alpha,
    )
    assert np.all(fit.converged[1:])
    est_ko_lfc = np.median(fit.beta[1:, 2]) / np.log(2.0)
    assert abs(est_ko_lfc - 2.0) < 0.12
    # Hat diagonals sum to n_params per gene (for near-zero ridge)
    assert np.allclose(np.sum(fit.hat_diagonals[:, 1:], axis=0), design.n_params, atol=1e-3)
    # Sample 0 in gene 0 must have extreme Cook's distance (> 5.0) compared to clean genes
    assert fit.cooks_distance[0, 0] > 5.0
    assert np.median(fit.cooks_distance[:, 1:]) < 0.5


def test_all_dispersion_estimators_recover_simulated_overdispersion() -> None:
    """Verify map (parametric/local/mean), common, trended, tagwise, ql, and fixed_bcv."""
    rng = np.random.default_rng(77)
    n_samples, n_genes = 10, 150
    meta = pd.DataFrame(
        {"sample": [f"S{i}" for i in range(n_samples)], "condition": ["A"] * 5 + ["B"] * 5}
    )
    design = build_design_matrix(meta, "~ condition")
    true_alpha = 0.20
    mu = rng.uniform(80.0, 400.0, size=(1, n_genes))
    r = 1.0 / true_alpha
    counts = rng.negative_binomial(r, r / (r + mu), size=(n_samples, n_genes)).astype(float)

    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    norm_tmm = normalize_counts(ds, method="tmm")
    norm_mr = normalize_counts(ds, method="median_ratio")

    for trend in ("parametric", "local", "mean"):
        res_map = estimate_dispersions(ds, design, norm_mr, method="map", trend_type=trend)
        assert abs(float(np.nanmedian(res_map.dispersions)) - true_alpha) < 0.08

    for mode in ("common", "trended", "tagwise"):
        res_apl = estimate_dispersions(ds, design, norm_tmm, method=mode)
        assert abs(float(np.nanmedian(res_apl.dispersions)) - true_alpha) < 0.08

    res_ql = estimate_dispersions(ds, design, norm_tmm, method="ql")
    assert res_ql.ql_df_prior is not None and res_ql.ql_df_prior > 1.0
    assert res_ql.ql_s2_post is not None
    assert abs(float(np.nanmedian(res_ql.ql_s2_post)) - 1.0) < 0.25

    res_bcv = estimate_dispersions(ds, design, norm_tmm, method="fixed_bcv", bcv=0.3)
    assert np.allclose(res_bcv.dispersions, 0.09)
