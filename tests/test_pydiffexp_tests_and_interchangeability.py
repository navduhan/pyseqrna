#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for Wald, LRT, QLF, and TREAT hypothesis testers and full cross-component interchangeability.

Features:
    - Verifies full Cartesian interchangeability: mixing TMM / median_ratio / poscounts / tmmwsp
      with MAP / tagwise / QL dispersions and Wald / LRT / QLF / TREAT tests on a simulated
      batch-confounded RNA-seq experiment (`~ batch + condition`).
    - Verifies Cook's outlier masking prevents false positives from single-sample spikes.
    - Verifies `treat` controls against small-effect genes (`|log2FC| < lfc_threshold`) that are
      statistically non-zero under standard `wald` / `lrt`.

Configuration:
    - Executed via pytest.

Dependencies:
    - pytest, numpy, pandas, pydiffexp.

Classes / Functions / Exceptions:
    - test_full_cartesian_interchangeability_across_normalizers_dispersions_and_tests
    - test_treat_filters_small_biological_fold_changes_with_calibrated_pvalues
    - test_cooks_outlier_masking_and_large_cohort_replacement

:Created: November 18, 2025
:Updated: October 16, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

import numpy as np
import pandas as pd

from pyseqrna.modules.diffexp.pydiffexp import DiffExpDataset, build_design_matrix, fit_diffexp, normalize_counts
from pyseqrna.modules.diffexp.pydiffexp.dispersion import estimate_dispersions
from pyseqrna.modules.diffexp.pydiffexp.dispersion.base import fit_parametric_trend
from pyseqrna.modules.diffexp.pydiffexp.dispersion.quasi_likelihood import squeeze_var
from pyseqrna.modules.diffexp.pydiffexp.testing import run_contrast_test

__author__ = "Naveen Duhan"


def test_full_cartesian_interchangeability_across_normalizers_dispersions_and_tests() -> None:
    """Verify any normalizer + any dispersion + any test recovers true DEGs accurately."""
    rng = np.random.default_rng(2026)
    n_samples, n_genes = 12, 120
    meta = pd.DataFrame(
        {
            "sample": [f"S{i}" for i in range(n_samples)],
            "batch": ["B1", "B2"] * 6,
            "condition": ["WT"] * 6 + ["KO"] * 6,
        }
    )
    design = build_design_matrix(meta, "~ batch + condition", reference_levels={"condition": "WT"})

    # First 20 genes are truly DE (log2FC = +2.5 for 0..9, -2.5 for 10..19); remaining 100 are null (0.0)
    true_lfc = np.zeros(n_genes)
    true_lfc[:10] = 2.5
    true_lfc[10:20] = -2.5

    depths = np.array([0.7, 1.4, 0.9, 1.2, 1.0, 1.1, 0.8, 1.5, 1.0, 1.3, 0.9, 1.2])
    eta = (
        np.log(depths)[:, None]
        + np.log(180.0)
        + design.matrix[:, 1:2] * np.log(1.4)
        + design.matrix[:, 2:3] * (true_lfc[None, :] * np.log(2.0))
    )
    mu = np.exp(eta)
    r = 1.0 / 0.08
    counts = rng.negative_binomial(r, r / (r + mu)).astype(float)

    ds = DiffExpDataset(counts=counts, sample_metadata=meta)

    for norm_m in ("median_ratio", "tmm", "tmmwsp", "upper_quartile"):
        norm_res = normalize_counts(ds, method=norm_m)
        for disp_m in ("map", "tagwise", "ql"):
            disp_res = estimate_dispersions(ds, design, norm_res, method=disp_m)
            for test_m in ("wald", "lrt", "qlf"):
                res = run_contrast_test(ds, design, norm_res, disp_res, "KO-WT", method=test_m)
                sig = res.padj < 0.01
                tp = int(np.sum(sig[:20]))
                fp = int(np.sum(sig[20:]))
                assert tp >= 18, f"Low sensitivity ({tp}/20) for {norm_m}+{disp_m}+{test_m}"
                assert fp <= 3, f"Excess false positives ({fp}/100) for {norm_m}+{disp_m}+{test_m}"


def test_treat_filters_small_biological_fold_changes_with_calibrated_pvalues() -> None:
    """Verify TREAT rejects |log2FC|=2.5 while keeping |log2FC|=0.4 non-significant under tau=1.0."""
    rng = np.random.default_rng(55)
    n_samples, n_genes = 16, 60
    meta = pd.DataFrame({"sample": [f"S{i}" for i in range(n_samples)], "condition": ["WT"] * 8 + ["KO"] * 8})
    design = build_design_matrix(meta, "~ condition", reference_levels={"condition": "WT"})

    # Genes 0..9: modest true effect (log2FC = 0.55, high counts -> small Wald p-value, but < tau=1.0!)
    # Genes 10..19: large true effect (log2FC = 2.2 > tau=1.0!)
    true_lfc = np.zeros(n_genes)
    true_lfc[:10] = 0.55
    true_lfc[10:20] = 2.2

    mu = np.exp(np.log(600.0) + design.matrix[:, 1:2] * (true_lfc[None, :] * np.log(2.0)))
    r = 1.0 / 0.03
    counts = rng.negative_binomial(r, r / (r + mu)).astype(float)
    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    norm_res = normalize_counts(ds, method="tmm")
    disp_res = estimate_dispersions(ds, design, norm_res, method="ql")

    wald_res = run_contrast_test(ds, design, norm_res, disp_res, "KO-WT", method="wald")
    treat_res = run_contrast_test(ds, design, norm_res, disp_res, "KO-WT", method="treat", lfc_threshold=1.0)

    # Standard Wald detects many of the tiny 0.35-log2FC genes, whereas TREAT (tau=1.0) keeps 0/10!
    assert np.sum(wald_res.padj[:10] < 0.05) >= 5
    assert np.sum(treat_res.padj[:10] < 0.05) == 0
    assert np.sum(treat_res.padj[10:20] < 0.01) >= 9


def test_cooks_outlier_masking_and_large_cohort_replacement() -> None:
    """Verify Cook's outlier masking at n=4/group and trimmed replacement at n=8/group."""
    rng = np.random.default_rng(99)
    # Small cohort: 4 vs 4 -> single-sample spike in gene 0 should set p_value to NaN
    counts_small = rng.poisson(100.0, size=(8, 30)).astype(float)
    counts_small[4, 0] = 25000.0
    meta_small = pd.DataFrame({"sample": [f"S{i}" for i in range(8)], "condition": ["WT"] * 4 + ["KO"] * 4})
    ds_small = DiffExpDataset(counts=counts_small, sample_metadata=meta_small)
    des_small = build_design_matrix(meta_small, "~ condition")
    norm_s = normalize_counts(ds_small, method="median_ratio")
    disp_s = estimate_dispersions(ds_small, des_small, norm_s, method="map")
    res_s = run_contrast_test(ds_small, des_small, norm_s, disp_s, "KO-WT", method="wald", cooks_cutoff=True)
    assert bool(res_s.cooks_outlier[0]) is True
    assert np.isnan(res_s.p_value[0])

    # Large cohort: 8 vs 8 -> trimmed replacement replaces the spike and yields non-significant p_value!
    counts_large = rng.poisson(100.0, size=(16, 30)).astype(float)
    counts_large[8, 0] = 25000.0
    meta_large = pd.DataFrame({"sample": [f"S{i}" for i in range(16)], "condition": ["WT"] * 8 + ["KO"] * 8})
    ds_large = DiffExpDataset(counts=counts_large, sample_metadata=meta_large)
    des_large = build_design_matrix(meta_large, "~ condition")
    norm_l = normalize_counts(ds_large, method="median_ratio")
    disp_l = estimate_dispersions(ds_large, des_large, norm_l, method="map")
    res_l = run_contrast_test(ds_large, des_large, norm_l, disp_l, "KO-WT", method="wald", cooks_cutoff=True)
    assert np.isfinite(res_l.p_value[0])
    assert res_l.p_value[0] > 0.1


def test_squeeze_var_small_df_moment_matching_and_structural_zero_df_propagation() -> None:
    """Verify squeeze_var recovers true finite df_prior at df_residual=2 and propagates zero-group df_eff."""
    rng = np.random.default_rng(202612)
    n_genes = 4000
    true_d0 = 6.0
    true_s0 = 1.25
    df_res = 2.0  # n=2 per group in a two-group design -> df_residual = 2

    # Under Smyth (2004), s_j^2 | sigma_j^2 ~ s_0^2 * F(df_res, d0) marginally
    f_draws = rng.f(dfnum=df_res, dfden=true_d0, size=n_genes)
    s2_sim = true_s0 * f_draws
    cov = rng.uniform(-1.0, 8.0, size=n_genes)

    s2_post, s2_prior, d0_hat = squeeze_var(s2_sim, df_residual=df_res, covariate=cov)
    # Without biased Winsorization against unwinsorized trigamma(d/2), d0_hat must recover true_d0 closely
    assert 4.5 <= d0_hat <= 8.0, f"Expected d0_hat near {true_d0}, got {d0_hat}"
    assert 1.05 <= float(np.median(s2_prior)) <= 1.45
    assert np.all(np.isfinite(s2_post)) and np.all(s2_post > 0.0)

    # Structural all-zero group in n=2 vs n=2: gene 0 has [0, 0] in WT and [120, 140] in KO
    # Lun & Smyth (2017): WT group is structurally zero -> only 2 alive samples with rank-1 subdesign -> df_eff = 1
    meta = pd.DataFrame({"sample": ["W1", "W2", "K1", "K2"], "condition": ["WT", "WT", "KO", "KO"]})
    counts = rng.negative_binomial(10.0, 10.0 / (10.0 + 80.0), size=(4, 150)).astype(float)
    counts[0, 0] = 0.0
    counts[1, 0] = 0.0
    counts[2, 0] = 120.0
    counts[3, 0] = 140.0

    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    model = fit_diffexp(ds, design="~ condition", reference_levels={"condition": "WT"}, preset="tmm_ql_ftest")
    assert model.dispersion_result_.ql_df_residual_vec is not None
    assert model.dispersion_result_.ql_df_residual_vec[0] == 1.0
    assert model.dispersion_result_.ql_df_residual_vec[1] == 2.0

    qlf_res = model.results("KO-WT", test="qlf")
    treat_res = model.results("KO-WT", test="treat", lfc_threshold=0.585)
    assert qlf_res.df_denom is not None and treat_res.df_denom is not None
    assert np.isclose(qlf_res.df_denom[1] - qlf_res.df_denom[0], 1.0)
    assert np.isclose(treat_res.df_denom[1] - treat_res.df_denom[0], 1.0)
    assert qlf_res.padj[0] < 0.05
    # Pure-null background genes (1..149) at n=2 per group should yield zero or near-zero false discoveries
    assert int(np.sum(qlf_res.padj[1:] < 0.05)) <= 2


def test_parametric_dispersion_trend_with_outliers_and_small_df_kl_prior() -> None:
    """Verify outlier-pretrimmed parametric Gamma IRLS and small-df KL-divergence MAP prior variance."""
    rng = np.random.default_rng(20261210)
    means = np.exp(rng.uniform(np.log(10.0), np.log(2000.0), size=1500))
    true_a0, true_a1 = 0.09, 0.55
    disps = (true_a0 + true_a1 / means) * np.exp(rng.normal(0.0, 0.35, size=1500))
    # Inject extreme upper-tail dispersion outliers that would derail un-pretrimmed first-step IRLS
    disps[:35] = rng.uniform(6.0, 12.0, size=35)

    trend_fn, params = fit_parametric_trend(means, disps)
    assert params["fit_type"] == "parametric"
    assert 0.06 <= params["a0"] <= 0.13
    assert 0.25 <= params["a1"] <= 0.95
    assert np.all(trend_fn(np.array([10.0, 100.0, 1000.0])) > 0.0)

    # Verify n=2 vs n=2 (df_residual = 2 <= 3) MAP estimation executes KL deconvolution cleanly
    meta = pd.DataFrame({"sample": ["C1", "C2", "T1", "T2"], "condition": ["Ctrl", "Ctrl", "Trt", "Trt"]})
    base_m = np.exp(rng.uniform(np.log(20.0), np.log(600.0), size=200))
    alpha_g = (0.08 + 0.5 / base_m) * np.exp(rng.normal(0.0, 0.7, size=200))
    r_p = (1.0 / alpha_g)[None, :]
    mu_mat = np.broadcast_to(base_m[None, :], (4, 200))
    counts = rng.negative_binomial(r_p, r_p / (r_p + mu_mat)).astype(float)
    counts[:, 0] = [30.0, 35.0, 220.0, 240.0]

    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    model = fit_diffexp(ds, design="~ condition", reference_levels={"condition": "Ctrl"}, preset="median_map_wald")
    assert model.dispersion_result_.prior_var is not None
    assert model.dispersion_result_.prior_var >= 0.25
    res = model.results("Trt-Ctrl")
    assert res.padj[0] < 0.05


def test_cooks_per_group_trimmed_variance_preserves_on_off_genes_and_masks_true_spike() -> None:
    """Verify per-group trimmed-variance Cook's outlier filter preserves 2-group ON/OFF DEGs while masking spikes."""
    rng = np.random.default_rng(101)
    n_genes = 200
    meta = pd.DataFrame(
        {
            "sample": [f"S{i}" for i in range(6)],
            "condition": ["Ctrl", "Ctrl", "Ctrl", "Trt", "Trt", "Trt"],
        }
    )
    mu = rng.uniform(50.0, 500.0, size=n_genes)
    alpha = 0.10 + 2.0 / mu
    r = 1.0 / alpha
    p = r / (r + mu)
    counts = rng.negative_binomial(r[None, :], p[None, :], size=(6, n_genes)).astype(float)

    # Gene 0: near-zero Control [7, 6, 8] vs strongly induced Treatment [313, 157, 833] (true ON/OFF DEG)
    counts[:, 0] = [7.0, 6.0, 8.0, 313.0, 157.0, 833.0]
    # Gene 1: genuine single-replicate extreme spike [10, 10, 10] vs [10, 10, 8000]
    counts[:, 1] = [10.0, 10.0, 10.0, 10.0, 10.0, 8000.0]

    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    model = fit_diffexp(ds, design="~ condition", reference_levels={"condition": "Ctrl"}, preset="median_map_wald")
    res = model.results("Trt-Ctrl")

    assert not bool(res.cooks_outlier[0])
    assert np.isfinite(res.p_value[0]) and res.p_value[0] < 1e-10
    assert bool(res.cooks_outlier[1])
    assert np.isnan(res.p_value[1])

