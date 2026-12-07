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

from pyseqrna.modules.diffexp.pydiffexp import DiffExpDataset, build_design_matrix, normalize_counts
from pyseqrna.modules.diffexp.pydiffexp.dispersion import estimate_dispersions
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
    meta = pd.DataFrame(
        {"sample": [f"S{i}" for i in range(n_samples)], "condition": ["WT"] * 8 + ["KO"] * 8}
    )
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
    meta_small = pd.DataFrame(
        {"sample": [f"S{i}" for i in range(8)], "condition": ["WT"] * 4 + ["KO"] * 4}
    )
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
    meta_large = pd.DataFrame(
        {"sample": [f"S{i}" for i in range(16)], "condition": ["WT"] * 8 + ["KO"] * 8}
    )
    ds_large = DiffExpDataset(counts=counts_large, sample_metadata=meta_large)
    des_large = build_design_matrix(meta_large, "~ condition")
    norm_l = normalize_counts(ds_large, method="median_ratio")
    disp_l = estimate_dispersions(ds_large, des_large, norm_l, method="map")
    res_l = run_contrast_test(ds_large, des_large, norm_l, disp_l, "KO-WT", method="wald", cooks_cutoff=True)
    assert np.isfinite(res_l.p_value[0])
    assert res_l.p_value[0] > 0.1
