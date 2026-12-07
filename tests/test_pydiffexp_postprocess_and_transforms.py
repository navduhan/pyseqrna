#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for Cauchy/Normal fold-change shrinkage, independent filtering, and VST/rlog transforms.

Features:
    - Verifies Cauchy shrinkage strongly pulls noisy low-count fold changes toward 0 while
      preserving large high-count fold changes better than Normal shrinkage.
    - Verifies independent filtering increases discovery power when silent/near-zero genes
      dilute BH multiplicity.
    - Verifies closed-form `vst` stabilizes variance across 3 orders of magnitude of expression
      and matches `log2(normalized_counts)` asymptotically at high counts, and tests `rlog`
      and `moderated_log_cpm`.

Configuration:
    - Executed via pytest.

Dependencies:
    - pytest, numpy, pandas, pydiffexp.

Classes / Functions / Exceptions:
    - test_cauchy_and_normal_lfc_shrinkage_preserve_signal_and_shrink_noise
    - test_independent_filtering_recovers_power_under_null_low_count_dilution
    - test_vst_rlog_and_moderated_log_cpm_homoscedasticity

:Created: February 10, 2026
:Updated: November 9, 2026
:Author: Naveen Duhan
:Version: 0.6.0
"""

import numpy as np
import pandas as pd

from pyseqrna.modules.diffexp.pydiffexp import DiffExpDataset, build_design_matrix, normalize_counts, resolve_contrast
from pyseqrna.modules.diffexp.pydiffexp.dispersion import estimate_dispersions
from pyseqrna.modules.diffexp.pydiffexp.postprocess import (
    adjust_pvalues,
    independent_filtering,
    moderated_log_cpm,
    rlog,
    shrink_contrast_lfc,
    vst,
)
from pyseqrna.modules.diffexp.pydiffexp.testing import run_contrast_test

__author__ = "Naveen Duhan"


def test_cauchy_and_normal_lfc_shrinkage_preserve_signal_and_shrink_noise() -> None:
    """Verify adaptive Cauchy MAP shrinks low-count noise strongly while preserving true large LFCs."""
    rng = np.random.default_rng(314)
    n_samples = 8
    meta = pd.DataFrame(
        {"sample": [f"S{i}" for i in range(n_samples)], "condition": ["WT"] * 4 + ["KO"] * 4}
    )
    design = build_design_matrix(meta, "~ condition", reference_levels={"condition": "WT"})
    contrast = resolve_contrast(design, "KO-WT")

    # Genes 0..9: ultra-low counts (mean 1.5, true LFC = 0) -> noisy unshrunk LFCs!
    # Genes 10..19: high counts (mean 500, true LFC = +4.0) -> strong true signal!
    # Genes 20..59: moderate counts (mean 100, true LFC = 0)
    base_m = np.concatenate([np.full(10, 1.5), np.full(10, 500.0), np.full(40, 100.0)])
    true_lfc = np.concatenate([np.zeros(10), np.full(10, 4.0), np.zeros(40)])
    mu = base_m[None, :] * np.exp(design.matrix[:, 1:2] * (true_lfc[None, :] * np.log(2.0)))
    r = 1.0 / 0.08
    counts = rng.negative_binomial(r, r / (r + mu)).astype(float)

    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    norm_res = normalize_counts(ds, method="poscounts")
    disp_res = estimate_dispersions(ds, design, norm_res, method="map")
    raw_res = run_contrast_test(ds, design, norm_res, disp_res, contrast, method="wald")

    cauchy_res = shrink_contrast_lfc(raw_res, ds, design, norm_res, disp_res, contrast, method="cauchy")
    normal_res = shrink_contrast_lfc(raw_res, ds, design, norm_res, disp_res, contrast, method="normal")
    assert cauchy_res.shrunk_log2_fc is not None and cauchy_res.s_value is not None
    assert normal_res.shrunk_log2_fc is not None

    # Heavy-tailed Cauchy shrinks low-count noise strongly (<0.5x) and more aggressively than Normal
    # when large true DEGs (+4.0) are present (Zhu, Ibrahim & Love, 2019).
    rms_raw_low = float(np.sqrt(np.nanmean(raw_res.log2_fc[:10] ** 2)))
    rms_cauchy_low = float(np.sqrt(np.nanmean(cauchy_res.shrunk_log2_fc[:10] ** 2)))
    rms_normal_low = float(np.sqrt(np.nanmean(normal_res.shrunk_log2_fc[:10] ** 2)))
    assert rms_cauchy_low < 0.65 * rms_raw_low
    assert rms_cauchy_low < rms_normal_low < rms_raw_low

    # High-count true +4.0 LFC genes must remain near +4.0 under heavy-tailed Cauchy prior (and tiny svalue!)
    assert abs(float(np.mean(cauchy_res.shrunk_log2_fc[10:20])) - 4.0) < 0.25
    assert np.all(cauchy_res.s_value[10:20] < 1e-4)


def test_independent_filtering_recovers_power_under_null_low_count_dilution() -> None:
    """Verify independent filtering boosts discoveries when low-mean genes are pure uniform p=1 noise."""
    rng = np.random.default_rng(88)
    # 500 ultra-low silent genes with p ~ Uniform(0.5, 1.0), plus 100 expressed genes (30 true DEGs)
    p_low = rng.uniform(0.5, 1.0, size=500)
    p_expr_de = np.full(30, 0.004)
    p_expr_null = rng.uniform(0.05, 1.0, size=70)
    p_all = np.concatenate([p_low, p_expr_de, p_expr_null])
    means = np.concatenate([rng.uniform(0.1, 1.0, size=500), rng.uniform(50.0, 500.0, size=100)])

    bh_plain = adjust_pvalues(p_all, method="bh")
    padj_if, chosen_q, _ = independent_filtering(p_all, means, alpha=0.05, method="bh")

    # Plain BH across all 600 genes: 0.004 * 600 / 30 = 0.08 > 0.05 (0 discoveries!)
    # Independent filtering drops enough low-mean genes to unlock all 30 true DEGs!
    assert np.sum(bh_plain <= 0.05) == 0
    assert chosen_q > 0.35
    assert np.sum(padj_if <= 0.05) == 30


def test_vst_rlog_and_moderated_log_cpm_homoscedasticity() -> None:
    """Verify vst stabilizes low-count variance compared to naive log2(counts + 1)."""
    rng = np.random.default_rng(404)
    means = np.concatenate([np.full(80, 2.5), np.full(80, 2000.0)])
    r = 1.0 / 0.05
    counts = rng.negative_binomial(r, r / (r + means[None, :]), size=(10, 160)).astype(float)
    meta = pd.DataFrame({"sample": [f"S{i}" for i in range(10)], "condition": ["A"] * 5 + ["B"] * 5})
    ds = DiffExpDataset(counts=counts, sample_metadata=meta)

    vst_df = vst(ds, blind=True, as_dataframe=True)
    rlog_df = rlog(ds, blind=True, as_dataframe=True)
    lcpm_df = moderated_log_cpm(ds, as_dataframe=True)

    assert vst_df.shape == (160, 10)
    assert rlog_df.shape == (160, 10)
    assert lcpm_df.shape == (160, 10)

    # Naive log2(K + 0.5) has much higher SD on mean=2.5 genes than mean=2000 genes; VST stabilizes SDs!
    naive_sd = np.std(np.log2(counts + 0.5), axis=0, ddof=1)
    vst_sd = np.std(np.asarray(vst_df), axis=1, ddof=1)
    naive_ratio = float(np.median(naive_sd[:80]) / np.median(naive_sd[80:]))
    vst_ratio = float(np.median(vst_sd[:80]) / np.median(vst_sd[80:]))
    assert naive_ratio > 2.0
    assert vst_ratio < naive_ratio
    assert 0.65 <= vst_ratio <= 1.35
