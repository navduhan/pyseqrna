#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for pydiffexp normalization strategies and the unified log-offset contract.

Features:
    - Verifies sequencing-depth recovery across all 7 normalizers (specifically ensuring TMM,
      TMMwsp, and UpperQuartile include library depth in canonical size_factors!).
    - Tests compositional bias robustness under asymmetric high-count overexpression.
    - Tests zero-inflated / sparse recovery for poscounts and tmmwsp when median_ratio raises cleanly.
    - Tests gene-specific transcript-length offset matrices and vectorized ave_log_cpm accuracy.

Configuration:
    - Executed via pytest.

Dependencies:
    - pytest, numpy, pandas, pydiffexp.

Classes / Functions / Exceptions:
    - test_all_seven_normalizers_recover_sequencing_depth
    - test_tmm_and_median_ratio_resist_compositional_hijacking
    - test_sparse_zero_inflated_normalizers
    - test_gene_level_offset_matrix_integration

:Created: November 3, 2024
:Updated: August 3, 2026
:Author: Naveen Duhan
:Version: 0.2.0
"""

import numpy as np
import pandas as pd
import pytest

from pyseqrna.modules.diffexp.pydiffexp import (
    DataValidationError,
    DiffExpDataset,
    available_normalizations,
    normalize_counts,
)

__author__ = "Naveen Duhan"


def test_all_seven_normalizers_recover_sequencing_depth() -> None:
    """Verify all 7 sample normalizers accurately recover known 1x/2x/4x library depths."""
    rng = np.random.default_rng(42)
    n_genes = 400
    base_expr = rng.uniform(40.0, 400.0, size=n_genes)
    true_depths = np.array([0.5, 0.5, 1.0, 1.0, 2.0, 2.0])
    counts = rng.poisson(true_depths[:, None] * base_expr[None, :]).astype(float) + 1.0

    meta = pd.DataFrame(
        {
            "sample": [f"S{i}" for i in range(6)],
            "condition": ["A", "A", "A", "B", "B", "B"],
        }
    )
    ds = DiffExpDataset(counts=counts, sample_metadata=meta)
    expected_sf = true_depths / np.exp(np.mean(np.log(true_depths)))

    for method in ("median_ratio", "poscounts", "iterative", "tmm", "tmmwsp", "upper_quartile", "total_count"):
        res = normalize_counts(ds, method=method)
        # Geometric mean of canonical size_factors must always be 1.0
        assert np.isclose(np.exp(np.mean(np.log(res.size_factors))), 1.0, atol=1e-6)
        # Crucially, TMM / TMMwsp / UQ size_factors MUST reflect the 4x sequencing depth!
        assert np.allclose(res.size_factors, expected_sf, rtol=0.08), f"{method} failed depth recovery"
        assert res.log_offsets.shape == ds.shape
        assert np.all(np.isfinite(res.ave_log_cpm))


def test_tmm_and_median_ratio_resist_compositional_hijacking() -> None:
    """Verify TMM and median_ratio resist RNA repertoire hijacking better than total_count."""
    rng = np.random.default_rng(7)
    n_genes = 500
    counts = np.tile(rng.integers(80, 250, size=n_genes).astype(float), (6, 1))
    # Hijack 5% of genes in group B with massive 50x overexpression while 95% of genes are unchanged (1.0x)
    counts[3:, :25] *= 50.0

    meta = pd.DataFrame(
        {
            "sample": [f"S{i}" for i in range(6)],
            "condition": ["A", "A", "A", "B", "B", "B"],
        }
    )
    ds = DiffExpDataset(counts=counts, sample_metadata=meta)

    tmm_res = normalize_counts(ds, method="tmm")
    mr_res = normalize_counts(ds, method="median_ratio")
    tc_res = normalize_counts(ds, method="total_count")

    # For unchanged housekeeping genes (index 100..500), normalized group ratio B/A should be ~1.0 under TMM & MR
    tmm_ratio = np.mean(tmm_res.normalized_counts[3:, 100:]) / np.mean(tmm_res.normalized_counts[:3, 100:])
    mr_ratio = np.mean(mr_res.normalized_counts[3:, 100:]) / np.mean(mr_res.normalized_counts[:3, 100:])
    tc_ratio = np.mean(tc_res.normalized_counts[3:, 100:]) / np.mean(tc_res.normalized_counts[:3, 100:])

    assert abs(tmm_ratio - 1.0) < 0.03
    assert abs(mr_ratio - 1.0) < 0.03
    # Whereas naive total_count severely under-scales group B (< 0.5)
    assert tc_ratio < 0.5


def test_sparse_zero_inflated_normalizers() -> None:
    """Verify poscounts and tmmwsp succeed when every gene contains zeros."""
    rng = np.random.default_rng(19)
    counts = rng.poisson(12.0, size=(6, 120)).astype(float)
    # Inject at least one zero per gene so median_ratio has zero strictly-positive genes
    for g in range(120):
        counts[g % 6, g] = 0.0
    counts[3:, :] *= 2.0

    meta = pd.DataFrame({"sample": [f"S{i}" for i in range(6)], "condition": ["A"] * 3 + ["B"] * 3})
    ds = DiffExpDataset(counts=counts, sample_metadata=meta)

    with pytest.raises(DataValidationError):
        normalize_counts(ds, method="median_ratio")

    pc_res = normalize_counts(ds, method="poscounts")
    wsp_res = normalize_counts(ds, method="tmmwsp")
    ratio_pc = np.mean(pc_res.size_factors[3:]) / np.mean(pc_res.size_factors[:3])
    ratio_wsp = np.mean(wsp_res.size_factors[3:]) / np.mean(wsp_res.size_factors[:3])
    assert np.isclose(ratio_pc, 2.0, rtol=0.15)
    assert np.isclose(ratio_wsp, 2.0, rtol=0.15)


def test_gene_level_offset_matrix_integration() -> None:
    """Verify gene-specific transcript-length offsets propagate into log_offsets."""
    assert "offset" in available_normalizations()
    counts = np.full((4, 10), 100.0)
    lengths = np.ones((4, 10))
    lengths[2:, 0] = 2.0  # Isoform switch doubles effective transcript length in group B for gene 0
    meta = pd.DataFrame({"sample": ["S1", "S2", "S3", "S4"], "condition": ["A", "A", "B", "B"]})
    ds = DiffExpDataset(counts=counts, sample_metadata=meta, offsets=lengths)

    res_tmm = normalize_counts(ds, method="tmm")
    # Effective offset ratio between group B and group A for gene 0 vs gene 1 should reflect 2x length
    diff_g0 = np.mean(res_tmm.log_offsets[2:, 0] - res_tmm.log_offsets[:2, 0])
    diff_g1 = np.mean(res_tmm.log_offsets[2:, 1] - res_tmm.log_offsets[:2, 1])
    assert np.isclose(np.exp(diff_g0 - diff_g1), 2.0, rtol=1e-4)

    res_off = normalize_counts(ds, method="offset")
    assert res_off.scale_matrix.shape == (4, 10)
