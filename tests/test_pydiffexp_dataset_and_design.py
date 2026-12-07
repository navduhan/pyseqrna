#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unit tests for DiffExpDataset, filter_by_expr, Wilkinson formula compilation, and contrast resolution.

Features:
    - Verifies orientation reconciliation, sample alignment, gene/sample subsetting, offset validation,
      CPM group filtering, multi-factor/interaction/cell-means design compilation, and null-space projection.

Configuration:
    - Executed via pytest.

Dependencies:
    - pytest, numpy, pandas, pydiffexp.

Classes / Functions / Exceptions:
    - test_dataset_genes_by_samples_alignment
    - test_filter_by_expr_retains_expressed_genes
    - test_multifactor_and_interaction_design
    - test_hyphenated_contrast_and_null_design_orthogonality
    - test_citations_and_methods_generation

:Created: September 15, 2024
:Updated: September 8, 2026
:Author: Naveen Duhan
:Version: 0.1.0
"""

import numpy as np
import pandas as pd
import pytest

from pyseqrna.modules.diffexp.pydiffexp import (
    DataValidationError,
    DesignMatrixError,
    DiffExpDataset,
    build_design_matrix,
    build_null_design,
    filter_by_expr,
    format_bibtex,
    generate_methods_text,
    get_citations,
    resolve_contrast,
)

__author__ = "Naveen Duhan"


def test_dataset_genes_by_samples_alignment() -> None:
    """Verify automatic transposition and reordering of (genes x samples) DataFrames."""
    counts_df = pd.DataFrame(
        {
            "Gene": ["G1", "G2", "G3"],
            "S3": [100, 0, 50],
            "S1": [120, 5, 60],
            "S2": [110, 0, 55],
        }
    )
    meta_df = pd.DataFrame(
        {
            "sample": ["S1", "S2", "S3"],
            "condition": ["WT", "WT", "KO"],
        }
    )
    ds = DiffExpDataset(counts=counts_df, sample_metadata=meta_df)
    assert ds.shape == (3, 3)
    assert ds.sample_names == ["S1", "S2", "S3"]
    assert ds.gene_names == ["G1", "G2", "G3"]
    assert np.allclose(ds.counts[:, 0], [120.0, 110.0, 100.0])

    exported = ds.to_counts_dataframe(genes_as_rows=True)
    assert list(exported.columns) == ["Gene", "S1", "S2", "S3"]

    with pytest.raises(DataValidationError):
        ds.set_offsets(np.zeros((3, 3)))


def test_filter_by_expr_retains_expressed_genes() -> None:
    """Verify CPM group-aware pre-filtering removes near-zero genes."""
    counts = np.array(
        [
            [500, 1, 200],
            [520, 0, 210],
            [490, 0, 5],
            [510, 2, 4],
        ],
        dtype=float,
    )
    groups = ["WT", "WT", "KO", "KO"]
    mask = filter_by_expr(counts, group=groups, min_count=10.0, min_total_count=15.0)
    assert mask.tolist() == [True, False, True]


def test_multifactor_and_interaction_design() -> None:
    """Verify additive multi-factor, interaction, and cell-means Wilkinson formulas."""
    meta = pd.DataFrame(
        {
            "batch": ["B1", "B1", "B2", "B2", "B1", "B2"],
            "condition": ["WT", "KO", "WT", "KO", "OE", "OE"],
            "rin": [8.5, 8.7, 9.0, 8.8, 9.1, 8.9],
        },
        index=[f"S{i}" for i in range(1, 7)],
    )
    spec = build_design_matrix(meta, "~ batch + rin + condition", reference_levels={"condition": "WT"})
    assert spec.has_intercept is True
    assert spec.column_names == [
        "Intercept",
        "batch_B2_vs_B1",
        "rin",
        "condition_KO_vs_WT",
        "condition_OE_vs_WT",
    ]
    assert spec.df_residual == 1

    cell_spec = build_design_matrix(meta, "~ 0 + condition")
    assert cell_spec.has_intercept is False
    assert cell_spec.column_names == ["condition[KO]", "condition[OE]", "condition[WT]"]

    # Rank-deficient duplicated factor should fail cleanly
    meta_bad = meta.copy()
    meta_bad["dup"] = meta_bad["batch"]
    with pytest.raises(DesignMatrixError):
        build_design_matrix(meta_bad, "~ batch + dup")


def test_hyphenated_contrast_and_null_design_orthogonality() -> None:
    """Verify hyphenated level contrast resolution and exact null-space projection."""
    meta = pd.DataFrame(
        {
            "batch": ["B1", "B2", "B1", "B2", "B1", "B2"],
            "condition": ["Col-0", "Col-0", "mut-1", "mut-1", "mut-2", "mut-2"],
        },
        index=[f"S{i}" for i in range(1, 7)],
    )
    spec = build_design_matrix(meta, "~ batch + condition")
    contrast = resolve_contrast(spec, "mut-2-mut-1")
    assert contrast.numerator == "mut-2"
    assert contrast.denominator == "mut-1"

    x_null = build_null_design(spec.matrix, contrast.vector)
    assert x_null.shape == (6, spec.n_params - 1)
    # Any beta in the null subspace satisfies c^T beta == 0; check column space consistency
    # Under mut-2 == mut-1, samples in mut-1 and mut-2 with same batch must have identical rows in x_null!
    assert np.allclose(x_null[2], x_null[4])
    assert np.allclose(x_null[3], x_null[5])


def test_citations_and_methods_generation() -> None:
    """Verify component-aware citation lookup and reproducible Methods prose generation."""
    entries = get_citations(normalization="tmm", dispersion="ql", test="qlf", lfc_shrink="cauchy")
    keys = [e.key for e in entries]
    assert "robinson2010tmm" in keys
    assert "lun2016" in keys
    assert "zhu2019" in keys
    bib = format_bibtex(entries)
    assert "@article{robinson2010tmm" in bib
    prose = generate_methods_text(normalization="tmm", dispersion="ql", test="qlf", lfc_shrink="cauchy")
    assert "Robinson & Oshlack, 2010" in prose
    assert "Zhu et al., 2019" in prose
