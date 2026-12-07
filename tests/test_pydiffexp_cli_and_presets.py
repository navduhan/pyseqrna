#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
End-to-end tests for `DiffExpModel`, workflow presets, unreplicated fallback, and CLI subcommands.

Features:
    - Verifies all 5 statistical presets (`median_map_wald`, `tmm_ql_ftest`, `tmm_tagwise_lrt`,
      `sparse_map_lrt`, `tmmwsp_ql_ftest`) plus custom cross-overrides and legacy column formatting.
    - Verifies automatic `fixed_bcv` fallback on 1x1 unreplicated experiments.
    - Verifies `pydiffexp` CLI subcommands (`run`, `normalize`, `transform`, `presets`, `cite`).

Configuration:
    - Executed via pytest.

Dependencies:
    - pytest, numpy, pandas, pathlib, pydiffexp.

Classes / Functions / Exceptions:
    - test_all_workflow_presets_and_wide_multi_contrast_export
    - test_unreplicated_experiment_auto_falls_back_to_fixed_bcv
    - test_cli_run_normalize_transform_presets_and_cite

:Created: March 30, 2026
:Updated: November 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path

import numpy as np
import pandas as pd

from pyseqrna.modules.diffexp.pydiffexp import available_presets, fit_diffexp
from pyseqrna.modules.diffexp.pydiffexp.cli import main as cli_main

__author__ = "Naveen Duhan"


def _make_three_group_dataset() -> tuple[pd.DataFrame, pd.DataFrame]:
    """Generate a synthetic 3-condition, 2-batch RNA-seq count DataFrame and metadata DataFrame."""
    rng = np.random.default_rng(2027)
    n_genes = 100
    samples = [f"S{i}" for i in range(1, 13)]
    meta = pd.DataFrame(
        {
            "sample": samples,
            "batch": ["B1", "B2"] * 6,
            "condition": ["WT"] * 4 + ["KO"] * 4 + ["OE"] * 4,
        }
    )
    # Genes 0..9: KO up 3x; Genes 10..19: OE down 3x; Genes 20..29: ultra-low silent counts
    mu = np.full((12, n_genes), 160.0)
    mu[:, 20:30] = 0.2
    mu[4:8, :10] *= 6.0
    mu[8:12, 10:20] /= 6.0
    r = 1.0 / 0.07
    counts = rng.negative_binomial(r, r / (r + mu)).astype(int)

    counts_df = pd.DataFrame(counts.T, columns=samples)
    counts_df.insert(0, "Gene", [f"AT1G{10000 + g}" for g in range(n_genes)])
    return counts_df, meta


def test_all_workflow_presets_and_wide_multi_contrast_export() -> None:
    """Verify all 5 statistical presets, gene-count preservation under filter_expr, and wide export."""
    counts_df, meta_df = _make_three_group_dataset()

    for preset in available_presets():
        model = fit_diffexp(
            counts=counts_df,
            sample_metadata=meta_df,
            design="~ batch + condition",
            reference_levels={"condition": "WT"},
            preset=preset,
        )
        ko_df = model.results_dataframe("KO-WT")
        # Even when filter_expr=True, keep_filtered_genes_as_na=True preserves all 100 input genes!
        assert len(ko_df) == 100
        sig_ko = set(ko_df.loc[ko_df["padj"] < 0.05, "Gene"])
        true_ko = {f"AT1G{10000 + g}" for g in range(10)}
        assert len(sig_ko & true_ko) >= 8, f"Preset {preset} missed true KO DEGs"

        wide_legacy = model.all_contrasts_dataframe(["KO-WT", "OE-WT", "OE-KO"], legacy_columns=True)
        assert "logFC(KO-WT)" in wide_legacy.columns
        assert "FDR(OE-KO)" in wide_legacy.columns
        assert len(model.methods_text()) > 80
        assert "@article{" in model.bibtex()


def test_unreplicated_experiment_auto_falls_back_to_fixed_bcv() -> None:
    """Verify 1-sample-per-group designs automatically switch to fixed_bcv without crashing."""
    counts_df = pd.DataFrame(
        {
            "Gene": [f"G{i}" for i in range(40)],
            "WT_1": [200] * 35 + [20] * 5,
            "KO_1": [205] * 35 + [800] * 5,
        }
    )
    meta_df = pd.DataFrame({"sample": ["WT_1", "KO_1"], "condition": ["WT", "KO"]})
    model = fit_diffexp(counts_df, meta_df, design="~ condition", preset="tmm_ql_ftest")
    assert model.dispersion_method == "fixed_bcv"
    df = model.results_dataframe("KO-WT")
    assert len(df) == 40
    assert np.all(df["log2FC"].iloc[35:] > 3.5)


def test_cli_run_normalize_transform_presets_and_cite(tmp_path: Path, capsys) -> None:
    """Verify all 5 `pydiffexp` CLI subcommands end-to-end on disk."""
    counts_df, meta_df = _make_three_group_dataset()
    counts_path = tmp_path / "counts.tsv"
    meta_path = tmp_path / "meta.tsv"
    counts_df.to_csv(counts_path, sep="\t", index=False)
    meta_df.to_csv(meta_path, sep="\t", index=False)

    out_de = tmp_path / "de_out"
    rc = cli_main(
        [
            "run",
            "-c",
            str(counts_path),
            "-m",
            str(meta_path),
            "-o",
            str(out_de),
            "--design",
            "~ batch + condition",
            "--contrasts",
            "KO-WT",
            "OE-WT",
            "--preset",
            "tmm_ql_ftest",
            "--lfc-shrink",
            "cauchy",
        ]
    )
    assert rc == 0
    assert (out_de / "contrasts" / "KO-WT.tsv").exists()
    assert (out_de / "combined_differential_expression.tsv").exists()
    assert (out_de / "sample_normalization_factors.tsv").exists()
    assert (out_de / "gene_dispersions.tsv").exists()
    assert (out_de / "methods.txt").exists()
    assert (out_de / "citations.bib").exists()

    norm_out = tmp_path / "tmm_counts.tsv"
    fac_out = tmp_path / "tmm_factors.tsv"
    assert (
        cli_main(
            [
                "normalize",
                "-c",
                str(counts_path),
                "-m",
                str(meta_path),
                "-o",
                str(norm_out),
                "--method",
                "tmm",
                "--factors-output",
                str(fac_out),
            ]
        )
        == 0
    )
    assert norm_out.exists() and fac_out.exists()

    vst_out = tmp_path / "vst.tsv"
    assert (
        cli_main(
            [
                "transform",
                "-c",
                str(counts_path),
                "-m",
                str(meta_path),
                "-o",
                str(vst_out),
                "--method",
                "vst",
            ]
        )
        == 0
    )
    assert vst_out.exists()

    assert cli_main(["presets"]) == 0
    assert cli_main(["cite", "--normalization", "tmm", "--dispersion", "ql", "--test", "qlf"]) == 0
    captured = capsys.readouterr().out
    assert "tmm_ql_ftest" in captured
    assert "Robinson & Oshlack" in captured
