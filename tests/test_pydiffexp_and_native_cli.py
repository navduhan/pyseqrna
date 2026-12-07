#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Integration Tests for Embedded ``PyDiffExpWrapper``, ``PyFeatCount``, and Direct Native CLI Subcommands.

Verifies:
    - Top-level ``pyseqrna.pydiffexp``, ``pyseqrna.pyfeatcount``, and ``pyseqrna.pymmg`` imports
    - ``create_diffexp_analyzer`` with ``'pydiffexp'`` (default),
      interchangeable normalizations/dispersions/tests, ``cauchy`` fold-change shrinkage,
      unreplicated ``fixed_bcv`` fallback, ``subset=True`` mode, and ``methods_citation.txt`` export
    - ``create_quantifier`` with ``'pyfeatcount'`` (default)
    - Direct CLI subcommand parsers and execution for ``pyseqrna pydiffexp``,
      ``pyseqrna pyfeatcount``, ``pyseqrna pymmg``, and ``pyseqrna pycoexpression``

:Created: September 12, 2026
:Updated: November 29, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path

import numpy as np
import pandas as pd

from pyseqrna.cli.argument_manager import ArgumentManager
from pyseqrna.cli.commands.pycoexpression_cmd import run_pycoexpression_subcommand
from pyseqrna.cli.commands.pydiffexp_cmd import run_pydiffexp_subcommand
from pyseqrna.cli.commands.pyfeatcount_cmd import run_pyfeatcount_subcommand
from pyseqrna.cli.commands.pymmg_cmd import run_pymmg_subcommand
from pyseqrna.modules.diffexp import create_diffexp_analyzer, get_default_tool
from pyseqrna.modules.quantification import create_quantifier, get_default_quantifier
from pyseqrna.pydiffexp import DiffExpDataset, DiffExpModel
from pyseqrna.pyfeatcount import OverlapMode, PyFeatCountQuantifier
from pyseqrna.pymmg import PyMMGAnalyzer, create_pymmg_analyzer


def _make_synthetic_de_inputs(base_dir: Path) -> tuple[Path, Path]:
    """Generate a 50-gene x 6-sample NB dataset with true up/down DEGs."""
    rng = np.random.default_rng(123)
    genes = [f"AT1G{i:05d}" for i in range(50)]
    samples = ["Ctrl_1", "Ctrl_2", "Ctrl_3", "Trt_1", "Trt_2", "Trt_3"]
    conds = ["Ctrl", "Ctrl", "Ctrl", "Trt", "Trt", "Trt"]

    mat = np.zeros((50, 6), dtype=int)
    for g in range(50):
        mu_ctrl = 120.0 + 15.0 * (g % 7)
        if g < 8:
            mu_trt = mu_ctrl * 5.0
        elif g < 16:
            mu_trt = mu_ctrl * 0.2
        else:
            mu_trt = mu_ctrl
        mat[g, :3] = rng.poisson(mu_ctrl, size=3)
        mat[g, 3:] = rng.poisson(mu_trt, size=3)

    counts_df = pd.DataFrame(mat, columns=samples)
    counts_df.insert(0, "Gene", genes)
    samples_df = pd.DataFrame({"sample": samples, "condition": conds})

    counts_path = base_dir / "counts.tsv"
    samples_path = base_dir / "samples.tsv"
    counts_df.to_csv(counts_path, sep="\t", index=False)
    samples_df.to_csv(samples_path, sep="\t", index=False)
    return counts_path, samples_path


def test_top_level_exports_and_default_registrations():
    """Verify default tool names and top-level pyseqrna.pydiffexp / pyfeatcount / pymmg exports."""
    assert get_default_tool() == "pydiffexp"
    assert get_default_quantifier() == "pyfeatcount"
    assert DiffExpDataset is not None and DiffExpModel is not None
    assert PyFeatCountQuantifier is not None and OverlapMode.UNION.value == "Union"
    assert PyMMGAnalyzer is not None and create_pymmg_analyzer is not None


def test_pydiffexp_wrapper_end_to_end_wald_and_ql(tmp_path):
    """Verify PyDiffExpWrapper runs in-memory across MAP/Wald + Cauchy shrinkage and QL/F-test."""
    counts_path, samples_path = _make_synthetic_de_inputs(tmp_path)

    # 1) Default pydiffexp with Cauchy shrinkage + All_gene_expression.xlsx & Filtered_DEGs.xlsx
    out_wald = tmp_path / "de_wald"
    analyzer = create_diffexp_analyzer(
        tool_name="pydiffexp",
        count_matrix_file=str(counts_path),
        sample_info_file=str(samples_path),
        comparisons=["Trt-Ctrl"],
        out_dir=str(out_wald),
        add_gene_names=False,
        diffexp_normalization="median_ratio",
        diffexp_dispersion="map",
        diffexp_test="wald",
        diffexp_shrinkage="cauchy",
    )
    res = analyzer.run()
    combined = res["results"]["combined_results"]
    assert "logFC(Trt-Ctrl)" in combined.columns
    assert "FDR(Trt-Ctrl)" in combined.columns
    assert "unshrunk_logFC(Trt-Ctrl)" in combined.columns
    assert "svalue(Trt-Ctrl)" in combined.columns
    assert (out_wald / "All_gene_expression.xlsx").is_file()
    assert (out_wald / "Filtered_DEGs.xlsx").is_file()
    assert (out_wald / "methods_citation.txt").is_file()
    assert (out_wald / "methods_citations.bib").is_file()

    # True up-regulated genes (0..7) and down-regulated genes (8..15) must be recovered
    sig_mask = combined["FDR(Trt-Ctrl)"] < 0.05
    assert int(sig_mask.iloc[:16].sum()) >= 14

    # 2) TMM / QL / QLF + subset=True
    out_ql = tmp_path / "de_ql"
    analyzer_ql = create_diffexp_analyzer(
        tool_name="pydiffexp",
        count_matrix_file=str(counts_path),
        sample_info_file=str(samples_path),
        comparisons=["Trt-Ctrl"],
        out_dir=str(out_ql),
        add_gene_names=False,
        subset=True,
        diffexp_normalization="tmm",
        diffexp_dispersion="ql",
        diffexp_test="qlf",
    )
    res_ql = analyzer_ql.run(save_results=False, filter_results=False)
    comb_ql = res_ql["results"]["combined_results"]
    assert len(comb_ql) == 50
    assert comb_ql["FDR(Trt-Ctrl)"].iloc[:16].lt(0.05).sum() >= 12


def test_direct_native_cli_subcommands_help_and_execution(tmp_path):
    """Verify -h help generation and execution for pydiffexp, pyfeatcount, pymmg, and pycoexpression."""
    am = ArgumentManager()

    # 1) Verify -h help text builds cleanly for all 4 direct native subcommands
    assert "pyseqrna pydiffexp" in am.create_pydiffexp_parser().format_help()
    assert "pyseqrna pyfeatcount" in am.create_pyfeatcount_parser().format_help()
    assert "pyseqrna pymmg" in am.create_pymmg_parser().format_help()
    assert "pyseqrna pycoexpression" in am.create_pycoexpression_parser().format_help()

    # 2) Execute `pyseqrna pydiffexp` shorthand (-c/-m/-o without explicit `run` token) + `presets`
    counts_path, samples_path = _make_synthetic_de_inputs(tmp_path)
    de_cli_out = tmp_path / "cli_pydiffexp"
    rc_presets = run_pydiffexp_subcommand(["presets"])
    assert rc_presets == 0
    rc_de = run_pydiffexp_subcommand(
        [
            "-c",
            str(counts_path),
            "-m",
            str(samples_path),
            "-o",
            str(de_cli_out),
            "--contrasts",
            "Trt-Ctrl",
            "--lfc-shrink",
            "cauchy",
        ]
    )
    assert rc_de == 0
    assert (de_cli_out / "combined_differential_expression.tsv").is_file()
    assert (de_cli_out / "methods.txt").is_file()

    # 3) Execute `pyseqrna pyfeatcount --dryrun` and `pyseqrna pymmg --dryrun` (+ pyfeatcount alias check)
    dummy_gtf = tmp_path / "genes.gtf"
    dummy_gtf.write_text('chr1\ttest\texon\t1\t200\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";\n', encoding="utf-8")

    q_inst = create_quantifier(
        quantifier_name="pyfeatcount",
        bam_dict={"S1": "S1.bam"},
        annotation_file=str(dummy_gtf),
        out_dir=str(tmp_path / "q_inst"),
        dryrun=True,
    )
    assert isinstance(q_inst, PyFeatCountQuantifier)

    pf_args = am.parse_pyfeatcount_args(
        ["-a", str(dummy_gtf), "-b", "S1=S1.bam", "S2=S2.bam", "-o", str(tmp_path / "pf_out"), "--dryrun"]
    )
    assert run_pyfeatcount_subcommand(pf_args, None) == 0

    mmg_args = am.parse_pymmg_args(
        ["-a", str(dummy_gtf), "-b", "S1=S1.bam", "S2=S2.bam", "-o", str(tmp_path / "mmg_out"), "--dryrun"]
    )
    assert run_pymmg_subcommand(mmg_args, None) == 0

    # 4) Execute `pyseqrna pycoexpression` on synthetic count table
    coexp_out = tmp_path / "coexp_cli_out"
    coexp_args = am.parse_pycoexpression_args(
        ["-m", str(counts_path), "-o", str(coexp_out), "-k", "2", "--cluster-size", "3", "--preprocessing"]
    )
    assert run_pycoexpression_subcommand(coexp_args, None) == 0
    assert (coexp_out / "coexpression_clusters.tsv").is_file()


__author__ = "Naveen Duhan"
