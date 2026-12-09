#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit and Regression Tests for PyCoexpression and DownstreamRunner Co-expression Execution.

Verifies matrix loading, replicate collapsing, Silhouette-based optimal K selection,
``coexpression.ini`` parameter loading, ``None`` CLI argument fallback (preventing
``float * NoneType`` crashes), user ``param_dir`` override precedence, duplicate gene
ID resilience, and ``DownstreamRunner.run_coexpression_analysis`` end-to-end execution.

:Created: February 14, 2025
:Updated: November 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import logging
import os
from pathlib import Path
from types import SimpleNamespace
from typing import Any

import numpy as np
import pandas as pd
import pytest

from pyseqrna.modules.coexpression import CoexpressionError, PyCoexpression
from pyseqrna.pipeline.runners.downstream import DownstreamRunner


def test_pycoexpression_dryrun(temp_outdir):
    """Test PyCoexpression in dry-run mode."""
    matrix_file = os.path.join(temp_outdir, "dummy_matrix.csv")
    pd.DataFrame({"Gene": ["G1"], "S1": [1.0], "S2": [2.0]}).to_csv(matrix_file, index=False)

    coexp = PyCoexpression(matrix_file=matrix_file, out_dir=temp_outdir, dryrun=True)

    assert coexp.dryrun is True
    res = coexp.run()
    assert res["command"] == "pycoexpression_native_run"
    assert res["out_dir"] == temp_outdir
    assert res["parameters"]["tightness"] == 1.0
    assert res["parameters"]["cluster_size"] == 11


def test_pycoexpression_load_matrix(temp_outdir):
    """Test loading CSV, TSV, and rejecting unsupported file extensions."""
    csv_file = os.path.join(temp_outdir, "matrix.csv")
    df_data = pd.DataFrame({"Gene": ["G1", "G2"], "S1": [10, 20], "S2": [15, 25]})
    df_data.to_csv(csv_file, index=False)

    coexp_csv = PyCoexpression(matrix_file=csv_file, out_dir=temp_outdir)
    loaded_csv = coexp_csv._load_matrix()
    assert list(loaded_csv.columns) == ["Gene", "S1", "S2"]

    tsv_file = os.path.join(temp_outdir, "matrix.tsv")
    df_data.to_csv(tsv_file, sep="\t", index=False)
    coexp_tsv = PyCoexpression(matrix_file=tsv_file, out_dir=temp_outdir)
    loaded_tsv = coexp_tsv._load_matrix()
    assert list(loaded_tsv.columns) == ["Gene", "S1", "S2"]

    bad_file = os.path.join(temp_outdir, "matrix.bad")
    with open(bad_file, "w", encoding="utf-8") as handle:
        handle.write("foo")
    coexp_bad = PyCoexpression(matrix_file=bad_file, out_dir=temp_outdir)
    with pytest.raises(CoexpressionError, match="Unsupported matrix file format"):
        coexp_bad._load_matrix()


def test_pycoexpression_collapse_replicates(temp_outdir):
    """Test replicate averaging across common sample suffix conventions including M1A/M1B."""
    csv_file = os.path.join(temp_outdir, "matrix_reps.csv")
    df_data = pd.DataFrame(
        {
            "Gene": ["G1", "G2"],
            "CondA_1": [10.0, 20.0],
            "CondA_2": [20.0, 30.0],
            "CondB-R1": [30.0, 40.0],
            "CondB-R2": [40.0, 50.0],
            "CondC1": [50.0, 60.0],
            "CondC2": [60.0, 70.0],
            "M12A": [100.0, 200.0],
            "M12B": [140.0, 240.0],
            "CondD": [70.0, 80.0],
        }
    )
    df_data.to_csv(csv_file, index=False)

    coexp = PyCoexpression(matrix_file=csv_file, out_dir=temp_outdir)
    loaded = coexp._load_matrix()
    expr_df = loaded.drop(columns=["Gene"])

    collapsed = coexp._collapse_replicates(expr_df)

    assert list(collapsed.columns) == ["CondA", "CondB", "CondC", "M12", "CondD"]
    assert collapsed.loc[0, "CondA"] == 15.0
    assert collapsed.loc[1, "CondA"] == 25.0
    assert collapsed.loc[0, "CondB"] == 35.0
    assert collapsed.loc[0, "CondC"] == 55.0
    assert collapsed.loc[0, "M12"] == 120.0
    assert collapsed.loc[1, "M12"] == 220.0
    assert collapsed.loc[0, "CondD"] == 70.0


def test_pycoexpression_run_basic(temp_outdir):
    """Test PyCoexpression run with a synthetic dataset containing two anti-correlated modules and flat genes."""
    rng = np.random.default_rng(42)
    genes = [f"Gene_{i}" for i in range(40)]

    data = {"Gene": genes}
    samples = ["S1", "S2", "S3", "S4", "S5", "S6"]

    for s_idx, s in enumerate(samples):
        values = []
        for i in range(40):
            if i < 15:
                p = [1.0, 2.0, 3.0, 2.0, 1.0, 0.0][s_idx]
                val = p + rng.normal(0, 0.1)
            elif i < 30:
                p = [3.0, 2.0, 1.0, 2.0, 3.0, 4.0][s_idx]
                val = p + rng.normal(0, 0.1)
            else:
                val = 1.0 + rng.normal(0, 0.01)
            values.append(val)
        data[s] = values

    df = pd.DataFrame(data)
    matrix_file = os.path.join(temp_outdir, "synthetic_matrix.csv")
    df.to_csv(matrix_file, index=False)

    coexp = PyCoexpression(matrix_file=matrix_file, out_dir=temp_outdir)
    res = coexp.run(tightness=1.0, k_values="2", outlier=3.0, cluster_size=5, replicates=False, preprocessing=False)

    assert res["command"] == "pycoexpression_native_run"
    assert res["valid_clusters"] == 2

    out_path = Path(temp_outdir)
    assert (out_path / "coexpression_clusters.tsv").exists()
    assert (out_path / "Unclustered_genes.tsv").exists()

    clusters_df = pd.read_csv(out_path / "coexpression_clusters.tsv", sep="\t")
    unclustered = clusters_df[clusters_df["Cluster"] == -1]["Gene"].tolist()
    for i in range(30, 40):
        assert f"Gene_{i}" in unclustered

    valid_clustered = clusters_df[clusters_df["Cluster"].isin([1, 2])]
    assert len(valid_clustered) >= 25

    assert (out_path / "Cluster_1.tsv").exists()
    assert (out_path / "Cluster_1.png").exists()
    assert (out_path / "Cluster_2.tsv").exists()
    assert (out_path / "Cluster_2.png").exists()


def test_pycoexpression_optimal_k_selection(temp_outdir):
    """Test Silhouette-based K estimation over space/range K specifications."""
    rng = np.random.default_rng(42)
    genes = [f"Gene_{i}" for i in range(45)]
    data = {"Gene": genes}
    samples = ["S1", "S2", "S3", "S4", "S5", "S6"]

    for s_idx, s in enumerate(samples):
        values = []
        for i in range(45):
            if i < 15:
                p = [1.0, 5.0, 1.0, 5.0, 1.0, 5.0][s_idx]
            elif i < 30:
                p = [5.0, 1.0, 5.0, 1.0, 5.0, 1.0][s_idx]
            else:
                p = [3.0, 3.0, -1.0, -1.0, 5.0, 5.0][s_idx]
            values.append(p + rng.normal(0, 0.1))
        data[s] = values

    df = pd.DataFrame(data)
    matrix_file = os.path.join(temp_outdir, "k_matrix.csv")
    df.to_csv(matrix_file, index=False)

    coexp = PyCoexpression(matrix_file=matrix_file, out_dir=temp_outdir)
    res = coexp.run(tightness=1.0, k_values="2-4", outlier=3.0, cluster_size=5, replicates=False, preprocessing=False)

    out_path = Path(temp_outdir)
    assert res["k_selected"] == 3
    assert (out_path / "coexpression_clusters.tsv").exists()
    assert (out_path / "Cluster_3.tsv").exists()


def test_pycoexpression_none_params_and_custom_ini_override(temp_outdir):
    """Regression test: explicit None arguments resolve from coexpression.ini without NoneType errors."""
    rng = np.random.default_rng(7)
    n_genes = 60
    genes = [f"AT1G{i:05d}" for i in range(n_genes)]
    samples = ["M1A", "M1B", "V1A", "V1B", "M6A", "M6B", "V6A", "V6B"]

    rows = []
    for i in range(n_genes):
        base = (
            np.array([1.0, 1.1, 4.0, 4.2, 1.5, 1.4, 8.0, 8.3])
            if i < 30
            else np.array([8.0, 7.8, 2.0, 2.1, 6.0, 6.2, 1.0, 0.9])
        )
        rows.append(base + rng.normal(0.0, 0.08, size=len(samples)))

    expr_df = pd.DataFrame(rows, columns=samples)
    expr_df.insert(0, "Gene", genes)
    matrix_file = Path(temp_outdir) / "rpkm_matrix.tsv"
    expr_df.to_csv(matrix_file, sep="\t", index=False)

    # 1. Bundled coexpression.ini fallback when all args are None (exact CLI default flow)
    out_default = Path(temp_outdir) / "default_ini_out"
    coexp_default = PyCoexpression(matrix_file=str(matrix_file), out_dir=str(out_default))
    res_default = coexp_default.run(
        tightness=None,
        k_values=None,
        outlier=None,
        cluster_size=None,
        replicates=None,
        preprocessing=None,
    )
    assert res_default["parameters"]["tightness"] == 1.0
    assert res_default["parameters"]["k_values"] == "4"
    assert res_default["parameters"]["outlier"] == 3.0
    assert res_default["parameters"]["cluster_size"] == 11
    assert res_default["parameters"]["replicates"] is False
    assert res_default["parameters"]["preprocessing"] is False
    assert (out_default / "coexpression_clusters.tsv").exists()

    # 2. Custom param_dir coexpression.ini overrides bundled defaults, while explicit run() args win
    custom_param_dir = Path(temp_outdir) / "custom_params"
    custom_param_dir.mkdir(parents=True, exist_ok=True)
    (custom_param_dir / "coexpression.ini").write_text(
        "[coexpression]\n"
        "tightness = 0.8\n"
        "k_values = 2\n"
        "outlier = 2.5\n"
        "cluster_size = 8\n"
        "replicates = True\n"
        "preprocessing = True\n",
        encoding="utf-8",
    )

    out_custom = Path(temp_outdir) / "custom_ini_out"
    coexp_custom = PyCoexpression(
        matrix_file=str(matrix_file),
        out_dir=str(out_custom),
        param_dir=str(custom_param_dir),
    )
    res_custom = coexp_custom.run(
        tightness=None,
        k_values=None,
        outlier=None,
        cluster_size=10,  # explicit override beats custom INI's 8
        replicates=None,
        preprocessing=None,
    )
    assert res_custom["parameters"]["tightness"] == pytest.approx(0.8)
    assert res_custom["parameters"]["k_values"] == "2"
    assert res_custom["parameters"]["outlier"] == pytest.approx(2.5)
    assert res_custom["parameters"]["cluster_size"] == 10
    assert res_custom["parameters"]["replicates"] is True
    assert res_custom["parameters"]["preprocessing"] is True
    assert res_custom["valid_clusters"] == 2


def test_downstream_runner_coexpression_with_none_ctx_fields(temp_outdir):
    """End-to-end test of DownstreamRunner.run_coexpression_analysis with None context fields."""
    rng = np.random.default_rng(19)
    norm_dir = Path(temp_outdir) / "4.Normalization"
    norm_dir.mkdir(parents=True, exist_ok=True)
    norm_file = norm_dir / "RPKM_normalized_counts.xlsx"

    genes = [f"AT2G{i:05d}" for i in range(50)]
    samples = ["M1A", "M1B", "A6A", "A6B", "V12A", "V12B"]
    matrix = []
    for i in range(50):
        prof = np.array([2.0, 2.2, 10.0, 9.8, 30.0, 31.0]) if i < 25 else np.array([30.0, 29.0, 8.0, 8.2, 1.0, 1.2])
        matrix.append(prof + rng.normal(0.0, 0.2, size=len(samples)))

    df = pd.DataFrame(matrix, columns=samples)
    df.insert(0, "Gene", genes)
    df.to_excel(norm_file, index=False)

    recorded_checkpoints = {}

    class DummyCheckpointManager:
        """Minimal checkpoint stub for DownstreamRunner verification."""

        @staticmethod
        def mark_stage_complete(stage, metadata=None, dry_run=False):
            """Record completed stage metadata."""
            recorded_checkpoints[stage] = {"metadata": metadata, "dry_run": dry_run}

        @staticmethod
        def get_stage_metadata(_stage):
            """Return empty stage metadata."""
            return {}

    std_logger = logging.getLogger("test_downstream_coexp")
    logger_wrapper = SimpleNamespace(
        info=std_logger.info,
        warning=std_logger.warning,
        error=std_logger.error,
        logger=std_logger,
    )

    def _clean_and_create(dir_path: Path, _stage_name: str) -> None:
        """Create target output directory cleanly."""
        dir_path.mkdir(parents=True, exist_ok=True)

    ctx: Any = SimpleNamespace(
        enable_coexpression=True,
        coexpression_tool="pycoexpression",
        coexpression_tightness=None,
        coexpression_k_values=None,
        coexpression_outlier=None,
        coexpression_cluster_size=None,
        coexpression_replicates=None,
        coexpression_preprocessing=None,
        normalization_method="rpkm",
        output_dir=str(temp_outdir),
        param_dir=None,
        dryrun=False,
        dry_run_manager=None,
        logger=logger_wrapper,
        checkpoint_manager=DummyCheckpointManager(),
        _clean_and_create_directory=_clean_and_create,
    )

    runner = DownstreamRunner(ctx)
    assert runner.run_coexpression_analysis() is True
    assert "coexpression" in recorded_checkpoints
    meta = recorded_checkpoints["coexpression"]["metadata"]
    assert meta["valid_clusters"] >= 2
    assert meta["parameters"]["tightness"] == 1.0
    assert (Path(temp_outdir) / "5.Coexpression" / "coexpression_clusters.tsv").exists()


def test_pycoexpression_duplicate_genes_and_errors(temp_outdir):
    """Test duplicate Gene ID resilience and validation exceptions in PyCoexpression."""
    coexp_missing = PyCoexpression(matrix_file="missing.csv", out_dir=temp_outdir)
    with pytest.raises(CoexpressionError, match="Expression matrix not found"):
        coexp_missing.run()

    empty_file = os.path.join(temp_outdir, "empty.csv")
    pd.DataFrame().to_csv(empty_file, index=False)
    coexp_empty = PyCoexpression(matrix_file=empty_file, out_dir=temp_outdir)
    with pytest.raises(CoexpressionError, match="Failed to read expression matrix"):
        coexp_empty.run()

    flat_file = os.path.join(temp_outdir, "flat.csv")
    pd.DataFrame({"Gene": ["G1", "G2"], "S1": [1.0, 1.0], "S2": [1.0, 1.0]}).to_csv(flat_file, index=False)
    coexp_flat = PyCoexpression(matrix_file=flat_file, out_dir=temp_outdir)
    with pytest.raises(CoexpressionError, match="Not enough non-flat genes available for clustering"):
        coexp_flat.run()

    # Duplicate gene IDs should preserve exact row length without .loc expansion crashes
    dup_file = os.path.join(temp_outdir, "dup_genes.csv")
    dup_genes = ["DUP_GENE", "DUP_GENE"] + [f"G_{i}" for i in range(18)]
    s1 = [1.0, 10.0] + [1.0 if i < 9 else 10.0 for i in range(18)]
    s2 = [10.0, 1.0] + [10.0 if i < 9 else 1.0 for i in range(18)]
    s3 = [2.0, 9.0] + [2.0 if i < 9 else 9.0 for i in range(18)]
    pd.DataFrame({"Gene": dup_genes, "S1": s1, "S2": s2, "S3": s3}).to_csv(dup_file, index=False)

    out_dup = Path(temp_outdir) / "dup_out"
    coexp_dup = PyCoexpression(matrix_file=dup_file, out_dir=str(out_dup))
    res_dup = coexp_dup.run(k_values="2", cluster_size=3)
    master = pd.read_csv(out_dup / "coexpression_clusters.tsv", sep="\t")
    assert len(master) == 20
    assert res_dup["valid_clusters"] == 2


__author__ = "Naveen Duhan"
