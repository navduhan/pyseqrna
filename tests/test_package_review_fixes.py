#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Regression Tests for PySeqRNA 1.0 Package Review Findings & Scientific Visualization Styling

Covers:
    1. FastQC 0.13.0 ``--outdir`` flag and dynamic ``--noextract`` capability detection
    2. Trim Galore ``.fq`` vs ``.fq.gz`` resolution and ``TrimmingError`` on missing local outputs
    3. ``InputProcessor`` duplicate and empty ``Replication`` sample-ID rejection
    4. ``PyFeatCount`` RefSeq-style GFF3 ``Parent`` traversal preventing intronic gene-span fallback
    5. ``run_trimming`` and ``run_alignment`` honoring ``resume_policy="rerun"`` vs ``"skip"``
    6. ``Visualization`` format-aware ``.tsv`` DE table loading and non-silent failure reporting
    7. ``PyFeatCount`` deterministic total-preserving largest-remainder integer rounding (fractional & EM)
    8. ``PyFeatCount`` coordinate-order-independent ``NH``-less multi-mapper rescue
    9. ``scientific-visualization`` outward 8-pt left/bottom axis spine gap across plots
   10. Bundled ``input_file.ini`` Quick Start dry-run and ``PyDiffExp`` NB simulation calibration

:Created: April 18, 2026
:Updated: December 7, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path
from types import SimpleNamespace
from typing import Any, cast
from unittest.mock import patch

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

from pyseqrna.cli.argument_manager import ArgumentManager
from pyseqrna.modules.diffexp.pydiffexp import fit_diffexp
from pyseqrna.modules.quality.fastqc import FastQCQualityControl
from pyseqrna.modules.quantification.pyfeatcount.annotation import parse_annotation_features
from pyseqrna.modules.quantification.pyfeatcount.multimap_em import (
    round_counts_preserving_total,
    run_em_rescue,
)
from pyseqrna.modules.quantification.pyfeatcount.quantifier import PyFeatCountQuantifier
from pyseqrna.modules.trimming.base import TrimmingError
from pyseqrna.modules.trimming.trim_galore import TrimGaloreTrimmer
from pyseqrna.modules.visualization import Visualization, VisualizationError
from pyseqrna.pipeline.pipeline import Pipeline
from pyseqrna.utils.checkpoint_manager import CheckpointManager
from pyseqrna.utils.input_processor import InputProcessor
from pyseqrna.utils.log_manager import LogManager
from pyseqrna.utils.pipeline_config import PipelineConfig
from pyseqrna.utils.plot_style import apply_scientific_axis_style


@patch("shutil.which", return_value="/opt/fastqc_0_13/fastqc")
@patch("pyseqrna.modules.quality.fastqc.FastQCQualityControl.load_config")
def test_fastqc_013_uses_outdir_and_omits_unsupported_noextract(mock_load_config, _mock_which, tmp_path):
    """FastQC 0.13.0 help without --noextract must emit --outdir and omit --noextract."""
    mock_load_config.return_value = {"fastqc": {"threads": "-t 8", "zip_out": "--noextract"}}
    FastQCQualityControl._HELP_CACHE.clear()
    r1 = tmp_path / "S1_R1.fastq.gz"
    r1.write_bytes(b"@r1\nACGT\n+\nIIII\n")

    with patch("subprocess.run") as mock_run:
        mock_run.return_value = SimpleNamespace(
            returncode=0, stdout="usage: fastqc [--outdir OUTDIR] [--threads N]", stderr=""
        )
        qc = FastQCQualityControl(sample_dict={"S1": [str(r1)]}, out_dir=str(tmp_path / "out"), cpu_threads=4)
        cmd = qc.prepare_command("S1", [str(r1)])

    assert "--outdir" in cmd
    assert " -o " not in cmd
    assert "--noextract" not in cmd

    FastQCQualityControl._HELP_CACHE.clear()
    with patch("subprocess.run") as mock_run_legacy:
        mock_run_legacy.return_value = SimpleNamespace(
            returncode=0, stdout="FastQC -o outdir --noextract --threads N", stderr=""
        )
        qc_legacy = FastQCQualityControl(sample_dict={"S1": [str(r1)]}, out_dir=str(tmp_path / "out2"), cpu_threads=4)
        cmd_legacy = qc_legacy.prepare_command("S1", [str(r1)])
    assert "--outdir" in cmd_legacy
    assert "--noextract" in cmd_legacy
    FastQCQualityControl._HELP_CACHE.clear()


@patch("shutil.which", return_value="/usr/bin/trim_galore")
def test_trimgalore_resolves_uncompressed_fq_and_fails_when_missing(_mock_which, tmp_path):
    """Trim Galore must resolve plain .fq outputs on disk and raise TrimmingError if absent."""
    r1 = tmp_path / "S1_R1.fastq"
    r2 = tmp_path / "S1_R2.fastq"
    r1.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    r2.write_text("@r1\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")

    out_dir = tmp_path / "out_ok"
    trimmer = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(out_dir),
        paired=True,
        cpu_threads=6,
    )

    def _fake_exec_create_plain_fq(_commands, _outdir, _name):
        """Simulate Rust Trim Galore 2.4.0 writing uncompressed _val_1.fq and _val_2.fq."""
        tdir = out_dir / "1.Quality_and_trimming" / "trim_galore_results"
        tdir.mkdir(parents=True, exist_ok=True)
        (tdir / "S1_val_1.fq").write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
        (tdir / "S1_val_2.fq").write_text("@r1\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")
        return {}

    with patch.object(trimmer, "execute_command", side_effect=_fake_exec_create_plain_fq):
        res = trimmer.run()

    assert res["S1"] == (
        str(out_dir / "1.Quality_and_trimming" / "trim_galore_results" / "S1_val_1.fq"),
        str(out_dir / "1.Quality_and_trimming" / "trim_galore_results" / "S1_val_2.fq"),
    )

    out_fail = tmp_path / "out_fail"
    trimmer_fail = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(out_fail),
        paired=True,
        cpu_threads=6,
    )
    with patch.object(trimmer_fail, "execute_command", return_value={}):
        with pytest.raises(TrimmingError, match="failed to produce valid output files"):
            trimmer_fail.run()


def test_input_processor_rejects_duplicate_and_empty_replication_ids(tmp_path):
    """Duplicate or empty Replication IDs must raise ValueError instead of silently overwriting."""
    logger = LogManager().get_logger("test_input_processor")
    proc = InputProcessor(logger)

    dup_sheet = tmp_path / "dup.tsv"
    dup_sheet.write_text(
        "SampleName\tReplication\tIdentifier\tFile1\n"
        "RepA\tS1\tCtrl\ta.fq.gz\n"
        "RepB\tS1\tCtrl\tb.fq.gz\n"
        "RepC\tS2\tTrt\tc.fq.gz\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Duplicate sample ID 'S1'"):
        proc.process_sample_file(dup_sheet, tmp_path)

    empty_sheet = tmp_path / "empty.tsv"
    empty_sheet.write_text(
        "SampleName\tReplication\tIdentifier\tFile1\nRepA\t\tCtrl\ta.fq.gz\n",
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="Empty or missing sample ID"):
        proc.process_sample_file(empty_sheet, tmp_path)


def test_refseq_gff3_parent_takes_precedence_over_gene_symbol(tmp_path):
    """RefSeq GFF3 exons carrying Parent=rna-... and gene=SYMBOL must map to ID=gene-LOC..., never intronic span."""
    gff = tmp_path / "refseq.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tRefSeq\tgene\t100\t900\t.\t+\t.\tID=gene-LOC1001;Name=ABC;gene=ABC\n"
        "chr1\tRefSeq\tmRNA\t100\t900\t.\t+\t.\tID=rna-XM_1;Parent=gene-LOC1001;gene=ABC\n"
        "chr1\tRefSeq\texon\t100\t250\t.\t+\t.\tID=exon-1;Parent=rna-XM_1;gene=ABC\n"
        "chr1\tRefSeq\texon\t700\t900\t.\t+\t.\tID=exon-2;Parent=rna-XM_1;gene=ABC\n",
        encoding="utf-8",
    )
    genes, transcripts, gene_to_tx, tx_to_exons, _n = parse_annotation_features(str(gff), "exon")

    assert list(genes.keys()) == ["gene-LOC1001"]
    assert "ABC" not in genes
    assert all(not tid.endswith(".gene_span") for tid in transcripts)
    assert gene_to_tx["gene-LOC1001"] == ["rna-XM_1"]
    assert tx_to_exons["rna-XM_1"] == [("chr1", 100, 250, "+"), ("chr1", 700, 900, "+")]


def test_trimming_and_alignment_honor_resume_policy_rerun_and_skip(tmp_path):
    """Completed trimming and alignment stages must re-execute when resume_policy='rerun'."""
    samples_file = tmp_path / "samples.tsv"
    r1 = tmp_path / "S1_R1.fastq.gz"
    r1.write_bytes(b"@r1\nACGT\n+\nIIII\n")
    samples_file.write_text(
        f"SampleName\tReplication\tIdentifier\tFile1\nSample1\tS1\tCtrl\t{r1.name}\n",
        encoding="utf-8",
    )
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    gff = tmp_path / "genes.gff3"
    gff.write_text("chr1\tsrc\tgene\t1\t8\t.\t+\t.\tID=G1\n", encoding="utf-8")

    outdir = tmp_path / "results"
    outdir.mkdir()
    trimmed_f = outdir / "S1_trimmed.fq.gz"
    trimmed_f.write_bytes(b"@r1\nACGT\n+\nIIII\n")
    bam_f = outdir / "S1.bam"
    bam_f.write_bytes(b"BAM\x01")

    ckpt = CheckpointManager(str(outdir))
    ckpt.mark_stage_complete("trimming", metadata={"tool": "trim_galore", "output_files": {"S1": str(trimmed_f)}})
    ckpt.mark_stage_complete("alignment", metadata={"tool": "star", "output_files": {"S1": {"bam": str(bam_f)}}})

    # Under resume_policy="skip", both reuse existing outputs without invoking tool constructors
    pipe_skip = Pipeline(
        input_file=str(samples_file),
        samples_path=str(tmp_path),
        reference_genome=str(ref),
        feature_file=str(gff),
        output_dir=str(outdir),
        resume="trimming",
        resume_policy="skip",
    )
    pipe_skip.checkpoint_manager = ckpt
    pipe_skip.sample_dict = {"S1": ["Sample1", "Ctrl", str(r1)]}
    with patch("pyseqrna.pipeline.runners.preprocessing.create_trimmer") as mock_trim_skip:
        assert pipe_skip.run_trimming() is True
        mock_trim_skip.assert_not_called()
    with patch("pyseqrna.pipeline.runners.alignment.create_aligner") as mock_align_skip:
        assert pipe_skip.run_alignment() is True
        mock_align_skip.assert_not_called()

    # Under resume_policy="rerun", both invalidate the checkpoint and invoke tool execution
    pipe_rerun = Pipeline(
        input_file=str(samples_file),
        samples_path=str(tmp_path),
        reference_genome=str(ref),
        feature_file=str(gff),
        output_dir=str(outdir),
        resume="trimming",
        resume_policy="rerun",
        dryrun=True,
    )
    pipe_rerun.checkpoint_manager = ckpt
    pipe_rerun.sample_dict = {"S1": ["Sample1", "Ctrl", str(r1)]}
    with patch("pyseqrna.pipeline.runners.preprocessing.create_trimmer") as mock_trim_rerun:
        mock_trim_rerun.return_value.run.return_value = {"S1": str(trimmed_f)}
        assert pipe_rerun.run_trimming() is True
        mock_trim_rerun.assert_called_once()

    ckpt.mark_stage_complete("alignment", metadata={"tool": "star", "output_files": {"S1": {"bam": str(bam_f)}}})
    with patch("pyseqrna.pipeline.runners.alignment.create_aligner") as mock_align_rerun:
        mock_align_rerun.return_value.check_index.return_value = True
        mock_align_rerun.return_value.index_dir = outdir / "idx"
        mock_align_rerun.return_value.run_alignment.return_value = {"S1": {"bam": str(bam_f)}}
        assert pipe_rerun.run_alignment() is True
        mock_align_rerun.assert_called_once()


def test_visualization_reads_tsv_de_results_and_propagates_invalid_table_errors(tmp_path):
    """Visualization must render DE plots from All_gene_expression.tsv and raise on unreadable files."""
    de_tsv = tmp_path / "All_gene_expression.tsv"
    de_df = pd.DataFrame(
        {
            "Gene": [f"G{i}" for i in range(1, 9)],
            "baseMean": [120.0, 95.0, 140.0, 80.0, 60.0, 75.0, 110.0, 90.0],
            "logFC(Ctrl-Trt)": [2.6, 2.1, -2.4, 0.1, -0.2, 0.05, 0.15, -0.1],
            "pvalue(Ctrl-Trt)": [1e-6, 1e-5, 2e-6, 0.6, 0.5, 0.8, 0.4, 0.7],
            "FDR(Ctrl-Trt)": [1e-5, 5e-5, 1e-5, 0.8, 0.8, 0.9, 0.7, 0.85],
        }
    )
    de_df.to_csv(de_tsv, sep="\t", index=False)

    norm_tsv = tmp_path / "RPKM_normalized_counts.tsv"
    norm_df = pd.DataFrame(
        {
            "Gene": [f"G{i}" for i in range(1, 9)],
            "C1": [20, 25, 150, 60, 50, 70, 80, 65],
            "C2": [22, 24, 145, 58, 52, 68, 82, 63],
            "T1": [130, 110, 28, 61, 49, 72, 79, 66],
            "T2": [126, 115, 30, 59, 51, 69, 81, 64],
        }
    )
    norm_df.to_csv(norm_tsv, sep="\t", index=False)

    viz_dir = tmp_path / "viz"
    viz = Visualization(outdir=str(viz_dir))
    res = viz.run(
        norm_counts_file=str(norm_tsv),
        de_results_file=str(de_tsv),
        pca_plot=True,
        tsne_plot=False,
        volcano_plot=True,
        ma_plot=True,
        deg_heatmap=True,
        venn=False,
        upset=False,
    )
    assert res["de_results_file"] == str(de_tsv)
    assert (viz_dir / "Volcano_Plots" / "Ctrl-Trt_volcano.png").is_file()
    assert (viz_dir / "MA_Plots" / "Ctrl-Trt_ma.png").is_file()
    assert list((viz_dir / "Heatmaps").glob("All_Top_*_genes_heatmap*.png"))

    bad_file = tmp_path / "All_gene_expression.unsupported"
    bad_file.write_text("corrupt", encoding="utf-8")
    with pytest.raises(VisualizationError):
        viz.run(de_results_file=str(bad_file), pca_plot=False, tsne_plot=False, sample_qc_plot=False, rle_plot=False)


def test_largest_remainder_rounding_preserves_total_in_fractional_and_em():
    """A single 50/50 split fragment must round to total count 1 rather than 0 + 0."""
    rounded = round_counts_preserving_total({"G1": 0.5, "G2": 0.5, "G3": 0.0})
    assert sum(rounded.values()) == 1
    assert rounded == {"G1": 1, "G2": 0, "G3": 0}

    em_rounded = run_em_rescue(
        unique_counts={"G1": 0.0, "G2": 0.0},
        equiv_classes=Counter({("G1", "G2"): 1}),
        gene_lengths={"G1": 1000, "G2": 1000},
    )
    assert sum(em_rounded.values()) == 1
    assert em_rounded["G1"] + em_rounded["G2"] == 1


def test_pyfeatcount_nhless_multimapper_order_independence(tmp_path):
    """NH-less multi-mapped BAM records must yield identical counts regardless of primary/secondary order."""
    pysam = pytest.importorskip("pysam")

    gff = tmp_path / "two_genes.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\tsrc\tgene\t100\t300\t.\t+\t.\tID=G1\n"
        "chr1\tsrc\texon\t100\t300\t.\t+\t.\tID=G1.e1;Parent=G1\n"
        "chr1\tsrc\tgene\t600\t800\t.\t+\t.\tID=G2\n"
        "chr1\tsrc\texon\t600\t800\t.\t+\t.\tID=G2.e1;Parent=G2\n",
        encoding="utf-8",
    )
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"SN": "chr1", "LN": 2000}]}

    def _make_rec(qname: str, pos0: int, is_secondary: bool, mapq: int = 0):
        """Construct an NH-less single-end aligned segment."""
        seg = pysam.AlignedSegment()
        seg.query_name = qname
        seg.query_sequence = "A" * 50
        seg.flag = 0x100 if is_secondary else 0
        seg.reference_id = 0
        seg.reference_start = pos0
        seg.mapping_quality = mapq
        seg.cigar = [(0, 50)]
        seg.query_qualities = pysam.qualitystring_to_array("I" * 50)
        return seg

    # BAM A: primary at G1 (pos 120) BEFORE secondary at G2 (pos 620)
    bam_a = tmp_path / "primary_first.bam"
    with pysam.AlignmentFile(str(bam_a), "wb", header=header) as out_a:
        out_a.write(_make_rec("mm_read", 120, is_secondary=False, mapq=0))
        out_a.write(_make_rec("uniq_g1", 150, is_secondary=False, mapq=60))
        out_a.write(_make_rec("mm_read", 620, is_secondary=True, mapq=0))
    pysam.index(str(bam_a))

    # BAM B: secondary at G1 (pos 120) BEFORE primary at G2 (pos 620)
    bam_b = tmp_path / "secondary_first.bam"
    with pysam.AlignmentFile(str(bam_b), "wb", header=header) as out_b:
        out_b.write(_make_rec("mm_read", 120, is_secondary=True, mapq=0))
        out_b.write(_make_rec("uniq_g1", 150, is_secondary=False, mapq=60))
        out_b.write(_make_rec("mm_read", 620, is_secondary=False, mapq=0))
    pysam.index(str(bam_b))

    for mm_mode in ("fractional", "em"):
        qf = PyFeatCountQuantifier(
            bam_dict={"PrimaryFirst": {"bam": str(bam_a)}, "SecondaryFirst": {"bam": str(bam_b)}},
            annotation_file=str(gff),
            out_dir=str(tmp_path / f"quant_{mm_mode}"),
            stranded="no",
            min_mapping_quality=10,
            multi_mapping_mode=mm_mode,
        )
        counts_df = qf.run()
        quant_res = qf.quantify()
        assert counts_df["PrimaryFirst"].tolist() == counts_df["SecondaryFirst"].tolist()
        assert int(np.sum(counts_df["PrimaryFirst"].to_numpy(dtype=int))) == 2
        assert int(quant_res["samples"]["PrimaryFirst"]["total_reads_counted"]) == 2
        assert int(quant_res["samples"]["SecondaryFirst"]["total_reads_counted"]) == 2


def test_scientific_visualization_outward_spine_spacing():
    """Visible left and bottom axes must carry an 8-point outward spine gap."""
    fig, ax = plt.subplots()
    try:
        apply_scientific_axis_style(ax)
        assert ax.spines["top"].get_visible() is False
        assert ax.spines["right"].get_visible() is False
        assert ax.spines["left"].get_position() == ("outward", 8.0)
        assert ax.spines["bottom"].get_position() == ("outward", 8.0)
    finally:
        plt.close(fig)


def test_quickstart_ini_dryrun_and_pydiffexp_simulation_calibration(tmp_path, monkeypatch):
    """Bundled input_file.ini must parse with slurm=False and PyDiffExp must control false positives and recover true DEGs."""
    repo_root = Path(__file__).resolve().parents[1]
    ini_path = repo_root / "input_file.ini"
    assert ini_path.is_file()

    monkeypatch.chdir(repo_root)
    monkeypatch.setattr(
        "sys.argv",
        ["pyseqrna", "-c", str(ini_path), "--dryrun", "--outdir", str(tmp_path / "qs_dryrun")],
    )
    args = ArgumentManager().parse_args()
    assert args.slurm is False
    pipe = Pipeline.from_config(PipelineConfig.from_namespace(args))
    assert pipe.run() is True

    # Reproducible NB simulation check: (A) Global null false-positive control, (B) 2-group sensitivity
    rng = np.random.default_rng(20261207)
    n_genes = 250
    genes = [f"SIMG{i:04d}" for i in range(n_genes)]
    samples = ["C1", "C2", "C3", "C4", "T1", "T2", "T3", "T4"]
    meta = pd.DataFrame({"condition": ["Ctrl"] * 4 + ["Trt"] * 4}, index=samples)

    means = rng.uniform(60.0, 400.0, size=(n_genes, 1))
    disp = 0.05
    r_param = 1.0 / disp

    # (A) Global null: 0 true DEGs -> empirical false discoveries at FDR <= 0.05 must stay <= 5%
    p_null = r_param / (r_param + means)
    null_counts = rng.negative_binomial(r_param, p_null, size=(n_genes, len(samples)))
    null_df = pd.DataFrame(null_counts, index=genes, columns=samples)
    null_model = fit_diffexp(counts=null_df, sample_metadata=meta, design="~ condition", lfc_shrink="cauchy")
    null_table = null_model.results_dataframe(contrast=cast(Any, ("condition", "Trt", "Ctrl")), legacy_columns=True)
    false_positives = int(np.count_nonzero(null_table["FDR"].to_numpy(dtype=float) <= 0.05))
    assert false_positives <= 5

    # (B) Signal design: first 15 genes 4x up, next 15 genes 4x down -> high sensitivity & low FDR
    fc_vec = np.ones((n_genes, len(samples)), dtype=float)
    fc_vec[:15, 4:] = 4.0
    fc_vec[15:30, 4:] = 0.25
    mu_sig = means * fc_vec
    p_sig = r_param / (r_param + mu_sig)
    sig_counts = rng.negative_binomial(r_param, p_sig, size=(n_genes, len(samples)))
    sig_df = pd.DataFrame(sig_counts, index=genes, columns=samples)
    sig_model = fit_diffexp(counts=sig_df, sample_metadata=meta, design="~ condition", lfc_shrink="cauchy")
    sig_table = sig_model.results_dataframe(contrast=cast(Any, ("condition", "Trt", "Ctrl")), legacy_columns=True)
    sig_mask = (sig_table["FDR"].to_numpy(dtype=float) <= 0.05) & (np.abs(sig_table["logFC"].to_numpy(dtype=float)) >= 1.0)
    called = set(sig_table.loc[sig_mask, "Gene"].astype(str))
    true_de = set(genes[:30])
    sensitivity = len(called & true_de) / len(true_de)
    empirical_fdr = len(called - true_de) / max(len(called), 1)
    assert sensitivity >= 0.90
    assert empirical_fdr <= 0.10


def test_executive_report_embeds_figures_and_avoids_raw_path_spam(tmp_path: Path) -> None:
    """Verify executive report embeds base64 plots, resolves bam_preparation/alignment_stats health, and omits path spam."""
    import json
    from pyseqrna.modules.reporting import ReportGenerator

    run_dir = tmp_path / "cluster_root" / "secret_host_path" / "pyseqrna_results"
    (run_dir / "1.Quality_and_trimming" / "trimming_stats").mkdir(parents=True)
    (run_dir / "2.Alignment" / "star_results").mkdir(parents=True)
    (run_dir / "2.Alignment" / "alignment_stats").mkdir(parents=True)
    (run_dir / "4.Differential_Expression").mkdir(parents=True)
    (run_dir / "5.Visualization" / "Sample_Plots").mkdir(parents=True)
    (run_dir / "5.Visualization" / "Volcano_Plots").mkdir(parents=True)

    pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "Raw_Reads": 1_000_000,
                "Trimmed_Reads": 980_000,
                "Read_Retention_Rate": 98.0,
                "Base_Retention_Rate": 95.5,
                "Avg_Raw_Length": 100.0,
                "Avg_Trimmed_Length": 96.4,
            }
        ]
    ).to_csv(run_dir / "1.Quality_and_trimming" / "trimming_stats" / "trimming_statistics.csv", index=False)
    (run_dir / "2.Alignment" / "star_results" / "S1_aligned.bam").write_bytes(b"BAM")
    (run_dir / "2.Alignment" / "star_results" / "S1_aligned.bam.bai").write_bytes(b"BAI")
    pd.DataFrame(
        [
            {
                "Sample_ID": "S1",
                "Total_Reads": 1_000_000,
                "Trimmed_Reads": 980_000,
                "Aligned_Reads": 950_000,
                "Alignment_Rate": 96.9,
                "Unique_Reads": 900_000,
                "Unique_Rate": 91.8,
                "Multi_Reads": 50_000,
                "Multi_Rate": 5.1,
            }
        ]
    ).to_csv(run_dir / "2.Alignment" / "alignment_stats" / "alignment_statistics.csv", index=False)
    pd.DataFrame([{"Comparisons": "C1-T1", "Total_DEGs": 42, "Up_DEGs": 25, "Down_DEGs": 17}]).to_csv(
        run_dir / "4.Differential_Expression" / "Filtered_DEGs_summary.tsv", sep="\t", index=False
    )

    tiny_png = (
        b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
        b"\x08\x06\x00\x00\x00\x1f\x15\xc4\x89\x00\x00\x00\nIDATx\x9cc\x00\x01"
        b"\x00\x00\x05\x00\x01\r\n-\xb4\x00\x00\x00\x00IEND\xaeB`\x82"
    )
    (run_dir / "5.Clustering").mkdir(parents=True)
    (run_dir / "5.Clustering" / "sample_clustering_samples_dendrogram.png").write_bytes(tiny_png)
    (run_dir / "5.Visualization" / "Sample_Plots" / "All_Samples_PCA_plot.png").write_bytes(tiny_png)
    (run_dir / "5.Visualization" / "Volcano_Plots" / "C1-T1_volcano.png").write_bytes(tiny_png)

    checkpoint = {
        "completed_stages": [
            "trimming",
            "alignment",
            "bam_preparation",
            "alignment_stats",
            "sample_clustering",
            "differential",
            "visualization",
        ],
        "stage_metadata": {
            "multimapped_groups": {
                "summary_stats": {
                    "sequence_files": {"fasta": "/cluster_root/secret_host_path/mmg_sequences.fa"},
                    "group_classes": {"cis_overlap": 1237, "tandem_paralog": 123},
                }
            }
        },
    }
    (run_dir / "pyseqrna_checkpoint.json").write_text(json.dumps(checkpoint), encoding="utf-8")

    written = ReportGenerator(
        output_dir=run_dir,
        title="Executive Test Report",
        reference_genome="/cluster_root/secret_host_path/TAIR10.fa",
        feature_file="/cluster_root/secret_host_path/TAIR10.gff3",
    ).generate(formats=("html", "md", "json", "pdf"))

    html_out = Path(written["html"]).read_text(encoding="utf-8")
    md_out = Path(written["md"]).read_text(encoding="utf-8")
    json_out = json.loads(Path(written["json"]).read_text(encoding="utf-8"))

    assert "data:image/png;base64," in html_out
    assert 'id="figureLightbox" closedby="any"' in html_out
    assert 'role="tablist"' in html_out
    assert "Per-Sample Read Trimming Summary" in html_out
    assert "Pairwise Differential Expression Summary" in html_out
    assert "secret_host_path" not in html_out
    assert "secret_host_path" not in md_out
    assert "No method-specific explanation was recorded" not in md_out
    assert "inventoryTable" not in html_out

    clust_stage = next(s for s in json_out["stage_summary"] if s["stage"] == "sample_clustering")
    assert clust_stage["health"] == "pass"

    warn_metric = next(row for row in json_out["dashboard_metrics"] if row[0] == "Warnings")
    assert warn_metric[1] == "0"


def test_apply_scientific_axis_style_preserves_rotated_tick_labels():
    """apply_scientific_axis_style must offset left/bottom spines outward without resetting rotated tick labels."""
    import matplotlib.pyplot as plt
    from pyseqrna.utils.plot_style import apply_scientific_axis_style

    fig, ax = plt.subplots()
    try:
        ax.bar([0, 1, 2], [10, 20, 30])
        ax.set_xticks([0, 1, 2])
        ax.set_xticklabels(["M1A", "A6B", "V12B"], rotation=45, ha="right")
        apply_scientific_axis_style(ax)
        assert ax.spines["left"].get_position() == ("outward", 8.0)
        assert ax.spines["bottom"].get_position() == ("outward", 8.0)
        assert not ax.spines["top"].get_visible()
        assert not ax.spines["right"].get_visible()
        rotations = [lbl.get_rotation() for lbl in ax.get_xticklabels()]
        alignments = [lbl.get_horizontalalignment() for lbl in ax.get_xticklabels()]
        assert rotations == [45.0, 45.0, 45.0]
        assert alignments == ["right", "right", "right"]
    finally:
        plt.close(fig)


def test_alignment_rerun_never_reuses_stale_sorted_bams(tmp_path: Path) -> None:
    """BAM preparation must reject stale sorted BAMs when alignment reruns produce newer or different source BAMs."""
    import os

    samples_file = tmp_path / "samples.tsv"
    r1 = tmp_path / "S1_R1.fastq.gz"
    r1.write_bytes(b"@r1\nACGT\n+\nIIII\n")
    samples_file.write_text(
        f"SampleName\tReplication\tIdentifier\tFile1\nSample1\tS1\tCtrl\t{r1.name}\n",
        encoding="utf-8",
    )
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    gff = tmp_path / "genes.gff3"
    gff.write_text("chr1\tsrc\tgene\t1\t8\t.\t+\t.\tID=G1\n", encoding="utf-8")

    outdir = tmp_path / "run_out"
    prep_dir = outdir / "2.Alignment" / "bam_preparation"
    star_dir = outdir / "2.Alignment" / "star_results"
    hisat_dir = outdir / "2.Alignment" / "hisat2_results"
    prep_dir.mkdir(parents=True)
    star_dir.mkdir(parents=True)
    hisat_dir.mkdir(parents=True)

    old_input_bam = star_dir / "S1_aligned.bam"
    old_input_bam.write_bytes(b"OLD_STAR_BAM")
    stale_sorted = prep_dir / "S1_sorted.bam"
    stale_bai = prep_dir / "S1_sorted.bam.bai"
    marker = prep_dir / "S1.prepared_bam.path"
    stale_sorted.write_bytes(b"OLD_SORTED_BAM")
    stale_bai.write_bytes(b"OLD_BAI")
    marker.write_text(f"{stale_sorted}\n{old_input_bam}\n", encoding="utf-8")

    os.utime(old_input_bam, (1_700_000_000, 1_700_000_000))
    os.utime(stale_sorted, (1_700_000_010, 1_700_000_010))
    os.utime(stale_bai, (1_700_000_020, 1_700_000_020))

    # Case A: Same source BAM path overwritten with a newer timestamp -> must NOT reuse stale_sorted
    os.utime(old_input_bam, (1_700_000_100, 1_700_000_100))
    ckpt = CheckpointManager(str(outdir))
    ckpt.mark_stage_complete("alignment", metadata={"tool": "star", "output_files": {"S1": {"bam": str(old_input_bam)}}})

    pipe = Pipeline(
        input_file=str(samples_file),
        samples_path=str(tmp_path),
        reference_genome=str(ref),
        feature_file=str(gff),
        output_dir=str(outdir),
        resume="bam_preparation",
        resume_policy="rerun",
    )
    pipe.checkpoint_manager = ckpt
    pipe.sample_dict = {"S1": ["Sample1", "Ctrl", str(r1)]}

    def _fake_exec_sort(commands, tool_name, outdir, max_workers=1):
        _ = (tool_name, outdir, max_workers)
        assert "S1" in commands
        stale_sorted.write_bytes(b"FRESH_SORTED_BAM")
        stale_bai.write_bytes(b"FRESH_BAI")
        os.utime(stale_sorted, (1_700_000_200, 1_700_000_200))
        os.utime(stale_bai, (1_700_000_210, 1_700_000_210))
        assert pipe.alignment_results is not None
        marker.write_text(f"{stale_sorted}\n{pipe.alignment_results['S1']['bam']}\n", encoding="utf-8")
        return {"S1": True}

    with patch.object(pipe.command_executor, "execute_local", side_effect=_fake_exec_sort) as mock_exec_a:
        assert pipe.run_bam_preparation() is True
        mock_exec_a.assert_called_once()
        assert stale_sorted.read_bytes() == b"FRESH_SORTED_BAM"

    # Case B: Different aligner produces a new BAM path (even if older mtime) -> provenance mismatch forces re-sort
    new_hisat_bam = hisat_dir / "S1_aligned.bam"
    new_hisat_bam.write_bytes(b"NEW_HISAT_BAM")
    os.utime(new_hisat_bam, (1_700_000_150, 1_700_000_150))

    with patch("pyseqrna.pipeline.runners.alignment.create_aligner") as mock_aligner:
        mock_aligner.return_value.check_index.return_value = True
        mock_aligner.return_value.index_dir = outdir / "idx"
        mock_aligner.return_value.run_alignment.return_value = {"S1": {"bam": str(new_hisat_bam)}}
        pipe.alignment_tool = "hisat2"
        assert pipe.run_alignment() is True
        # run_alignment must purge the stale sorted BAM immediately
        assert not stale_sorted.exists()
        assert not marker.exists()


@patch("shutil.which", return_value="/usr/bin/trim_galore")
def test_trimgalore_rerun_prefers_fresh_plain_fastq_over_stale_gzip(_mock_which: Any, tmp_path: Path) -> None:
    """Trim Galore rerun producing fresh .fq files must never return older .fq.gz leftovers."""
    import gzip
    import os

    r1 = tmp_path / "S1_R1.fastq"
    r2 = tmp_path / "S1_R2.fastq"
    r1.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    r2.write_text("@r1\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")

    out_dir = tmp_path / "trim_rerun"
    tdir = out_dir / "1.Quality_and_trimming" / "trim_galore_results"
    tdir.mkdir(parents=True)
    stale_gz_1 = tdir / "S1_val_1.fq.gz"
    stale_gz_2 = tdir / "S1_val_2.fq.gz"
    with gzip.open(stale_gz_1, "wt", encoding="utf-8") as fh:
        fh.write("@old\nAAAA\n+\nIIII\n")
    with gzip.open(stale_gz_2, "wt", encoding="utf-8") as fh:
        fh.write("@old\nTTTT\n+\nIIII\n")
    os.utime(stale_gz_1, (1_700_000_000, 1_700_000_000))
    os.utime(stale_gz_2, (1_700_000_000, 1_700_000_000))

    trimmer = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(out_dir),
        paired=True,
        cpu_threads=6,
    )

    def _fake_exec_write_fresh_plain(_commands: Any, _outdir: Any, _name: Any) -> dict[str, Any]:
        (tdir / "S1_val_1.fq").write_text("@fresh\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
        (tdir / "S1_val_2.fq").write_text("@fresh\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")
        return {}

    with patch.object(trimmer, "execute_command", side_effect=_fake_exec_write_fresh_plain):
        res = trimmer.run()

    assert res["S1"] == (str(tdir / "S1_val_1.fq"), str(tdir / "S1_val_2.fq"))

    # Also verify a failed rerun that writes no new files does not silently reuse untouched stale .fq.gz
    with patch.object(trimmer, "execute_command", return_value={}):
        with pytest.raises(TrimmingError, match="failed to produce valid output files"):
            trimmer.run()


def test_dryrun_preserves_completed_checkpoint_entries_byte_for_byte(tmp_path: Path) -> None:
    """Running --dryrun on a completed run directory must never overwrite real pyseqrna_checkpoint.json entries."""
    import json

    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    for sname in ("C1", "C2", "T1", "T2"):
        (reads_dir / f"{sname}_R1.fastq.gz").write_bytes(b"@r1\nACGT\n+\nIIII\n")

    samples_file = tmp_path / "samples.tsv"
    samples_file.write_text(
        "SampleName\tReplication\tIdentifier\tFile1\n"
        "Ctrl1\tC1\tCtrl\tC1_R1.fastq.gz\n"
        "Ctrl2\tC2\tCtrl\tC2_R1.fastq.gz\n"
        "Trt1\tT1\tTrt\tT1_R1.fastq.gz\n"
        "Trt2\tT2\tTrt\tT2_R1.fastq.gz\n",
        encoding="utf-8",
    )
    ref = tmp_path / "ref.fa"
    ref.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    gff = tmp_path / "genes.gff3"
    gff.write_text("chr1\tsrc\tgene\t1\t8\t.\t+\t.\tID=G1\n", encoding="utf-8")

    completed_dir = tmp_path / "completed_run"
    completed_dir.mkdir()
    real_stages = (
        "quality",
        "trimming",
        "quality_trim",
        "alignment",
        "bam_preparation",
        "alignment_stats",
        "quantification",
        "normalization",
        "sample_clustering",
        "differential",
    )
    ckpt = CheckpointManager(str(completed_dir))
    for idx, stg in enumerate(real_stages, start=1):
        ckpt.mark_stage_complete(
            stg,
            metadata={"tool": f"real_tool_{idx}", "real_artifact": f"/real/output/{stg}.tsv"},
            dry_run=False,
        )

    real_run_record = completed_dir / "pyseqrna_run_record.json"
    real_run_record.write_text('{"real_run": true}\n', encoding="utf-8")
    report_dir = completed_dir / "7.Report"
    report_dir.mkdir()
    real_html_report = report_dir / "pyseqrna_report.html"
    real_html_report.write_text("<html>REAL REPORT</html>\n", encoding="utf-8")

    before_ckpt_bytes = ckpt.checkpoint_file.read_bytes()
    before_record_bytes = real_run_record.read_bytes()
    before_report_bytes = real_html_report.read_bytes()

    dry_pipe = Pipeline(
        input_file=str(samples_file),
        samples_path=str(reads_dir),
        reference_genome=str(ref),
        feature_file=str(gff),
        output_dir=str(completed_dir),
        dryrun=True,
    )
    assert dry_pipe.run() is True

    assert ckpt.checkpoint_file.read_bytes() == before_ckpt_bytes
    saved_payload = json.loads(ckpt.checkpoint_file.read_text(encoding="utf-8"))
    assert saved_payload["dry_run_completed"] is False
    for idx, stg in enumerate(real_stages, start=1):
        assert saved_payload["stage_metadata"][stg]["dry_run"] is False
        assert saved_payload["stage_metadata"][stg]["tool"] == f"real_tool_{idx}"
        assert saved_payload["stage_metadata"][stg]["real_artifact"] == f"/real/output/{stg}.tsv"

    assert real_run_record.read_bytes() == before_record_bytes
    assert real_html_report.read_bytes() == before_report_bytes
    assert (completed_dir / "dry_run_report.txt").is_file()
    assert (completed_dir / "pyseqrna_dry_run_record.json").is_file()


def test_quickstart_dryrun_leaves_target_outdir_uncreated_for_subsequent_real_run(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    """README Quick Start dry-run must write preview artifacts to <outdir>_dryrun without creating <outdir>."""
    repo_root = Path(__file__).resolve().parents[1]
    target_out = tmp_path / "pyseqrna_quickstart_results"

    monkeypatch.chdir(repo_root)
    monkeypatch.setattr(
        "sys.argv",
        ["pyseqrna", "-c", str(repo_root / "input_file.ini"), "--dryrun", "--outdir", str(target_out)],
    )
    args = ArgumentManager().parse_args()
    dry_pipe = Pipeline.from_config(PipelineConfig.from_namespace(args))
    assert dry_pipe.run() is True

    # Target directory must NOT have been created by --dryrun so the subsequent real run succeeds non-interactively
    assert not target_out.exists()
    preview_dir = tmp_path / "pyseqrna_quickstart_results_dryrun"
    assert (preview_dir / "dry_run_report.txt").is_file()
    assert (preview_dir / "pyseqrna_dry_run_record.json").is_file()

    created = dry_pipe.file_manager.create_main_output_directory(
        str(target_out),
        dry_run=False,
        force_overwrite=False,
        allow_prompt=False,
    )
    assert Path(created).resolve() == target_out.resolve()
    assert target_out.is_dir()


@patch("shutil.which", return_value="/usr/bin/trim_galore")
def test_trimgalore_slurm_mode_resolves_fresh_plain_fastq_and_validates_completion(_mock_which: Any, tmp_path: Path) -> None:
    """SLURM-mode Trim Galore must resolve plain .fq outputs after blocking scheduler completion and fail if absent."""
    r1 = tmp_path / "S1_R1.fastq"
    r2 = tmp_path / "S1_R2.fastq"
    r1.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    r2.write_text("@r1\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")

    out_dir = tmp_path / "slurm_trim_out"
    tdir = out_dir / "1.Quality_and_trimming" / "trim_galore_results"
    trimmer = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(out_dir),
        paired=True,
        slurm=True,
        cpu_threads=6,
    )

    def _mock_completed_slurm(*_args: Any, **_kwargs: Any) -> dict[str, str]:
        tdir.mkdir(parents=True, exist_ok=True)
        (tdir / "S1_val_1.fq").write_text("@fresh\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
        (tdir / "S1_val_2.fq").write_text("@fresh\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")
        return {}

    with patch.object(trimmer.command_executor, "execute_slurm", side_effect=_mock_completed_slurm):
        res = trimmer.run()

    assert res["S1"] == (str(tdir / "S1_val_1.fq"), str(tdir / "S1_val_2.fq"))

    out_fail = tmp_path / "slurm_trim_fail"
    trimmer_fail = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(out_fail),
        paired=True,
        slurm=True,
        cpu_threads=6,
    )
    with patch.object(trimmer_fail.command_executor, "execute_slurm", return_value={}):
        with pytest.raises(TrimmingError, match="failed to produce valid output files"):
            trimmer_fail.run()


def test_input_processor_preserves_leading_zero_numeric_sample_ids(tmp_path: Path) -> None:
    """Sample sheets containing distinct numeric-looking IDs '001' and '1' must be preserved as distinct strings."""
    logger = LogManager().get_logger("test_numeric_sample_ids")
    proc = InputProcessor(logger)

    sheet = tmp_path / "numeric_ids.tsv"
    sheet.write_text(
        "SampleName\tReplication\tIdentifier\tFile1\n001\t001\t01\ts001.fq.gz\n1\t1\t1\ts1.fq.gz\n",
        encoding="utf-8",
    )
    parsed = proc.process_sample_file(sheet, tmp_path)
    assert list(parsed["samples"].keys()) == ["001", "1"]
    assert parsed["samples"]["001"][1] == "01"
    assert parsed["samples"]["1"][1] == "1"
    assert parsed["combinations"] == ["01-1"]


def test_report_full_ranking_kegg_highlighting_and_probability_validation(tmp_path: Path) -> None:
    """Reports must rank full 105-contrast and 2,001+ GO tables, keep KEGG highlights in Markdown, and flag invalid FDR."""
    import json
    from pyseqrna.modules.reporting import ReportGenerator
    from pyseqrna.modules.reporting.inventory import ReportInventoryMixin

    run_dir = tmp_path / "report_edge_cases"
    (run_dir / "4.Differential_Expression").mkdir(parents=True)
    (run_dir / "6.Functional_Annotation" / "Gene_Ontology").mkdir(parents=True)
    (run_dir / "6.Functional_Annotation" / "KEGG_Pathway").mkdir(parents=True)

    # 105 DE contrasts with the largest contrast placed at row 105
    de_rows = [
        {"Comparisons": f"C{i:03d}-T{i:03d}", "Total_DEGs": i, "Up_DEGs": i // 2, "Down_DEGs": i - (i // 2)}
        for i in range(1, 105)
    ]
    de_rows.append({"Comparisons": "BIG_105-TOP", "Total_DEGs": 9999, "Up_DEGs": 5000, "Down_DEGs": 4999})
    pd.DataFrame(de_rows).to_csv(run_dir / "4.Differential_Expression" / "Filtered_DEGs_summary.tsv", sep="\t", index=False)

    # 2,002 GO rows: 2,000 mediocre rows (FDR=0.01), 1 invalid negative FDR (-0.01), 1 stored zero, and row 2,003 at 1e-10
    go_rows = [
        {
            "Group": f"G{i % 20}",
            "GO ID": f"GO:{i:07d}",
            "GO Term": f"term_{i}",
            "Ontology": "BP",
            "Counts": 10,
            "GeneRatio": "10/100",
            "FoldEnrichment": 2.0,
            "FDR": 0.01,
            "Pvalues": 0.001,
        }
        for i in range(1, 2001)
    ]
    go_rows.append(
        {
            "Group": "G_BAD",
            "GO ID": "GO:9999991",
            "GO Term": "invalid_negative_fdr",
            "Ontology": "BP",
            "Counts": 5,
            "GeneRatio": "5/100",
            "FoldEnrichment": 1.5,
            "FDR": -0.01,
            "Pvalues": -0.01,
        }
    )
    go_rows.append(
        {
            "Group": "G_ZERO",
            "GO ID": "GO:9999992",
            "GO Term": "stored_zero_hit",
            "Ontology": "BP",
            "Counts": 80,
            "GeneRatio": "80/200",
            "FoldEnrichment": 8.0,
            "FDR": 0.0,
            "Pvalues": 0.0,
        }
    )
    go_rows.append(
        {
            "Group": "G_BEST_2001",
            "GO ID": "GO:9999999",
            "GO Term": "strongest_tail_hit",
            "Ontology": "BP",
            "Counts": 50,
            "GeneRatio": "50/150",
            "FoldEnrichment": 6.5,
            "FDR": 1e-10,
            "Pvalues": 1e-12,
        }
    )
    pd.DataFrame(go_rows).to_csv(
        run_dir / "6.Functional_Annotation" / "Gene_Ontology" / "GO_Summary.tsv", sep="\t", index=False
    )

    kegg_url = "https://www.kegg.jp/kegg-bin/show_pathway?ath00010/AT1G01010%09%23d95f02,white"
    pd.DataFrame(
        [
            {
                "Group": "C1-T1",
                "Pathway_ID": "ath00010",
                "Description": "Glycolysis / Gluconeogenesis",
                "Counts": 12,
                "GeneRatio": "12/80",
                "FoldEnrichment": 4.2,
                "FDR": -0.01,
                "Pvalues": 1.25,
                "KEGG_URL": kegg_url,
            }
        ]
    ).to_csv(run_dir / "6.Functional_Annotation" / "KEGG_Pathway" / "KEGG_Summary.tsv", sep="\t", index=False)

    checkpoint = {
        "completed_stages": ["differential", "gene_ontology", "pathway_enrichment"],
        "stage_metadata": {},
    }
    (run_dir / "pyseqrna_checkpoint.json").write_text(json.dumps(checkpoint), encoding="utf-8")

    written = ReportGenerator(output_dir=run_dir, title="Edge Case Report").generate(formats=("html", "md", "json"))
    md_out = Path(written["md"]).read_text(encoding="utf-8")
    json_out = json.loads(Path(written["json"]).read_text(encoding="utf-8"))

    # 1. Full 105 contrasts counted and ranked before display cap of 100
    de_summary = json_out["quantitative_summaries"]["differential_deg"]
    assert de_summary["total_rows"] == 105
    assert de_summary["displayed_rows"] == 100
    assert de_summary["records"][0]["Comparison"] == "BIG_105-TOP"
    assert "Showing top 100 of 105 entries" in md_out
    tables_kpi = next(row for row in json_out["dashboard_metrics"] if row[0] == "Result tables")
    assert "105 pairwise DE contrasts summarized." in tables_kpi[2]

    # 2. Full 2,003 GO rows ranked before display cap of 15; tail hit at row 2,003 included; stored 0 != '< 1e-300'
    go_summary = json_out["quantitative_summaries"]["enrichment_go"]
    assert go_summary["total_rows"] == 2003
    assert go_summary["displayed_rows"] == 15
    top_go_ids = [rec["GO ID"] for rec in go_summary["records"]]
    assert "GO:9999999" in top_go_ids
    assert "GO:9999992" in top_go_ids
    assert "GO:9999991" not in top_go_ids
    zero_rec = next(rec for rec in go_summary["records"] if rec["GO ID"] == "GO:9999992")
    assert zero_rec["FDR"] == "0.00e+00"
    assert "< 1e-300" not in md_out

    # 3. Markdown KEGG link preserves short pathway ID label AND full gene-highlighted show_pathway URL
    assert f"[ath00010]({kegg_url})" in md_out

    # 4. Invalid negative or >1 probabilities are explicitly flagged, and documented string bounds are preserved
    kegg_rec = json_out["quantitative_summaries"]["enrichment_kegg"]["records"][0]
    assert kegg_rec["FDR"] == "INVALID (-0.01)"
    assert kegg_rec["Pvalues"] == "INVALID (1.25)"
    assert ReportInventoryMixin._format_probability_value("< 1e-16") == "< 1e-16"


@patch("shutil.which", return_value="/usr/bin/trim_galore")
def test_trimgalore_rejects_nonblocking_slurm_and_unresolved_pending_jobs(_mock_which: Any, tmp_path: Path) -> None:
    """ReadTrimmer must reject wait_for_completion=false and unresolved pending SLURM job IDs."""
    r1 = tmp_path / "S1_R1.fastq"
    r2 = tmp_path / "S1_R2.fastq"
    r1.write_text("@r1\nACGTACGT\n+\nIIIIIIII\n", encoding="utf-8")
    r2.write_text("@r1\nTGCATGCA\n+\nIIIIIIII\n", encoding="utf-8")

    nonblocking_trimmer = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(tmp_path / "nb_slurm"),
        paired=True,
        slurm=True,
        slurm_config={"wait_for_completion": "false"},
        cpu_threads=4,
    )
    with pytest.raises(TrimmingError, match="Non-blocking SLURM submission"):
        nonblocking_trimmer.run()

    pending_trimmer = TrimGaloreTrimmer(
        sample_dict={"S1": ["Sample1", "Ctrl", str(r1), str(r2)]},
        out_dir=str(tmp_path / "pending_slurm"),
        paired=True,
        slurm=True,
        cpu_threads=4,
    )
    with patch.object(pending_trimmer.command_executor, "execute_slurm", return_value={"S1": "4242"}):
        with pytest.raises(TrimmingError, match="unresolved pending job IDs"):
            pending_trimmer.run()


def test_enrichment_ranking_retains_valid_upper_bounds_and_flags_invalid_bounds(tmp_path: Path) -> None:
    """Enrichment ranking must rank '< 1e-12' by its numeric upper bound ahead of weaker FDRs and preserve its text."""
    import json
    from pyseqrna.modules.reporting import ReportGenerator

    run_dir = tmp_path / "bounded_fdr_run"
    go_dir = run_dir / "6.Functional_Annotation" / "Gene_Ontology"
    go_dir.mkdir(parents=True)

    rows = [
        {
            "Group": f"G{i}",
            "GO ID": f"GO:{i:07d}",
            "GO Term": f"weak_term_{i}",
            "Ontology": "BP",
            "Counts": 12,
            "GeneRatio": "12/120",
            "FoldEnrichment": 2.1,
            "FDR": "0.01",
            "Pvalues": "0.001",
        }
        for i in range(1, 21)
    ]
    rows.extend(
        [
            {
                "Group": "G_EXACT_12",
                "GO ID": "GO:8000012",
                "GO Term": "exact_1e_minus_12",
                "Ontology": "BP",
                "Counts": 40,
                "GeneRatio": "40/120",
                "FoldEnrichment": 5.0,
                "FDR": "1e-12",
                "Pvalues": "1e-14",
            },
            {
                "Group": "G_BOUND_12",
                "GO ID": "GO:8000011",
                "GO Term": "bounded_lt_1e_minus_12",
                "Ontology": "BP",
                "Counts": 42,
                "GeneRatio": "42/120",
                "FoldEnrichment": 5.5,
                "FDR": "< 1e-12",
                "Pvalues": "< 1e-14",
            },
            {
                "Group": "G_EXACT_15",
                "GO ID": "GO:8000015",
                "GO Term": "stronger_1e_minus_15",
                "Ontology": "BP",
                "Counts": 55,
                "GeneRatio": "55/120",
                "FoldEnrichment": 7.0,
                "FDR": "1e-15",
                "Pvalues": "1e-17",
            },
            {
                "Group": "G_BAD_BOUND_NEG",
                "GO ID": "GO:8999991",
                "GO Term": "invalid_neg_bound",
                "Ontology": "BP",
                "Counts": 5,
                "GeneRatio": "5/120",
                "FoldEnrichment": 1.1,
                "FDR": "< -1e-12",
                "Pvalues": "< 0",
            },
            {
                "Group": "G_BAD_BOUND_GT1",
                "GO ID": "GO:8999992",
                "GO Term": "invalid_gt1_bound",
                "Ontology": "BP",
                "Counts": 5,
                "GeneRatio": "5/120",
                "FoldEnrichment": 1.1,
                "FDR": "< 1.5",
                "Pvalues": "> 1.0",
            },
        ]
    )
    pd.DataFrame(rows).to_csv(go_dir / "GO_Summary.tsv", sep="\t", index=False)
    (run_dir / "pyseqrna_checkpoint.json").write_text(
        json.dumps({"completed_stages": ["gene_ontology"], "stage_metadata": {}}),
        encoding="utf-8",
    )

    written = ReportGenerator(output_dir=run_dir, title="Bounded FDR Report").generate(formats=("html", "md", "json"))
    md_out = Path(written["md"]).read_text(encoding="utf-8")
    json_out = json.loads(Path(written["json"]).read_text(encoding="utf-8"))

    go_records = json_out["quantitative_summaries"]["enrichment_go"]["records"]
    assert len(go_records) == 15
    assert go_records[0]["GO ID"] == "GO:8000015"
    assert go_records[1]["GO ID"] == "GO:8000011"
    assert go_records[1]["FDR"] == "< 1e-12"
    assert go_records[2]["GO ID"] == "GO:8000012"
    assert go_records[2]["FDR"] == "1.00e-12"
    assert "GO:8999991" not in [r["GO ID"] for r in go_records]
    assert "GO:8999992" not in [r["GO ID"] for r in go_records]
    assert "< 1e-12" in md_out


def test_rpkm_and_tpm_retain_all_gff3_gene_biotypes_with_exon_union_lengths(tmp_path: Path) -> None:
    """Length normalizers must retain ncRNA_gene/pseudogene biotypes and use merged exon-union lengths."""
    from pyseqrna.modules.normalization import create_normalizer

    gff3_path = tmp_path / "ensembl_multi_biotype.gff3"
    gff3_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                # Protein-coding gene: genomic span 5000 bp, merged exon union = 200 + 200 = 400 bp
                "chr1\tEnsembl\tgene\t1\t5000\t.\t+\t.\tID=gene:ENSG00000100001;biotype=protein_coding",
                "chr1\tEnsembl\tmRNA\t1\t5000\t.\t+\t.\tID=transcript:ENST00000100001;Parent=gene:ENSG00000100001",
                "chr1\tEnsembl\texon\t1\t200\t.\t+\t.\tParent=transcript:ENST00000100001",
                "chr1\tEnsembl\texon\t4801\t5000\t.\t+\t.\tParent=transcript:ENST00000100001",
                # lncRNA gene (feature == ncRNA_gene): merged exon union = 201 + 199 = 400 bp
                "chr1\tEnsembl\tncRNA_gene\t6000\t9000\t.\t-\t.\tID=gene:ENSG00000200002;biotype=lncRNA",
                "chr1\tEnsembl\tlnc_RNA\t6000\t9000\t.\t-\t.\tID=transcript:ENST00000200002;Parent=gene:ENSG00000200002",
                "chr1\tEnsembl\texon\t6000\t6200\t.\t-\t.\tParent=transcript:ENST00000200002",
                "chr1\tEnsembl\texon\t8802\t9000\t.\t-\t.\tParent=transcript:ENST00000200002",
                # Pseudogene (feature == pseudogene): exon union = 500 bp
                "chr1\tEnsembl\tpseudogene\t10001\t10500\t.\t+\t.\tID=gene:ENSG00000300003;biotype=processed_pseudogene",
                "chr1\tEnsembl\tpseudogenic_transcript\t10001\t10500\t.\t+\t.\tID=transcript:ENST00000300003;Parent=gene:ENSG00000300003",
                "chr1\tEnsembl\texon\t10001\t10500\t.\t+\t.\tParent=transcript:ENST00000300003",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    counts_df = pd.DataFrame(
        {
            "Gene": ["ENSG00000100001", "ENSG00000200002", "ENSG00000300003"],
            "S1": [400, 400, 500],
            "S2": [800, 400, 500],
        }
    )

    rpkm_norm = create_normalizer(
        normalizer_name="rpkm",
        count_matrix_file=counts_df,
        annotation_file=str(gff3_path),
        out_dir=str(tmp_path / "rpkm_gff"),
    )
    rpkm_df = rpkm_norm.run(plot=False, save_results=False)
    assert list(rpkm_df["Gene"]) == ["ENSG00000100001", "ENSG00000200002", "ENSG00000300003"]
    # In S1, total_reads = 1300; counts/lengths are 400/400 = 1, 400/400 = 1, 500/500 = 1 -> equal RPKM!
    expected_s1_rpkm = 1e9 / 1300.0
    np.testing.assert_allclose(rpkm_df["S1"].to_numpy(), np.repeat(expected_s1_rpkm, 3), rtol=1e-10)

    lengths_tsv = tmp_path / "Gene_Lengths.tsv"
    pd.DataFrame(
        {
            "Gene": ["ENSG00000100001", "ENSG00000200002", "ENSG00000300003"],
            "Chr": ["chr1", "chr1", "chr1"],
            "Strand": ["+", "-", "+"],
            "Exon_Count": [2, 2, 1],
            "Length": [400, 400, 500],
        }
    ).to_csv(lengths_tsv, sep="\t", index=False)

    tpm_norm = create_normalizer(
        normalizer_name="tpm",
        count_matrix_file=counts_df,
        gene_lengths_file=str(lengths_tsv),
        out_dir=str(tmp_path / "tpm_precomputed"),
    )
    tpm_df = tpm_norm.run(plot=False, save_results=False)
    assert list(tpm_df["Gene"]) == ["ENSG00000100001", "ENSG00000200002", "ENSG00000300003"]
    # Equal RPK across all 3 genes in S1 -> each gene has TPM = 1e6 / 3
    np.testing.assert_allclose(tpm_df["S1"].to_numpy(), np.repeat(1e6 / 3.0, 3), rtol=1e-10)


def test_gsea_rank_extraction_signs_unsigned_qlf_and_lrt_statistics(tmp_path: Path) -> None:
    """Directional GSEA ranking must sign unsigned F/LR/QLF/LRT statistics while preserving signed Wald stats."""
    from pyseqrna.pipeline.runners.annotation import AnnotationRunner

    de_dir = tmp_path / "5.Differential_Expression"
    de_dir.mkdir(parents=True)
    de_tsv = de_dir / "All_gene_expression.tsv"
    pd.DataFrame(
        {
            "Gene": ["G_DOWN", "G_UP", "G_SHRUNK_DOWN"],
            "logFC(Salt-Ctrl)": [-2.0, 2.0, 0.0],
            "unshrunk_logFC(Salt-Ctrl)": [-2.0, 2.0, -1.5],
            "stat(Salt-Ctrl)": [30.0, 20.0, 16.0],
            "pvalue(Salt-Ctrl)": [1e-6, 1e-4, 1e-3],
            "logFC(EdgeR-Ctrl)": [-2.0, 2.0, -1.0],
            "F(EdgeR-Ctrl)": [30.0, 20.0, 9.0],
            "logFC(Wald-Ctrl)": [-2.0, 2.0, -1.0],
            "stat(Wald-Ctrl)": [-5.5, 4.5, -2.5],
        }
    ).to_csv(de_tsv, sep="\t", index=False)

    ctx = SimpleNamespace(
        output_dir=str(tmp_path),
        diffexp_tool="pydiffexp",
        diffexp_test="wald",
        logger=LogManager(),
    )
    runner = AnnotationRunner(cast(Any, ctx))
    universe, ranks_by_comp, dirs_by_comp = runner._load_de_universe_and_ranks(de_dir)

    assert universe == ["G_DOWN", "G_UP", "G_SHRUNK_DOWN"]
    assert dirs_by_comp["Salt-Ctrl"]["G_DOWN"] == "down"
    assert dirs_by_comp["Salt-Ctrl"]["G_UP"] == "up"

    qlf_ranks = ranks_by_comp["Salt-Ctrl"]
    np.testing.assert_allclose(qlf_ranks["G_DOWN"], -np.sqrt(30.0), rtol=1e-12)
    np.testing.assert_allclose(qlf_ranks["G_UP"], np.sqrt(20.0), rtol=1e-12)
    np.testing.assert_allclose(qlf_ranks["G_SHRUNK_DOWN"], -4.0, rtol=1e-12)
    assert qlf_ranks["G_DOWN"] < qlf_ranks["G_UP"]

    edger_ranks = ranks_by_comp["EdgeR-Ctrl"]
    np.testing.assert_allclose(edger_ranks["G_DOWN"], -np.sqrt(30.0), rtol=1e-12)
    np.testing.assert_allclose(edger_ranks["G_UP"], np.sqrt(20.0), rtol=1e-12)

    wald_ranks = ranks_by_comp["Wald-Ctrl"]
    np.testing.assert_allclose(wald_ranks.to_numpy(), np.array([-5.5, 4.5, -2.5]), rtol=1e-12)


def test_pymmg_resolves_nonstandard_gff3_transcript_biotypes_to_root_genes(tmp_path: Path) -> None:
    """PyMMG interval loading must resolve V_gene_segment/unconfirmed_transcript/3-level DAGs to root ENSG IDs."""
    from pyseqrna.modules.pymmg.annotation_bins import load_mmg_gene_intervals

    gff3_path = tmp_path / "human_segments.gff3"
    gff3_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr14\tHAVANA\tgene\t1000\t2000\t.\t+\t.\tID=gene:ENSG00000211900;Name=IGHV",
                "chr14\tHAVANA\tV_gene_segment\t1000\t2000\t.\t+\t.\tID=transcript:ENST00000390567;Parent=gene:ENSG00000211900",
                "chr14\tHAVANA\texon\t1000\t1200\t.\t+\t.\tParent=transcript:ENST00000390567",
                "chr14\tHAVANA\texon\t1500\t2000\t.\t+\t.\tParent=transcript:ENST00000390567",
                "chr2\tHAVANA\tncRNA_gene\t3000\t3600\t.\t-\t.\tID=gene:ENSG00000299999",
                "chr2\tHAVANA\tunconfirmed_transcript\t3000\t3600\t.\t-\t.\tID=transcript:ENST00000688888;Parent=gene:ENSG00000299999",
                "chr2\tHAVANA\texon\t3000\t3600\t.\t-\t.\tParent=transcript:ENST00000688888",
                "chr3\tHAVANA\tmiRNA_gene\t5000\t5200\t.\t+\t.\tID=gene:ENSG00000311111",
                "chr3\tHAVANA\tprimary_transcript\t5000\t5200\t.\t+\t.\tID=transcript:ENST00000711110;Parent=gene:ENSG00000311111",
                "chr3\tHAVANA\tmiRNA\t5020\t5042\t.\t+\t.\tID=transcript:ENST00000711111;Parent=transcript:ENST00000711110",
                "chr3\tHAVANA\texon\t5020\t5042\t.\t+\t.\tParent=transcript:ENST00000711111",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    _gene_bins, gene_loci, gene_exons = load_mmg_gene_intervals(gff3_path)
    assert set(gene_loci.keys()) == {"ENSG00000211900", "ENSG00000299999", "ENSG00000311111"}
    assert set(gene_exons.keys()) == {"ENSG00000211900", "ENSG00000299999", "ENSG00000311111"}
    assert not any(gid.startswith("ENST") for gid in gene_loci)
    assert not any(gid.startswith("ENST") for gid in gene_exons)


def test_run_record_archives_effective_settings_and_git_provenance(tmp_path: Path) -> None:
    """pyseqrna_run_record.json must archive effective_settings and repository git commit metadata."""
    import json

    r1 = tmp_path / "s1_R1.fastq"
    r1.write_text("@r1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n", encoding="utf-8")
    r2 = tmp_path / "s2_R1.fastq"
    r2.write_text("@r2\nACGTACGTACGT\n+\nIIIIIIIIIIII\n", encoding="utf-8")
    input_tsv = tmp_path / "samples.tsv"
    input_tsv.write_text(
        f"SampleName\tReplication\tFactor\tRead1\nCtrl\tC1\tControl\t{r1.name}\nTrt\tT1\tTreated\t{r2.name}\n",
        encoding="utf-8",
    )
    genome_fa = tmp_path / "ref.fa"
    genome_fa.write_text(">chr1\n" + ("ACGT" * 50) + "\n", encoding="utf-8")
    gff_file = tmp_path / "ref.gff3"
    gff_file.write_text(
        "chr1\ttest\tgene\t1\t100\t.\t+\t.\tID=gene:G1\n"
        "chr1\ttest\tmRNA\t1\t100\t.\t+\t.\tID=transcript:T1;Parent=gene:G1\n"
        "chr1\ttest\texon\t1\t100\t.\t+\t.\tParent=transcript:T1\n",
        encoding="utf-8",
    )

    out_dir = tmp_path / "record_out"
    pipeline = Pipeline(
        input_file=str(input_tsv),
        samples_path=str(tmp_path),
        reference_genome=str(genome_fa),
        feature_file=str(gff_file),
        output_dir=str(out_dir),
        dryrun=True,
    )
    record_path = pipeline._write_run_record(success=True)
    record = json.loads(record_path.read_text(encoding="utf-8"))

    assert "effective_settings" in record
    eff = record["effective_settings"]
    assert eff["diffexp_tool"] == "pydiffexp"
    assert eff["diffexp_normalization"] == "median_ratio"
    assert eff["diffexp_dispersion"] == "map"
    assert eff["diffexp_test"] == "wald"
    assert eff["normalization_method"] == "rpkm"
    assert record["git"]["commit"] is not None
    assert len(str(record["git"]["commit"])) >= 7


def test_ora_background_excludes_ineligible_untested_genes_and_rejects_unmapped_explicit_background(
    tmp_path: Path,
) -> None:
    """ORA background must use only expressed/tested eligible genes per contrast and never fall back on unmapped IDs."""
    from pyseqrna.modules.annotation.core.pvalues_stats import run_ora_enrichment
    from pyseqrna.pipeline.runners.annotation import AnnotationRunner

    de_dir = tmp_path / "4.Differential_Expression"
    de_dir.mkdir(parents=True)
    all_genes = [f"G{i:03d}" for i in range(1, 101)]
    base_means = [100.0 if i <= 10 else 0.0 for i in range(1, 101)]
    lfcs = [2.5 if i <= 2 else (0.2 if i <= 10 else np.nan) for i in range(1, 101)]
    pvals = [1e-4 if i <= 2 else (0.5 if i <= 10 else np.nan) for i in range(1, 101)]
    fdrs = [1e-3 if i <= 2 else (0.7 if i <= 10 else np.nan) for i in range(1, 101)]
    pd.DataFrame(
        {
            "Gene": all_genes,
            "baseMean(T-C)": base_means,
            "logFC(T-C)": lfcs,
            "pvalue(T-C)": pvals,
            "FDR(T-C)": fdrs,
        }
    ).to_csv(de_dir / "All_gene_expression.tsv", sep="\t", index=False)

    ctx = SimpleNamespace(
        output_dir=str(tmp_path),
        diffexp_tool="pydiffexp",
        diffexp_test="wald",
        logger=LogManager(),
    )
    runner = AnnotationRunner(cast(Any, ctx))
    universe, _ranks, _dirs = runner._load_de_universe_and_ranks(de_dir)
    assert universe == all_genes[:10]
    assert len(universe) == 10

    terms_df = pd.DataFrame(
        {
            "ID": ["GO:0000001", "GO:0000002"],
            "Term": ["target_pathway", "other_pathway"],
            "Ontology": ["BP", "BP"],
            "Gene": [
                ",".join(["G001", "G002"]),
                ",".join(all_genes[2:100]),
            ],
        }
    )
    res_eligible = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["G001", "G002"],
        background_genes=universe,
        pvalue_cutoff=1.0,
        fdr_cutoff=1.0,
        min_geneset_size=2,
    )
    res_inflated = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["G001", "G002"],
        background_genes=all_genes,
        pvalue_cutoff=1.0,
        fdr_cutoff=1.0,
        min_geneset_size=2,
    )
    assert res_eligible.background_genes_total == 10
    p_elig = float(res_eligible.df.loc[res_eligible.df["GO ID"] == "GO:0000001", "FDR"].iloc[0])
    p_infl = float(res_inflated.df.loc[res_inflated.df["GO ID"] == "GO:0000001", "FDR"].iloc[0])
    assert p_elig > 0.04
    assert p_infl < 0.001

    res_unmapped = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["G001", "G002"],
        background_genes=["UNMAPPED_A", "UNMAPPED_B"],
        pvalue_cutoff=1.0,
        fdr_cutoff=1.0,
        min_geneset_size=2,
    )
    assert res_unmapped.empty
    assert res_unmapped.background_genes_total == 0
    assert res_unmapped.tested_terms == 0


def test_annotation_resume_preserves_saved_wald_signed_statistics_even_if_cli_diffexp_test_changes(
    tmp_path: Path,
) -> None:
    """Annotation rank extraction must not reinterpret saved signed Wald stats when CLI --diffexp-test=qlf is passed."""
    from pyseqrna.pipeline.runners.annotation import AnnotationRunner

    de_dir = tmp_path / "4.Differential_Expression"
    de_dir.mkdir(parents=True)
    pd.DataFrame(
        {
            "Gene": ["G_UP", "G_DOWN"],
            "baseMean(T-C)": [50.0, 50.0],
            "logFC(T-C)": [2.0, -2.0],
            "stat(T-C)": [4.0, -4.0],
            "pvalue(T-C)": [1e-4, 1e-4],
            "FDR(T-C)": [1e-3, 1e-3],
        }
    ).to_csv(de_dir / "All_gene_expression.tsv", sep="\t", index=False)

    ckpt = CheckpointManager(str(tmp_path), persist=False)
    ckpt.mark_stage_complete("differential", metadata={"tool": "pydiffexp", "diffexp_test": "wald"}, dry_run=True)

    # Simulate resuming annotation with --diffexp-test qlf on the CLI without re-running differential expression
    ctx = SimpleNamespace(
        output_dir=str(tmp_path),
        diffexp_tool="pydiffexp",
        diffexp_test="qlf",
        checkpoint_manager=ckpt,
        logger=LogManager(),
    )
    runner = AnnotationRunner(cast(Any, ctx))
    _u, ranks_by_comp, _d = runner._load_de_universe_and_ranks(de_dir)
    np.testing.assert_allclose(ranks_by_comp["T-C"].loc[["G_UP", "G_DOWN"]].to_numpy(), np.array([4.0, -4.0]))


def test_pyfeatcount_rejects_zero_shared_contigs_and_warns_on_partial_contig_overlap(tmp_path: Path) -> None:
    """PyFeatCount must fail when BAM @SQ and annotation share zero contigs, while counting valid shared contigs."""
    pysam = pytest.importorskip("pysam")
    from pyseqrna.modules.quantification.base import QuantificationError

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 1000, "SN": "chr1"}, {"LN": 1000, "SN": "chrUn_1"}]}
    bam_path = tmp_path / "one_frag.bam"
    seg = pysam.AlignedSegment()
    seg.query_name = "frag1"
    seg.query_sequence = "A" * 50
    seg.flag = 0
    seg.reference_id = 0
    seg.reference_start = 100
    seg.mapping_quality = 60
    seg.cigar = [(0, 50)]
    seg.query_qualities = pysam.qualitystring_to_array("I" * 50)
    seg.set_tag("NH", 1)
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_b:
        out_b.write(seg)
    pysam.index(str(bam_path))

    gtf_chr1 = tmp_path / "chr1.gtf"
    gtf_chr1.write_text('chr1\ttest\texon\t80\t200\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";\n', encoding="utf-8")
    q_ok = PyFeatCountQuantifier(
        bam_dict={"S1": str(bam_path)},
        annotation_file=str(gtf_chr1),
        out_dir=str(tmp_path / "ok_out"),
        stranded="no",
    )
    df_ok = q_ok.run()
    assert int(df_ok.loc[df_ok["Gene"] == "G1", "S1"].iloc[0]) == 1
    assert q_ok.sample_assignment_summaries["S1"]["BAM_Contigs_Unannotated"] == 1

    gtf_chr9 = tmp_path / "chr9.gtf"
    gtf_chr9.write_text('chr9\ttest\texon\t80\t200\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";\n', encoding="utf-8")
    q_bad = PyFeatCountQuantifier(
        bam_dict={"S1": str(bam_path)},
        annotation_file=str(gtf_chr9),
        out_dir=str(tmp_path / "bad_out"),
        stranded="no",
    )
    with pytest.raises(QuantificationError, match="Incompatible BAM and annotation contigs"):
        q_bad.run()


def test_resume_quantification_reruns_when_stranded_changes_and_failed_resume_updates_run_record(
    tmp_path: Path,
) -> None:
    """--resume quantification must re-run when --quant-stranded changes, and failed resume must write success=false."""
    import json

    pysam = pytest.importorskip("pysam")

    r1 = tmp_path / "c1_R1.fastq"
    r2 = tmp_path / "t1_R1.fastq"
    r1.write_text("@r1\n" + ("A" * 50) + "\n+\n" + ("I" * 50) + "\n", encoding="utf-8")
    r2.write_text("@r2\n" + ("A" * 50) + "\n+\n" + ("I" * 50) + "\n", encoding="utf-8")
    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text(
        f"SampleName\tReplication\tIdentifier\tFile1\nCtrl\tC1\tCtrl\t{r1.name}\nTrt\tT1\tTrt\t{r2.name}\n",
        encoding="utf-8",
    )
    genome_fa = tmp_path / "ref.fa"
    genome_fa.write_text(">chr1\n" + ("ACGT" * 100) + "\n", encoding="utf-8")
    gtf_path = tmp_path / "genes.gtf"
    gtf_path.write_text('chr1\ttest\texon\t50\t250\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";\n', encoding="utf-8")

    out_dir = tmp_path / "resume_run"
    bam_dir = out_dir / "2.Alignment" / "prepared_bams"
    bam_dir.mkdir(parents=True)
    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 400, "SN": "chr1"}]}
    bams = {}
    for sid in ("C1", "T1"):
        bp = bam_dir / f"{sid}.sorted.bam"
        seg = pysam.AlignedSegment()
        seg.query_name = f"{sid}_read1"
        seg.query_sequence = "A" * 50
        seg.flag = 0  # forward strand -> sense for stranded='yes', antisense for stranded='reverse'
        seg.reference_id = 0
        seg.reference_start = 80
        seg.mapping_quality = 60
        seg.cigar = [(0, 50)]
        seg.query_qualities = pysam.qualitystring_to_array("I" * 50)
        seg.set_tag("NH", 1)
        with pysam.AlignmentFile(str(bp), "wb", header=header) as out_b:
            out_b.write(seg)
        pysam.index(str(bp))
        bams[sid] = str(bp)

    ckpt = CheckpointManager(str(out_dir))
    ckpt.mark_stage_complete("alignment", metadata={"tool": "star", "output_files": bams})
    ckpt.mark_stage_complete("bam_preparation", metadata={"tool": "samtools", "output_files": bams})

    p1 = Pipeline(
        input_file=str(samples_tsv),
        samples_path=str(tmp_path),
        reference_genome=str(genome_fa),
        feature_file=str(gtf_path),
        output_dir=str(out_dir),
        resume="quantification",
        resume_policy="skip",
        quant_stranded="yes",
        run_multimapped_groups=False,
        normalize_counts=False,
        skip_diffexp=True,
        skip_functional_annotation=True,
        skip_report=True,
    )
    assert p1.run() is True
    df1 = pd.read_excel(out_dir / "3.Quantification" / "Raw_Counts.xlsx")
    assert int(df1.loc[df1["Gene"] == "G1", "C1"].iloc[0]) == 1
    rec1 = json.loads((out_dir / "pyseqrna_run_record.json").read_text(encoding="utf-8"))
    assert rec1["success"] is True

    # Resume with --quant-stranded reverse under default resume_policy=skip -> MUST re-run quantification!
    p2 = Pipeline(
        input_file=str(samples_tsv),
        samples_path=str(tmp_path),
        reference_genome=str(genome_fa),
        feature_file=str(gtf_path),
        output_dir=str(out_dir),
        resume="quantification",
        resume_policy="skip",
        quant_stranded="reverse",
        run_multimapped_groups=False,
        normalize_counts=False,
        skip_diffexp=True,
        skip_functional_annotation=True,
        skip_report=True,
    )
    assert p2.run() is True
    df2 = pd.read_excel(out_dir / "3.Quantification" / "Raw_Counts.xlsx")
    assert int(df2.loc[df2["Gene"] == "G1", "C1"].iloc[0]) == 0

    # Now move Raw_Counts.xlsx away and attempt --resume differential -> must fail AND overwrite run record with success=false
    moved = out_dir / "3.Quantification" / "Raw_Counts.xlsx.moved"
    (out_dir / "3.Quantification" / "Raw_Counts.xlsx").rename(moved)
    p3 = Pipeline(
        input_file=str(samples_tsv),
        samples_path=str(tmp_path),
        reference_genome=str(genome_fa),
        feature_file=str(gtf_path),
        output_dir=str(out_dir),
        resume="differential",
        resume_policy="skip",
    )
    assert p3.run() is False
    rec3 = json.loads((out_dir / "pyseqrna_run_record.json").read_text(encoding="utf-8"))
    assert rec3["success"] is False
    assert "quantification" in str(rec3["error"]).lower()
    history_records = sorted((out_dir / "run_records").glob("pyseqrna_run_record_*.json"))
    assert len(history_records) >= 3


def test_ensembl_resolver_distinguishes_exact_gff_header_match_from_assembly_fallback(tmp_path: Path) -> None:
    """EnsemblFTPResolver must label version mismatches on a matched assembly as gff_assembly_fallback."""
    from pyseqrna.modules.annotation.ensembl_ftp import EnsemblFTPResolver

    gff_fallback = tmp_path / "tair10_future_ver.gff3"
    gff_fallback.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "#!genome-version TAIR10",
                "#!genome-build-accession GCA_000001735.1",
                "#!genebuild-last-updated 2019-12",
                "1\ttest\tgene\t1\t100\t.\t+\t.\tID=gene:AT1G01010",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    resolver = EnsemblFTPResolver(cache_dir=str(tmp_path / "cache"), use_cache=False)
    resolved = resolver.resolve_release(species="athaliana", gff_path=str(gff_fallback))
    assert resolved.assembly_accession == "GCA_000001735.1"
    assert resolved.version == "2010_09"
    assert resolved.requested_version == "2019_12"
    assert resolved.selection_reason == "gff_assembly_fallback"


__author__ = "Naveen Duhan"
