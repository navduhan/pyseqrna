#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
End-to-End Tests for PySeqRNA Distributed SLURM Controller and Python Array Workers

Verifies:
    1. ``ResourceManager`` SLURM allocation detection (``SLURM_CPUS_PER_TASK``, ``SLURM_MEM_*``)
    2. Self-submitting SLURM controller (``pyseqrna.cli.slurm_controller``)
    3. ``run_python_slurm_tasks`` & ``python -m pyseqrna.utils.slurm_worker`` with a simulated scheduler
    4. Per-sample SLURM array parity for ``TrimmingStats``, ``AlignmentStats`` (BAM mode), and ``PyMMGAnalyzer``
    5. Per-sample ``PyFeatCount`` SLURM resource sizing and non-blocking guard
    6. Multi-contrast SLURM array sharding for ``Visualization`` and ``AnnotationRunner`` (ORA + GSEA)
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
import stat
import sys
from typing import Dict, Tuple

import numpy as np
import pandas as pd
import pytest

from pyseqrna.cli.argument_manager import ArgumentManager
from pyseqrna.cli.slurm_controller import should_submit_slurm_controller, submit_slurm_controller
from pyseqrna.modules.alignment import AlignmentStats
from pyseqrna.modules.pymmg.analyzer import PyMMGAnalyzer
from pyseqrna.modules.quantification.base import QuantificationError
from pyseqrna.modules.quantification.pyfeatcount import PyFeatCountQuantifier
from pyseqrna.modules.trimming import TrimmingStats
from pyseqrna.modules.visualization import Visualization
from pyseqrna.pipeline.pipeline import Pipeline
from pyseqrna.utils.checkpoint_manager import CheckpointManager
from pyseqrna.utils.command_executor import CommandExecutor
from pyseqrna.utils.resource_manager import ResourceManager
from pyseqrna.utils.slurm_worker import run_python_slurm_tasks


def _install_simulated_slurm(
    bin_dir: Path,
    execute_jobs: bool = True,
) -> Path:
    """
    Create executable ``scontrol``, ``sinfo``, ``sbatch``, ``squeue``, and ``sacct`` scripts
    that parse ``#SBATCH --array=...`` and execute real generated SLURM array scripts locally.
    """
    bin_dir.mkdir(parents=True, exist_ok=True)
    state_dir = bin_dir / "slurm_state"
    state_dir.mkdir(parents=True, exist_ok=True)

    def _write_exec(name: str, body: str) -> None:
        target = bin_dir / name
        target.write_text(body, encoding="utf-8")
        target.chmod(target.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    _write_exec(
        "scontrol",
        f"#!{sys.executable}\nimport sys\nprint('Slurmctld(primary) at sim-host is UP')\nsys.exit(0)\n",
    )
    _write_exec(
        "sinfo",
        f"#!{sys.executable}\nimport sys\nprint('compute*')\nsys.exit(0)\n",
    )
    _write_exec(
        "squeue",
        f"#!{sys.executable}\nimport sys\nsys.exit(0)\n",
    )
    _write_exec(
        "sacct",
        f"""#!{sys.executable}
import pathlib, sys
state_dir = pathlib.Path({str(state_dir)!r})
args = sys.argv[1:]
job_id = ""
for idx, tok in enumerate(args):
    if tok == "-j" and idx + 1 < len(args):
        job_id = args[idx + 1].split("_")[0]
state_file = state_dir / f"{{job_id}}.state"
if state_file.exists():
    print(state_file.read_text().strip())
else:
    print("COMPLETED")
sys.exit(0)
""",
    )
    cpu_m_pattern = r"^#SBATCH\s+--cpus-per-task=(\d+)"
    _write_exec(
        "sbatch",
        f"""#!{sys.executable}
import os, pathlib, re, subprocess, sys

state_dir = pathlib.Path({str(state_dir)!r})
execute_jobs = {bool(execute_jobs)!r}
counter_file = state_dir / "next_id"
job_id = int(counter_file.read_text().strip()) + 1 if counter_file.exists() else 5001
counter_file.write_text(str(job_id))

script_arg = [a for a in sys.argv[1:] if not a.startswith("-")][-1]
script_path = pathlib.Path(script_arg)
text = script_path.read_text(encoding="utf-8")

cpus_m = re.search({cpu_m_pattern!r}, text, flags=re.M)
cpus = cpus_m.group(1) if cpus_m else "1"
out_m = re.search(r"^#SBATCH\\s+--output=(.+)$", text, flags=re.M)
err_m = re.search(r"^#SBATCH\\s+--error=(.+)$", text, flags=re.M)

arr_m = re.search(r"^#SBATCH\\s+--array=(\\d+)-(\\d+)", text, flags=re.M)
state = "COMPLETED"

if execute_jobs:
    if arr_m:
        start_idx, end_idx = int(arr_m.group(1)), int(arr_m.group(2))
        for task_idx in range(start_idx, end_idx + 1):
            env = dict(os.environ)
            env["PYSEQRNA_PYTHON"] = {sys.executable!r}
            env["SLURM_JOB_ID"] = f"{{job_id}}_{{task_idx}}"
            env["SLURM_ARRAY_JOB_ID"] = str(job_id)
            env["SLURM_ARRAY_TASK_ID"] = str(task_idx)
            env["SLURM_CPUS_PER_TASK"] = cpus
            proc = subprocess.run(["/bin/bash", str(script_path)], env=env, stdin=subprocess.DEVNULL)
            if proc.returncode != 0:
                state = "FAILED"
    else:
        env = dict(os.environ)
        env["PYSEQRNA_PYTHON"] = {sys.executable!r}
        env["SLURM_JOB_ID"] = str(job_id)
        env["SLURM_CPUS_PER_TASK"] = cpus
        out_handle = None
        err_handle = None
        try:
            if out_m:
                out_path = pathlib.Path(out_m.group(1).strip())
                out_path.parent.mkdir(parents=True, exist_ok=True)
                out_handle = open(out_path, "w", encoding="utf-8")
            if err_m:
                err_path = pathlib.Path(err_m.group(1).strip())
                err_path.parent.mkdir(parents=True, exist_ok=True)
                err_handle = open(err_path, "w", encoding="utf-8")
            proc = subprocess.run(
                ["/bin/bash", str(script_path)],
                env=env,
                stdin=subprocess.DEVNULL,
                stdout=out_handle,
                stderr=err_handle,
            )
            if proc.returncode != 0:
                state = "FAILED"
        finally:
            if out_handle is not None:
                out_handle.close()
            if err_handle is not None:
                err_handle.close()

(state_dir / f"{{job_id}}.state").write_text(state)
(state_dir / f"{{job_id}}.script").write_text(str(script_path))
print(f"Submitted batch job {{job_id}}")
sys.exit(0)
""",
    )
    return state_dir


def _fast_slurm_cfg() -> Dict[str, str]:
    """Return fast-polling SLURM config dictionary for simulated scheduler tests."""
    return {
        "partition": "compute",
        "time": "01:00:00",
        "cpus": "2",
        "memory": "4",
        "array_max_parallel": "4",
        "initial_delay": "0",
        "check_interval": "1",
        "wait_timeout_seconds": "60",
    }


def _top_level_square_worker(label: str, value: int, offset: int = 0) -> Tuple[str, int, str]:
    """Picklable top-level worker used to test run_python_slurm_tasks."""
    return label, (value * value) + offset, os.environ.get("SLURM_CPUS_PER_TASK", "")


def test_resource_manager_respects_slurm_cpu_and_memory_env(monkeypatch: pytest.MonkeyPatch) -> None:
    """ResourceManager must honor SLURM_CPUS_PER_TASK and SLURM_MEM_PER_NODE/CPU."""
    rm = ResourceManager(logging.getLogger("test_rm_slurm"))
    monkeypatch.setenv("SLURM_CPUS_PER_TASK", "6")
    monkeypatch.setenv("SLURM_MEM_PER_NODE", "24576")
    assert rm._safe_cpu_count() == 6
    assert rm.get_cpu_count(1.0) == 6
    assert pytest.approx(rm._safe_memory_gb(), rel=1e-3) == 24.0

    monkeypatch.delenv("SLURM_MEM_PER_NODE")
    monkeypatch.setenv("SLURM_MEM_PER_CPU", "2048")
    assert pytest.approx(rm._safe_memory_gb(), rel=1e-3) == 12.0


def test_self_submitting_slurm_controller_submission(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """CLI controller helper submits a single coordinator SLURM job when outside SLURM_JOB_ID."""
    bin_dir = tmp_path / "sim_bin"
    state_dir = _install_simulated_slurm(bin_dir, execute_jobs=False)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    monkeypatch.delenv("SLURM_JOB_ID", raising=False)
    monkeypatch.delenv("PYSEQRNA_CONTROLLER_SUBMITTED", raising=False)

    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text("sampleName\tsampleID\tFactor\nS1\t1\tCtrl\n", encoding="utf-8")
    genome_fa = tmp_path / "genome.fa"
    genome_fa.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    genes_gff = tmp_path / "genes.gff3"
    genes_gff.write_text("##gff-version 3\n", encoding="utf-8")
    outdir = tmp_path / "controller_out"

    argv = [
        str(samples_tsv),
        str(reads_dir),
        str(genome_fa),
        str(genes_gff),
        "--outdir",
        str(outdir),
        "--slurm",
        "--threads",
        "6",
        "--memory",
        "24",
    ]
    monkeypatch.setattr("sys.argv", ["pyseqrna", *argv])
    args = ArgumentManager().parse_args()
    assert should_submit_slurm_controller(args) is True

    rc = submit_slurm_controller(args, argv)
    assert rc == 0

    controller_script = outdir / "logs" / "pyseqrna_controller.slurm"
    assert controller_script.is_file()
    script_body = controller_script.read_text(encoding="utf-8")
    assert "#SBATCH --cpus-per-task=6" in script_body
    assert "#SBATCH --mem=24G" in script_body
    assert "--no-slurm-submit-controller" in script_body
    assert "PYSEQRNA_CONTROLLER_SUBMITTED=1" in script_body
    assert (state_dir / "5002.script").exists() or (state_dir / "5001.script").exists()

    # Inside SLURM_JOB_ID, controller must NOT re-submit itself
    monkeypatch.setenv("SLURM_JOB_ID", "5002")
    assert should_submit_slurm_controller(args) is False


def test_run_python_slurm_tasks_executes_array_and_cleans_manifest(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """run_python_slurm_tasks executes picklable callables via SLURM array and returns exact results."""
    bin_dir = tmp_path / "sim_bin"
    _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    work_out = tmp_path / "worker_out"
    tasks = {
        "Sample_01": (_top_level_square_worker, ("Sample_01", 5), {"offset": 1}),
        "Cond A/1 vs Cond B/2": (_top_level_square_worker, ("Cond A/1 vs Cond B/2", 7), {"offset": 2}),
        "Sample_03": (_top_level_square_worker, ("Sample_03", 9), {"offset": 3}),
    }
    results = run_python_slurm_tasks(
        tasks=tasks,
        outdir=work_out,
        tool_name="unit_worker",
        slurm_config=_fast_slurm_cfg(),
    )
    assert results["Sample_01"] == ("Sample_01", 26, "2")
    assert results["Cond A/1 vs Cond B/2"] == ("Cond A/1 vs Cond B/2", 51, "2")
    assert results["Sample_03"] == ("Sample_03", 84, "2")
    # Temporary .slurm_pyworker_* directory must be cleaned up
    assert not list(work_out.glob(".slurm_pyworker_*"))


def _write_fastq(path: Path, sequences: list[str]) -> None:
    lines = []
    for idx, seq in enumerate(sequences):
        lines.extend([f"@read_{idx}", seq, "+", "I" * len(seq)])
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def _build_synthetic_bam_and_gff(base_dir: Path) -> Tuple[Path, Dict[str, str]]:
    """Create a 2-chromosome GFF3 and 2 coordinate-sorted BAMs with unique and paralog multi-mapped reads."""
    pysam = pytest.importorskip("pysam")
    gff = base_dir / "test.gff3"
    gff.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\ttest\tgene\t100\t300\t.\t+\t.\tID=GENE_A",
                "chr1\ttest\texon\t100\t300\t.\t+\t.\tID=GENE_A.e1;Parent=GENE_A",
                "chr1\ttest\tgene\t500\t700\t.\t+\t.\tID=GENE_B",
                "chr1\ttest\texon\t500\t700\t.\t+\t.\tID=GENE_B.e1;Parent=GENE_B",
                "chr1\ttest\tgene\t900\t1100\t.\t+\t.\tID=GENE_U",
                "chr1\ttest\texon\t900\t1100\t.\t+\t.\tID=GENE_U.e1;Parent=GENE_U",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 2000, "SN": "chr1"}]}
    bam_map: Dict[str, str] = {}
    for s_idx, sample_id in enumerate(("S1", "S2"), start=1):
        unsorted_bam = base_dir / f"{sample_id}.unsorted.bam"
        sorted_bam = base_dir / f"{sample_id}.sorted.bam"
        with pysam.AlignmentFile(str(unsorted_bam), "wb", header=header) as out_bam:
            # Multi-mapped reads shared between paralogs GENE_A (pos 120) and GENE_B (pos 520)
            for r_i in range(6 * s_idx):
                a1 = pysam.AlignedSegment()
                a1.query_name = f"mm_{sample_id}_{r_i}"
                a1.query_sequence = "A" * 50
                a1.flag = 0
                a1.reference_id = 0
                a1.reference_start = 120
                a1.mapping_quality = 3
                a1.cigar = ((0, 50),)
                a1.query_qualities = pysam.qualitystring_to_array("I" * 50)
                a1.set_tag("NH", 2)
                out_bam.write(a1)

                a2 = pysam.AlignedSegment()
                a2.query_name = f"mm_{sample_id}_{r_i}"
                a2.query_sequence = "A" * 50
                a2.flag = 256  # secondary alignment
                a2.reference_id = 0
                a2.reference_start = 520
                a2.mapping_quality = 3
                a2.cigar = ((0, 50),)
                a2.query_qualities = pysam.qualitystring_to_array("I" * 50)
                a2.set_tag("NH", 2)
                out_bam.write(a2)

            # Unique reads on GENE_U (pos 920)
            for u_i in range(4 * s_idx):
                u = pysam.AlignedSegment()
                u.query_name = f"uniq_{sample_id}_{u_i}"
                u.query_sequence = "C" * 50
                u.flag = 0
                u.reference_id = 0
                u.reference_start = 920
                u.mapping_quality = 60
                u.cigar = ((0, 50),)
                u.query_qualities = pysam.qualitystring_to_array("I" * 50)
                u.set_tag("NH", 1)
                out_bam.write(u)

        pysam.sort("-o", str(sorted_bam), str(unsorted_bam))
        pysam.index(str(sorted_bam))
        unsorted_bam.unlink()
        bam_map[sample_id] = str(sorted_bam)

    return gff, bam_map


def test_trimming_stats_matches_local_on_simulated_slurm(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """TrimmingStats produces identical results on SLURM per-sample arrays vs local execution."""
    bin_dir = tmp_path / "sim_bin"
    _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    fq_dir = tmp_path / "fastqs"
    fq_dir.mkdir()
    samples_dict: Dict[str, list[str]] = {}
    trimmed_dict: Dict[str, list[str]] = {}
    for idx, sid in enumerate(("S1", "S2"), start=1):
        r1 = fq_dir / f"{sid}_R1.fq"
        r2 = fq_dir / f"{sid}_R2.fq"
        t1 = fq_dir / f"{sid}_trim_R1.fq"
        t2 = fq_dir / f"{sid}_trim_R2.fq"
        _write_fastq(r1, ["ACGT" * 15] * (10 * idx))
        _write_fastq(r2, ["TGCA" * 15] * (10 * idx))
        _write_fastq(t1, ["ACGT" * 14] * (9 * idx))
        _write_fastq(t2, ["TGCA" * 14] * (9 * idx))
        samples_dict[sid] = [str(idx), "Cond", str(r1), str(r2)]
        trimmed_dict[sid] = [str(t1), str(t2)]

    ts_local = TrimmingStats(
        samples_dict=samples_dict,
        trimmed_dict=trimmed_dict,
        out_dir=str(tmp_path / "ts_local"),
        paired=True,
        cpu_threads=2,
        slurm=False,
    )
    ts_slurm = TrimmingStats(
        samples_dict=samples_dict,
        trimmed_dict=trimmed_dict,
        out_dir=str(tmp_path / "ts_slurm"),
        paired=True,
        cpu_threads=2,
        slurm=True,
        slurm_config=_fast_slurm_cfg(),
    )
    assert ts_local.calculate_statistics() == ts_slurm.calculate_statistics()


def test_bam_python_stages_match_local_on_simulated_slurm(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """AlignmentStats (BAM mode) and PyMMGAnalyzer produce identical results on SLURM arrays."""
    pytest.importorskip("pysam")
    bin_dir = tmp_path / "sim_bin"
    _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    fq_dir = tmp_path / "fastqs_bam"
    fq_dir.mkdir()
    samples_dict: Dict[str, list[str]] = {}
    trimmed_dict: Dict[str, list[str]] = {}
    for idx, sid in enumerate(("S1", "S2"), start=1):
        r1 = fq_dir / f"{sid}_R1.fq"
        t1 = fq_dir / f"{sid}_trim_R1.fq"
        _write_fastq(r1, ["ACGT" * 15] * (10 * idx))
        _write_fastq(t1, ["ACGT" * 14] * (10 * idx))
        samples_dict[sid] = [str(idx), "Cond", str(r1)]
        trimmed_dict[sid] = [str(t1)]

    gff_path, bam_map = _build_synthetic_bam_and_gff(tmp_path)
    as_local = AlignmentStats(
        sample_dict=samples_dict,
        trimmed_dict=trimmed_dict,
        bam_dict=bam_map,
        out_dir=str(tmp_path / "as_local"),
        cpu_threads=2,
        paired=False,
        source="bam",
        slurm=False,
    )
    as_slurm = AlignmentStats(
        sample_dict=samples_dict,
        trimmed_dict=trimmed_dict,
        bam_dict=bam_map,
        out_dir=str(tmp_path / "as_slurm"),
        cpu_threads=2,
        paired=False,
        source="bam",
        slurm=True,
        slurm_config=_fast_slurm_cfg(),
    )
    local_align_stats = as_local.calculate_statistics()
    slurm_align_stats = as_slurm.calculate_statistics()
    assert {k: vars(v) for k, v in local_align_stats.items()} == {k: vars(v) for k, v in slurm_align_stats.items()}

    mmg_local = PyMMGAnalyzer(
        bam_files=bam_map,
        gff_file=str(gff_path),
        out_dir=str(tmp_path / "mmg_local"),
        min_count=3,
        percent_sample=0.5,
        export_fasta=False,
        cpu_threads=2,
        slurm=False,
    )
    mmg_slurm = PyMMGAnalyzer(
        bam_files=bam_map,
        gff_file=str(gff_path),
        out_dir=str(tmp_path / "mmg_slurm"),
        min_count=3,
        percent_sample=0.5,
        export_fasta=False,
        cpu_threads=2,
        slurm=True,
        slurm_config=_fast_slurm_cfg(),
    )
    df_local = mmg_local.analyze_multimapped_groups()
    df_slurm = mmg_slurm.analyze_multimapped_groups()
    assert not df_local.empty
    pd.testing.assert_frame_equal(df_local, df_slurm)


def test_pyfeatcount_slurm_resource_sizing_and_nonblocking_guard(tmp_path: Path) -> None:
    """PyFeatCount rejects non-blocking SLURM and Pipeline sizes per-sample quantification arrays cleanly."""
    gff_path = tmp_path / "dummy.gff3"
    gff_path.write_text(
        "##gff-version 3\nchr1\ttest\tgene\t100\t300\t.\t+\t.\tID=GENE_A\nchr1\ttest\texon\t100\t300\t.\t+\t.\tParent=GENE_A\n",
        encoding="utf-8",
    )
    bam_stub = tmp_path / "S1.bam"
    bam_stub.write_bytes(b"BAM\x01")
    quant = PyFeatCountQuantifier(
        bam_dict={"S1": str(bam_stub)},
        annotation_file=str(gff_path),
        out_dir=str(tmp_path / "pfc_nb"),
        slurm=True,
        slurm_config={"wait_for_completion": "false"},
    )
    with pytest.raises(QuantificationError, match="wait_for_completion=false"):
        quant._run_slurm_quantification()

    reads_dir = tmp_path / "reads"
    reads_dir.mkdir(exist_ok=True)
    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text("sampleName\tsampleID\tFactor\nS1\t1\tA\nS2\t2\tB\n", encoding="utf-8")
    genome_fa = tmp_path / "genome.fa"
    genome_fa.write_text(">chr1\n" + ("ACGT" * 500) + "\n", encoding="utf-8")

    pipeline = Pipeline(
        input_file=str(samples_tsv),
        samples_path=str(reads_dir),
        reference_genome=str(genome_fa),
        feature_file=str(gff_path),
        output_dir=str(tmp_path / "pipe_out"),
        threads=32,
        memory=128,
        slurm=True,
        slurm_cpus_per_task=0,
        slurm_memory_per_task=0,
        slurm_array_max_parallel=6,
        dryrun=True,
    )
    task_cpus, task_cfg = pipeline._get_sample_parallel_resources("pyfeatcount", 12)
    assert task_cpus == 2
    assert task_cfg["cpus"] == "2"
    assert task_cfg["memory"] == "8"
    assert task_cfg["array_max_parallel"] == "6"


def test_multi_contrast_visualization_and_annotation_slurm_shards(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Visualization and AnnotationRunner shard multi-contrast plots and ORA/GSEA across SLURM arrays."""
    bin_dir = tmp_path / "sim_bin"
    _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    rng = np.random.default_rng(42)
    genes = [f"GENE_{i:03d}" for i in range(1, 61)]
    de_df = pd.DataFrame(
        {
            "Gene": genes,
            "logFC(A-B)": np.concatenate([np.full(15, 2.5), np.full(15, -2.2), rng.normal(0, 0.3, 30)]),
            "pvalue(A-B)": np.concatenate([np.full(30, 1e-5), np.linspace(0.1, 0.9, 30)]),
            "FDR(A-B)": np.concatenate([np.full(30, 1e-4), np.linspace(0.2, 0.95, 30)]),
            "logFC(C-B)": np.concatenate([rng.normal(0, 0.3, 30), np.full(15, 2.8), np.full(15, -2.4)]),
            "pvalue(C-B)": np.concatenate([np.linspace(0.1, 0.9, 30), np.full(30, 2e-5)]),
            "FDR(C-B)": np.concatenate([np.linspace(0.2, 0.95, 30), np.full(30, 2e-4)]),
        }
    )
    norm_df = pd.DataFrame(
        {
            "Gene": genes,
            "S1": rng.uniform(10, 500, 60),
            "S2": rng.uniform(10, 500, 60),
            "S3": rng.uniform(10, 500, 60),
        }
    )

    run_dir = tmp_path / "pipeline_run"
    de_dir = run_dir / "4.Differential_Expression"
    diff_genes_dir = de_dir / "diff_genes"
    diff_genes_dir.mkdir(parents=True)
    norm_dir = run_dir / "4.Normalization"
    norm_dir.mkdir(parents=True)

    de_tsv = de_dir / "All_gene_expression.tsv"
    de_df.to_csv(de_tsv, sep="\t", index=False)
    norm_tsv = norm_dir / "RPKM_normalized_counts.tsv"
    norm_df.to_csv(norm_tsv, sep="\t", index=False)

    (diff_genes_dir / "A-B.txt").write_text("\n".join(genes[:20]) + "\n", encoding="utf-8")
    (diff_genes_dir / "A-B_up.txt").write_text("\n".join(genes[:12]) + "\n", encoding="utf-8")
    (diff_genes_dir / "A-B_down.txt").write_text("\n".join(genes[12:20]) + "\n", encoding="utf-8")
    (diff_genes_dir / "C-B.txt").write_text("\n".join(genes[30:50]) + "\n", encoding="utf-8")
    (diff_genes_dir / "C-B_up.txt").write_text("\n".join(genes[30:42]) + "\n", encoding="utf-8")
    (diff_genes_dir / "C-B_down.txt").write_text("\n".join(genes[42:50]) + "\n", encoding="utf-8")

    # 1. Multi-contrast Visualization SLURM sharding
    viz_out = tmp_path / "viz_slurm"
    vis = Visualization(outdir=str(viz_out), slurm=True, slurm_config=_fast_slurm_cfg())
    vis.run(
        norm_counts_file=str(norm_tsv),
        de_results_file=str(de_tsv),
        pca_plot=False,
        tsne_plot=False,
        sample_qc_plot=False,
        rle_plot=False,
        deg_heatmap=False,
        venn=False,
        upset=False,
        stringtie_summary_plot=False,
        volcano_plot=True,
        ma_plot=True,
        de_diagnostic_plots=True,
    )
    assert (viz_out / "Volcano_Plots" / "A-B_volcano.png").is_file()
    assert (viz_out / "Volcano_Plots" / "C-B_volcano.png").is_file()
    assert (viz_out / "MA_Plots" / "A-B_ma.png").is_file()
    assert (viz_out / "MA_Plots" / "C-B_ma.png").is_file()
    assert (viz_out / "DE_Diagnostics" / "A-B_pvalue_histogram.png").is_file()
    assert (viz_out / "DE_Diagnostics" / "C-B_pvalue_histogram.png").is_file()

    # 2. Multi-contrast AnnotationRunner SLURM sharding (offline GMT)
    gmt_file = tmp_path / "custom_sets.gmt"
    gmt_file.write_text(
        "\n".join(
            [
                "GO:0000001\tCell Cycle Control\t" + "\t".join(genes[:15]),
                "GO:0000002\tStress Response\t" + "\t".join(genes[30:45]),
                "GO:0000003\tHousekeeping\t" + "\t".join(genes[15:30]),
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    reads_dir = tmp_path / "reads_ann"
    reads_dir.mkdir(exist_ok=True)
    samples_tsv = tmp_path / "samples_ann.tsv"
    samples_tsv.write_text(
        "sampleName\tsampleID\tFactor\nS1\t1\tA\nS2\t2\tB\nS3\t3\tC\n",
        encoding="utf-8",
    )
    genome_fa = tmp_path / "genome_ann.fa"
    genome_fa.write_text(">chr1\nACGTACGT\n", encoding="utf-8")
    genes_gff = tmp_path / "genes_ann.gff3"
    genes_gff.write_text("##gff-version 3\n", encoding="utf-8")

    pipeline = Pipeline(
        input_file=str(samples_tsv),
        samples_path=str(reads_dir),
        reference_genome=str(genome_fa),
        feature_file=str(genes_gff),
        output_dir=str(run_dir),
        slurm=True,
        gene_ontology=True,
        kegg_pathway=True,
        gmt_file=str(gmt_file),
        run_gsea=True,
        skip_functional_annotation=False,
        add_gene_names=False,
    )
    # Use fast polling interval for the simulated SLURM scheduler
    monkeypatch.setattr(
        pipeline,
        "_get_sample_parallel_resources",
        lambda _stage, _cnt: (2, _fast_slurm_cfg()),
    )
    pipeline.checkpoint_manager = CheckpointManager(str(run_dir), logger=pipeline.logger.logger)
    pipeline.checkpoint_manager.mark_stage_complete(
        "differential",
        metadata={"output_file": str(de_tsv)},
    )
    assert pipeline.annotation.run_annotation() is True
    assert (run_dir / "6.Functional_Annotation" / "Gene_Ontology" / "GO_Summary.tsv").is_file()
    assert (run_dir / "6.Functional_Annotation" / "KEGG_Pathway" / "KEGG_Summary.tsv").is_file()
    assert (run_dir / "6.Functional_Annotation" / "Gene_Ontology" / "A-B_GO_directional_dotplot.png").is_file()
    assert (run_dir / "6.Functional_Annotation" / "KEGG_Pathway" / "C-B_KEGG_directional_dotplot.png").is_file()


def test_cli_self_submitting_controller_fresh_outdir_and_existing_dir_guard(
    tmp_path: Path,
) -> None:
    """
    End-to-end CLI regression test:
    1. ``python -m pyseqrna ... --outdir <fresh_path> --slurm`` creates ``<outdir>/logs`` on the login node,
       and the submitted non-interactive SLURM batch job claims ``<outdir>`` cleanly without ``FileExistsError``.
    2. A second non-interactive CLI run against the now-existing ``<outdir>`` without ``--force`` fails fast
       on the login node without submitting another SLURM batch job.
    3. A third non-interactive CLI run with ``--force`` overwrites cleanly before submission and succeeds.
    """
    import subprocess

    bin_dir = tmp_path / "sim_bin"
    state_dir = _install_simulated_slurm(bin_dir, execute_jobs=True)

    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    _write_fastq(reads_dir / "S1_R1.fastq", ["ACGT" * 15] * 5)
    _write_fastq(reads_dir / "S2_R1.fastq", ["TGCA" * 15] * 5)

    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text(
        "sampleName\tsampleID\tFactor\tFile1\nS1\t1\tCtrl\tS1_R1.fastq\nS2\t2\tTreat\tS2_R1.fastq\n",
        encoding="utf-8",
    )
    genome_fa = tmp_path / "genome.fa"
    genome_fa.write_text(">chr1\n" + ("ACGT" * 50) + "\n", encoding="utf-8")
    genes_gff = tmp_path / "genes.gff3"
    genes_gff.write_text(
        "##gff-version 3\nchr1\ttest\tgene\t1\t100\t.\t+\t.\tID=G1\nchr1\ttest\texon\t1\t100\t.\t+\t.\tParent=G1\n",
        encoding="utf-8",
    )

    fresh_outdir = tmp_path / "fresh_cli_slurm_out"
    assert not fresh_outdir.exists()

    repo_root = Path(__file__).resolve().parents[1]
    env = dict(os.environ)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    env.pop("SLURM_JOB_ID", None)
    env.pop("PYSEQRNA_CONTROLLER_SUBMITTED", None)
    env.pop("PYSEQRNA_CONTROLLER_BOOTSTRAP", None)

    base_cmd = [
        sys.executable,
        "-m",
        "pyseqrna",
        str(samples_tsv),
        str(reads_dir),
        str(genome_fa),
        str(genes_gff),
        "--outdir",
        str(fresh_outdir),
        "--slurm",
        "--skip-quality",
        "--skip-trim",
        "--skip-alignment",
        "--skip-quantification",
        "--skip-normalization",
        "--no-clustering",
        "--no-coexpression",
        "--skip-diffexp",
        "--skip-functional-annotation",
    ]

    # 1. Fresh outdir from CLI must submit and succeed inside the batch job
    first = subprocess.run(
        base_cmd,
        cwd=str(repo_root),
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
    )
    assert first.returncode == 0, f"CLI failed:\nSTDOUT:\n{first.stdout}\nSTDERR:\n{first.stderr}"
    assert "Submitted PySeqRNA as SLURM controller job 5001" in first.stdout

    controller_out = fresh_outdir / "logs" / "pyseqrna_controller.slurm.out"
    controller_err = fresh_outdir / "logs" / "pyseqrna_controller.slurm.err"
    assert controller_out.is_file()
    out_text = controller_out.read_text(encoding="utf-8")
    err_text = controller_err.read_text(encoding="utf-8") if controller_err.exists() else ""
    assert "Status: SUCCESS" in out_text, f"Batch job failed:\nOUT:\n{out_text}\nERR:\n{err_text}"
    assert "Output directory already exists" not in out_text
    assert "Output directory already exists" not in err_text
    assert not (fresh_outdir / "logs" / ".pyseqrna_controller_bootstrap").exists()
    assert (fresh_outdir / "1.Quality_and_trimming").is_dir()
    assert (state_dir / "5001.state").read_text(encoding="utf-8").strip() == "COMPLETED"

    # 2. Second non-interactive run against existing outdir without --force must fail fast on login node
    second = subprocess.run(
        base_cmd,
        cwd=str(repo_root),
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
    )
    assert second.returncode != 0
    assert "Output directory already exists" in (second.stdout + second.stderr)
    assert not (state_dir / "5002.script").exists(), "Should not submit a second SLURM job on existing outdir"

    # 3. Third non-interactive run with --force and --slurm-wait-controller must overwrite cleanly and succeed
    third = subprocess.run(
        [*base_cmd, "--force", "--slurm-wait-controller", "--slurm-wait-timeout-hours", "0.05"],
        cwd=str(repo_root),
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
    )
    assert third.returncode == 0, f"Forced CLI run failed:\n{third.stdout}\n{third.stderr}"
    assert "PySeqRNA SLURM controller completed" in third.stdout
    assert (state_dir / "5002.state").read_text(encoding="utf-8").strip() == "COMPLETED"
    assert "Status: SUCCESS" in controller_out.read_text(encoding="utf-8")


def test_slurm_retry_ignores_previous_job_success_and_failure(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Asynchronous SLURM retry regression test (single jobs and array jobs, including JobFileAppend=1):
    - A retry queued while a previous run's ``Status: FAILED`` log sits on disk must NOT fail early.
    - A retry queued while a previous run's ``Status: SUCCESS`` log sits on disk must NOT succeed early
      when the new job itself fails.
    """
    bin_dir = tmp_path / "async_sim_bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    state_dir = bin_dir / "state"
    state_dir.mkdir(parents=True, exist_ok=True)

    def _write_exec(name: str, body: str) -> None:
        target = bin_dir / name
        target.write_text(body, encoding="utf-8")
        target.chmod(target.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    _write_exec("scontrol", f"#!{sys.executable}\nprint('Slurmctld(primary) is UP')\n")
    _write_exec("sinfo", f"#!{sys.executable}\nprint('compute*')\n")
    _write_exec(
        "squeue",
        f"""#!{sys.executable}
import pathlib, sys
state_dir = pathlib.Path({str(state_dir)!r})
args = sys.argv[1:]
job_id = ""
for idx, tok in enumerate(args):
    if tok == "-j" and idx + 1 < len(args):
        job_id = args[idx + 1].split("_")[0]
st_file = state_dir / f"{{job_id}}.squeue"
if st_file.exists():
    txt = st_file.read_text().strip()
    if txt:
        print(txt)
""",
    )
    _write_exec(
        "sacct",
        f"""#!{sys.executable}
import pathlib, sys
state_dir = pathlib.Path({str(state_dir)!r})
args = sys.argv[1:]
job_id = ""
for idx, tok in enumerate(args):
    if tok == "-j" and idx + 1 < len(args):
        job_id = args[idx + 1].split("_")[0]
st_file = state_dir / f"{{job_id}}.sacct"
if st_file.exists():
    print(st_file.read_text().strip())
""",
    )
    # Background sbatch that leaves job PENDING for 0.35s before executing (and appends like JobFileAppend=1)
    runner_helper = bin_dir / "_bg_runner.py"
    runner_helper.write_text(
        """import os, pathlib, re, subprocess, sys, time

state_dir = pathlib.Path(sys.argv[1])
job_id = sys.argv[2]
script_path = pathlib.Path(sys.argv[3])
time.sleep(0.35)

text = script_path.read_text(encoding="utf-8")
out_m = re.search(r"^#SBATCH\\s+--output=(.+)$", text, flags=re.M)
err_m = re.search(r"^#SBATCH\\s+--error=(.+)$", text, flags=re.M)
arr_m = re.search(r"^#SBATCH\\s+--array=(\\d+)-(\\d+)", text, flags=re.M)
final_state = "COMPLETED"

if arr_m:
    s_idx, e_idx = int(arr_m.group(1)), int(arr_m.group(2))
    for t_idx in range(s_idx, e_idx + 1):
        env = dict(os.environ)
        env["PYSEQRNA_PYTHON"] = sys.executable
        env["SLURM_JOB_ID"] = f"{job_id}_{t_idx}"
        env["SLURM_ARRAY_JOB_ID"] = str(job_id)
        env["SLURM_ARRAY_TASK_ID"] = str(t_idx)
        proc = subprocess.run(["/bin/bash", str(script_path)], env=env, stdin=subprocess.DEVNULL)
        if proc.returncode != 0:
            final_state = "FAILED"
else:
    env = dict(os.environ)
    env["PYSEQRNA_PYTHON"] = sys.executable
    env["SLURM_JOB_ID"] = str(job_id)
    out_h = open(out_m.group(1).strip(), "a", encoding="utf-8") if out_m else None
    err_h = open(err_m.group(1).strip(), "a", encoding="utf-8") if err_m else None
    try:
        proc = subprocess.run(["/bin/bash", str(script_path)], env=env, stdin=subprocess.DEVNULL, stdout=out_h, stderr=err_h)
        if proc.returncode != 0:
            final_state = "FAILED"
    finally:
        if out_h:
            out_h.close()
        if err_h:
            err_h.close()

(state_dir / f"{job_id}.sacct").write_text(final_state)
(state_dir / f"{job_id}.squeue").unlink(missing_ok=True)
""",
        encoding="utf-8",
    )
    _write_exec(
        "sbatch",
        f"""#!{sys.executable}
import os, pathlib, re, subprocess, sys
state_dir = pathlib.Path({str(state_dir)!r})
counter = state_dir / "next_id"
job_id = int(counter.read_text().strip()) + 1 if counter.exists() else 7001
counter.write_text(str(job_id))
script_arg = [a for a in sys.argv[1:] if not a.startswith("-")][-1]
inject_status = os.environ.get("SIM_INJECT_STALE_STATUS", "").strip()
if inject_status:
    text = pathlib.Path(script_arg).read_text(encoding="utf-8")
    out_m = re.search(r"^#SBATCH\\s+--output=(.+)$", text, flags=re.M)
    if out_m and "%A" not in out_m.group(1):
        p = pathlib.Path(out_m.group(1).strip())
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(
            f"=== STALE SLURM EXECUTION LOG ===\\nJob ID: 6000\\nSubmission Token: stale_tok\\nStatus: {{inject_status}}\\n",
            encoding="utf-8",
        )
    else:
        log_m = re.search(r'^LOG_DIR="(.+)"$', text, flags=re.M)
        tool_m = re.search(r'^TOOL="(.+)"$', text, flags=re.M)
        samples = re.findall(r"^SAMPLES\\[\\d+\\]='?([^'\\n]+)'?$", text, flags=re.M)
        if log_m and tool_m:
            ldir = pathlib.Path(log_m.group(1))
            tname = tool_m.group(1)
            for sname in samples:
                (ldir / f"{{sname}}_{{tname}}.slurm.out").write_text(
                    f"=== STALE SLURM ARRAY EXECUTION LOG ===\\nArray Job ID: 6000\\nSubmission Token: stale_tok\\nStatus: {{inject_status}}\\n",
                    encoding="utf-8",
                )
(state_dir / f"{{job_id}}.squeue").write_text("PENDING")
subprocess.Popen(
    [{sys.executable!r}, {str(runner_helper)!r}, str(state_dir), str(job_id), script_arg],
    stdin=subprocess.DEVNULL,
    stdout=subprocess.DEVNULL,
    stderr=subprocess.DEVNULL,
)
print(f"Submitted batch job {{job_id}}")
""",
    )

    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")
    executor = CommandExecutor(logger=logging.getLogger("test_slurm_retry"))
    cfg = {
        "partition": "compute",
        "time": "00:10:00",
        "cpus": "1",
        "memory": "2",
        "initial_delay": "0",
        "check_interval": "1",
        "wait_timeout_seconds": "15",
    }

    # --- Single-job retry checks ---
    single_out = tmp_path / "single_retry"
    single_logs = single_out / "logs"
    single_logs.mkdir(parents=True)
    stale_single_log = single_logs / "S1_retry_tool.slurm.out"
    stale_single_log.write_text(
        "=== RETRY_TOOL SLURM EXECUTION LOG ===\nJob ID: 6999\nSubmission Token: old_fail_tok\nStatus: FAILED\n",
        encoding="utf-8",
    )
    marker_ok = single_out / "ran_ok.txt"
    monkeypatch.setenv("SIM_INJECT_STALE_STATUS", "FAILED")
    executor.execute_slurm(
        commands={"S1": f"{sys.executable} -c \"import pathlib; pathlib.Path({str(marker_ok)!r}).write_text('ok')\""},
        tool_name="retry_tool",
        outdir=str(single_out),
        slurm_config=cfg,
    )
    assert marker_ok.read_text(encoding="utf-8") == "ok"

    # Now simulate a prior Status: SUCCESS present even while PENDING; a failing retry MUST NOT read old SUCCESS!
    monkeypatch.setenv("SIM_INJECT_STALE_STATUS", "SUCCESS")
    with pytest.raises(RuntimeError, match="retry_tool"):
        executor.execute_slurm(
            commands={"S1": f'{sys.executable} -c "import sys; sys.exit(3)"'},
            tool_name="retry_tool",
            outdir=str(single_out),
            slurm_config=cfg,
        )

    # --- Array-job retry checks ---
    arr_out = tmp_path / "array_retry"
    arr_logs = arr_out / "logs"
    arr_logs.mkdir(parents=True)
    for sid in ("A1", "A2"):
        (arr_logs / f"{sid}_arr_tool.slurm.out").write_text(
            "=== ARR_TOOL SLURM ARRAY EXECUTION LOG ===\nArray Job ID: 6998\nSubmission Token: old_arr_fail\nStatus: FAILED\n",
            encoding="utf-8",
        )
    m1 = arr_out / "a1.txt"
    m2 = arr_out / "a2.txt"
    monkeypatch.setenv("SIM_INJECT_STALE_STATUS", "FAILED")
    executor.execute_slurm(
        commands={
            "A1": f"{sys.executable} -c \"import pathlib; pathlib.Path({str(m1)!r}).write_text('1')\"",
            "A2": f"{sys.executable} -c \"import pathlib; pathlib.Path({str(m2)!r}).write_text('2')\"",
        },
        tool_name="arr_tool",
        outdir=str(arr_out),
        slurm_config=cfg,
    )
    assert m1.read_text(encoding="utf-8") == "1"
    assert m2.read_text(encoding="utf-8") == "2"

    # Now A1/A2 logs hold Status: SUCCESS even while PENDING; a failing array retry MUST raise RuntimeError
    monkeypatch.setenv("SIM_INJECT_STALE_STATUS", "SUCCESS")
    with pytest.raises(RuntimeError, match="arr_tool"):
        executor.execute_slurm(
            commands={
                "A1": f'{sys.executable} -c "import sys; sys.exit(0)"',
                "A2": f'{sys.executable} -c "import sys; sys.exit(4)"',
            },
            tool_name="arr_tool",
            outdir=str(arr_out),
            slurm_config=cfg,
        )
    monkeypatch.delenv("SIM_INJECT_STALE_STATUS", raising=False)


def test_colliding_worker_labels_execute_every_task_without_skipping(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """Tasks whose sanitized names collide must each get a distinct label so zero tasks are skipped."""
    bin_dir = tmp_path / "sim_bin"
    _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    colliding_keys = [
        "A/B",
        "A_B_2",
        "A B",
        "a_b_2",
        "a_b",
        "a/b",
        "a:b",
        "a_b_1",
        "",
        "...",
        "task_10",
        "///",
        ":::",
        "_S1",
        "S1_",
    ]
    tasks = {key: (_top_level_square_worker, (key, idx + 2), {"offset": idx}) for idx, key in enumerate(colliding_keys)}
    work_out = tmp_path / "collision_worker_out"
    results = run_python_slurm_tasks(
        tasks=tasks,
        outdir=work_out,
        tool_name="collision_check",
        slurm_config=_fast_slurm_cfg(),
    )
    assert len(results) == len(colliding_keys)
    for idx, key in enumerate(colliding_keys):
        expected_val = ((idx + 2) ** 2) + idx
        assert results[key] == (key, expected_val, "2"), f"Mismatch or skipped task for key {key!r}"

    # Direct CommandExecutor.execute_slurm check with colliding keys as well
    direct_out = tmp_path / "direct_collision_out"
    direct_out.mkdir(parents=True)
    direct_keys = ["a_b_2", "a_b", "a/b", "a:b", "a_b_1"]
    direct_cmds = {
        key: (
            f"{sys.executable} -c "
            f"\"import pathlib; pathlib.Path({str(direct_out / f'out_{idx}.txt')!r}).write_text({key!r})\""
        )
        for idx, key in enumerate(direct_keys)
    }
    executor = CommandExecutor(logger=logging.getLogger("test_collision_direct"))
    executor.execute_slurm(
        commands=direct_cmds,
        tool_name="direct_collide",
        outdir=str(direct_out),
        slurm_config=_fast_slurm_cfg(),
    )
    for idx, key in enumerate(direct_keys):
        marker = direct_out / f"out_{idx}.txt"
        assert marker.is_file(), f"Command index {idx} ({key!r}) was skipped!"
        assert marker.read_text(encoding="utf-8") == key


def test_cli_wait_controller_timeout_preserves_bootstrap_dir_and_cleans_failed_sbatch(
    tmp_path: Path,
) -> None:
    """
    1. When ``--slurm-wait-controller`` times out while an accepted controller job is still queued (PENDING),
       PySeqRNA must preserve ``<outdir>/logs`` and ``.pyseqrna_controller_bootstrap`` so the queued job
       succeeds when SLURM later dispatches it.
    2. When ``sbatch`` itself fails before accepting a job, PySeqRNA removes the newly created ``<outdir>``.
    """
    import subprocess

    bin_dir = tmp_path / "timeout_sim_bin"
    _install_simulated_slurm(bin_dir, execute_jobs=False)

    # Configure squeue to report PENDING so job 5001 stays queued past the client wait timeout
    squeue_script = bin_dir / "squeue"
    squeue_script.write_text(
        f"#!{sys.executable}\nprint('PENDING')\n",
        encoding="utf-8",
    )
    squeue_script.chmod(squeue_script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()
    _write_fastq(reads_dir / "S1_R1.fastq", ["ACGT" * 15] * 4)
    _write_fastq(reads_dir / "S2_R1.fastq", ["TGCA" * 15] * 4)

    samples_tsv = tmp_path / "samples.tsv"
    samples_tsv.write_text(
        "sampleName\tsampleID\tFactor\tFile1\nS1\t1\tCtrl\tS1_R1.fastq\nS2\t2\tTreat\tS2_R1.fastq\n",
        encoding="utf-8",
    )
    genome_fa = tmp_path / "genome.fa"
    genome_fa.write_text(">chr1\n" + ("ACGT" * 40) + "\n", encoding="utf-8")
    genes_gff = tmp_path / "genes.gff3"
    genes_gff.write_text(
        "##gff-version 3\nchr1\ttest\tgene\t1\t100\t.\t+\t.\tID=G1\nchr1\ttest\texon\t1\t100\t.\t+\t.\tParent=G1\n",
        encoding="utf-8",
    )

    queued_outdir = tmp_path / "queued_timeout_out"
    repo_root = Path(__file__).resolve().parents[1]
    env = dict(os.environ)
    env["PATH"] = f"{bin_dir}{os.pathsep}{env.get('PATH', '')}"
    env["PYSEQRNA_SLURM_INITIAL_DELAY"] = "0"
    env["PYSEQRNA_SLURM_CHECK_INTERVAL"] = "1"
    env.pop("SLURM_JOB_ID", None)
    env.pop("PYSEQRNA_CONTROLLER_SUBMITTED", None)
    env.pop("PYSEQRNA_CONTROLLER_BOOTSTRAP", None)

    cmd = [
        sys.executable,
        "-m",
        "pyseqrna",
        str(samples_tsv),
        str(reads_dir),
        str(genome_fa),
        str(genes_gff),
        "--outdir",
        str(queued_outdir),
        "--slurm",
        "--slurm-wait-controller",
        "--slurm-wait-timeout-hours",
        "0.0003",
        "--skip-quality",
        "--skip-trim",
        "--skip-alignment",
        "--skip-quantification",
        "--skip-normalization",
        "--no-clustering",
        "--no-coexpression",
        "--skip-diffexp",
        "--skip-functional-annotation",
    ]
    timed_out = subprocess.run(
        cmd,
        cwd=str(repo_root),
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
    )
    assert timed_out.returncode != 0
    assert "did not complete within" in (timed_out.stdout + timed_out.stderr)

    # Accepted queued job's directory, script, and bootstrap token MUST be retained!
    controller_script = queued_outdir / "logs" / "pyseqrna_controller.slurm"
    bootstrap_marker = queued_outdir / "logs" / ".pyseqrna_controller_bootstrap"
    assert queued_outdir.is_dir()
    assert controller_script.is_file()
    assert bootstrap_marker.is_file()

    # Now dispatch the queued job 5001 and verify it runs cleanly using the retained bootstrap directory
    job_env = dict(env)
    job_env["SLURM_JOB_ID"] = "5001"
    job_env["PYSEQRNA_PYTHON"] = sys.executable
    out_log = queued_outdir / "logs" / "pyseqrna_controller.slurm.out"
    err_log = queued_outdir / "logs" / "pyseqrna_controller.slurm.err"
    with open(out_log, "w", encoding="utf-8") as out_h, open(err_log, "w", encoding="utf-8") as err_h:
        dispatched = subprocess.run(
            ["/bin/bash", str(controller_script)],
            cwd=str(repo_root),
            env=job_env,
            stdin=subprocess.DEVNULL,
            stdout=out_h,
            stderr=err_h,
        )
    assert dispatched.returncode == 0, out_log.read_text(encoding="utf-8")
    assert "Status: SUCCESS" in out_log.read_text(encoding="utf-8")
    assert not bootstrap_marker.exists()

    # Conversely, when sbatch itself rejects submission (no job accepted), fresh outdir is cleaned up
    sbatch_script = bin_dir / "sbatch"
    sbatch_script.write_text(
        f"#!{sys.executable}\nimport sys\nprint('sbatch: error: invalid account', file=sys.stderr)\nsys.exit(1)\n",
        encoding="utf-8",
    )
    sbatch_script.chmod(sbatch_script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    rejected_outdir = tmp_path / "rejected_sbatch_out"
    rejected = subprocess.run(
        [*cmd[: cmd.index("--outdir") + 1], str(rejected_outdir), *cmd[cmd.index("--outdir") + 2 :]],
        cwd=str(repo_root),
        env=env,
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
    )
    assert rejected.returncode != 0
    assert not rejected_outdir.exists()


def test_failed_job_printing_status_success_still_fails_single_and_array(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    A command that prints ``Status: SUCCESS`` (or even a fake wrapper footer) to stdout and exits non-zero,
    or whose scheduler reports a terminal failure state, must never be reported as successful.
    """
    bin_dir = tmp_path / "sim_bin"
    state_dir = _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    executor = CommandExecutor(logger=logging.getLogger("test_spoof_status"))
    cfg = _fast_slurm_cfg()

    spoof_cmd = (
        f"{sys.executable} -c "
        "\"import sys; print('Status: SUCCESS'); print('Return Code: 0'); print('Status: SUCCESS'); sys.exit(7)\""
    )

    # 1. Single-job wrapper where command prints Status: SUCCESS and exits 7
    single_out = tmp_path / "spoof_single"
    with pytest.raises(RuntimeError, match="spoof_single_tool"):
        executor.execute_slurm(
            commands={"S1": spoof_cmd},
            tool_name="spoof_single_tool",
            outdir=str(single_out),
            slurm_config=cfg,
        )
    stdout_log = single_out / "logs" / "S1_spoof_single_tool.slurm.out"
    status_file = single_out / "logs" / ".S1_spoof_single_tool.slurm.status"
    assert stdout_log.is_file()
    assert status_file.is_file()
    assert "return_code=7" in status_file.read_text(encoding="utf-8")
    assert executor._slurm_job_log_status(stdout_log) == "FAILED"
    # Even if .status sidecar is absent and expected_token is None, stdout footer parser must still return FAILED
    status_file.unlink()
    assert executor._slurm_job_log_status(stdout_log) == "FAILED"

    # 2. Multi-task array job where task 1 prints Status: SUCCESS and exits 7
    arr_out = tmp_path / "spoof_array"
    with pytest.raises(RuntimeError, match="spoof_array_tool"):
        executor.execute_slurm(
            commands={
                "S1": f'{sys.executable} -c "import sys; sys.exit(0)"',
                "S2": spoof_cmd,
            },
            tool_name="spoof_array_tool",
            outdir=str(arr_out),
            slurm_config=cfg,
        )

    # 3. Terminal scheduler failure (e.g. epilog/cgroup OUT_OF_MEMORY) overrides exit-code-0 wrapper success
    sacct_script = bin_dir / "sacct"
    sacct_script.write_text(
        f"#!{sys.executable}\nprint('OUT_OF_MEMORY')\n",
        encoding="utf-8",
    )
    sacct_script.chmod(sacct_script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    _ = state_dir

    epilog_out = tmp_path / "epilog_oom"
    with pytest.raises(RuntimeError, match="OUT_OF_MEMORY"):
        executor.execute_slurm(
            commands={"S1": f'{sys.executable} -c "import sys; sys.exit(0)"'},
            tool_name="epilog_tool",
            outdir=str(epilog_out),
            slurm_config=cfg,
        )


def test_wait_continues_while_slurm_reports_completing_or_active_states(
    tmp_path: Path,
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    """
    Single jobs and arrays must keep polling while SLURM reports active states
    (e.g. ``COMPLETING`` or ``STAGE_OUT``) even after wrapper ``.status`` files record ``SUCCESS``:
    - If ``sacct`` subsequently reports ``OUT_OF_MEMORY``, ``execute_slurm`` must raise ``RuntimeError``.
    - If ``squeue`` clears and ``sacct`` is unavailable, ``execute_slurm`` falls back to wrapper ``SUCCESS``.
    """
    bin_dir = tmp_path / "completing_sim_bin"
    state_dir = _install_simulated_slurm(bin_dir, execute_jobs=True)
    monkeypatch.setenv("PATH", f"{bin_dir}{os.pathsep}{os.environ.get('PATH', '')}")

    # Scripting squeue to emit per-job queued poll sequences from state_dir/<job_id>.polls
    squeue_script = bin_dir / "squeue"
    squeue_script.write_text(
        f"""#!{sys.executable}
import pathlib, sys

state_dir = pathlib.Path({str(state_dir)!r})
args = sys.argv[1:]
job_id = ""
for idx, tok in enumerate(args):
    if tok == "-j" and idx + 1 < len(args):
        job_id = args[idx + 1].split("_")[0]

count_file = state_dir / f"{{job_id}}.polls"
polls = int(count_file.read_text().strip()) + 1 if count_file.exists() else 1
count_file.write_text(str(polls))

seq = [s for s in (state_dir / "squeue_sequence").read_text().splitlines() if s.strip()]
if polls <= len(seq):
    print(seq[polls - 1])
sys.exit(0)
""",
        encoding="utf-8",
    )
    squeue_script.chmod(squeue_script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    sacct_script = bin_dir / "sacct"
    sacct_script.write_text(
        f"""#!{sys.executable}
import pathlib, sys

state_dir = pathlib.Path({str(state_dir)!r})
mode = (state_dir / "sacct_mode").read_text().strip()
if mode == "UNAVAILABLE":
    sys.exit(1)
print(mode)
sys.exit(0)
""",
        encoding="utf-8",
    )
    sacct_script.chmod(sacct_script.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)

    executor = CommandExecutor(logger=logging.getLogger("test_completing_wait"))
    cfg = _fast_slurm_cfg()

    # 1. Single job: wrapper succeeds, squeue reports COMPLETING twice, then sacct reports OUT_OF_MEMORY
    (state_dir / "squeue_sequence").write_text("COMPLETING\nCOMPLETING\n", encoding="utf-8")
    (state_dir / "sacct_mode").write_text("OUT_OF_MEMORY", encoding="utf-8")
    single_oom = tmp_path / "single_completing_oom"
    with pytest.raises(RuntimeError, match="OUT_OF_MEMORY"):
        executor.execute_slurm(
            commands={"S1": f'{sys.executable} -c "import sys; sys.exit(0)"'},
            tool_name="single_comp_oom",
            outdir=str(single_oom),
            slurm_config=cfg,
        )
    assert int((state_dir / "5001.polls").read_text(encoding="utf-8").strip()) == 3

    # 2. Array job: both tasks succeed in wrapper, squeue reports COMPLETING then STAGE_OUT, then sacct reports OUT_OF_MEMORY
    (state_dir / "squeue_sequence").write_text("COMPLETING\nSTAGE_OUT\n", encoding="utf-8")
    (state_dir / "sacct_mode").write_text("OUT_OF_MEMORY", encoding="utf-8")
    array_oom = tmp_path / "array_completing_oom"
    with pytest.raises(RuntimeError, match="OUT_OF_MEMORY"):
        executor.execute_slurm(
            commands={
                "S1": f'{sys.executable} -c "import sys; sys.exit(0)"',
                "S2": f'{sys.executable} -c "import sys; sys.exit(0)"',
            },
            tool_name="array_comp_oom",
            outdir=str(array_oom),
            slurm_config=cfg,
        )
    assert int((state_dir / "5002.polls").read_text(encoding="utf-8").strip()) == 3

    # 3. Single + Array fallback when sacct is unavailable: waits out COMPLETING twice, then succeeds once squeue clears
    (state_dir / "squeue_sequence").write_text("COMPLETING\nCOMPLETING\n", encoding="utf-8")
    (state_dir / "sacct_mode").write_text("UNAVAILABLE", encoding="utf-8")
    single_ok = tmp_path / "single_completing_ok"
    executor.execute_slurm(
        commands={"S1": f'{sys.executable} -c "import sys; sys.exit(0)"'},
        tool_name="single_comp_ok",
        outdir=str(single_ok),
        slurm_config=cfg,
    )
    assert int((state_dir / "5003.polls").read_text(encoding="utf-8").strip()) == 3

    array_ok = tmp_path / "array_completing_ok"
    executor.execute_slurm(
        commands={
            "S1": f'{sys.executable} -c "import sys; sys.exit(0)"',
            "S2": f'{sys.executable} -c "import sys; sys.exit(0)"',
        },
        tool_name="array_comp_ok",
        outdir=str(array_ok),
        slurm_config=cfg,
    )
    assert int((state_dir / "5004.polls").read_text(encoding="utf-8").strip()) == 3
