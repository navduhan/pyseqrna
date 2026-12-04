"""Regression tests for command building, resume, run status, and plotting fixes."""

import shlex
from pathlib import Path
from unittest.mock import patch

import matplotlib
import pandas as pd
import pytest

from pyseqrna.cli.argument_manager import ArgumentManager
from pyseqrna.modules.alignment.bwa import BwaAligner
from pyseqrna.modules.alignment.hisat2 import Hisat2Aligner
from pyseqrna.modules.alignment.star import StarAligner
from pyseqrna.modules.trimming.trimmomatic import TrimmomaticTrimmer
from pyseqrna.modules.visualization import Visualization
from pyseqrna.pipeline import Pipeline
from pyseqrna.utils.checkpoint_manager import CheckpointManager
from pyseqrna.utils.command_builder import config_option_args, join_command, split_option

matplotlib.use("Agg")


def _executed_commands(mock_execute):
    args, _ = mock_execute.call_args
    return args[0]


# --------------------------------------------------------------------------- command builder


def test_join_command_quotes_paths_but_not_shell_operators():
    command = join_command(["hisat2", "-U", "/data/my reads.fq", "|", "samtools", "sort", "-o", "out;x.bam", "-"])

    assert " | " in command
    assert shlex.split(command.split(" | ")[0]) == ["hisat2", "-U", "/data/my reads.fq"]
    assert "'out;x.bam'" in command


def test_config_option_args_skips_meta_keys_threads_and_na():
    params = {
        "index_dir": "hisat2_index",
        "threads": "--threads 120",
        "minIntronLength": "--min-intronlen 30",
        "unused": "NA",
        "managed": "-p 4",
    }

    args = config_option_args(params, skip_keys=("index_dir", "threads"), skip_flags={"-p"})

    assert args == ["--min-intronlen", "30"]
    assert split_option("  na ") == []


# --------------------------------------------------------------------------- aligners


@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist", return_value=True)
@patch("shutil.which", return_value="/usr/bin/tool")
@patch("pyseqrna.modules.alignment.hisat2.Hisat2Aligner.check_index", return_value=True)
@patch("pyseqrna.modules.alignment.hisat2.Hisat2Aligner.execute_command", return_value={})
def test_hisat2_applies_alignment_section_and_quotes_paths(mock_execute, _check, _which, _verify, temp_outdir, tmp_path):
    param_dir = tmp_path / "params"
    param_dir.mkdir()
    (param_dir / "hisat2.ini").write_text(
        "[index]\nthreads = -p 50\n\n[alignment]\nthreads = --threads 120\nmaxIntronLength = --max-intronlen 5000\n"
    )
    aligner = Hisat2Aligner(genome="/ref/genome.fa", out_dir=temp_outdir, param_dir=str(param_dir), cpu_threads=4)

    aligner.run_alignment({"s1": ["/data/my reads_R1.fq.gz"]}, paired=False)
    command = _executed_commands(mock_execute)["s1"]
    hisat2_args = shlex.split(command.split(" | ")[0])

    assert ["--max-intronlen", "5000"] == hisat2_args[hisat2_args.index("--max-intronlen") :][:2]
    assert "/data/my reads_R1.fq.gz" in hisat2_args
    assert "--threads" not in hisat2_args  # threads come from cpu_threads, not the INI
    assert hisat2_args[hisat2_args.index("-p") + 1] == "4"


@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist", return_value=True)
@patch("shutil.which", return_value="/usr/bin/tool")
@patch("pyseqrna.modules.alignment.bwa.BwaAligner.check_index", return_value=True)
@patch("pyseqrna.modules.alignment.bwa.BwaAligner.execute_command", return_value={})
def test_bwa_mem_uses_index_inside_index_dir(mock_execute, _check, _which, _verify, temp_outdir):
    aligner = BwaAligner(genome="/ref/genome.fa.gz", out_dir=temp_outdir, cpu_threads=2)

    aligner.run_alignment({"s1": ["r1.fq.gz"]}, paired=False)
    bwa_args = shlex.split(_executed_commands(mock_execute)["s1"].split(" | ")[0])

    expected_prefix = str(Path(aligner.index_dir) / "genome.fa")
    assert expected_prefix in bwa_args
    assert "/ref/genome.fa.gz" not in bwa_args
    assert "-M" not in bwa_args  # the old "-M 4" mismatch setting must not leak in


@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist", return_value=True)
@patch("shutil.which", return_value="/usr/bin/tool")
@patch("pyseqrna.modules.alignment.star.StarAligner.check_index", return_value=True)
@patch("pyseqrna.modules.alignment.star.StarAligner.execute_command", return_value={})
def test_star_read_files_command_only_for_gzipped_reads(mock_execute, _check, _which, _verify, temp_outdir):
    aligner = StarAligner(genome="/ref/genome.fa", out_dir=temp_outdir, cpu_threads=2)

    aligner.run_alignment({"plain": ["r1.fastq", "r2.fastq"], "gz": ["r1.fq.gz", "r2.fq.gz"]}, paired=True)
    commands = _executed_commands(mock_execute)

    assert "--readFilesCommand" not in commands["plain"]
    assert "--readFilesCommand" in commands["gz"]
    assert "--outSAMtype BAM Unsorted" in commands["plain"]


@patch("shutil.which", return_value="/usr/bin/tool")
@patch("pyseqrna.modules.alignment.star.StarAligner.execute_command", return_value={})
def test_star_index_supports_gff3_and_scales_sa_index(mock_execute, _which, temp_outdir, tmp_path):
    genome = tmp_path / "genome.fa"
    genome.write_text(">chr1\n" + "ACGT" * 5000 + "\n")
    aligner = StarAligner(genome=str(genome), out_dir=temp_outdir, cpu_threads=2)

    aligner.build_index(gff="/ref/genes.gff3")
    star_args = shlex.split(_executed_commands(mock_execute)["star_index"])

    assert star_args[star_args.index("--sjdbGTFtagExonParentTranscript") + 1] == "Parent"
    sa_bases = int(star_args[star_args.index("--genomeSAindexNbases") + 1])
    assert sa_bases < 14  # tiny genome gets a small SA index
    assert "--limitGenomeGenerateRAM" not in star_args


# --------------------------------------------------------------------------- trimmomatic


@patch("shutil.which", return_value="/usr/bin/trimmomatic")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist", return_value=True)
def test_trimmomatic_reads_mode_section_and_orders_arguments(_verify, _which, temp_outdir):
    trimmer = TrimmomaticTrimmer(sample_dict={"s1": ["r1.fq.gz", "r2.fq.gz"]}, out_dir=temp_outdir, paired=True, cpu_threads=3)

    args = shlex.split(trimmer.prepare_command("s1", ["r1.fq.gz", "r2.fq.gz"]))

    assert args[1] == "PE"
    assert args[2:4] == ["-threads", "3"]
    assert "--threads" not in args
    assert args.index("-phred33") < args.index("r1.fq.gz")
    step_positions = [i for i, arg in enumerate(args) if arg.startswith(("ILLUMINACLIP:", "LEADING:", "MINLEN:"))]
    assert len(step_positions) == 3
    assert min(step_positions) > args.index("r2.fq.gz") + 4  # steps come after the four output files


# --------------------------------------------------------------------------- checkpoints and resume


def test_rerunning_a_stage_invalidates_downstream_stages(temp_outdir):
    manager = CheckpointManager(temp_outdir)
    for stage in ("quality", "trimming", "alignment", "bam_preparation", "quantification", "differential"):
        manager.mark_stage_complete(stage, metadata={"tool": "x"})

    manager.mark_stage_incomplete("trimming")

    assert manager.is_stage_complete("quality")
    for stage in ("trimming", "alignment", "bam_preparation", "quantification", "differential"):
        assert not manager.is_stage_complete(stage)
    assert "visualization" in manager.get_downstream_stages("normalization")


def test_checkpoint_save_failure_is_raised(temp_outdir):
    manager = CheckpointManager(temp_outdir)
    manager.checkpoint_file = Path(temp_outdir) / "missing_dir" / "checkpoint.json"

    with pytest.raises(RuntimeError, match="Could not save checkpoint"):
        manager.mark_stage_complete("quality", metadata={"tool": "fastqc"})


def _pipeline(temp_outdir, **kwargs):
    return Pipeline(
        input_file="dummy_input.txt",
        samples_path="dummy_samples",
        reference_genome="dummy_genome.fasta",
        feature_file="dummy_annotation.gtf",
        output_dir=temp_outdir,
        logger=None,
        **kwargs,
    )


def test_resume_skip_reruns_stage_when_settings_changed(temp_outdir):
    pipeline = _pipeline(temp_outdir, resume_policy="skip")

    assert pipeline._ask_user_rerun_stage("quality", "fastqc") is False
    assert pipeline._ask_user_rerun_stage("quality", "fastqc (different tool)", settings_changed=True) is True


def test_pipeline_fails_when_required_inputs_are_missing(temp_outdir):
    pipeline = _pipeline(temp_outdir, resume="quantification", resume_policy="skip")
    pipeline.setup = lambda: True
    pipeline._log_pipeline_status_for_current_run = lambda: None
    pipeline._load_prepared_bams_from_checkpoint = lambda: False
    pipeline._load_alignment_results_from_checkpoint = lambda: False
    pipeline.run_report = lambda: pytest.fail("report must not run after a blocked stage")

    assert pipeline.run() is False

    record = (Path(temp_outdir) / "pyseqrna_run_record.json").read_text()
    assert '"success": false' in record
    assert "alignment results are missing" in record


# --------------------------------------------------------------------------- CLI


def test_cli_can_turn_off_booleans_set_in_config(tmp_path, monkeypatch):
    config_file = tmp_path / "run.ini"
    config_file.write_text(
        "[General]\n"
        "input_file = samples.tsv\n"
        "samples_path = reads\n"
        "reference_genome = ref.fa\n"
        "feature_file = genes.gtf\n"
        "[SLURM]\n"
        "slurm = True\n"
        "[DifferentialExpression]\n"
        "add_gene_names = True\n",
        encoding="utf-8",
    )
    monkeypatch.setattr("sys.argv", ["pyseqrna", "-c", str(config_file), "--no-slurm", "--no-add-gene-names"])

    args = ArgumentManager().parse_args()

    assert args.slurm is False
    assert args.add_gene_names is False


# --------------------------------------------------------------------------- volcano


def test_volcano_highlights_genes_by_fdr(temp_outdir, monkeypatch):
    deg = pd.DataFrame(
        {
            "Gene": ["sig", "raw_only", "ns"],
            "logFC(A-B)": [3.0, 3.0, 0.1],
            "pvalue(A-B)": [1e-6, 0.01, 0.5],
            "FDR(A-B)": [1e-4, 0.2, 0.8],
        }
    )
    captured = {}
    viz = Visualization(outdir=temp_outdir)
    monkeypatch.setattr(viz, "_save_figure", lambda fig, path: captured.setdefault("fig", fig))

    viz.plot_volcano(degDF=deg, comp="A-B", FOLD=2, pValue=0.05, label_top_n=0)

    legend_text = [text.get_text() for text in captured["fig"].axes[0].get_legend().get_texts()]
    assert "Up-regulated (1)" in legend_text
