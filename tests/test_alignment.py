#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit Tests for Alignment and Alignment Statistics Modules

Tests ``StarAligner`` initialization and command construction alongside
``AlignmentStats`` STAR/HISAT2/Bowtie2 log discovery (including post-``bam_preparation``
directory layouts), cached ``trimming_statistics.csv`` reuse, and per-sample
multi-process ``ProcessPoolExecutor`` BAM fallback.

:Created: January 20, 2025
:Updated: December 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from unittest.mock import patch

import pytest

from pyseqrna.modules.alignment.star import StarAligner as STAR
from pyseqrna.modules.alignment.stats import AlignmentStats


@pytest.fixture
def mock_star_config():
    """Return mock STAR configuration parameters."""
    return {
        "alignment": {"--outSAMtype": "BAM SortedByCoordinate"},  # STAR uses 'alignment' section for run_alignment params
        "star": {"--runThreadN": "4"},  # STAR uses 'star' section for index building
    }


@patch("shutil.which")
@patch("pyseqrna.modules.alignment.star.StarAligner.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_star_initialization(mock_verify, mock_load_config, mock_which, mock_star_config, temp_outdir):
    """Test STAR initialization."""
    mock_which.return_value = "/usr/bin/STAR"
    mock_load_config.return_value = mock_star_config
    mock_verify.return_value = True

    aligner = STAR(genome="/path/to/genome.fasta", out_dir=temp_outdir, logger=None)

    assert aligner.name == "star"


@patch("shutil.which")
@patch("pyseqrna.modules.alignment.star.StarAligner.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
@patch("pyseqrna.modules.alignment.star.StarAligner.check_index")
@patch("pyseqrna.modules.alignment.star.StarAligner.execute_command")
def test_run_alignment(
    mock_execute, mock_check_index, mock_verify, mock_load_config, mock_which, mock_star_config, temp_outdir
):
    """Test STAR alignment execution."""
    mock_which.return_value = "/usr/bin/STAR"
    mock_load_config.return_value = mock_star_config
    mock_verify.return_value = True
    mock_check_index.return_value = True
    mock_execute.return_value = {}

    aligner = STAR(genome="/path/to/genome.fasta", out_dir=temp_outdir, logger=None)

    target = {"sample1": ["sample_R1.fastq.gz", "sample_R2.fastq.gz"]}
    aligner.run_alignment(target, paired=True)

    # Verify execute_command was called with correct commands
    args, _ = mock_execute.call_args
    commands = args[0]
    assert "sample1" in commands
    cmd = commands["sample1"]

    assert "STAR" in cmd
    assert "--readFilesIn sample_R1.fastq.gz sample_R2.fastq.gz" in cmd
    assert "--outFileNamePrefix" in cmd


@patch("shutil.which")
@patch("pyseqrna.modules.alignment.star.StarAligner.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_star_read_files_command_uses_resolved_executable(mock_verify, mock_load_config, mock_which, temp_outdir):
    """Test STAR compressed-read command is resolved to an absolute helper path."""
    mock_which.side_effect = lambda name: {
        "STAR": "/usr/bin/STAR",
        "gzcat": "/usr/bin/gzcat",
        "zcat": "/usr/bin/zcat",
    }.get(name)
    mock_load_config.return_value = {"alignment": {"zipped_file": "--readFilesCommand zcat"}}
    mock_verify.return_value = True

    aligner = STAR(genome="/path/to/genome.fasta", out_dir=temp_outdir, logger=None)
    resolved = aligner._resolve_read_files_command("--readFilesCommand zcat", prefer_gzcat=True)

    assert resolved == "--readFilesCommand /usr/bin/gzcat"


@patch("shutil.which")
@patch("pyseqrna.modules.alignment.star.StarAligner.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
@patch("pyseqrna.modules.alignment.star.StarAligner.check_index")
def test_star_not_found(mock_check_index, mock_verify, mock_load_config, mock_which, temp_outdir):
    """Test that STAR alignment fails when STAR executable is not found."""
    mock_which.return_value = None
    mock_load_config.return_value = {}
    mock_verify.return_value = True
    mock_check_index.return_value = False

    aligner = STAR(genome="/path/to/genome.fasta", out_dir=temp_outdir, logger=None)

    # STAR does not validate executable at init, but shutil.which confirms it's missing
    import shutil

    assert shutil.which("STAR") is None

    # Attempting to build index should fail since STAR binary is not available
    from pyseqrna.modules.alignment.base import AlignmentError

    with pytest.raises((AlignmentError, Exception)):
        aligner.build_index()


def test_alignment_stats_finds_star_logs_after_bam_preparation_and_reuses_trimming_csv(tmp_path):
    """Verify AlignmentStats finds STAR Log.final.out in star_results/ when BAMs are in bam_preparation/."""
    project_dir = tmp_path / "results"
    trim_stats_dir = project_dir / "1.Quality_and_trimming" / "trimming_stats"
    star_res_dir = project_dir / "2.Alignment" / "star_results"
    bam_prep_dir = project_dir / "2.Alignment" / "bam_preparation"
    align_stats_dir = project_dir / "2.Alignment" / "alignment_stats"
    for d in (trim_stats_dir, star_res_dir, bam_prep_dir):
        d.mkdir(parents=True)

    (trim_stats_dir / "trimming_statistics.csv").write_text(
        "Sample_ID,Raw_Reads,Trimmed_Reads\nM1A,17000000,16496474\nM1B,18000000,17500000\n",
        encoding="utf-8",
    )

    star_log_m1a = (
        "                          Number of input reads |\t16496474\n"
        "                   Uniquely mapped reads number |\t14042238\n"
        "        Number of reads mapped to multiple loci |\t1904830\n"
        "        Number of reads mapped to too many loci |\t1184\n"
    )
    star_log_m1b = (
        "                          Number of input reads |\t17500000\n"
        "                   Uniquely mapped reads number |\t15000000\n"
        "        Number of reads mapped to multiple loci |\t2000000\n"
        "        Number of reads mapped to too many loci |\t500\n"
    )
    (star_res_dir / "M1A_Log.final.out").write_text(star_log_m1a, encoding="utf-8")
    (star_res_dir / "M1B_Log.final.out").write_text(star_log_m1b, encoding="utf-8")

    # Simulate bam_preparation checkpoint layout without explicit 'log' key (and non-existent raw FASTQs)
    sample_dict = {
        "M1A": ["M1A", "M1", "/nonexistent/M1A_R1.fastq.gz", "/nonexistent/M1A_R2.fastq.gz"],
        "M1B": ["M1B", "M1", "/nonexistent/M1B_R1.fastq.gz", "/nonexistent/M1B_R2.fastq.gz"],
    }
    bam_dict = {
        "M1A": {
            "bam": str(bam_prep_dir / "M1A_sorted.bam"),
            "original_bam": str(star_res_dir / "M1A_Aligned.out.bam"),
            "bai": str(bam_prep_dir / "M1A_sorted.bam.bai"),
        },
        "M1B": {
            "bam": str(bam_prep_dir / "M1B_sorted.bam"),
            "original_bam": str(star_res_dir / "M1B_Aligned.out.bam"),
            "bai": str(bam_prep_dir / "M1B_sorted.bam.bai"),
        },
    }

    calc = AlignmentStats(
        sample_dict=sample_dict,
        trimmed_dict={},
        bam_dict=bam_dict,
        out_dir=str(align_stats_dir),
        cpu_threads=4,
        paired=True,
        source="auto",
        alignment_tool="star",
    )
    stats = calc.calculate_statistics()

    assert calc.resolved_source == "logs"
    assert stats["M1A"].total_reads == 17000000
    assert stats["M1A"].trimmed_reads == 16496474
    assert stats["M1A"].unique_mapped == 14042238
    assert stats["M1A"].multi_mapped == 1904830
    assert stats["M1A"].aligned_reads == 14042238 + 1904830
    assert stats["M1A"].unmapped_reads == 16496474 - (14042238 + 1904830)
    assert pytest.approx(stats["M1A"].unique_rate + stats["M1A"].multi_rate, rel=1e-6) == stats["M1A"].alignment_rate


def test_alignment_stats_parses_hisat2_logs_in_auto_mode(tmp_path):
    """Verify AlignmentStats parses HISAT2 paired-end stderr logs in auto mode."""
    project_dir = tmp_path / "hisat_proj"
    logs_dir = project_dir / "2.Alignment" / "logs"
    bam_prep_dir = project_dir / "2.Alignment" / "bam_preparation"
    align_stats_dir = project_dir / "2.Alignment" / "alignment_stats"
    logs_dir.mkdir(parents=True)
    bam_prep_dir.mkdir(parents=True)

    hisat2_stderr = (
        "10000 reads; of these:\n"
        "  10000 (100.00%) were paired; of these:\n"
        "    1000 (10.00%) aligned concordantly 0 times\n"
        "    7500 (75.00%) aligned concordantly exactly 1 time\n"
        "    1500 (15.00%) aligned concordantly >1 times\n"
        "    ----\n"
        "    1000 pairs aligned concordantly 0 times; of these:\n"
        "      200 (20.00%) aligned discordantly 1 time\n"
        "    ----\n"
        "    800 pairs aligned 0 times concordantly or discordantly; of these:\n"
        "      1600 mates make up the pairs; of these:\n"
        "        1200 (75.00%) aligned 0 times\n"
        "        300 (18.75%) aligned exactly 1 time\n"
        "        100 (6.25%) aligned >1 times\n"
        "94.00% overall alignment rate\n"
    )
    (logs_dir / "S1_hisat2_alignment.err").write_text(hisat2_stderr, encoding="utf-8")

    calc = AlignmentStats(
        sample_dict={"S1": ["S1", "G1", "/nonexistent/S1_R1.fq.gz", "/nonexistent/S1_R2.fq.gz"]},
        trimmed_dict={},
        bam_dict={"S1": {"bam": str(bam_prep_dir / "S1_sorted.bam")}},
        out_dir=str(align_stats_dir),
        cpu_threads=2,
        paired=True,
        source="auto",
        alignment_tool="hisat2",
    )
    stats = calc.calculate_statistics()

    assert calc.resolved_source == "logs"
    assert stats["S1"].trimmed_reads == 10000
    assert stats["S1"].unique_mapped == 7500 + 200 + 150
    assert stats["S1"].multi_mapped == 1500 + 50
    assert stats["S1"].aligned_reads == 9400


def test_alignment_stats_mixed_log_and_multiprocess_bam_fallback(tmp_path):
    """Verify per-sample fallback uses logs when present and ProcessPoolExecutor BAMs when missing."""
    pysam = pytest.importorskip("pysam")

    project_dir = tmp_path / "mixed_proj"
    star_res_dir = project_dir / "2.Alignment" / "star_results"
    align_stats_dir = project_dir / "2.Alignment" / "alignment_stats"
    star_res_dir.mkdir(parents=True)

    # S1 has a STAR log; S2 and S3 only have BAM files
    (star_res_dir / "S1_Log.final.out").write_text(
        "                          Number of input reads |\t100\n"
        "                   Uniquely mapped reads number |\t80\n"
        "        Number of reads mapped to multiple loci |\t10\n",
        encoding="utf-8",
    )

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 1000, "SN": "chr1"}]}
    bam_dict = {"S1": {"bam": str(star_res_dir / "S1_Aligned.out.bam")}}

    for idx, sid in enumerate(("S2", "S3"), start=1):
        bp = star_res_dir / f"{sid}_Aligned.out.bam"
        recs = []
        # Create single-end BAM with unique, multi, and unmapped reads
        for k in range(10 * idx):
            seg = pysam.AlignedSegment()
            seg.query_name = f"{sid}_u_{k}"
            seg.query_sequence = "A" * 40
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = 50 + k
            seg.mapping_quality = 60
            seg.cigar = [(0, 40)]
            seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
            seg.set_tag("NH", 1)
            recs.append(seg)
        for k in range(2 * idx):
            seg = pysam.AlignedSegment()
            seg.query_name = f"{sid}_m_{k}"
            seg.query_sequence = "C" * 40
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = 200 + k
            seg.mapping_quality = 3
            seg.cigar = [(0, 40)]
            seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
            seg.set_tag("NH", 2)
            recs.append(seg)
        for k in range(3):
            seg = pysam.AlignedSegment()
            seg.query_name = f"{sid}_unmap_{k}"
            seg.query_sequence = "T" * 40
            seg.flag = 4
            seg.reference_id = -1
            seg.reference_start = -1
            seg.mapping_quality = 0
            seg.query_qualities = pysam.qualitystring_to_array("I" * 40)
            recs.append(seg)

        with pysam.AlignmentFile(str(bp), "wb", header=header) as out_bam:
            for r in recs:
                out_bam.write(r)
        pysam.index(str(bp))
        bam_dict[sid] = {"bam": str(bp)}

    sample_dict = {sid: [sid, "G1", f"/nonexistent/{sid}.fq.gz"] for sid in ("S1", "S2", "S3")}
    calc = AlignmentStats(
        sample_dict=sample_dict,
        trimmed_dict={},
        bam_dict=bam_dict,
        out_dir=str(align_stats_dir),
        cpu_threads=3,
        paired=False,
        source="auto",
        alignment_tool="star",
    )
    stats = calc.calculate_statistics()

    assert calc.resolved_source == "mixed"
    assert calc.sample_sources == {"S1": "logs", "S2": "bam", "S3": "bam"}
    assert stats["S1"].unique_mapped == 80
    assert (stats["S2"].unique_mapped, stats["S2"].multi_mapped, stats["S2"].unmapped_reads) == (10, 2, 3)
    assert (stats["S3"].unique_mapped, stats["S3"].multi_mapped, stats["S3"].unmapped_reads) == (20, 4, 3)


__author__ = "Naveen Duhan"
