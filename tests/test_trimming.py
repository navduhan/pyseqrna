#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit Tests for Trimming and Parallel Trimming Statistics Modules

Tests ``TrimGaloreTrimmer`` command construction and verifies exact parity between
sequential and multi-process ``TrimmingStats`` FASTQ parsing on paired-end and
single-end ``.fastq.gz`` inputs.

:Created: January 20, 2025
:Updated: September 9, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import gzip
from pathlib import Path
from unittest.mock import patch

import pytest

from pyseqrna.modules.trimming.stats import (
    TrimmingStats,
    _analyze_fastq_file_worker,
    _read_fastq_binary_counts,
)
from pyseqrna.modules.trimming.trim_galore import TrimGaloreTrimmer as TrimGalore


@pytest.fixture
def mock_trim_config():
    """Return mock Trim Galore configuration parameters."""
    return {"trim_galore": {"--quality": "20", "--length": "20"}}


@patch("shutil.which")
@patch("pyseqrna.modules.trimming.trim_galore.TrimGaloreTrimmer.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_trimgalore_initialization(mock_verify, mock_load_config, mock_which, mock_trim_config, temp_outdir):
    """Test TrimGalore initialization."""
    mock_which.return_value = "/usr/bin/trim_galore"
    mock_load_config.return_value = mock_trim_config
    mock_verify.return_value = True

    trimmer = TrimGalore(sample_dict={"sample1": ["/path/to/read1.fq"]}, out_dir=temp_outdir, logger=None)

    assert trimmer.name == "trim_galore"


@patch("shutil.which")
@patch("pyseqrna.modules.trimming.trim_galore.TrimGaloreTrimmer.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_prepare_command(mock_verify, mock_load_config, mock_which, mock_trim_config, temp_outdir):
    """Test TrimGalore command preparation."""
    mock_which.return_value = "/usr/bin/trim_galore"
    mock_load_config.return_value = mock_trim_config
    mock_verify.return_value = True

    # Added paired=True and cpu_threads=24 -> --cores 7 (~24 actual OS threads)
    trimmer = TrimGalore(
        sample_dict={"sample1": ["/path/to/read1.fq"]},
        out_dir=temp_outdir,
        logger=None,
        paired=True,
        cpu_threads=24,
    )

    reads = ["sample_R1.fastq.gz", "sample_R2.fastq.gz"]
    cmd = trimmer.prepare_command("sample1", reads)

    assert "trimgalore" in cmd or "trim_galore" in cmd
    assert "-o" in cmd or "--output_dir" in cmd
    assert "sample_R1.fastq.gz" in cmd
    assert "sample_R2.fastq.gz" in cmd
    assert "--paired" in cmd
    assert "--basename sample1" in cmd
    assert "--cores 7" in cmd


@patch("shutil.which")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_trimgalore_not_found(mock_verify, mock_which, temp_outdir):
    """Test error when TrimGalore is not found."""
    mock_which.return_value = None
    mock_verify.return_value = True

    from pyseqrna.modules.trimming.base import TrimmingError

    with pytest.raises(TrimmingError, match="Trim Galore executable not found"):
        TrimGalore(sample_dict={"sample1": ["/path/to/read1.fq"]}, out_dir=temp_outdir, logger=None)


def _write_gz_fastq(path: Path, records: list[tuple[str, str]]) -> Path:
    """
    Write synthetic FASTQ records to a gzip-compressed ``.fastq.gz`` file.

    Args:
        path: Output ``.fastq.gz`` path.
        records: List of ``(read_id, sequence)`` pairs.

    Returns:
        Path: Written file path.
    """
    with gzip.open(path, "wt", encoding="utf-8") as handle:
        for read_id, seq in records:
            qual = "I" * len(seq)
            handle.write(f"@{read_id}\n{seq}\n+\n{qual}\n")
    return path


def test_trimming_stats_parallel_matches_sequential_paired(tmp_path):
    """Verify multi-process TrimmingStats matches sequential counts on paired-end .fastq.gz files."""
    reads_dir = tmp_path / "reads"
    reads_dir.mkdir()

    samples_dict = {}
    trimmed_dict = {}
    for idx, sample_id in enumerate(("S1", "S2", "S3"), start=1):
        raw_r1 = _write_gz_fastq(
            reads_dir / f"{sample_id}_R1.fastq.gz",
            [(f"{sample_id}_r{k}", "ACGTACGTAA" * (idx + 1)) for k in range(12 + idx)],
        )
        raw_r2 = _write_gz_fastq(
            reads_dir / f"{sample_id}_R2.fastq.gz",
            [(f"{sample_id}_r{k}", "TGCATGCATT" * (idx + 1)) for k in range(12 + idx)],
        )
        trim_r1 = _write_gz_fastq(
            reads_dir / f"{sample_id}_val_1.fq.gz",
            [(f"{sample_id}_r{k}", "ACGTACGT" * (idx + 1)) for k in range(10 + idx)],
        )
        trim_r2 = _write_gz_fastq(
            reads_dir / f"{sample_id}_val_2.fq.gz",
            [(f"{sample_id}_r{k}", "TGCATGCA" * (idx + 1)) for k in range(10 + idx)],
        )
        samples_dict[sample_id] = ["1", sample_id, str(raw_r1), str(raw_r2)]
        trimmed_dict[sample_id] = [str(trim_r1), str(trim_r2)]

    seq_calc = TrimmingStats(
        samples_dict=samples_dict,
        trimmed_dict=trimmed_dict,
        out_dir=str(tmp_path / "out_seq"),
        cpu_threads=1,
        paired=True,
    )
    par_calc = TrimmingStats(
        samples_dict=samples_dict,
        trimmed_dict=trimmed_dict,
        out_dir=str(tmp_path / "out_par"),
        cpu_threads=4,
        paired=True,
    )

    seq_stats = seq_calc.calculate_statistics()
    par_stats = par_calc.calculate_statistics()

    assert list(par_stats.keys()) == ["S1", "S2", "S3"]
    assert par_stats == seq_stats
    assert par_stats["S1"].raw_reads == 13
    assert par_stats["S1"].trimmed_reads == 11

    # Also verify binary reader matches worker output directly
    sample_r1 = samples_dict["S2"][2]
    bin_reads, bin_bases = _read_fastq_binary_counts(sample_r1)
    _fpath, wk_reads, wk_bases, _wk_avg, wk_err = _analyze_fastq_file_worker(sample_r1)
    assert wk_err is None
    assert (bin_reads, bin_bases) == (wk_reads, wk_bases)


__author__ = "Naveen Duhan"
