#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit Tests for Quality Control Modules

Tests ``FastQCQualityControl`` initialization, command construction, and post-trimming
paired-end tuple/list sample dictionary handling.

:Created: January 20, 2025
:Updated: August 11, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import os
from unittest.mock import patch

import pytest

from pyseqrna.modules.quality.fastqc import FastQCQualityControl


@pytest.fixture
def mock_fastqc_config():
    """Return mock FastQC configuration parameters."""
    return {"fastqc": {"--threads": "4", "--noextract": ""}}


@patch("shutil.which")
@patch("pyseqrna.modules.quality.fastqc.FastQCQualityControl.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
@patch("os.getcwd")
def test_fastqc_initialization(mock_getcwd, mock_verify, mock_load_config, mock_which, mock_fastqc_config, temp_outdir):
    """Test FastQC initialization."""
    mock_which.return_value = "/usr/bin/fastqc"
    mock_load_config.return_value = mock_fastqc_config
    mock_verify.return_value = True
    mock_getcwd.return_value = os.path.dirname(temp_outdir)

    qc = FastQCQualityControl(sample_dict={"sample1": ["/path/to/read1.fq"]}, out_dir=temp_outdir, logger=None)

    assert qc.name == "fastqc"


@patch("shutil.which")
@patch("pyseqrna.modules.quality.fastqc.FastQCQualityControl.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
@patch("os.getcwd")
def test_prepare_command(mock_getcwd, mock_verify, mock_load_config, mock_which, mock_fastqc_config, temp_outdir):
    """Test FastQC command preparation."""
    mock_which.return_value = "/usr/bin/fastqc"
    mock_load_config.return_value = mock_fastqc_config
    mock_verify.return_value = True
    mock_getcwd.return_value = os.path.dirname(temp_outdir)

    # FastQC caps --threads to len(reads) (2 JVM threads for R1 + R2)
    qc = FastQCQualityControl(sample_dict={"sample1": ["/path/to/read1.fq"]}, out_dir=temp_outdir, logger=None, cpu_threads=4)

    reads = ["sample_R1.fastq.gz", "sample_R2.fastq.gz"]
    cmd = qc.prepare_command("sample1", reads)

    assert "fastqc" in cmd
    assert "--outdir" in cmd
    assert "sample_R1.fastq.gz" in cmd
    assert "sample_R2.fastq.gz" in cmd
    assert "--threads 2" in cmd


@patch("shutil.which")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
@patch("os.getcwd")
def test_fastqc_not_found(mock_getcwd, mock_verify, mock_which, temp_outdir):
    """Test error when FastQC is not found."""
    mock_which.return_value = None
    mock_verify.return_value = True
    mock_getcwd.return_value = os.path.dirname(temp_outdir)

    from pyseqrna.modules.quality.base import QualityControlError

    with pytest.raises(QualityControlError, match="FastQC executable not found"):
        FastQCQualityControl(sample_dict={"sample1": ["/path/to/read1.fq"]}, out_dir=temp_outdir, logger=None)


@patch("shutil.which")
@patch("pyseqrna.modules.quality.fastqc.FastQCQualityControl.load_config")
def test_fastqc_post_trim_accepts_paired_tuples_and_two_element_lists(
    mock_load_config, mock_which, mock_fastqc_config, tmp_path
):
    """Verify paired-end post-trimming FastQC accepts Trim Galore (r1, r2) tuples and [r1, r2] lists."""
    mock_which.return_value = "/usr/bin/fastqc"
    mock_load_config.return_value = mock_fastqc_config

    r1 = tmp_path / "M1A_val_1.fq.gz"
    r2 = tmp_path / "M1A_val_2.fq.gz"
    r1.write_bytes(b"@r1\nACGT\n+\nIIII\n")
    r2.write_bytes(b"@r1\nTGCA\n+\nIIII\n")

    qc = FastQCQualityControl(
        sample_dict={"M1A": (str(r1), str(r2))},
        out_dir=str(tmp_path / "out"),
        paired=True,
        dryrun=True,
        cpu_threads=4,
    )
    qc.name = "fastqc_trim"

    with patch.object(qc, "execute_command", return_value={}) as mock_exec:
        results = qc.run()

    assert "M1A" in results
    executed_cmds = mock_exec.call_args[0][0]
    assert "M1A" in executed_cmds
    assert str(r1) in executed_cmds["M1A"]
    assert str(r2) in executed_cmds["M1A"]


__author__ = "Naveen Duhan"
