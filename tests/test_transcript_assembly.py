#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit tests for StringTie transcript assembly command construction, dry-run simulation, and executable checks.

:Created: November 8, 2024
:Updated: July 14, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from unittest.mock import patch

import pytest

from pyseqrna.modules.transcript_assembly import create_transcript_assembler, get_available_transcript_assemblers
from pyseqrna.modules.transcript_assembly.stringtie import StringTieAssembler


@patch("shutil.which")
@patch("pyseqrna.modules.transcript_assembly.base.FileManager.verify_files_exist")
@patch("pyseqrna.modules.transcript_assembly.base.ConfigManager.read_tool_config")
def test_stringtie_command_construction(mock_config, mock_verify, mock_which, temp_outdir):
    """Test that StringTie commands include expected assembly inputs and outputs."""
    mock_which.return_value = "/usr/bin/stringtie"
    mock_verify.return_value = True
    mock_config.return_value = {"stringtie": {"extra_args": "", "merge_extra_args": ""}}

    assembler = StringTieAssembler(
        bam_dict={"sample1": {"bam": "/path/to/sample1.sorted.bam"}},
        annotation_file="/path/to/genes.gtf",
        out_dir=temp_outdir,
        cpu_threads=8,
    )

    sample_dir = Path(temp_outdir) / "stringtie_results" / "sample1"
    command = assembler._build_sample_command("sample1", "/path/to/sample1.sorted.bam", sample_dir)

    assert "/usr/bin/stringtie /path/to/sample1.sorted.bam" in command
    assert "-p 8" in command
    assert "-G /path/to/genes.gtf" in command
    assert f"-o {sample_dir / 'sample1.gtf'}" in command
    assert f"-A {sample_dir / 'sample1.gene_abund.tab'}" in command


@patch("shutil.which")
@patch("pyseqrna.modules.transcript_assembly.base.FileManager.verify_files_exist")
@patch("pyseqrna.modules.transcript_assembly.base.ConfigManager.read_tool_config")
def test_stringtie_dryrun_records_commands(mock_config, mock_verify, mock_which, temp_outdir):
    """Test StringTie dry-run emits per-sample and merge commands without external tools."""
    mock_which.return_value = None
    mock_verify.return_value = True
    mock_config.return_value = {"stringtie": {"extra_args": "", "merge_extra_args": ""}}

    assembler = create_transcript_assembler(
        "stringtie",
        bam_dict={"sample1": {"bam": "/path/to/sample1.sorted.bam"}},
        annotation_file="/path/to/genes.gtf",
        out_dir=temp_outdir,
        dryrun=True,
        cpu_threads=4,
        merge=True,
    )

    results = assembler.run()
    simulated = assembler.dry_run_manager.simulated_operations

    assert results["tool"] == "stringtie"
    assert results["merged"] is True
    assert "stringtie" in get_available_transcript_assemblers()
    assert len(simulated) == 2
    assert simulated[0]["stage"] == "stringtie"
    assert simulated[1]["stage"] == "stringtie_merge"


@patch("shutil.which")
@patch("pyseqrna.modules.transcript_assembly.base.FileManager.verify_files_exist")
def test_stringtie_requires_executable_outside_dryrun(mock_verify, mock_which, temp_outdir):
    """Test StringTie raises when executable is missing outside dry-run mode."""
    mock_which.return_value = None
    mock_verify.return_value = True

    with pytest.raises(Exception, match="stringtie executable not found"):
        StringTieAssembler(
            bam_dict={"sample1": {"bam": "/path/to/sample1.sorted.bam"}},
            annotation_file="/path/to/genes.gtf",
            out_dir=temp_outdir,
        )


__author__ = "Naveen Duhan"
