#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit Tests for Quantification and Multimapped Groups Modules

Tests ``FeatureCountsQuantifier`` command building and verifies exact parity between
sequential and multi-process ``ProcessPoolExecutor`` execution for
``GenomicOverlapsQuantifier`` and ``MultimappedGroupsAnalyzer``.

:Created: January 20, 2025
:Updated: December 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from unittest.mock import patch

import pandas as pd
import pytest

from pyseqrna.modules.multimapped_groups.analyzer import MultimappedGroupsAnalyzer
from pyseqrna.modules.quantification.featurecounts import FeatureCountsQuantifier as FeatureCounts
from pyseqrna.modules.quantification.genomic_overlaps import GenomicOverlapsQuantifier, OverlapMode


@pytest.fixture
def mock_fc_config():
    """Return mock featureCounts configuration parameters."""
    return {"featureCount": {"-T": "4", "-p": ""}}  # Note: Config section name might be featureCount or featurecounts


@patch("shutil.which")
@patch("pyseqrna.modules.quantification.featurecounts.FeatureCountsQuantifier.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_featurecounts_initialization(mock_verify, mock_load_config, mock_which, mock_fc_config, temp_outdir):
    """Test FeatureCounts initialization."""
    mock_which.return_value = "/usr/bin/featureCounts"
    mock_load_config.return_value = mock_fc_config
    mock_verify.return_value = True

    quantifier = FeatureCounts(bam_dict={"sample1": ["/path/to/bam"]}, annotation_file="/path/to/gtf", out_dir=temp_outdir)

    assert quantifier.tool_name == "featurecounts"  # Changed from name to tool_name
    assert quantifier.executable_path == "/usr/bin/featureCounts"
    assert quantifier.annotation_file == "/path/to/gtf"


@patch("shutil.which")
@patch("pyseqrna.modules.quantification.featurecounts.FeatureCountsQuantifier.load_config")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_build_command(mock_verify, mock_load_config, mock_which, mock_fc_config, temp_outdir):
    """Test FeatureCounts command preparation."""
    mock_which.return_value = "/usr/bin/featureCounts"
    mock_load_config.return_value = mock_fc_config
    mock_verify.return_value = True

    quantifier = FeatureCounts(bam_dict={"sample1": ["/path/to/bam"]}, annotation_file="/path/to/gtf", out_dir=temp_outdir)

    # Test _build_command directly
    cmd = quantifier._build_command("sample1", "/path/to/sample1.bam")

    assert "/usr/bin/featureCounts" in cmd
    assert "-a /path/to/gtf" in cmd
    assert "-o" in cmd
    assert "/path/to/sample1.bam" in cmd


@patch("shutil.which")
@patch("pyseqrna.utils.file_manager.FileManager.verify_files_exist")
def test_featurecounts_not_found(mock_verify, mock_which, temp_outdir):
    """Test error when FeatureCounts is not found."""
    mock_which.return_value = None
    mock_verify.return_value = True

    from pyseqrna.modules.quantification.base import QuantificationError

    with pytest.raises(QuantificationError, match="featureCounts executable not found"):
        FeatureCounts(bam_dict={"sample1": ["/path/to/bam"]}, annotation_file="/path/to/gtf", out_dir=temp_outdir)


def _create_mini_gff_and_bams(base_dir: Path) -> tuple[Path, dict[str, str]]:
    """
    Create a miniature GFF3 annotation and three coordinate-sorted, indexed BAM files.

    Includes uniquely mapped and NH>1 multi-mapped alignments across two genes so both
    ``GenomicOverlapsQuantifier`` and ``MultimappedGroupsAnalyzer`` can be verified.

    Args:
        base_dir: Temporary directory for synthetic GFF3 and BAM files.

    Returns:
        tuple[Path, dict[str, str]]: ``(gff_path, bam_dict)`` mapping sample IDs to BAM paths.
    """
    pysam = pytest.importorskip("pysam")

    gff_path = base_dir / "mini_genes.gff3"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\tensembl\tgene\t100\t300\t.\t+\t.\tID=gene:AT1G01010;Name=NAC001",
                "chr1\tensembl\tmRNA\t100\t300\t.\t+\t.\tID=transcript:AT1G01010.1;Parent=gene:AT1G01010",
                "chr1\tensembl\texon\t100\t250\t.\t+\t.\tParent=transcript:AT1G01010.1",
                "chr1\tensembl\tgene\t500\t750\t.\t+\t.\tID=gene:AT1G01020;Name=ARV1",
                "chr1\tensembl\tmRNA\t500\t750\t.\t+\t.\tID=transcript:AT1G01020.1;Parent=gene:AT1G01020",
                "chr1\tensembl\texon\t500\t700\t.\t+\t.\tParent=transcript:AT1G01020.1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    header = {
        "HD": {"VN": "1.6", "SO": "coordinate"},
        "SQ": [{"LN": 2000, "SN": "chr1"}],
    }

    bam_dict: dict[str, str] = {}
    for sample_idx, sample_id in enumerate(("S1", "S2", "S3"), start=1):
        bam_path = base_dir / f"{sample_id}.bam"
        records = []

        # Unique reads on AT1G01010 (0-based start 110..160)
        for k in range(3 * sample_idx):
            seg = pysam.AlignedSegment()
            seg.query_name = f"{sample_id}_uniq_g1_{k}"
            seg.query_sequence = "A" * 50
            seg.flag = 0
            seg.reference_id = 0
            seg.reference_start = 110
            seg.mapping_quality = 60
            seg.cigar = [(0, 50)]
            seg.query_qualities = pysam.qualitystring_to_array("I" * 50)
            seg.set_tag("NH", 1)
            records.append(seg)

        # Multi-mapped paired/mate alignments sharing query_name across AT1G01010 and AT1G01020
        for k in range(2 + sample_idx):
            qname = f"{sample_id}_mmg_{k}"
            seg1 = pysam.AlignedSegment()
            seg1.query_name = qname
            seg1.query_sequence = "C" * 50
            seg1.flag = 0
            seg1.reference_id = 0
            seg1.reference_start = 120
            seg1.mapping_quality = 3
            seg1.cigar = [(0, 50)]
            seg1.query_qualities = pysam.qualitystring_to_array("I" * 50)
            seg1.set_tag("NH", 2)
            records.append(seg1)

            seg2 = pysam.AlignedSegment()
            seg2.query_name = qname
            seg2.query_sequence = "G" * 50
            seg2.flag = 0
            seg2.reference_id = 0
            seg2.reference_start = 520
            seg2.mapping_quality = 3
            seg2.cigar = [(0, 50)]
            seg2.query_qualities = pysam.qualitystring_to_array("I" * 50)
            seg2.set_tag("NH", 2)
            records.append(seg2)

        records.sort(key=lambda r: r.reference_start)
        with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_bam:
            for rec in records:
                out_bam.write(rec)
        pysam.index(str(bam_path))
        bam_dict[sample_id] = str(bam_path)

    return gff_path, bam_dict


def test_genomic_overlaps_parallel_matches_sequential(tmp_path):
    """Verify ProcessPoolExecutor GenomicOverlapsQuantifier matches sequential quantification."""
    gff_path, bam_dict = _create_mini_gff_and_bams(tmp_path)

    seq_q = GenomicOverlapsQuantifier(
        bam_dict=bam_dict,
        annotation_file=str(gff_path),
        out_dir=str(tmp_path / "go_seq"),
        overlap_mode=OverlapMode.UNION,
        filter_strategy="strict",
        min_mapping_quality=10,
        count_multi_mapping=False,
        cpu_threads=1,
    )
    seq_q.parallel_samples = 1
    df_seq = seq_q.run()

    par_q = GenomicOverlapsQuantifier(
        bam_dict=bam_dict,
        annotation_file=str(gff_path),
        out_dir=str(tmp_path / "go_par"),
        overlap_mode=OverlapMode.UNION,
        filter_strategy="strict",
        min_mapping_quality=10,
        count_multi_mapping=False,
        cpu_threads=3,
    )
    par_q.parallel_samples = 3
    df_par = par_q.run()

    pd.testing.assert_frame_equal(df_par, df_seq)
    row_g1 = df_par.loc[df_par["Gene"] == "AT1G01010"].iloc[0]
    assert (int(row_g1["S1"]), int(row_g1["S2"]), int(row_g1["S3"])) == (3, 6, 9)


def test_multimapped_groups_parallel_matches_sequential(tmp_path):
    """Verify ProcessPoolExecutor MultimappedGroupsAnalyzer matches sequential MMG counts."""
    gff_path, bam_dict = _create_mini_gff_and_bams(tmp_path)

    seq_mmg = MultimappedGroupsAnalyzer(
        bam_files=bam_dict,
        gff_file=str(gff_path),
        out_dir=str(tmp_path / "mmg_seq"),
        min_count=1,
        percent_sample=0.5,
        cpu_threads=1,
    )
    res_seq = seq_mmg.run(save_results=False)

    par_mmg = MultimappedGroupsAnalyzer(
        bam_files=bam_dict,
        gff_file=str(gff_path),
        out_dir=str(tmp_path / "mmg_par"),
        min_count=1,
        percent_sample=0.5,
        cpu_threads=3,
    )
    res_par = par_mmg.run(save_results=False)

    pd.testing.assert_frame_equal(res_par["results"], res_seq["results"])
    assert par_mmg.sample_summaries == seq_mmg.sample_summaries
    assert len(res_par["results"]) == 1
    row = res_par["results"].iloc[0]
    assert row["Gene"] == "AT1G01010-AT1G01020"
    assert (int(row["S1"]), int(row["S2"]), int(row["S3"])) == (3, 4, 5)


__author__ = "Naveen Duhan"
