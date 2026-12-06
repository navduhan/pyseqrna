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

from collections import Counter
from pathlib import Path
import time
from unittest.mock import patch

import pandas as pd
import pytest

from pyseqrna.modules.multimapped_groups import (
    MultimappedGroupsAnalyzer,
    filter_mmg_fasta_by_ids,
)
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
            seg2.flag = 0x100  # Secondary alignment at paralog locus AT1G01020!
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
    """Verify ProcessPoolExecutor MultimappedGroupsAnalyzer captures 0x100 secondary paralogs and matches sequential."""
    gff_path, bam_dict = _create_mini_gff_and_bams(tmp_path)
    genome_fa = tmp_path / "mini_genome.fa"
    genome_fa.write_text(">chr1\n" + ("ACGT" * 500) + "\n", encoding="utf-8")

    seq_mmg = MultimappedGroupsAnalyzer(
        bam_files=bam_dict,
        gff_file=str(gff_path),
        reference_genome=str(genome_fa),
        out_dir=str(tmp_path / "mmg_seq"),
        min_count=1,
        percent_sample=0.5,
        cpu_threads=1,
    )
    res_seq = seq_mmg.run(save_results=True)

    par_mmg = MultimappedGroupsAnalyzer(
        bam_files=bam_dict,
        gff_file=str(gff_path),
        reference_genome=str(genome_fa),
        out_dir=str(tmp_path / "mmg_par"),
        min_count=1,
        percent_sample=0.5,
        cpu_threads=3,
    )
    res_par = par_mmg.run(save_results=True)

    pd.testing.assert_frame_equal(res_par["results"], res_seq["results"])
    assert par_mmg.sample_summaries == seq_mmg.sample_summaries
    assert len(res_par["results"]) == 1
    row = res_par["results"].iloc[0]
    assert row["Gene"] == "AT1G01010;AT1G01020"
    assert (int(row["S1"]), int(row["S2"]), int(row["S3"])) == (3, 4, 5)
    assert (tmp_path / "mmg_par" / "sequences" / "mmg_representatives.fa").is_file()
    assert (tmp_path / "mmg_par" / "sequences" / "mmg_shared_footprints.fa").is_file()


def test_mmg_support_gated_inverted_index_collapse_and_hyphenated_genes(tmp_path):
    """Verify support-gated O(G*d) collapsing preserves hyphenated IDs and ignores 1-read artifacts."""
    gff_path = tmp_path / "genes.gff3"
    gff_path.write_text(
        "##gff-version 3\nchr1\t.\tgene\t1\t200\t.\t+\t.\tID=HLA-A\nchr2\t.\tgene\t1\t200\t.\t+\t.\tID=HLA-B\n",
        encoding="utf-8",
    )
    analyzer = MultimappedGroupsAnalyzer(
        bam_files={"S1": "a.bam", "S2": "b.bam"},
        gff_file=str(gff_path),
        out_dir=str(tmp_path / "out"),
        min_count=50,
        percent_sample=0.5,
        dryrun=True,
    )

    # 1) Supported 3-gene family HLA-A;HLA-B;HLA-C absorbs HLA-A;HLA-B cleanly
    # 2) Unsupported 1-read artifact AT1G01010;AT1G01020;AT9G99999 MUST NOT absorb 500-read AT1G01010;AT1G01020!
    counts_s1 = Counter(
        {
            ("HLA-A", "HLA-B"): 40,
            ("HLA-A", "HLA-B", "HLA-C"): 80,
            ("AT1G01010", "AT1G01020"): 500,
            ("AT1G01010", "AT1G01020", "AT9G99999"): 1,
        }
    )
    counts_s2 = Counter(
        {
            ("HLA-A", "HLA-B"): 30,
            ("HLA-A", "HLA-B", "HLA-C"): 90,
            ("AT1G01010", "AT1G01020"): 480,
        }
    )
    # Add 2,000 synthetic 1-read noise pairs to verify sub-second inverted index speed
    for k in range(2000):
        counts_s1[(f"NOISE_A_{k}", f"NOISE_B_{k}")] = 1

    t0 = time.perf_counter()
    collapsed = analyzer._collapse_groups({"S1": counts_s1, "S2": counts_s2})
    elapsed = time.perf_counter() - t0
    assert elapsed < 1.0

    # HLA-A;HLA-B merged into supported HLA-A;HLA-B;HLA-C (40+80=120, 30+90=120)
    assert collapsed["S1"][("HLA-A", "HLA-B", "HLA-C")] == 120
    assert collapsed["S2"][("HLA-A", "HLA-B", "HLA-C")] == 120
    assert ("HLA-A", "HLA-B") not in collapsed["S1"]

    # Real 500-read pair AT1G01010;AT1G01020 was NOT swallowed into 1-read AT9G99999 artifact!
    assert collapsed["S1"][("AT1G01010", "AT1G01020")] == 500
    assert collapsed["S2"][("AT1G01010", "AT1G01020")] == 480


def test_mmg_fasta_metadata_export_and_deg_fasta_subsetting(tmp_path):
    """Verify spliced member/representative/footprint FASTA generation, reverse-complementing, and DEG subsetting."""
    from pyseqrna.modules.multimapped_groups.analyzer import _reverse_complement

    exon1_seq = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"  # 39 bp
    intron_seq = "GTAAGT" + ("T" * 30) + "TTGCAG"  # 42 bp
    exon2_seq = "CCGGTTAACCGGTTAACCGGTTAACCGGTTAA"  # 32 bp
    spliced_expected = exon1_seq + exon2_seq

    # chr1 (+) has AT1G01010; chr2 (-) has reverse-complement paralog AT2G02020 (with 1 SNP)
    paralog_spliced = exon1_seq[:-1] + "A" + exon2_seq
    chr1_seq = ("N" * 20) + exon1_seq + intron_seq + exon2_seq + ("N" * 20)
    # On '-' strand, genomic forward carries revcomp(exon2) + revcomp(intron) + revcomp(exon1_mut)
    chr2_seq = (
        ("N" * 30)
        + _reverse_complement(exon2_seq)
        + _reverse_complement(intron_seq)
        + _reverse_complement(paralog_spliced[: len(exon1_seq)])
        + ("N" * 30)
    )

    genome_fa = tmp_path / "genome.fa"
    genome_fa.write_text(f">chr1\n{chr1_seq}\n>chr2\n{chr2_seq}\n", encoding="utf-8")

    # 1-based inclusive coordinates for GFF3
    c1_e1_s, c1_e1_e = 21, 20 + len(exon1_seq)
    c1_e2_s = c1_e1_e + len(intron_seq) + 1
    c1_e2_e = c1_e2_s + len(exon2_seq) - 1

    c2_e2_s, c2_e2_e = 31, 30 + len(exon2_seq)
    c2_e1_s = c2_e2_e + len(intron_seq) + 1
    c2_e1_e = c2_e1_s + len(exon1_seq) - 1

    gff_path = tmp_path / "paralog.gff3"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                f"chr1\t.\tgene\t{c1_e1_s}\t{c1_e2_e}\t.\t+\t.\tID=gene:AT1G01010",
                f"chr1\t.\tmRNA\t{c1_e1_s}\t{c1_e2_e}\t.\t+\t.\tID=transcript:AT1G01010.1;Parent=gene:AT1G01010",
                f"chr1\t.\texon\t{c1_e1_s}\t{c1_e1_e}\t.\t+\t.\tParent=transcript:AT1G01010.1",
                f"chr1\t.\texon\t{c1_e2_s}\t{c1_e2_e}\t.\t+\t.\tParent=transcript:AT1G01010.1",
                f"chr2\t.\tgene\t{c2_e2_s}\t{c2_e1_e}\t.\t-\t.\tID=gene:AT2G02020",
                f"chr2\t.\tmRNA\t{c2_e2_s}\t{c2_e1_e}\t.\t-\t.\tID=transcript:AT2G02020.1;Parent=gene:AT2G02020",
                f"chr2\t.\texon\t{c2_e2_s}\t{c2_e2_e}\t.\t-\t.\tParent=transcript:AT2G02020.1",
                f"chr2\t.\texon\t{c2_e1_s}\t{c2_e1_e}\t.\t-\t.\tParent=transcript:AT2G02020.1",
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    out_dir = tmp_path / "mmg_out"
    analyzer = MultimappedGroupsAnalyzer(
        bam_files={"S1": str(tmp_path / "S1.bam"), "S2": str(tmp_path / "S2.bam")},
        gff_file=str(gff_path),
        reference_genome=str(genome_fa),
        out_dir=str(out_dir),
        feature="exon",
        export_fasta=True,
    )
    analyzer._load_gene_intervals()

    results_df = pd.DataFrame(
        [{"MMG": "MMG_1", "Gene": "AT1G01010;AT2G02020", "S1": 250, "S2": 310}]
    )
    created = analyzer._export_mmg_sequences_and_metadata(results_df)
    assert len(created) == 5

    meta_df = analyzer.metadata_df
    assert len(meta_df) == 1
    assert meta_df.iloc[0]["Group_Class"] == "trans_paralog"
    assert meta_df.iloc[0]["Group_Size"] == 2
    assert float(meta_df.iloc[0]["Mean_Seq_Identity_Pct"]) > 95.0

    member_fa = (out_dir / "sequences" / "mmg_member_transcripts.fa").read_text(encoding="utf-8")
    assert spliced_expected in member_fa.replace("\n", "")
    assert paralog_spliced in member_fa.replace("\n", "")

    rep_fa_path = out_dir / "sequences" / "mmg_representatives.fa"
    deg_fa_path = tmp_path / "Filtered_DEG_MMGs_representatives.fa"
    written = filter_mmg_fasta_by_ids(rep_fa_path, deg_fa_path, {"MMG_1": ["A6-M6", "V6-M6"]})
    assert written == deg_fa_path
    deg_text = deg_fa_path.read_text(encoding="utf-8")
    assert ">MMG_1|" in deg_text
    assert "|deg_comparisons=A6-M6,V6-M6" in deg_text


def test_mmg_4kb_sorted_bin_lookup_handles_boundary_and_spliced_reads(tmp_path):
    """Verify 4096 bp sorted genomic bins handle bin-boundary and multi-kb spliced reads accurately."""
    from pyseqrna.modules.multimapped_groups.analyzer import _genes_overlapping_read_binned

    gff_path = tmp_path / "bins.gff3"
    gff_path.write_text(
        "\n".join(
            [
                "##gff-version 3",
                "chr1\t.\tgene\t4080\t4120\t.\t+\t.\tID=G_BOUNDARY",
                "chr1\t.\texon\t4080\t4120\t.\t+\t.\tgene_id=G_BOUNDARY",
                "chr1\t.\tgene\t25000\t25100\t.\t+\t.\tID=G_DISTAL",
                "chr1\t.\texon\t25000\t25100\t.\t+\t.\tgene_id=G_DISTAL",
                "chr1\t.\tgene\t12000\t12500\t.\t+\t.\tID=G_INTRON_BYPASSED",
                "chr1\t.\texon\t12000\t12500\t.\t+\t.\tgene_id=G_INTRON_BYPASSED",
            ]
        )
        + "\n",
        encoding="utf-8",
    )
    analyzer = MultimappedGroupsAnalyzer(
        bam_files={"S1": "a.bam"},
        gff_file=str(gff_path),
        out_dir=str(tmp_path / "out"),
        dryrun=True,
    )
    assert analyzer.bin_size == 4096
    bins = analyzer._load_gene_intervals()

    class _FakeRead:
        """Minimal mock read exposing reference_name, is_reverse, and get_blocks."""

        def __init__(self, blocks):
            """Initialize mock read with aligned reference blocks."""
            self.reference_name = "chr1"
            self.is_reverse = False
            self._blocks = blocks

        def get_blocks(self):
            """Return aligned 0-based half-open blocks."""
            return self._blocks

    # Unspliced read crossing bin 0 -> bin 1 boundary (4090..4110)
    ov_boundary = _genes_overlapping_read_binned(_FakeRead([(4090, 4110)]), bins, analyzer.bin_size, 1, 0.0)
    assert ov_boundary == {"G_BOUNDARY": 20}

    # Spliced read jumping from 4085..4100 over G_INTRON_BYPASSED to 25010..25040
    ov_spliced = _genes_overlapping_read_binned(
        _FakeRead([(4085, 4100), (25010, 25040)]),
        bins,
        analyzer.bin_size,
        1,
        0.0,
    )
    assert ov_spliced == {"G_BOUNDARY": 15, "G_DISTAL": 30}


__author__ = "Naveen Duhan"
