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
from typing import Any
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


def test_genomic_overlaps_spliced_intron_modes_and_ambiguity(tmp_path):
    """Verify CIGAR N intron skips, Union/IntersectionStrict/IntersectionNotEmpty, and ambiguity handling."""
    pysam = pytest.importorskip("pysam")

    gtf_path = tmp_path / "modes.gtf"
    gtf_path.write_text(
        "\n".join(
            [
                # GENE_OUTER has two exons (101..200 and 801..900) spanning intron 201..800
                'chr1\ttest\texon\t101\t200\t.\t+\t.\tgene_id "GENE_OUTER"; transcript_id "TX_OUTER";',
                'chr1\ttest\texon\t801\t900\t.\t+\t.\tgene_id "GENE_OUTER"; transcript_id "TX_OUTER";',
                # GENE_INTRON sits wholly inside GENE_OUTER's intron (401..500) on '+' strand
                'chr1\ttest\texon\t401\t500\t.\t+\t.\tgene_id "GENE_INTRON"; transcript_id "TX_INTRON";',
                # Overlapping pair: GENE_OV1 (1101..1250) and GENE_OV2 (1201..1350) share 1201..1250
                'chr1\ttest\texon\t1101\t1250\t.\t+\t.\tgene_id "GENE_OV1"; transcript_id "TX_OV1";',
                'chr1\ttest\texon\t1201\t1350\t.\t+\t.\tgene_id "GENE_OV2"; transcript_id "TX_OV2";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 3000, "SN": "chr1"}]}
    bam_path = tmp_path / "modes.bam"

    def _mk_read(qname: str, pos0: int, cigar: list[tuple[int, int]], flag: int = 0) -> Any:
        """Create a single synthetic BAM alignment record."""
        r = pysam.AlignedSegment()
        r.query_name = qname
        qlen = sum(length for op, length in cigar if op in (0, 1, 4))
        r.query_sequence = "A" * qlen
        r.flag = flag
        r.reference_id = 0
        r.reference_start = pos0
        r.mapping_quality = 60
        r.cigar = cigar
        r.query_qualities = pysam.qualitystring_to_array("I" * qlen)
        r.set_tag("NH", 1)
        return r

    reads = [
        # 1) Spliced read (50M600N50M at 0-based 150 -> blocks 150..200 and 800..850):
        #    wholly inside GENE_OUTER exons, skips completely over GENE_INTRON (400..500)!
        _mk_read("r_spliced", 150, [(0, 50), (3, 600), (0, 50)]),
        # 2) Exon-intron overhang read (0-based 180..230): 20 bp in GENE_OUTER exon + 30 bp in intron
        _mk_read("r_overhang", 180, [(0, 50)]),
    # 3) Partial overlap read (0-based 1170..1220): 30 bp unique to GENE_OV1 + 20 bp in OV1∩OV2
        #    -> Ambiguous in Union ({OV1}∪{OV1,OV2}={OV1,OV2}), but uniquely GENE_OV1 in
        #       IntersectionStrict & IntersectionNotEmpty ({OV1}∩{OV1,OV2}={OV1})!
        _mk_read("r_partial_ov", 1170, [(0, 50)]),
        # 4) Pure shared-zone read (0-based 1205..1245): wholly inside OV1∩OV2 -> Ambiguous in ALL 3 modes!
        _mk_read("r_pure_ambig", 1205, [(0, 40)]),
    ]
    reads.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_b:
        for rec in reads:
            out_b.write(rec)

    counts_by_mode = {}
    for mode in (OverlapMode.UNION, OverlapMode.INTERSECTION_STRICT, OverlapMode.INTERSECTION_NOT_EMPTY):
        q = GenomicOverlapsQuantifier(
            bam_dict={"S1": str(bam_path)},
            annotation_file=str(gtf_path),
            out_dir=str(tmp_path / f"out_{mode.value}"),
            overlap_mode=mode,
            stranded="yes",
        )
        df = q.run().set_index("Gene")["S1"].to_dict()
        counts_by_mode[mode] = df

    # Spliced read NEVER contaminates GENE_INTRON in any mode
    for mode in counts_by_mode:
        assert counts_by_mode[mode]["GENE_INTRON"] == 0
        assert counts_by_mode[mode]["GENE_OV2"] == 0

    # Union: r_spliced + r_overhang -> GENE_OUTER=2; r_partial_ov & r_pure_ambig -> ambiguous (OV1=0)
    assert counts_by_mode[OverlapMode.UNION]["GENE_OUTER"] == 2
    assert counts_by_mode[OverlapMode.UNION]["GENE_OV1"] == 0

    # IntersectionStrict: r_spliced is 100% in GENE_OUTER (r_overhang hits intron -> ∅),
    # and r_partial_ov is 100% inside GENE_OV1 ({OV1} ∩ {OV1, OV2} = {OV1}) -> OV1=1!
    assert counts_by_mode[OverlapMode.INTERSECTION_STRICT]["GENE_OUTER"] == 1
    assert counts_by_mode[OverlapMode.INTERSECTION_STRICT]["GENE_OV1"] == 1

    # IntersectionNotEmpty: r_spliced + r_overhang -> GENE_OUTER=2; r_partial_ov -> GENE_OV1=1!
    assert counts_by_mode[OverlapMode.INTERSECTION_NOT_EMPTY]["GENE_OUTER"] == 2
    assert counts_by_mode[OverlapMode.INTERSECTION_NOT_EMPTY]["GENE_OV1"] == 1


def test_genomic_overlaps_paired_dutp_auto_strand_stringtie_gz_and_em(tmp_path):
    """Verify paired-end dUTP fragment counting, auto-strand inference, .gtf.gz StringTie IDs, and EM rescue."""
    import gzip

    pysam = pytest.importorskip("pysam")

    # Compressed StringTie-style GTF with NO 'gene' rows (STRG.1 on '+', STRG.2 on '-', paralogs PARA_A & PARA_B on '+')
    gtf_gz = tmp_path / "stringtie_merged.gtf.gz"
    with gzip.open(gtf_gz, "wt", encoding="utf-8") as gz_h:
        gz_h.write(
            "\n".join(
                [
                    'chr1\tStringTie\texon\t101\t400\t1000\t+\t.\tgene_id "STRG.1"; transcript_id "STRG.1.1";',
                    'chr1\tStringTie\texon\t601\t900\t1000\t-\t.\tgene_id "STRG.2"; transcript_id "STRG.2.1";',
                    'chr1\tStringTie\texon\t1201\t1500\t1000\t+\t.\tgene_id "PARA_HIGH"; transcript_id "PARA_HIGH.1";',
                    'chr1\tStringTie\texon\t1801\t2100\t1000\t+\t.\tgene_id "PARA_LOW"; transcript_id "PARA_LOW.1";',
                ]
            )
            + "\n"
        )

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 3000, "SN": "chr1"}]}
    bam_path = tmp_path / "dutp_pe.bam"
    records = []

    def _add_dutp_pair(qname: str, pos1: int, pos2: int, gene_is_plus: bool, nh: int = 1, secondary: bool = False) -> None:
        """Append a reverse-stranded (dUTP) proper pair: Read1 antisense, Read2 sense."""
        sec_bit = 0x100 if secondary else 0
        # For '+' gene in dUTP: Read1 is reverse (0x10), Read2 is forward (0x20 on mate)
        # For '-' gene in dUTP: Read1 is forward, Read2 is reverse
        r1 = pysam.AlignedSegment()
        r1.query_name = qname
        r1.query_sequence = "A" * 50
        r1.flag = 0x1 | 0x2 | 0x40 | (0x10 if gene_is_plus else 0x20) | sec_bit
        r1.reference_id = 0
        r1.reference_start = pos1
        r1.mapping_quality = 3 if nh > 1 else 60
        r1.cigar = [(0, 50)]
        r1.next_reference_id = 0
        r1.next_reference_start = pos2
        r1.query_qualities = pysam.qualitystring_to_array("I" * 50)
        r1.set_tag("NH", nh)

        r2 = pysam.AlignedSegment()
        r2.query_name = qname
        r2.query_sequence = "T" * 50
        r2.flag = 0x1 | 0x2 | 0x80 | (0x20 if gene_is_plus else 0x10) | sec_bit
        r2.reference_id = 0
        r2.reference_start = pos2
        r2.mapping_quality = 3 if nh > 1 else 60
        r2.cigar = [(0, 50)]
        r2.next_reference_id = 0
        r2.next_reference_start = pos1
        r2.query_qualities = pysam.qualitystring_to_array("I" * 50)
        r2.set_tag("NH", nh)
        records.extend([r1, r2])

    # 15 proper dUTP pairs on STRG.1 ('+') and 12 proper dUTP pairs on STRG.2 ('-')
    for i in range(15):
        _add_dutp_pair(f"strg1_{i}", 120, 280, gene_is_plus=True)
    for i in range(12):
        _add_dutp_pair(f"strg2_{i}", 620, 780, gene_is_plus=False)

    # 18 unique pairs on PARA_HIGH, 2 unique pairs on PARA_LOW (9:1 ratio, equal 300 bp length)
    for i in range(18):
        _add_dutp_pair(f"phigh_{i}", 1220, 1380, gene_is_plus=True)
    for i in range(2):
        _add_dutp_pair(f"plow_{i}", 1820, 1980, gene_is_plus=True)

    # 20 multi-mapped pairs (NH=2) hitting both PARA_HIGH (primary) and PARA_LOW (0x100 secondary)
    for i in range(20):
        _add_dutp_pair(f"mm_para_{i}", 1230, 1370, gene_is_plus=True, nh=2, secondary=False)
        _add_dutp_pair(f"mm_para_{i}", 1830, 1970, gene_is_plus=True, nh=2, secondary=True)

    records.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_b:
        for rec in records:
            out_b.write(rec)

    # 1) Auto-stranded unique counting
    out_auto = tmp_path / "auto_unique"
    q_auto = GenomicOverlapsQuantifier(
        bam_dict={"S1": str(bam_path)},
        annotation_file=str(gtf_gz),
        out_dir=str(out_auto),
        stranded="auto",
        multi_mapping_mode="none",
    )
    df_auto = q_auto.run().set_index("Gene")["S1"].to_dict()
    assert df_auto == {"PARA_HIGH": 18, "PARA_LOW": 2, "STRG.1": 15, "STRG.2": 12}
    assert q_auto.sample_assignment_summaries["S1"]["Inferred_Strand"] == "reverse"
    assert (out_auto / "Gene_Lengths.tsv").is_file()
    assert (out_auto / "Quantification_Summary.tsv").is_file()

    # 2) Fractional (50/50 -> +10 each) vs 2-stage EM (90/10 -> +18 / +2)
    q_frac = GenomicOverlapsQuantifier(
        bam_dict={"S1": str(bam_path)},
        annotation_file=str(gtf_gz),
        out_dir=str(tmp_path / "frac"),
        stranded="reverse",
        multi_mapping_mode="fractional",
    )
    df_frac = q_frac.run().set_index("Gene")["S1"].to_dict()
    assert (df_frac["PARA_HIGH"], df_frac["PARA_LOW"]) == (28, 12)

    q_em = GenomicOverlapsQuantifier(
        bam_dict={"S1": str(bam_path)},
        annotation_file=str(gtf_gz),
        out_dir=str(tmp_path / "em"),
        stranded="reverse",
        multi_mapping_mode="em",
    )
    df_em = q_em.run().set_index("Gene")["S1"].to_dict()
    assert (df_em["PARA_HIGH"], df_em["PARA_LOW"]) == (36, 4)


def test_genomic_overlaps_exact_parity_against_htseq_count(tmp_path):
    """Head-to-head parity test against external htseq-count across modes and strandedness."""
    import shutil
    import subprocess

    pysam = pytest.importorskip("pysam")
    htseq_bin = shutil.which("htseq-count") or (
        "/Users/naveen.duhan/.local/bin/htseq-count"
        if Path("/Users/naveen.duhan/.local/bin/htseq-count").is_file()
        else None
    )
    if not htseq_bin:
        pytest.skip("htseq-count executable not installed in environment")

    gtf_path = tmp_path / "parity.gtf"
    gtf_path.write_text(
        "\n".join(
            [
                'chr1\ttest\texon\t101\t250\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";',
                'chr1\ttest\texon\t501\t650\t.\t+\t.\tgene_id "G1"; transcript_id "G1.1";',
                'chr1\ttest\texon\t321\t420\t.\t-\t.\tgene_id "G2_INTRON_MINUS"; transcript_id "G2.1";',
                'chr1\ttest\texon\t901\t1050\t.\t+\t.\tgene_id "G3_OV_A"; transcript_id "G3.1";',
                'chr1\ttest\texon\t1001\t1150\t.\t+\t.\tgene_id "G4_OV_B"; transcript_id "G4.1";',
            ]
        )
        + "\n",
        encoding="utf-8",
    )

    header = {"HD": {"VN": "1.6", "SO": "coordinate"}, "SQ": [{"LN": 2000, "SN": "chr1"}]}
    bam_path = tmp_path / "parity.bam"

    def _seg(qname: str, pos0: int, cigar: list[tuple[int, int]], is_rev: bool = False, nh: int = 1, mapq: int = 60):
        """Construct single-end BAM segment for HTSeq parity check."""
        s = pysam.AlignedSegment()
        s.query_name = qname
        qlen = sum(ln for op, ln in cigar if op in (0, 1, 4))
        s.query_sequence = "G" * qlen
        s.flag = 0x10 if is_rev else 0
        s.reference_id = 0
        s.reference_start = pos0
        s.mapping_quality = mapq
        s.cigar = cigar
        s.query_qualities = pysam.qualitystring_to_array("I" * qlen)
        s.set_tag("NH", nh)
        return s

    segs = [
        _seg("u1", 120, [(0, 50)], is_rev=False),  # G1 exonic '+'
        _seg("u2_splice", 210, [(0, 40), (3, 250), (0, 40)], is_rev=False),  # G1 spliced over G2_INTRON_MINUS
        _seg("u3_overhang", 230, [(0, 40)], is_rev=False),  # G1 exon overhang
        _seg("u4_minus", 340, [(0, 50)], is_rev=True),  # G2_INTRON_MINUS '-'
        _seg("u5_antisense_g1", 130, [(0, 50)], is_rev=True),  # antisense to G1
        _seg("u6_partial_ov", 970, [(0, 50)], is_rev=False),  # 30 bp G3_OV_A + 20 bp G3∩G4
        _seg("u7_full_ambig", 1005, [(0, 40)], is_rev=False),  # wholly inside G3∩G4
        _seg("u8_multimap", 140, [(0, 50)], is_rev=False, nh=2, mapq=3),  # NH=2 multi-mapper
        _seg("u9_lowmapq", 520, [(0, 50)], is_rev=False, nh=1, mapq=2),  # MAPQ < 10
    ]
    segs.sort(key=lambda x: x.reference_start)
    with pysam.AlignmentFile(str(bam_path), "wb", header=header) as out_b:
        for rec in segs:
            out_b.write(rec)
    pysam.index(str(bam_path))

    mode_pairs = [
        (OverlapMode.UNION, "union"),
        (OverlapMode.INTERSECTION_STRICT, "intersection-strict"),
        (OverlapMode.INTERSECTION_NOT_EMPTY, "intersection-nonempty"),
    ]
    for go_mode, ht_mode in mode_pairs:
        for strand_opt in ("no", "yes", "reverse"):
            proc = subprocess.run(
                [
                    htseq_bin,
                    "-f",
                    "bam",
                    "-r",
                    "pos",
                    "-s",
                    strand_opt,
                    "-a",
                    "10",
                    "-t",
                    "exon",
                    "-i",
                    "gene_id",
                    "-m",
                    ht_mode,
                    str(bam_path),
                    str(gtf_path),
                ],
                check=True,
                capture_output=True,
                text=True,
            )
            ht_counts = {}
            for line in proc.stdout.splitlines():
                if line and not line.startswith("__"):
                    gid, cnt = line.split("\t")
                    ht_counts[gid] = int(cnt)

            go_q = GenomicOverlapsQuantifier(
                bam_dict={"S1": str(bam_path)},
                annotation_file=str(gtf_path),
                out_dir=str(tmp_path / f"go_{go_mode.value}_{strand_opt}"),
                overlap_mode=go_mode,
                stranded=strand_opt,
                min_mapping_quality=10,
                multi_mapping_mode="none",
            )
            go_counts = go_q.run().set_index("Gene")["S1"].to_dict()
            assert go_counts == ht_counts, f"Mismatch in mode={ht_mode}, strand={strand_opt}: {go_counts} vs {ht_counts}"


__author__ = "Naveen Duhan"
