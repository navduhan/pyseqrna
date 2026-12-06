#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Multimapped Groups (MMG) Quantification, Classification, and Sequence Extraction Module

This module identifies, quantifies, classifies, and extracts sequences for Multimapped Gene
Groups (MMGs) from aligned RNA-seq BAM files. It captures both trans/tandem paralogous gene
families (via primary and ``0x100`` secondary ``NH > 1`` alignments) and cis-overlapping
multi-gene loci, collapses nested subgroups using a support-gated inverted index, and exports
member transcript, representative, and shared multi-mapping footprint FASTA/BED deliverables.

Features:
    - True multi-locus paralog detection across primary and ``0x100`` secondary BAM alignments
    - Merged exonic union interval lookup per gene (with automatic gene-span fallback)
    - Optional library strand-specificity filtering (``no``, ``yes``, ``reverse``)
    - Hyphen-safe group serialization (``;`` delimiter) preserving symbols like ``HLA-A``
    - Support-gated inverted-index subgroup collapsing in $O(G \\cdot \\bar{d})$ time
    - Structural classification (``trans_paralog``, ``tandem_paralog``, ``cis_overlap``) and sequence identity
    - Automated FASTA/BED export (``mmg_member_transcripts.fa``, ``mmg_representatives.fa``,
      ``mmg_shared_footprints.fa``, and ``mmg_shared_footprints.bed``)
    - Multi-process BAM and footprint extraction via ``ProcessPoolExecutor``

Configuration:
    Configured via ``MultimappedGroupsAnalyzer`` constructor parameters including ``bam_files``,
    ``gff_file``, ``reference_genome``, ``out_dir``, ``feature`` (default ``'exon'``),
    ``min_count``, ``percent_sample``, ``stranded``, and ``export_fasta``.

Dependencies:
    - pysam
    - pandas
    - numpy
    - matplotlib / seaborn (optional, for QC plots)

Classes / Functions / Exceptions:
    - MultimappedGroupsError: Custom exception for multimapped groups analysis errors.
    - _GenomeSequenceAccessor: Indexed or streaming FASTA sequence slicer with ``chr``-prefix resolution.
    - _reverse_complement: Compute reverse-complement nucleotide sequence.
    - _estimate_pairwise_identity_pct: Compute mean pairwise sequence identity across group members.
    - _is_mocked_callable: Detect unit-test mocked callables for safe in-process fallback.
    - _read_reference_blocks_standalone: Extract aligned reference coordinate blocks for a BAM read.
    - _read_matches_strand: Evaluate strand compatibility for stranded RNA-seq libraries.
    - _genes_overlapping_read_binned: Identify overlapping genes using genomic bin intervals.
    - _count_mmg_for_bam: Count multimapped gene groups directly from a single BAM file.
    - _init_mmg_worker: Initialize binned annotation intervals inside a worker process.
    - _count_mmg_sample_worker: Top-level picklable BAM worker for ``ProcessPoolExecutor``.
    - _collect_bam_footprints_worker: Extract merged MMG read alignment blocks for target genes.
    - MultimappedGroupsAnalyzer: Core analyzer for multimapped gene groups and FASTA generation.

:Created: May 20, 2021
:Updated: December 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import difflib
import gzip
import json
import logging
import multiprocessing
import re
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from datetime import datetime
from pathlib import Path
from typing import Any, Dict, FrozenSet, List, Optional, Set, Tuple, Union

import numpy as np
import pandas as pd

from ...utils.command_executor import CommandExecutor
from ...utils.file_manager import FileManager
from ...utils.resource_manager import ResourceManager

try:
    import pysam

    HAS_PYSAM = True
except ImportError:
    pysam = None
    HAS_PYSAM = False

try:
    import pyfastx

    HAS_PYFASTX = True
except ImportError:
    pyfastx = None
    HAS_PYFASTX = False

try:
    import matplotlib.pyplot as plt
    import seaborn as sns

    HAS_PLOTTING = True
    logging.getLogger("matplotlib").setLevel(logging.WARNING)
    logging.getLogger("fontTools").setLevel(logging.WARNING)
except ImportError:
    HAS_PLOTTING = False

_REVCOMP_TABLE = str.maketrans("ACGTUacgtuNn", "TGCAAtgcaaNn")
_MMG_WORKER_STATE: Dict[str, Any] = {}


class MultimappedGroupsError(Exception):
    """Custom exception for multimapped groups analysis errors."""

    pass


def _reverse_complement(seq: str) -> str:
    """
    Return the reverse-complement of a DNA/RNA nucleotide string.

    Args:
        seq: Input nucleotide sequence.

    Returns:
        str: Reverse-complemented sequence.
    """
    return seq.translate(_REVCOMP_TABLE)[::-1]


def _wrap_fasta_sequence(seq: str, width: int = 80) -> str:
    """
    Wrap a nucleotide sequence into fixed-width FASTA lines.

    Args:
        seq: Raw nucleotide string.
        width: Characters per line (default 80).

    Returns:
        str: Newline-joined wrapped sequence string.
    """
    if not seq:
        return ""
    return "\n".join(seq[i : i + width] for i in range(0, len(seq), width))


def _estimate_pairwise_identity_pct(sequences: List[str]) -> Optional[float]:
    """
    Compute mean pairwise nucleotide sequence identity (%) among MMG member sequences.

    Uses exact ``difflib.SequenceMatcher`` ratio for moderate sequences (<= 6 kb) and
    15-mer Jaccard/containment approximation for very long transcripts to stay sub-millisecond.

    Args:
        sequences: List of 5'->3' spliced member nucleotide sequences.

    Returns:
        Optional[float]: Mean pairwise identity percentage in ``[0.0, 100.0]``, or ``None`` if <2 sequences.
    """
    clean_seqs = [s.upper() for s in sequences if s]
    if len(clean_seqs) < 2:
        return None

    # Cap pairwise comparisons to at most the first 8 members for large transposon families
    sampled = clean_seqs[:8]
    scores: List[float] = []
    k = 15

    for idx_a in range(len(sampled)):
        seq_a = sampled[idx_a]
        for idx_b in range(idx_a + 1, len(sampled)):
            seq_b = sampled[idx_b]
            if max(len(seq_a), len(seq_b)) <= 6000:
                matcher = difflib.SequenceMatcher(None, seq_a, seq_b, autojunk=False)
                scores.append(matcher.ratio() * 100.0)
            else:
                kmers_a = {seq_a[i : i + k] for i in range(0, max(1, len(seq_a) - k + 1), 2)}
                kmers_b = {seq_b[i : i + k] for i in range(0, max(1, len(seq_b) - k + 1), 2)}
                union_len = len(kmers_a | kmers_b)
                if union_len > 0:
                    jaccard = len(kmers_a & kmers_b) / float(union_len)
                    # Convert k-mer Jaccard to approximate nucleotide identity via Mash-like relation
                    scores.append(min(100.0, (2.0 * jaccard / (1.0 + jaccard)) ** (1.0 / k) * 100.0 if jaccard > 0 else 0.0))

    if not scores:
        return None
    return round(float(sum(scores) / len(scores)), 2)


class _GenomeSequenceAccessor:
    """
    Lightweight reference FASTA slicer supporting ``pysam.FastaFile`` and pure-Python fallback.

    Automatically reconciles ``chr`` contig-prefix differences between GFF annotations and
    reference genome FASTA headers.
    """

    def __init__(self, fasta_path: Union[str, Path]):
        """
        Initialize the genome sequence accessor.

        Args:
            fasta_path: Path to an uncompressed or bgzipped reference genome FASTA file.
        """
        self.fasta_path = Path(fasta_path)
        self._pysam_fasta: Optional[Any] = None
        self._memory_seqs: Dict[str, str] = {}
        self._contig_alias: Dict[str, str] = {}

        if HAS_PYSAM and not str(self.fasta_path).endswith(".gz"):
            try:
                self._pysam_fasta = pysam.FastaFile(str(self.fasta_path))
                for ref in self._pysam_fasta.references:
                    self._register_contig(ref)
                return
            except Exception:
                self._pysam_fasta = None

        self._load_fasta_into_memory()

    def _register_contig(self, contig: str) -> None:
        """Register exact and ``chr``-normalized aliases for a FASTA contig name."""
        self._contig_alias[contig] = contig
        if contig.startswith("chr"):
            stripped = contig[3:]
            self._contig_alias.setdefault(stripped, contig)
        else:
            self._contig_alias.setdefault(f"chr{contig}", contig)

    def _load_fasta_into_memory(self) -> None:
        """Load plain or ``.gz`` FASTA sequences into memory when ``pysam.FastaFile`` is unavailable."""
        open_fn = gzip.open if str(self.fasta_path).endswith(".gz") else open
        current_name: Optional[str] = None
        chunks: List[str] = []

        with open_fn(self.fasta_path, "rt", encoding="utf-8", errors="replace") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_name is not None:
                        self._memory_seqs[current_name] = "".join(chunks)
                        self._register_contig(current_name)
                    current_name = line[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(line)
            if current_name is not None:
                self._memory_seqs[current_name] = "".join(chunks)
                self._register_contig(current_name)

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        """
        Fetch a 0-based half-open ``[start0, end0)`` slice from ``chrom``.

        Args:
            chrom: Chromosome/contig name from GFF/BAM.
            start0: 0-based start coordinate (inclusive).
            end0: 0-based end coordinate (exclusive).

        Returns:
            str: Uppercase nucleotide sequence, or empty string if contig is absent.
        """
        resolved = self._contig_alias.get(chrom)
        if resolved is None or end0 <= start0:
            return ""
        s0 = max(0, int(start0))
        e0 = max(s0, int(end0))
        if self._pysam_fasta is not None:
            try:
                return self._pysam_fasta.fetch(resolved, s0, e0).upper()
            except Exception:
                return ""
        seq = self._memory_seqs.get(resolved, "")
        return seq[s0:e0].upper() if seq else ""

    def fetch_spliced(self, intervals: List[Tuple[str, int, int, str]]) -> str:
        """
        Extract and splice 0-based half-open intervals in 5'->3' transcription orientation.

        Args:
            intervals: List of ``(chrom, start0, end0, strand)`` tuples for one gene.

        Returns:
            str: Spliced nucleotide sequence (reverse-complemented when ``strand == '-'``).
        """
        if not intervals:
            return ""
        ordered = sorted(intervals, key=lambda iv: iv[1])
        strand = ordered[0][3]
        raw_seq = "".join(self.fetch(chrom, s0, e0) for chrom, s0, e0, _st in ordered)
        if not raw_seq:
            return ""
        return _reverse_complement(raw_seq) if strand == "-" else raw_seq

    def close(self) -> None:
        """Close any open ``pysam.FastaFile`` file descriptor."""
        if self._pysam_fasta is not None:
            try:
                self._pysam_fasta.close()
            except Exception:
                pass
            self._pysam_fasta = None


def _is_mocked_callable(func: Any) -> bool:
    """
    Determine whether a callable has been replaced with a ``unittest.mock`` object.

    Args:
        func: Method or function reference to inspect.

    Returns:
        bool: True if ``func`` appears to be a mock object, False otherwise.
    """
    return bool(hasattr(func, "_mock_name") or hasattr(func, "assert_called"))


def _read_reference_blocks_standalone(read: Any) -> List[Tuple[int, int]]:
    """
    Extract aligned reference coordinate blocks for a ``pysam`` read alignment.

    Args:
        read: ``pysam.AlignedSegment`` alignment record.

    Returns:
        List[Tuple[int, int]]: List of ``(start, end)`` 0-based half-open reference blocks.
    """
    try:
        blocks = read.get_blocks()
    except Exception:
        blocks = []

    if blocks:
        return blocks

    if read.reference_start is None or read.reference_end is None:
        return []

    return [(read.reference_start, read.reference_end)]


def _read_matches_strand(read: Any, feature_strand: str, stranded: str) -> bool:
    """
    Check whether a BAM alignment is compatible with ``feature_strand`` under ``stranded`` protocol.

    Args:
        read: ``pysam.AlignedSegment`` alignment record.
        feature_strand: Feature strand from GFF/GTF (``'+'``, ``'-'``, or ``'.'``).
        stranded: Library strandedness mode (``'no'``, ``'yes'``, or ``'reverse'``).

    Returns:
        bool: True if the read orientation matches the requested strandedness rule.
    """
    if stranded == "no" or feature_strand not in {"+", "-"}:
        return True

    is_rev = bool(read.is_reverse)
    is_read2 = bool(getattr(read, "is_paired", False) and getattr(read, "is_read2", False))

    # Effective transcript strand inferred from read alignment
    if stranded == "yes":
        inferred_strand = ("+" if is_rev else "-") if is_read2 else ("-" if is_rev else "+")
    elif stranded == "reverse":
        inferred_strand = ("-" if is_rev else "+") if is_read2 else ("+" if is_rev else "-")
    else:
        return True

    return inferred_strand == feature_strand


def _genes_overlapping_read_binned(
    read: Any,
    gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    bin_size: int,
    min_overlap: int,
    fraction_overlap: float,
    stranded: str = "no",
) -> Dict[str, int]:
    """
    Identify genes overlapped by an aligned read using pre-indexed genomic bins.

    Args:
        read: ``pysam.AlignedSegment`` alignment record.
        gene_bins: Chromosome-to-bin lookup mapping bin index to ``(start, end, gene_id, strand)``.
        bin_size: Genomic bin width in base pairs.
        min_overlap: Minimum overlapping aligned bases required.
        fraction_overlap: Minimum fraction of aligned read length overlapping a feature.
        stranded: Strandedness rule (``'no'``, ``'yes'``, or ``'reverse'``).

    Returns:
        Dict[str, int]: Mapping of overlapping ``gene_id`` to overlapping aligned base count.
    """
    if read.reference_name not in gene_bins:
        return {}

    read_blocks = _read_reference_blocks_standalone(read)
    if not read_blocks:
        return {}

    if len(read_blocks) == 1:
        read_start, read_end = read_blocks[0]
        read_aligned_length = read_end - read_start
    else:
        read_start = min(start for start, _end in read_blocks)
        read_end = max(end for _start, end in read_blocks)
        read_aligned_length = sum(max(0, end - start) for start, end in read_blocks)

    if read_aligned_length <= 0:
        return {}

    chrom_bins = gene_bins[read.reference_name]
    genes: Dict[str, int] = {}

    if len(read_blocks) == 1:
        start_bin = read_start // bin_size
        end_bin = max(start_bin, (read_end - 1) // bin_size)
        if start_bin == end_bin:
            for gene_start, gene_end, gene_id, gene_strand in chrom_bins.get(start_bin, ()):
                if gene_start >= read_end:
                    break
                if gene_end <= read_start:
                    continue
                if stranded != "no" and not _read_matches_strand(read, gene_strand, stranded):
                    continue
                ov = min(read_end, gene_end) - max(read_start, gene_start)
                if ov > 0:
                    genes[gene_id] = genes.get(gene_id, 0) + ov
            min_req = max(min_overlap, fraction_overlap * read_aligned_length)
            return {gid: ov for gid, ov in genes.items() if ov >= min_req}
        touched_bins = list(range(start_bin, end_bin + 1))
    else:
        # Only visit bins touched by aligned exon blocks (skips multi-kb intronic gaps)
        bin_set = set()
        for bs, be in read_blocks:
            if be > bs:
                sb = bs // bin_size
                eb = max(sb, (be - 1) // bin_size)
                for b_id in range(sb, eb + 1):
                    bin_set.add(b_id)
        touched_bins = sorted(bin_set)

    seen_intervals = set()
    for bin_id in touched_bins:
        for interval in chrom_bins.get(bin_id, ()):
            gene_start = interval[0]
            if gene_start >= read_end:
                break
            gene_end = interval[1]
            if gene_end <= read_start:
                continue
            if len(touched_bins) > 1:
                if interval in seen_intervals:
                    continue
                seen_intervals.add(interval)

            gene_id = interval[2]
            gene_strand = interval[3]
            if stranded != "no" and not _read_matches_strand(read, gene_strand, stranded):
                continue

            overlap = 0
            for block_start, block_end in read_blocks:
                if block_end > gene_start and block_start < gene_end:
                    overlap += min(block_end, gene_end) - max(block_start, gene_start)

            if overlap > 0:
                genes[gene_id] = genes.get(gene_id, 0) + overlap

    min_req = max(min_overlap, fraction_overlap * read_aligned_length)
    return {gid: ov for gid, ov in genes.items() if ov >= min_req}


def _count_mmg_for_bam(
    sample_name: str,
    bam_file: str,
    gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    bin_size: int,
    min_overlap: int,
    fraction_overlap: float,
    include_ambiguous_unique: bool,
    stranded: str = "no",
) -> Tuple[str, Counter, Dict[str, int]]:
    """
    Count multimapped gene groups for a single sample BAM file across primary and secondary alignments.

    Includes SAM ``0x100`` secondary alignments when ``NH > 1`` so multi-locus paralogous
    gene families across chromosomes or distant loci are accurately unioned by ``query_name``.

    Args:
        sample_name: Sample identifier.
        bam_file: Path to the aligned BAM file.
        gene_bins: Pre-indexed chromosome genomic bin dictionary.
        bin_size: Genomic bin size in base pairs.
        min_overlap: Minimum base overlap threshold.
        fraction_overlap: Minimum read-length fraction overlap threshold.
        include_ambiguous_unique: Whether uniquely mapped reads overlapping multiple genes count.
        stranded: Strandedness rule (``'no'``, ``'yes'``, or ``'reverse'``).

    Returns:
        Tuple[str, Counter, Dict[str, int]]: ``(sample_name, tuple_group_counts, sample_summary)``.

    Raises:
        MultimappedGroupsError: If ``pysam`` is unavailable or ``bam_file`` is missing.
    """
    if not HAS_PYSAM:
        raise MultimappedGroupsError("pysam is required for multimapped groups analysis")

    if not Path(bam_file).exists():
        raise MultimappedGroupsError(f"BAM file not found for {sample_name}: {bam_file}")

    read_to_genes: Dict[str, Set[str]] = defaultdict(set)
    total_alignments = 0
    primary_alignments = 0
    secondary_alignments = 0
    multimapped_alignments = 0
    ambiguous_unique_alignments = 0

    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam.fetch(until_eof=True):
            total_alignments += 1
            if read.is_unmapped or read.is_supplementary or read.is_qcfail or read.is_duplicate:
                continue

            is_sec = bool(read.is_secondary)
            if is_sec:
                secondary_alignments += 1
            else:
                primary_alignments += 1

            try:
                nh = int(read.get_tag("NH"))
            except KeyError:
                nh = 2 if is_sec else 1

            is_multimapped = nh > 1 or is_sec
            if not is_multimapped and not include_ambiguous_unique:
                continue

            gene_overlaps = _genes_overlapping_read_binned(
                read=read,
                gene_bins=gene_bins,
                bin_size=bin_size,
                min_overlap=min_overlap,
                fraction_overlap=fraction_overlap,
                stranded=stranded,
            )
            if not gene_overlaps:
                continue

            is_ambiguous_unique = (not is_multimapped) and include_ambiguous_unique and len(gene_overlaps) > 1
            if not is_multimapped and not is_ambiguous_unique:
                continue

            if is_multimapped:
                multimapped_alignments += 1
            elif is_ambiguous_unique:
                ambiguous_unique_alignments += 1

            read_to_genes[read.query_name].update(gene_overlaps.keys())

    group_counts: Counter = Counter()
    for genes in read_to_genes.values():
        if len(genes) > 1:
            group_counts[tuple(sorted(genes))] += 1

    sample_summary = {
        "total_alignments": total_alignments,
        "primary_alignments": primary_alignments,
        "secondary_alignments": secondary_alignments,
        "multimapped_alignments": multimapped_alignments,
        "ambiguous_unique_alignments": ambiguous_unique_alignments,
        "reads_touching_features": len(read_to_genes),
        "multimapped_groups": len(group_counts),
        "grouped_reads": int(sum(group_counts.values())),
    }

    return sample_name, group_counts, sample_summary


def _init_mmg_worker(
    gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    bin_size: int,
    min_overlap: int,
    fraction_overlap: float,
    include_ambiguous_unique: bool,
    stranded: str,
) -> None:
    """
    Initialize shared read-only genomic interval bins inside an MMG worker process.

    Args:
        gene_bins: Pre-indexed chromosome genomic bin dictionary.
        bin_size: Genomic bin size in base pairs.
        min_overlap: Minimum overlapping base count.
        fraction_overlap: Minimum read-length fraction overlap.
        include_ambiguous_unique: Whether ambiguous uniquely mapped reads are included.
        stranded: Strandedness rule (``'no'``, ``'yes'``, or ``'reverse'``).
    """
    _MMG_WORKER_STATE.clear()
    _MMG_WORKER_STATE.update(
        {
            "gene_bins": gene_bins,
            "bin_size": bin_size,
            "min_overlap": min_overlap,
            "fraction_overlap": fraction_overlap,
            "include_ambiguous_unique": include_ambiguous_unique,
            "stranded": stranded,
        }
    )


def _count_mmg_sample_worker(sample_name: str, bam_file: str) -> Tuple[str, Counter, Dict[str, int]]:
    """
    Top-level ``ProcessPoolExecutor`` worker for counting multimapped groups in one BAM file.

    Args:
        sample_name: Sample identifier.
        bam_file: Path to the sample BAM file.

    Returns:
        Tuple[str, Counter, Dict[str, int]]: ``(sample_name, group_counts, sample_summary)``.
    """
    return _count_mmg_for_bam(
        sample_name=sample_name,
        bam_file=bam_file,
        gene_bins=_MMG_WORKER_STATE["gene_bins"],
        bin_size=_MMG_WORKER_STATE["bin_size"],
        min_overlap=_MMG_WORKER_STATE["min_overlap"],
        fraction_overlap=_MMG_WORKER_STATE["fraction_overlap"],
        include_ambiguous_unique=_MMG_WORKER_STATE["include_ambiguous_unique"],
        stranded=_MMG_WORKER_STATE["stranded"],
    )


def _collect_bam_footprints_worker(
    bam_file: str,
    target_loci: Dict[str, Tuple[str, int, int, str]],
    include_ambiguous_unique: bool,
) -> Dict[str, List[Tuple[int, int]]]:
    """
    Extract merged multi-mapping alignment block intervals within target MMG genes from a BAM.

    Uses indexed ``bam.fetch(chrom, start, end)`` when a ``.bai`` index is present so only
    filtered MMG loci are visited.

    Args:
        bam_file: Path to coordinate-sorted and indexed BAM file.
        target_loci: Mapping of ``gene_id -> (chrom, start0, end0, strand)``.
        include_ambiguous_unique: Whether cis-overlapping multi-gene loci are included.

    Returns:
        Dict[str, List[Tuple[int, int]]]: Merged ``(start0, end0)`` footprint blocks per ``gene_id``.
    """
    footprints: Dict[str, List[Tuple[int, int]]] = {}
    if not HAS_PYSAM or not Path(bam_file).exists():
        return footprints

    bai_exists = Path(f"{bam_file}.bai").exists()
    if not bai_exists:
        return footprints

    try:
        with pysam.AlignmentFile(bam_file, "rb") as bam:
            valid_refs = set(bam.references)
            for gene_id, (chrom, start0, end0, _strand) in target_loci.items():
                fetch_chrom = chrom
                if fetch_chrom not in valid_refs:
                    alt = chrom[3:] if chrom.startswith("chr") else f"chr{chrom}"
                    if alt in valid_refs:
                        fetch_chrom = alt
                    else:
                        continue

                blocks_raw: List[Tuple[int, int]] = []
                try:
                    for read in bam.fetch(fetch_chrom, max(0, start0), max(start0 + 1, end0)):
                        if read.is_unmapped or read.is_supplementary or read.is_qcfail or read.is_duplicate:
                            continue
                        try:
                            nh = int(read.get_tag("NH"))
                        except KeyError:
                            nh = 2 if read.is_secondary else 1
                        if nh <= 1 and not read.is_secondary and not include_ambiguous_unique:
                            continue
                        for b_start, b_end in _read_reference_blocks_standalone(read):
                            ov_s = max(start0, b_start)
                            ov_e = min(end0, b_end)
                            if ov_e > ov_s:
                                blocks_raw.append((ov_s, ov_e))
                except ValueError:
                    continue

                if blocks_raw:
                    blocks_raw.sort()
                    merged: List[List[int]] = [[blocks_raw[0][0], blocks_raw[0][1]]]
                    for bs, be in blocks_raw[1:]:
                        if bs <= merged[-1][1]:
                            merged[-1][1] = max(merged[-1][1], be)
                        else:
                            merged.append([bs, be])
                    footprints[gene_id] = [(m[0], m[1]) for m in merged]
    except Exception:
        return footprints

    return footprints


class MultimappedGroupsAnalyzer:
    """
    Analyzer for multimapped gene groups (MMGs) and sequence extraction from BAM files.

    Identifies groups of genes sharing multi-mapped or ambiguous overlapping RNA-seq reads,
    collapses nested subgroups via a fast support-gated inverted index, classifies paralog vs.
    cis-overlap structure, and exports member/representative/footprint FASTA and BED files.
    """

    def __init__(
        self,
        bam_files: Dict[str, str],
        gff_file: str,
        out_dir: str = ".",
        feature: str = "exon",
        min_count: int = 100,
        percent_sample: float = 0.5,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager=None,
        **kwargs: Any,
    ):
        """
        Initialize the multimapped groups analyzer.

        Args:
            bam_files: Dictionary mapping sample names to BAM file paths.
            gff_file: Path to GFF3 or GTF annotation file.
            out_dir: Output directory for MMG tables, sequences, and plots.
            feature: Feature interval granularity (``'exon'`` [default] or ``'gene'``).
            min_count: Minimum read count per sample for MMG filtering.
            percent_sample: Minimum fraction of samples meeting ``min_count``.
            dryrun: Whether to run in dry-run simulation mode.
            logger: Optional logger instance.
            dry_run_manager: Optional dry-run manager instance.
            **kwargs: Optional parameters including ``reference_genome``, ``stranded``
                (``'no'``/``'yes'``/``'reverse'``), ``export_fasta`` (bool), ``group_delimiter``
                (default ``';'``), ``cpu_threads``, ``max_workers``, ``min_overlap``,
                ``fraction_overlap``, ``include_ambiguous_unique``, and ``collapse_contained_groups``.
        """
        if logger is None:
            logging.basicConfig(level=logging.INFO)
            self.logger = logging.getLogger(__name__)
        else:
            self.logger = logger

        self.bam_files = bam_files
        self.gff_file = gff_file
        self.reference_genome: Optional[str] = kwargs.get("reference_genome")
        self.out_dir = Path(out_dir)
        self.feature = str(feature or "exon").strip()
        self.min_count = int(min_count)
        self.percent_sample = float(percent_sample)
        self.dryrun = dryrun
        self.dry_run_manager = dry_run_manager
        self.cpu_threads = int(kwargs.get("cpu_threads", kwargs.get("threads", 1)) or 1)
        max_worker_cap = int(kwargs.get("max_workers", 32) or 32)
        self.max_workers = min(max(1, len(bam_files)), max(1, self.cpu_threads), max(1, max_worker_cap))
        self.bin_size = int(kwargs.get("bin_size", 4096) or 4096)
        self.min_overlap = max(1, int(kwargs.get("min_overlap", 1) or 1))
        self.fraction_overlap = max(0.0, min(1.0, float(kwargs.get("fraction_overlap", 0.0) or 0.0)))
        self.include_ambiguous_unique = bool(kwargs.get("include_ambiguous_unique", True))
        self.collapse_contained_groups = bool(kwargs.get("collapse_contained_groups", True))
        raw_stranded = str(kwargs.get("stranded", "no") or "no").strip().lower()
        strand_aliases = {
            "0": "no",
            "false": "no",
            "unstranded": "no",
            "no": "no",
            "1": "yes",
            "true": "yes",
            "forward": "yes",
            "stranded": "yes",
            "yes": "yes",
            "2": "reverse",
            "reversely_stranded": "reverse",
            "reverse": "reverse",
        }
        self.stranded = strand_aliases.get(raw_stranded, "no")
        self.export_fasta = bool(kwargs.get("export_fasta", True))
        self.group_delimiter = str(kwargs.get("group_delimiter", ";") or ";")
        self.kwargs = kwargs

        self.file_manager = FileManager(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)
        self.command_executor = CommandExecutor(logger=self.logger)

        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)

        self.results: Dict[str, Any] = {}
        self.gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = {}
        self.gene_loci: Dict[str, Tuple[str, int, int, str]] = {}
        self.gene_exons: Dict[str, List[Tuple[str, int, int, str]]] = {}
        self.sample_summaries: Dict[str, Dict[str, int]] = {}
        self.metadata_df: pd.DataFrame = pd.DataFrame()
        self.sequence_files: Dict[str, str] = {}

        bam_count = str(len(bam_files)).replace("\n", "").replace("\r", "")
        self.logger.info(f"Multimapped groups analyzer initialized with {bam_count} BAM files")
        self.logger.info(f"Using up to {self.max_workers} worker(s) for multimapped groups analysis")
        self.logger.info(
            "MMG overlap rules: feature=%s, stranded=%s, min_overlap=%d, fraction_overlap=%.2f, "
            "include_ambiguous_unique=%s, collapse_contained_groups=%s",
            self.feature,
            self.stranded,
            self.min_overlap,
            self.fraction_overlap,
            self.include_ambiguous_unique,
            self.collapse_contained_groups,
        )
        self.logger.info(
            "STAR alignments are recommended for multimapped groups because STAR reliably reports NH tags and secondary alignments"
        )

    def _create_mmg_log(self, log_file: Path) -> None:
        """
        Create a detailed execution log file for multimapped groups analysis.

        Args:
            log_file: Output log file path.
        """
        with open(log_file, "w", encoding="utf-8") as handle:
            handle.write("=" * 80 + "\n")
            handle.write("MULTIMAPPED GROUPS ANALYSIS LOG\n")
            handle.write("=" * 80 + "\n")
            handle.write(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            handle.write(f"GFF File: {self.gff_file}\n")
            handle.write(f"Reference Genome: {self.reference_genome or 'Not provided'}\n")
            handle.write(f"Output Directory: {self.out_dir}\n")
            handle.write(f"Feature Mode: {self.feature}\n")
            handle.write(f"Strandedness: {self.stranded}\n")
            handle.write(f"Group Delimiter: {self.group_delimiter}\n")
            handle.write(f"Min Count: {self.min_count}\n")
            handle.write(f"Percent Sample: {self.percent_sample}\n")
            handle.write(f"Minimum Overlap: {self.min_overlap}\n")
            handle.write(f"Fraction Overlap: {self.fraction_overlap}\n")
            handle.write(f"Include Ambiguous Unique Reads: {self.include_ambiguous_unique}\n")
            handle.write(f"Collapse Contained Groups: {self.collapse_contained_groups}\n")
            handle.write(f"Export FASTA/BED Sequences: {self.export_fasta}\n")
            handle.write(f"BAM Files: {len(self.bam_files)}\n")
            for sample, bam_file in self.bam_files.items():
                handle.write(f"  {sample}: {bam_file}\n")
            handle.write("-" * 80 + "\n")
            handle.write("PROCESSING LOG:\n")

    def _update_mmg_log(self, log_file: Path, result_data: dict) -> None:
        """
        Append completion summary details to the multimapped groups log file.

        Args:
            log_file: Output log file path.
            result_data: Summary statistics dictionary.
        """
        with open(log_file, "a", encoding="utf-8") as handle:
            handle.write("-" * 80 + "\n")
            handle.write(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            handle.write("Status: SUCCESS\n")
            handle.write(f"Total Multimapped Groups: {result_data.get('total_groups', 0)}\n")
            handle.write(f"Total Samples: {result_data.get('total_samples', 0)}\n")
            handle.write(f"Output Files Created: {result_data.get('output_files', 0)}\n")
            handle.write("=" * 80 + "\n")

    def _extract_attribute(self, attributes: str, keys: List[str]) -> Optional[str]:
        """
        Extract the first matching GFF3 or GTF attribute value.

        Args:
            attributes: Raw 9th-column GFF3/GTF attribute string.
            keys: Ordered attribute keys to query.

        Returns:
            Optional[str]: Matched attribute value or ``None``.
        """
        if not isinstance(attributes, str):
            return None

        for key in keys:
            gtf_match = re.search(rf'{re.escape(key)}\s+"([^"]+)"', attributes)
            if gtf_match:
                return gtf_match.group(1)

            gff_match = re.search(rf"(?:^|;)\s*{re.escape(key)}=([^;]+)", attributes)
            if gff_match:
                return gff_match.group(1).strip()

        return None

    def _clean_gene_id(self, gene_id: str) -> str:
        """
        Normalize common GFF3/GTF identifier prefixes while preserving internal hyphens.

        Args:
            gene_id: Raw gene or transcript identifier.

        Returns:
            str: Cleaned identifier.
        """
        cleaned = str(gene_id).strip()
        for prefix in ("gene:", "gene-", "GeneID:", "transcript:", "rna:", "rna-"):
            if cleaned.startswith(prefix):
                cleaned = cleaned[len(prefix) :]
        return cleaned

    def _load_gene_intervals(self) -> Dict[str, Dict[int, List[Tuple[int, int, str, str]]]]:
        """
        Load gene loci and merged exonic intervals from GFF3/GTF into genomic lookup bins.

        Maps ``exon`` features through ``mRNA``/``transcript`` parents back to their canonical
        ``gene_id`` so isoforms of a single gene are merged into one union exon model rather
        than treated as distinct features. Falls back per gene to full gene span when exons
        are absent.

        Returns:
            Dict[str, Dict[int, List[Tuple[int, int, str, str]]]]: Chromosome-to-bin interval map.

        Raises:
            MultimappedGroupsError: If annotation file is missing or unreadable.
        """
        if self.gene_bins:
            return self.gene_bins

        gff_path = Path(self.gff_file)
        if not gff_path.exists():
            raise MultimappedGroupsError(f"Annotation file not found: {self.gff_file}")

        self.logger.info(f"Loading annotation intervals (mode={self.feature}) from: {self.gff_file}")
        transcript_to_gene: Dict[str, str] = {}
        raw_exons_by_tx: Dict[str, List[Tuple[str, int, int, str, Optional[str]]]] = defaultdict(list)
        raw_exons_by_gene: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
        gene_loci: Dict[str, Tuple[str, int, int, str]] = {}
        custom_feature_intervals: List[Tuple[str, int, int, str, str]] = []

        transcript_types = {
            "mRNA",
            "transcript",
            "lnc_RNA",
            "ncRNA",
            "rRNA",
            "tRNA",
            "snRNA",
            "snoRNA",
            "miRNA",
            "pseudogenic_transcript",
        }
        gene_types = {"gene", "ncRNA_gene", "pseudogene", "transposable_element_gene"}
        open_fn = gzip.open if str(gff_path).endswith(".gz") else open

        try:
            with open_fn(gff_path, "rt", encoding="utf-8", errors="replace") as handle:
                for line in handle:
                    if not line.strip() or line.startswith("#"):
                        continue

                    fields = line.rstrip("\n").split("\t")
                    if len(fields) < 9:
                        continue

                    chrom = fields[0]
                    ftype = fields[2]
                    start0 = max(0, int(fields[3]) - 1)
                    end0 = int(fields[4])
                    strand = fields[6]
                    attrs = fields[8]
                    if end0 <= start0:
                        continue

                    if ftype in gene_types:
                        gid = self._extract_attribute(attrs, ["gene_id", "ID", "Name", "gene_name"])
                        if gid:
                            gid = self._clean_gene_id(gid)
                            if gid in gene_loci:
                                prev_c, prev_s, prev_e, prev_st = gene_loci[gid]
                                gene_loci[gid] = (prev_c, min(prev_s, start0), max(prev_e, end0), prev_st)
                            else:
                                gene_loci[gid] = (chrom, start0, end0, strand)

                    elif ftype in transcript_types:
                        tid = self._extract_attribute(attrs, ["transcript_id", "ID"])
                        parent_gid = self._extract_attribute(attrs, ["gene_id", "Parent", "gene"])
                        if tid and parent_gid:
                            clean_tid = self._clean_gene_id(tid.split(",")[0])
                            clean_gid = self._clean_gene_id(parent_gid.split(",")[0])
                            transcript_to_gene[clean_tid] = clean_gid
                            transcript_to_gene[tid.strip()] = clean_gid

                    elif ftype == "exon":
                        direct_gid = self._extract_attribute(attrs, ["gene_id"])
                        parent_ref = self._extract_attribute(attrs, ["Parent", "transcript_id"])
                        if direct_gid:
                            clean_gid = self._clean_gene_id(direct_gid)
                            raw_exons_by_gene[clean_gid].append((chrom, start0, end0, strand))
                        elif parent_ref:
                            for parent_token in parent_ref.split(","):
                                raw_exons_by_tx[parent_token.strip()].append((chrom, start0, end0, strand, None))

                    if ftype == self.feature and self.feature not in {"exon", "exons", "auto", "gene"}:
                        cid = self._extract_attribute(attrs, ["gene_id", "ID", "Name", "Parent"])
                        if cid:
                            custom_feature_intervals.append((chrom, start0, end0, self._clean_gene_id(cid), strand))

            # Resolve exon -> transcript -> gene links
            for tx_key, exon_list in raw_exons_by_tx.items():
                clean_tx = self._clean_gene_id(tx_key)
                mapped_gene = transcript_to_gene.get(tx_key) or transcript_to_gene.get(clean_tx)
                if not mapped_gene:
                    mapped_gene = clean_tx.rsplit(".", 1)[0] if "." in clean_tx else clean_tx
                for chrom, s0, e0, strand, _ in exon_list:
                    raw_exons_by_gene[mapped_gene].append((chrom, s0, e0, strand))

            # Merge overlapping/adjacent exons per gene and backfill missing gene_loci
            merged_exons_by_gene: Dict[str, List[Tuple[str, int, int, str]]] = {}
            for gid, intervals in raw_exons_by_gene.items():
                if not intervals:
                    continue
                intervals.sort(key=lambda iv: (iv[0], iv[1], iv[2]))
                merged: List[List[Any]] = [[intervals[0][0], intervals[0][1], intervals[0][2], intervals[0][3]]]
                for chrom, s0, e0, strand in intervals[1:]:
                    last = merged[-1]
                    if chrom == last[0] and s0 <= last[2]:
                        last[2] = max(last[2], e0)
                    else:
                        merged.append([chrom, s0, e0, strand])
                merged_tuples = [(m[0], int(m[1]), int(m[2]), m[3]) for m in merged]
                merged_exons_by_gene[gid] = merged_tuples
                if gid not in gene_loci:
                    gene_loci[gid] = (
                        merged_tuples[0][0],
                        min(iv[1] for iv in merged_tuples),
                        max(iv[2] for iv in merged_tuples),
                        merged_tuples[0][3],
                    )

            self.gene_loci = gene_loci
            self.gene_exons = merged_exons_by_gene

            # Populate genomic lookup bins according to requested feature granularity
            gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = defaultdict(lambda: defaultdict(list))
            interval_count = 0

            def _bin_interval(chrom: str, s0: int, e0: int, gid: str, strand: str) -> None:
                """Insert one 0-based half-open interval into all overlapping genomic bins."""
                nonlocal interval_count
                iv = (s0, e0, gid, strand)
                s_bin = s0 // self.bin_size
                e_bin = max(s_bin, (e0 - 1) // self.bin_size)
                for b_idx in range(s_bin, e_bin + 1):
                    gene_bins[chrom][b_idx].append(iv)
                interval_count += 1

            if self.feature in {"exon", "exons", "auto"}:
                all_gene_ids = set(gene_loci.keys()) | set(merged_exons_by_gene.keys())
                for gid in sorted(all_gene_ids):
                    exons = merged_exons_by_gene.get(gid)
                    if exons:
                        for chrom, s0, e0, strand in exons:
                            _bin_interval(chrom, s0, e0, gid, strand)
                    elif gid in gene_loci:
                        chrom, s0, e0, strand = gene_loci[gid]
                        _bin_interval(chrom, s0, e0, gid, strand)
            elif self.feature == "gene":
                for gid, (chrom, s0, e0, strand) in sorted(gene_loci.items()):
                    _bin_interval(chrom, s0, e0, gid, strand)
            else:
                for chrom, s0, e0, gid, strand in custom_feature_intervals:
                    _bin_interval(chrom, s0, e0, gid, strand)

            self.gene_bins = {
                chrom: {b_idx: sorted(ivs, key=lambda iv: (iv[0], iv[1])) for b_idx, ivs in bins.items()}
                for chrom, bins in gene_bins.items()
            }
            self.logger.info(
                "Loaded %d %s interval(s) representing %d gene(s) across %d reference sequence(s)",
                interval_count,
                self.feature,
                len(self.gene_loci) or len(self.gene_exons),
                len(self.gene_bins),
            )
            return self.gene_bins

        except Exception as exc:
            raise MultimappedGroupsError(f"Failed to load annotation intervals: {exc}")

    def _read_reference_blocks(self, read: Any) -> List[Tuple[int, int]]:
        """
        Return aligned reference blocks for a read.

        Args:
            read: ``pysam.AlignedSegment`` alignment record.

        Returns:
            List[Tuple[int, int]]: Aligned ``(start, end)`` 0-based coordinate blocks.
        """
        return _read_reference_blocks_standalone(read)

    def _read_aligned_length(self, read: Any) -> int:
        """
        Return the number of reference bases covered by aligned blocks.

        Args:
            read: ``pysam.AlignedSegment`` alignment record.

        Returns:
            int: Total aligned reference bases.
        """
        return sum(max(0, end - start) for start, end in self._read_reference_blocks(read))

    def _genes_overlapping_read(self, read: Any) -> Dict[str, int]:
        """
        Return genes overlapped by a read alignment with overlap lengths.

        Args:
            read: ``pysam.AlignedSegment`` alignment record.

        Returns:
            Dict[str, int]: Mapping of overlapping ``gene_id`` to overlap length in bp.
        """
        return _genes_overlapping_read_binned(
            read=read,
            gene_bins=self.gene_bins,
            bin_size=self.bin_size,
            min_overlap=self.min_overlap,
            fraction_overlap=self.fraction_overlap,
            stranded=self.stranded,
        )

    def _normalize_group_key(self, key: Union[Tuple[str, ...], str]) -> Tuple[str, ...]:
        """
        Normalize a group key into a canonical sorted ``Tuple[str, ...]``.

        Args:
            key: Tuple of gene IDs or delimiter-joined string.

        Returns:
            Tuple[str, ...]: Sorted tuple of gene IDs.
        """
        if isinstance(key, tuple):
            return tuple(sorted(str(g) for g in key if g))
        text = str(key)
        if self.group_delimiter in text:
            parts = text.split(self.group_delimiter)
        elif "|" in text:
            parts = text.split("|")
        else:
            parts = text.split("-")
        return tuple(sorted(p.strip() for p in parts if p.strip()))

    def _format_group_key(self, group: Tuple[str, ...]) -> str:
        """
        Serialize a canonical gene-ID tuple using ``self.group_delimiter``.

        Args:
            group: Sorted tuple of member gene IDs.

        Returns:
            str: Delimiter-joined group string (e.g., ``'AT1G01010;AT3G05500'``).
        """
        return self.group_delimiter.join(group)

    def _count_sample_groups(self, sample_name: str, bam_file: str) -> Tuple[str, Counter, Dict[str, int]]:
        """
        Count multimapped gene groups for one sample directly from a BAM file.

        Args:
            sample_name: Sample identifier.
            bam_file: Path to the sample BAM file.

        Returns:
            Tuple[str, Counter, Dict[str, int]]: ``(sample_name, group_counts, sample_summary)``.
        """
        self.logger.info(f"Counting multimapped groups for sample {sample_name}")
        sample_name, group_counts, sample_summary = _count_mmg_for_bam(
            sample_name=sample_name,
            bam_file=bam_file,
            gene_bins=self.gene_bins,
            bin_size=self.bin_size,
            min_overlap=self.min_overlap,
            fraction_overlap=self.fraction_overlap,
            include_ambiguous_unique=self.include_ambiguous_unique,
            stranded=self.stranded,
        )
        self.logger.info(
            "Sample %s: %d MMG read(s) across %d group(s)",
            sample_name,
            sample_summary["grouped_reads"],
            sample_summary["multimapped_groups"],
        )
        return sample_name, group_counts, sample_summary

    def _collapse_groups(self, group_counts_by_sample: Dict[str, Counter]) -> Dict[str, Counter]:
        """
        Collapse observed subgroups into minimal supported containing parent groups via an inverted index.

        Only groups meeting cohort recurrence support are eligible parent targets, preventing
        high-expression paralog pairs from being absorbed into 1-read chimeric artifacts and
        reducing complexity from $O(G^2)$ to $O(G \\cdot \\bar{d})$.

        Args:
            group_counts_by_sample: Sample-to-Counter mapping of ``Tuple[str, ...]`` (or string) groups.

        Returns:
            Dict[str, Counter]: Collapsed sample-to-Counter mapping keyed by ``Tuple[str, ...]``.
        """
        normalized_by_sample: Dict[str, Counter] = {}
        for sample, counts in group_counts_by_sample.items():
            norm_counter: Counter = Counter()
            for raw_key, cnt in counts.items():
                g_tuple = self._normalize_group_key(raw_key)
                if len(g_tuple) > 1 and cnt > 0:
                    norm_counter[g_tuple] += int(cnt)
            normalized_by_sample[sample] = norm_counter

        if not self.collapse_contained_groups:
            return normalized_by_sample

        all_groups: Set[Tuple[str, ...]] = {g for counts in normalized_by_sample.values() for g in counts}
        if len(all_groups) <= 1:
            return normalized_by_sample

        sample_names = list(normalized_by_sample.keys())
        required_samples = len(sample_names) * self.percent_sample if sample_names else 1.0
        min_parent_reads = max(1, self.min_count)

        # Only recurrently supported groups may act as collapse targets (avoids chimeric noise absorption)
        eligible_parents: List[Tuple[str, ...]] = []
        for group in all_groups:
            if len(group) < 3:
                # A 2-gene group cannot strictly contain a smaller >=2-gene group
                continue
            samples_meeting = sum(1 for s in sample_names if normalized_by_sample[s].get(group, 0) >= min_parent_reads)
            if samples_meeting >= required_samples:
                eligible_parents.append(group)

        if not eligible_parents:
            return normalized_by_sample

        # Build inverted index: gene -> set of eligible parent groups containing that gene
        gene_to_parents: Dict[str, Set[Tuple[str, ...]]] = defaultdict(set)
        parent_sets: Dict[Tuple[str, ...], FrozenSet[str]] = {}
        for parent in eligible_parents:
            pset = frozenset(parent)
            parent_sets[parent] = pset
            for gene in parent:
                gene_to_parents[gene].add(parent)

        parent_map: Dict[Tuple[str, ...], Tuple[str, ...]] = {g: g for g in all_groups}
        for group in all_groups:
            g_len = len(group)
            # Start intersection from the rarest gene posting list
            postings = [gene_to_parents.get(gene) for gene in group]
            if any(not p for p in postings):
                continue
            postings_sorted = sorted(postings, key=len)  # type: ignore[arg-type]
            candidates = set(postings_sorted[0])  # type: ignore[arg-type]
            for next_posting in postings_sorted[1:]:
                candidates &= next_posting  # type: ignore[operator]
                if not candidates:
                    break
            strict_supersets = [cand for cand in candidates if len(cand) > g_len]
            if strict_supersets:
                parent_map[group] = min(strict_supersets, key=lambda cand: (len(cand), cand))

        # Resolve transitive containment chains (A subset B subset C -> C)
        changed = False
        for group in list(parent_map.keys()):
            target = parent_map[group]
            visited = {group}
            while parent_map.get(target, target) != target and parent_map[target] not in visited:
                visited.add(target)
                target = parent_map[target]
            if target != group:
                changed = True
            parent_map[group] = target

        if not changed:
            return normalized_by_sample

        collapsed_counts: Dict[str, Counter] = {}
        for sample, counts in normalized_by_sample.items():
            merged: Counter = Counter()
            for group, cnt in counts.items():
                merged[parent_map[group]] += cnt
            collapsed_counts[sample] = merged

        collapsed_total = len({parent_map[g] for g in all_groups})
        self.logger.info(f"Collapsed contained multimapped groups from {len(all_groups)} to {collapsed_total}")
        return collapsed_counts

    def _filter_genes(self, mmg_df: pd.DataFrame) -> pd.DataFrame:
        """
        Filter multimapped gene groups by ``min_count`` and ``percent_sample`` and assign stable IDs.

        Args:
            mmg_df: Unfiltered DataFrame with ``Gene`` and sample count columns.

        Returns:
            pd.DataFrame: Filtered DataFrame with ``MMG`` identifier column at position 0.
        """
        self.logger.info("Filtering multimapped gene groups")

        if mmg_df.empty:
            return mmg_df

        sample_cols = [col for col in mmg_df.columns if col not in ("MMG", "Gene")]
        has_multi = mmg_df["Gene"].astype(str).apply(
            lambda val: (self.group_delimiter in val) or ("|" in val) or ("-" in val)
        )
        filtered_df = mmg_df[has_multi].copy()

        if sample_cols and not filtered_df.empty:
            required_samples = len(sample_cols) * self.percent_sample
            above_threshold = (filtered_df[sample_cols] >= self.min_count).sum(axis=1)
            filtered_df = filtered_df[above_threshold >= required_samples].copy()
            if not filtered_df.empty:
                filtered_df["Total_Counts"] = filtered_df[sample_cols].sum(axis=1).astype(int)
                filtered_df["Samples_Detected"] = (filtered_df[sample_cols] > 0).sum(axis=1).astype(int)
                filtered_df = filtered_df.sort_values(
                    ["Total_Counts", "Samples_Detected", "Gene"],
                    ascending=[False, False, True],
                )

        filtered_df.insert(0, "MMG", [f"MMG_{i + 1}" for i in range(len(filtered_df))])
        filtered_df = filtered_df.drop(columns=["Total_Counts", "Samples_Detected"], errors="ignore")

        self.logger.info(f"Filtered from {len(mmg_df)} to {len(filtered_df)} multimapped groups")
        return filtered_df.reset_index(drop=True)

    def _classify_mmg_locus_structure(self, genes: Tuple[str, ...], tandem_window_bp: int = 100_000) -> Tuple[str, str]:
        """
        Classify an MMG into ``cis_overlap``, ``tandem_paralog``, or ``trans_paralog``.

        Args:
            genes: Tuple of member gene IDs.
            tandem_window_bp: Maximum genomic distance on the same chromosome for ``tandem_paralog``.

        Returns:
            Tuple[str, str]: ``(group_class, comma_joined_chromosomes)``.
        """
        loci = [self.gene_loci[g] for g in genes if g in self.gene_loci]
        if len(loci) < 2:
            chroms = sorted({loc[0] for loc in loci})
            return "unclassified", ",".join(chroms)

        chroms = sorted({loc[0] for loc in loci})
        if len(chroms) > 1:
            return "trans_paralog", ",".join(chroms)

        # All members on one chromosome: check coordinate overlap vs tandem proximity
        ordered = sorted(loci, key=lambda loc: (loc[1], loc[2]))
        has_overlap = False
        max_gap = 0
        prev_end = ordered[0][2]
        for _c, s0, e0, _st in ordered[1:]:
            if s0 < prev_end:
                has_overlap = True
            else:
                max_gap = max(max_gap, s0 - prev_end)
            prev_end = max(prev_end, e0)

        if has_overlap:
            return "cis_overlap", chroms[0]
        if max_gap <= tandem_window_bp:
            return "tandem_paralog", chroms[0]
        return "trans_paralog", chroms[0]

    def _collect_shared_footprints(self, target_genes: Set[str]) -> Dict[str, List[Tuple[int, int]]]:
        """
        Collect unioned multi-mapping read alignment footprints across BAMs for ``target_genes``.

        Args:
            target_genes: Set of member gene IDs belonging to filtered MMGs.

        Returns:
            Dict[str, List[Tuple[int, int]]]: Merged 0-based ``(start0, end0)`` footprint blocks per gene.
        """
        target_loci = {gid: self.gene_loci[gid] for gid in target_genes if gid in self.gene_loci}
        if not target_loci or not HAS_PYSAM or not self.bam_files:
            return {}

        indexed_bams = [b for b in self.bam_files.values() if Path(b).exists() and Path(f"{b}.bai").exists()]
        if not indexed_bams:
            return {}

        raw_by_gene: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
        workers = max(1, min(len(indexed_bams), self.max_workers))

        if workers > 1 and len(indexed_bams) > 1:
            try:
                mp_ctx = multiprocessing.get_context("spawn")
                with ProcessPoolExecutor(max_workers=workers, mp_context=mp_ctx) as executor:
                    futures = [
                        executor.submit(
                            _collect_bam_footprints_worker,
                            bam_path,
                            target_loci,
                            self.include_ambiguous_unique,
                        )
                        for bam_path in indexed_bams
                    ]
                    for fut in as_completed(futures):
                        for gid, ivs in fut.result().items():
                            raw_by_gene[gid].extend(ivs)
            except (PermissionError, OSError):
                for bam_path in indexed_bams:
                    for gid, ivs in _collect_bam_footprints_worker(
                        bam_path, target_loci, self.include_ambiguous_unique
                    ).items():
                        raw_by_gene[gid].extend(ivs)
        else:
            for bam_path in indexed_bams:
                for gid, ivs in _collect_bam_footprints_worker(
                    bam_path, target_loci, self.include_ambiguous_unique
                ).items():
                    raw_by_gene[gid].extend(ivs)

        merged_footprints: Dict[str, List[Tuple[int, int]]] = {}
        for gid, ivs in raw_by_gene.items():
            if not ivs:
                continue
            ivs.sort()
            merged: List[List[int]] = [[ivs[0][0], ivs[0][1]]]
            for s0, e0 in ivs[1:]:
                if s0 <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e0)
                else:
                    merged.append([s0, e0])
            merged_footprints[gid] = [(m[0], m[1]) for m in merged]

        return merged_footprints

    def _export_mmg_sequences_and_metadata(self, results_df: pd.DataFrame) -> List[str]:
        """
        Compute MMG structural/sequence metadata and export FASTA/BED deliverables.

        Generates:
            - ``multimapped_groups_metadata.tsv``: Group size, locus class, sequence identity, representative gene.
            - ``sequences/mmg_member_transcripts.fa``: Spliced exonic cDNA sequences for all member genes.
            - ``sequences/mmg_representatives.fa``: One canonical (longest) sequence per MMG.
            - ``sequences/mmg_shared_footprints.bed`` & ``sequences/mmg_shared_footprints.fa``:
              Exact multi-mapping read footprint intervals and sequences per MMG member gene.

        Args:
            results_df: Filtered MMG count DataFrame with ``MMG``, ``Gene``, and sample columns.

        Returns:
            List[str]: Paths of generated metadata, FASTA, and BED files.
        """
        if results_df.empty or self.dryrun:
            return []

        created_files: List[str] = []
        sample_cols = [c for c in results_df.columns if c not in ("MMG", "Gene")]

        genome_accessor: Optional[_GenomeSequenceAccessor] = None
        if self.export_fasta and self.reference_genome and Path(self.reference_genome).is_file():
            try:
                genome_accessor = _GenomeSequenceAccessor(self.reference_genome)
            except Exception as exc:
                self.logger.warning(f"Could not open reference genome {self.reference_genome} for MMG FASTA export: {exc}")
                genome_accessor = None

        all_member_genes: Set[str] = set()
        parsed_groups: List[Tuple[str, str, Tuple[str, ...], int, int]] = []
        for _, row in results_df.iterrows():
            mmg_id = str(row["MMG"])
            gene_str = str(row["Gene"])
            members = self._normalize_group_key(gene_str)
            all_member_genes.update(members)
            total_cnt = int(row[sample_cols].sum()) if sample_cols else 0
            detected_n = int((row[sample_cols] > 0).sum()) if sample_cols else 0
            parsed_groups.append((mmg_id, gene_str, members, total_cnt, detected_n))

        footprints_by_gene = self._collect_shared_footprints(all_member_genes) if genome_accessor is not None else {}

        seq_dir = self.out_dir / "sequences"
        member_fa_lines: List[str] = []
        rep_fa_lines: List[str] = []
        foot_fa_lines: List[str] = []
        foot_bed_lines: List[str] = []
        meta_rows: List[Dict[str, Any]] = []

        try:
            for mmg_id, gene_str, members, total_cnt, detected_n in parsed_groups:
                group_class, chrom_summary = self._classify_mmg_locus_structure(members)
                member_seqs: Dict[str, str] = {}
                member_locus_labels: Dict[str, str] = {}

                if genome_accessor is not None:
                    for gid in members:
                        exons = self.gene_exons.get(gid)
                        if not exons and gid in self.gene_loci:
                            c, s0, e0, st = self.gene_loci[gid]
                            exons = [(c, s0, e0, st)]
                        if exons:
                            seq = genome_accessor.fetch_spliced(exons)
                            if seq:
                                member_seqs[gid] = seq
                        if gid in self.gene_loci:
                            c, s0, e0, st = self.gene_loci[gid]
                            member_locus_labels[gid] = f"{c}:{s0 + 1}-{e0}({st})"
                        else:
                            member_locus_labels[gid] = "unknown"

                identity_pct = _estimate_pairwise_identity_pct(list(member_seqs.values())) if member_seqs else None
                if member_seqs:
                    rep_gene = max(members, key=lambda g: (len(member_seqs.get(g, "")), g))
                    rep_seq = member_seqs.get(rep_gene, "")
                else:
                    rep_gene = members[0] if members else ""
                    rep_seq = ""

                footprint_bp = 0
                for gid in members:
                    if gid in member_seqs:
                        seq = member_seqs[gid]
                        loc_str = member_locus_labels.get(gid, "unknown")
                        member_fa_lines.append(
                            f">{mmg_id}|{gid}|locus={loc_str}|length={len(seq)}bp|"
                            f"group_size={len(members)}|class={group_class}|total_reads={total_cnt}\n"
                            f"{_wrap_fasta_sequence(seq)}"
                        )

                    if genome_accessor is not None and gid in self.gene_loci:
                        chrom, g_s0, g_e0, strand = self.gene_loci[gid]
                        blocks = footprints_by_gene.get(gid)
                        if not blocks:
                            exons = self.gene_exons.get(gid)
                            blocks = [(iv[1], iv[2]) for iv in exons] if exons else [(g_s0, g_e0)]
                        gene_fp_ivs: List[Tuple[str, int, int, str]] = []
                        for b_s0, b_e0 in blocks:
                            footprint_bp += max(0, b_e0 - b_s0)
                            foot_bed_lines.append(f"{chrom}\t{b_s0}\t{b_e0}\t{mmg_id}|{gid}\t{total_cnt}\t{strand}")
                            gene_fp_ivs.append((chrom, b_s0, b_e0, strand))
                        fp_seq = genome_accessor.fetch_spliced(gene_fp_ivs)
                        if fp_seq:
                            foot_fa_lines.append(
                                f">{mmg_id}|{gid}|footprint_segments={len(gene_fp_ivs)}|length={len(fp_seq)}bp|"
                                f"class={group_class}|total_reads={total_cnt}\n"
                                f"{_wrap_fasta_sequence(fp_seq)}"
                            )

                if rep_seq:
                    id_tag = f"{identity_pct:.2f}%" if identity_pct is not None else "NA"
                    rep_fa_lines.append(
                        f">{mmg_id}|rep={rep_gene}|genes={gene_str}|length={len(rep_seq)}bp|"
                        f"group_size={len(members)}|class={group_class}|identity={id_tag}|total_reads={total_cnt}\n"
                        f"{_wrap_fasta_sequence(rep_seq)}"
                    )

                meta_rows.append(
                    {
                        "MMG": mmg_id,
                        "Gene": gene_str,
                        "Group_Size": len(members),
                        "Group_Class": group_class,
                        "Chromosomes": chrom_summary,
                        "Representative_Gene": rep_gene,
                        "Representative_Length_bp": len(rep_seq) if rep_seq else None,
                        "Mean_Seq_Identity_Pct": identity_pct,
                        "Footprint_Span_bp": footprint_bp if footprint_bp > 0 else None,
                        "Total_Counts": total_cnt,
                        "Samples_Detected": detected_n,
                    }
                )
        finally:
            if genome_accessor is not None:
                genome_accessor.close()

        self.metadata_df = pd.DataFrame(meta_rows)
        meta_tsv = self.out_dir / "multimapped_groups_metadata.tsv"
        self.metadata_df.to_csv(meta_tsv, sep="\t", index=False)
        created_files.append(str(meta_tsv))
        self.logger.info(f"Saved MMG structural and sequence metadata to: {meta_tsv}")

        if member_fa_lines or rep_fa_lines:
            seq_dir.mkdir(parents=True, exist_ok=True)
            if member_fa_lines:
                member_fa = seq_dir / "mmg_member_transcripts.fa"
                member_fa.write_text("\n".join(member_fa_lines) + "\n", encoding="utf-8")
                created_files.append(str(member_fa))
                self.sequence_files["member_transcripts_fasta"] = str(member_fa)
                self.logger.info(f"Saved MMG member transcript sequences to: {member_fa}")

            if rep_fa_lines:
                rep_fa = seq_dir / "mmg_representatives.fa"
                rep_fa.write_text("\n".join(rep_fa_lines) + "\n", encoding="utf-8")
                created_files.append(str(rep_fa))
                self.sequence_files["representatives_fasta"] = str(rep_fa)
                self.logger.info(f"Saved MMG representative sequences to: {rep_fa}")

            if foot_bed_lines:
                foot_bed = seq_dir / "mmg_shared_footprints.bed"
                foot_bed.write_text("\n".join(foot_bed_lines) + "\n", encoding="utf-8")
                created_files.append(str(foot_bed))
                self.sequence_files["shared_footprints_bed"] = str(foot_bed)

            if foot_fa_lines:
                foot_fa = seq_dir / "mmg_shared_footprints.fa"
                foot_fa.write_text("\n".join(foot_fa_lines) + "\n", encoding="utf-8")
                created_files.append(str(foot_fa))
                self.sequence_files["shared_footprints_fasta"] = str(foot_fa)
                self.logger.info(f"Saved MMG shared footprint sequences to: {foot_fa}")

        return created_files

    def analyze_multimapped_groups(self) -> pd.DataFrame:
        """
        Perform complete multimapped groups counting, collapsing, and filtering.

        Returns:
            pd.DataFrame: Filtered MMG count matrix with ``MMG``, ``Gene``, and sample columns.

        Raises:
            MultimappedGroupsError: If BAM or annotation processing fails.
        """
        try:
            self.logger.info("Starting multimapped groups analysis")

            log_file = self.out_dir / "multimapped_groups_analysis.log"
            if not self.dryrun:
                self._create_mmg_log(log_file)

            if self.dryrun:
                self.logger.info("DRYRUN: Would count multimapped groups directly from BAM files")
                return pd.DataFrame()

            self._load_gene_intervals()
            if not self.gene_bins:
                self.logger.warning("No annotation intervals were loaded for multimapped groups")
                return pd.DataFrame()

            sample_group_counts: Dict[str, Counter] = {}
            self.sample_summaries = {}

            use_multiprocess = (
                self.max_workers > 1
                and not _is_mocked_callable(self._count_sample_groups)
                and not _is_mocked_callable(self._genes_overlapping_read)
            )

            if use_multiprocess:
                self.logger.info(
                    f"Counting multimapped groups in parallel across {self.max_workers} worker process(es)"
                )
                init_args = (
                    self.gene_bins,
                    self.bin_size,
                    self.min_overlap,
                    self.fraction_overlap,
                    self.include_ambiguous_unique,
                    self.stranded,
                )
                raw_summaries: Dict[str, Dict[str, int]] = {}
                try:
                    mp_ctx = multiprocessing.get_context("spawn")
                    with ProcessPoolExecutor(
                        max_workers=self.max_workers,
                        mp_context=mp_ctx,
                        initializer=_init_mmg_worker,
                        initargs=init_args,
                    ) as executor:
                        future_to_sample = {
                            executor.submit(_count_mmg_sample_worker, sample, bam_file): sample
                            for sample, bam_file in self.bam_files.items()
                        }
                        for future in as_completed(future_to_sample):
                            sample = future_to_sample[future]
                            try:
                                sample_name, group_counts, sample_summary = future.result()
                                sample_group_counts[sample_name] = group_counts
                                raw_summaries[sample_name] = sample_summary
                                self.logger.info(
                                    "Sample %s: %d MMG read(s) across %d group(s)",
                                    sample_name,
                                    sample_summary["grouped_reads"],
                                    sample_summary["multimapped_groups"],
                                )
                            except Exception as exc:
                                self.logger.error(f"Failed to count multimapped groups for {sample}: {exc}")
                except (PermissionError, OSError) as exc:
                    self.logger.warning(
                        f"ProcessPoolExecutor unavailable in current environment ({exc}); falling back to ThreadPoolExecutor"
                    )
                    with ThreadPoolExecutor(max_workers=self.max_workers) as executor:
                        future_to_sample = {
                            executor.submit(self._count_sample_groups, sample, bam_file): sample
                            for sample, bam_file in self.bam_files.items()
                        }
                        for future in as_completed(future_to_sample):
                            sample = future_to_sample[future]
                            try:
                                sample_name, group_counts, sample_summary = future.result()
                                sample_group_counts[sample_name] = group_counts
                                raw_summaries[sample_name] = sample_summary
                            except Exception as inner_exc:
                                self.logger.error(f"Failed to count multimapped groups for {sample}: {inner_exc}")

                self.sample_summaries = {
                    sample: raw_summaries[sample] for sample in self.bam_files if sample in raw_summaries
                }
            else:
                for sample, bam_file in self.bam_files.items():
                    sample_name, group_counts, sample_summary = self._count_sample_groups(sample, bam_file)
                    sample_group_counts[sample_name] = group_counts
                    self.sample_summaries[sample_name] = sample_summary

            sample_group_counts = self._collapse_groups(sample_group_counts)
            all_groups = sorted({group for counts in sample_group_counts.values() for group in counts})
            if not all_groups:
                self.logger.warning("No multimapped groups found in any sample")
                return pd.DataFrame()

            rows = []
            sample_names = list(self.bam_files.keys())
            for group in all_groups:
                rows.append(
                    [self._format_group_key(group)]
                    + [int(sample_group_counts.get(sample, Counter()).get(group, 0)) for sample in sample_names]
                )

            df_result = pd.DataFrame(rows, columns=["Gene"] + sample_names)
            df_filtered = self._filter_genes(df_result)

            if df_filtered.empty:
                self.logger.warning("No multimapped groups met the filtering criteria")
                return pd.DataFrame()

            self.logger.info(f"Final result: {len(df_filtered)} multimapped gene groups")

            if not self.dryrun:
                result_data = {
                    "total_groups": len(df_filtered),
                    "total_samples": len(self.bam_files),
                    "output_files": 1,
                }
                self._update_mmg_log(log_file, result_data)

            return df_filtered

        except Exception as exc:
            self.logger.error(f"Multimapped groups analysis failed: {exc}")
            raise MultimappedGroupsError(f"Multimapped groups analysis failed: {exc}")

    def _create_visualizations(self, results_df: pd.DataFrame) -> List[str]:
        """
        Create publication-style summary QC plots for multimapped groups.

        Args:
            results_df: Filtered MMG count matrix DataFrame.

        Returns:
            List[str]: Paths to saved PNG and PDF plot files.
        """
        if not HAS_PLOTTING:
            self.logger.warning("Matplotlib/seaborn not available, skipping MMG visualizations")
            return []

        if results_df.empty:
            return []

        plots_dir = self.out_dir / "plots"
        plots_dir.mkdir(parents=True, exist_ok=True)

        sample_cols = [col for col in results_df.columns if col not in ("MMG", "Gene", "Total_Counts", "Samples_Detected")]
        if not sample_cols:
            return []

        plot_df = results_df.copy()
        if "Total_Counts" not in plot_df.columns:
            plot_df["Total_Counts"] = plot_df[sample_cols].sum(axis=1)
        if "Samples_Detected" not in plot_df.columns:
            plot_df["Samples_Detected"] = (plot_df[sample_cols] > 0).sum(axis=1)

        top_df = plot_df.nlargest(min(30, len(plot_df)), "Total_Counts").copy()
        heatmap_data = np.log1p(top_df[sample_cols].astype(float))
        heatmap_data.index = top_df["MMG"]
        sample_totals = plot_df[sample_cols].sum().sort_values(ascending=False)

        palette = {
            "counts": "#0072B2",
            "samples": "#009E73",
            "sample_total": "#E69F00",
            "text": "#222222",
        }
        style_context = {
            "font.family": "sans-serif",
            "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
            "font.size": 9,
            "axes.labelsize": 10,
            "axes.titlesize": 11,
            "xtick.labelsize": 8,
            "ytick.labelsize": 8,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "figure.dpi": 120,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }

        output_files = []
        with plt.rc_context(style_context):
            sns.set_theme(style="ticks", context="paper")
            fig_width = min(max(11.0, len(sample_cols) * 0.7), 18.0)
            fig_height = 9.0
            fig = plt.figure(figsize=(fig_width, fig_height))
            grid = fig.add_gridspec(2, 2, hspace=0.4, wspace=0.35)
            axes = [
                fig.add_subplot(grid[0, 0]),
                fig.add_subplot(grid[0, 1]),
                fig.add_subplot(grid[1, 0]),
                fig.add_subplot(grid[1, 1]),
            ]

            ax = axes[0]
            bar_df = top_df.sort_values("Total_Counts", ascending=True)
            ax.barh(bar_df["MMG"], bar_df["Total_Counts"], color=palette["counts"])
            ax.set_title("Top multimapped groups")
            ax.set_xlabel("Total grouped reads")
            ax.set_ylabel("")
            ax.grid(axis="x", color="#D9D9D9", linewidth=0.6, alpha=0.7)

            ax = axes[1]
            sns.heatmap(
                heatmap_data,
                ax=ax,
                cmap="cividis",
                linewidths=0.25,
                linecolor="white",
                cbar_kws={"label": "log1p(count)"},
            )
            ax.set_title("Top group counts by sample")
            ax.set_xlabel("Sample")
            ax.set_ylabel("MMG")

            ax = axes[2]
            detected_counts = plot_df["Samples_Detected"].value_counts().sort_index()
            detected_x = list(range(len(detected_counts)))
            ax.bar(detected_x, detected_counts.values, color=palette["samples"])
            ax.set_title("Sample recurrence")
            ax.set_xlabel("Samples with count > 0")
            ax.set_ylabel("Number of MMGs")
            ax.set_xticks(detected_x)
            ax.set_xticklabels(detected_counts.index.astype(str))
            ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)

            ax = axes[3]
            sample_x = list(range(len(sample_totals)))
            ax.bar(sample_x, sample_totals.values, color=palette["sample_total"])
            ax.set_title("MMG burden by sample")
            ax.set_xlabel("Sample")
            ax.set_ylabel("Grouped reads")
            ax.set_xticks(sample_x)
            ax.set_xticklabels(sample_totals.index.astype(str), rotation=45, ha="right")
            ax.grid(axis="y", color="#D9D9D9", linewidth=0.6, alpha=0.7)

            for label, ax in zip(["A", "B", "C", "D"], axes):
                ax.text(
                    -0.12,
                    1.08,
                    label,
                    transform=ax.transAxes,
                    fontsize=12,
                    fontweight="bold",
                    va="top",
                    ha="left",
                )
                sns.despine(ax=ax, left=False, bottom=False)

            fig.suptitle(
                "Multimapped group quality control",
                fontsize=14,
                fontweight="bold",
                y=0.995,
            )
            png_file = plots_dir / "multimapped_groups_overview.png"
            pdf_file = plots_dir / "multimapped_groups_overview.pdf"
            fig.savefig(png_file, dpi=300, bbox_inches="tight")
            fig.savefig(pdf_file, bbox_inches="tight")
            plt.close(fig)
            output_files.extend([str(png_file), str(pdf_file)])

        self.logger.info(f"Created multimapped groups visualizations in {plots_dir}")
        return output_files

    def run(self, save_results: bool = True) -> Dict[str, Any]:
        """
        Run complete multimapped groups analysis, metadata annotation, FASTA export, and plotting.

        Args:
            save_results: Whether to write Excel/CSV/TSV, FASTA/BED, and plot files to ``out_dir``.

        Returns:
            Dict[str, Any]: Dictionary containing ``results``, ``metadata``, ``sequence_files``,
            ``summary``, and ``output_files``.

        Raises:
            MultimappedGroupsError: If analysis fails.
        """
        try:
            self.logger.info("Starting multimapped groups analysis")
            results_df = self.analyze_multimapped_groups()

            output_files: List[str] = []
            if save_results and not self.dryrun and not results_df.empty:
                seq_and_meta_files = self._export_mmg_sequences_and_metadata(results_df)
                output_files.extend(seq_and_meta_files)

                output_file = self.out_dir / "multimapped_groups_results.xlsx"
                with pd.ExcelWriter(output_file) as writer:
                    results_df.to_excel(writer, sheet_name="MMG_Counts", index=False)
                    if not self.metadata_df.empty:
                        self.metadata_df.to_excel(writer, sheet_name="MMG_Metadata", index=False)
                output_files.append(str(output_file))
                self.logger.info(f"Results saved to: {output_file}")

                csv_file = self.out_dir / "multimapped_groups_results.csv"
                results_df.to_csv(csv_file, index=False)
                output_files.append(str(csv_file))
                self.logger.info(f"Results saved to: {csv_file}")

                if self.sample_summaries:
                    sample_summary_file = self.out_dir / "multimapped_groups_sample_summary.tsv"
                    sample_summary_df = pd.DataFrame.from_dict(self.sample_summaries, orient="index")
                    sample_summary_df.index.name = "Sample_ID"
                    sample_summary_df.reset_index().to_csv(sample_summary_file, sep="\t", index=False)
                    output_files.append(str(sample_summary_file))
                    self.logger.info(f"Sample summary saved to: {sample_summary_file}")

                    sample_summary_json = self.out_dir / "multimapped_groups_sample_summary.json"
                    with open(sample_summary_json, "w", encoding="utf-8") as handle:
                        json.dump(self.sample_summaries, handle, indent=2)
                    output_files.append(str(sample_summary_json))

                output_files.extend(self._create_visualizations(results_df))
            elif not self.dryrun and not results_df.empty and self.reference_genome:
                # Populate in-memory metadata even when save_results=False if desired
                self.metadata_df = pd.DataFrame(
                    [
                        {
                            "MMG": str(row["MMG"]),
                            "Gene": str(row["Gene"]),
                            "Group_Size": len(self._normalize_group_key(str(row["Gene"]))),
                            "Group_Class": self._classify_mmg_locus_structure(
                                self._normalize_group_key(str(row["Gene"]))
                            )[0],
                        }
                        for _, row in results_df.iterrows()
                    ]
                )

            class_counts: Dict[str, int] = {}
            if not self.metadata_df.empty and "Group_Class" in self.metadata_df.columns:
                class_counts = {
                    str(k): int(v) for k, v in self.metadata_df["Group_Class"].value_counts().to_dict().items()
                }

            summary_stats = {
                "total_groups": len(results_df) if not results_df.empty else 0,
                "total_samples": len(self.bam_files),
                "feature": self.feature,
                "stranded": self.stranded,
                "min_count": self.min_count,
                "percent_sample": self.percent_sample,
                "group_classes": class_counts,
                "sequence_files": dict(self.sequence_files),
                "output_files": len(output_files),
                "total_grouped_reads": (
                    int(results_df[[col for col in results_df.columns if col in self.bam_files]].sum().sum())
                    if not results_df.empty
                    else 0
                ),
            }

            self.logger.info("Multimapped groups analysis completed successfully")

            return {
                "results": results_df,
                "metadata": self.metadata_df,
                "sequence_files": dict(self.sequence_files),
                "summary": summary_stats,
                "output_files": output_files,
            }

        except Exception as exc:
            self.logger.error(f"Multimapped groups analysis failed: {exc}")
            raise MultimappedGroupsError(f"Multimapped groups analysis failed: {exc}")

    def get_summary_stats(self, results: Dict[str, Any]) -> Dict[str, Any]:
        """
        Generate JSON-serializable summary statistics for multimapped groups results.

        Args:
            results: Results dictionary returned by ``run()``.

        Returns:
            Dict[str, Any]: Dictionary containing summary statistics.
        """
        try:
            if "summary" in results:
                summary = results["summary"].copy()
                for key, value in summary.items():
                    if isinstance(value, np.integer):
                        summary[key] = int(value)
                    elif isinstance(value, np.floating):
                        summary[key] = float(value)
                    elif isinstance(value, np.ndarray):
                        summary[key] = value.tolist()
                return summary
            return {
                "total_groups": 0,
                "total_samples": len(self.bam_files),
                "min_count": self.min_count,
                "percent_sample": self.percent_sample,
                "output_files": 0,
            }
        except Exception as exc:
            self.logger.warning(f"Failed to generate summary stats: {exc}")
            return {
                "total_groups": 0,
                "total_samples": len(self.bam_files),
                "min_count": self.min_count,
                "percent_sample": self.percent_sample,
                "output_files": 0,
            }


def filter_mmg_fasta_by_ids(
    source_fasta: Union[str, Path],
    output_fasta: Union[str, Path],
    mmg_to_comparisons: Dict[str, List[str]],
) -> Optional[Path]:
    """
    Subset an MMG FASTA file to records belonging to differentially expressed ``MMG_*`` IDs.

    Appends ``|deg_comparisons=...`` to each retained FASTA header so downstream BLAST,
    MSA, or primer-design workflows know which experimental contrasts regulated each MMG.

    Args:
        source_fasta: Path to ``mmg_representatives.fa`` or ``mmg_member_transcripts.fa``.
        output_fasta: Destination path for filtered DEG-MMG FASTA.
        mmg_to_comparisons: Mapping of ``MMG_k`` ID to list of significant comparison names.

    Returns:
        Optional[Path]: Written ``output_fasta`` path if at least one sequence matched, else ``None``.
    """
    src = Path(source_fasta)
    if not src.is_file() or not mmg_to_comparisons:
        return None

    kept_chunks: List[str] = []
    keep_current = False

    with open(src, "r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            if raw_line.startswith(">"):
                header = raw_line[1:].strip()
                mmg_id = header.split("|", 1)[0].strip()
                if mmg_id in mmg_to_comparisons:
                    keep_current = True
                    comps = ",".join(sorted(set(mmg_to_comparisons[mmg_id])))
                    kept_chunks.append(f">{header}|deg_comparisons={comps}\n")
                else:
                    keep_current = False
            elif keep_current:
                kept_chunks.append(raw_line)

    if not kept_chunks:
        return None

    dst = Path(output_fasta)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("".join(kept_chunks), encoding="utf-8")
    return dst


__author__ = "Naveen Duhan"
