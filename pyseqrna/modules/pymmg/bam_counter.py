#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Single-Pass Primary + Secondary BAM Streaming Counter and Footprint Workers.

Streams primary and ``0x100`` secondary ``NH > 1`` alignments from BAM files to union
multi-mapped gene sets by ``query_name`` and extracts indexed multi-mapping footprints.

:Created: June 9, 2025
:Updated: November 13, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import Counter, defaultdict
from pathlib import Path
from typing import Any, Dict, List, Set, Tuple

from .annotation_bins import genes_overlapping_read_binned, read_reference_blocks_standalone
from .exceptions import PyMMGError

pysam: Any = None
try:
    import pysam as _pysam  # type: ignore[import-not-found]

    pysam = _pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False

_MMG_WORKER_STATE: Dict[str, Any] = {}


def is_mocked_callable(func: Any) -> bool:
    """Return ``True`` if ``func`` has been patched with a ``unittest.mock`` object."""
    return bool(hasattr(func, "_mock_name") or hasattr(func, "assert_called"))


def count_mmg_for_bam(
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
    Count multimapped gene groups for one BAM file across primary and ``0x100`` secondary alignments.
    """
    if not HAS_PYSAM:
        raise PyMMGError("pysam is required for PyMMG multimapped groups analysis")
    if not Path(bam_file).exists():
        raise PyMMGError(f"BAM file not found for {sample_name}: {bam_file}")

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

            gene_overlaps = genes_overlapping_read_binned(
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

            if read.query_name:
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


def init_mmg_worker(
    gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    bin_size: int,
    min_overlap: int,
    fraction_overlap: float,
    include_ambiguous_unique: bool,
    stranded: str,
) -> None:
    """Initialize shared read-only genomic interval bins inside a ``ProcessPoolExecutor`` worker."""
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


def count_mmg_sample_worker(sample_name: str, bam_file: str) -> Tuple[str, Counter, Dict[str, int]]:
    """Top-level ``ProcessPoolExecutor`` worker entry point for counting MMGs in one BAM."""
    return count_mmg_for_bam(
        sample_name=sample_name,
        bam_file=bam_file,
        gene_bins=_MMG_WORKER_STATE["gene_bins"],
        bin_size=_MMG_WORKER_STATE["bin_size"],
        min_overlap=_MMG_WORKER_STATE["min_overlap"],
        fraction_overlap=_MMG_WORKER_STATE["fraction_overlap"],
        include_ambiguous_unique=_MMG_WORKER_STATE["include_ambiguous_unique"],
        stranded=_MMG_WORKER_STATE["stranded"],
    )


def collect_bam_footprints_worker(
    bam_file: str,
    target_loci: Dict[str, Tuple[str, int, int, str]],
    include_ambiguous_unique: bool,
) -> Dict[str, List[Tuple[int, int]]]:
    """Extract merged multi-mapping alignment block intervals within ``target_loci`` from an indexed BAM."""
    footprints: Dict[str, List[Tuple[int, int]]] = {}
    bam_path = Path(bam_file)
    has_bai = Path(f"{bam_file}.bai").exists() or bam_path.with_suffix(".bai").exists()
    if not HAS_PYSAM or not bam_path.exists() or not has_bai:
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
                    elif chrom == "chrM" and "MT" in valid_refs:
                        fetch_chrom = "MT"
                    elif chrom == "MT" and "chrM" in valid_refs:
                        fetch_chrom = "chrM"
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
                        for b_start, b_end in read_reference_blocks_standalone(read):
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


__author__ = "Naveen Duhan"
