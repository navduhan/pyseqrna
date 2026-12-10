#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Single-Pass CIGAR Block Set-Algebra & BAM Streaming Engine for ``PyFeatCount``.

Implements exact ``Union``, ``IntersectionStrict``, and ``IntersectionNotEmpty`` overlap
resolution over aligned CIGAR reference blocks, paired-end fragment pairing, 3-state and
``auto`` library strandedness inference, and ``ProcessPoolExecutor`` worker entry points.

:Created: May 28, 2025
:Updated: November 23, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import Counter, defaultdict
import os
from typing import Any, Dict, List, Optional, Sequence, Set, Tuple

import numpy as np

from ..base import QuantificationError
from .models import BIN_SIZE, SUMMARY_KEYS, OverlapMode
from .multimap_em import round_counts_preserving_total, run_em_rescue

pysam: Any = None
try:
    import pysam as _pysam  # type: ignore[import-not-found]

    pysam = _pysam
except ImportError:
    pass

_PF_WORKER_STATE: Dict[str, Any] = {}


def infer_expected_tx_strand(read: Any, stranded: str) -> str:
    """Return expected transcript strand (``'+'``, ``'-'``, or ``'*'``) implied by a BAM alignment."""
    if stranded == "no":
        return "*"

    is_rev = bool(read.is_reverse)
    if read.is_paired and read.is_read2:
        if stranded == "yes":
            return "+" if is_rev else "-"
        return "-" if is_rev else "+"

    if stranded == "yes":
        return "-" if is_rev else "+"
    return "+" if is_rev else "-"


def merge_stranded_blocks(
    blocks: List[Tuple[str, str, int, int]],
) -> List[Tuple[str, str, int, int]]:
    """Merge overlapping or adjacent ``(chrom, tx_strand, start0, end0)`` 0-based half-open blocks."""
    if len(blocks) <= 1:
        return blocks
    ordered = sorted(blocks, key=lambda b: (b[0], b[1], b[2], b[3]))
    merged: List[List[Any]] = []
    for chrom, tx_strand, s0, e0 in ordered:
        if e0 <= s0:
            continue
        if merged and merged[-1][0] == chrom and merged[-1][1] == tx_strand and s0 <= merged[-1][3]:
            if e0 > merged[-1][3]:
                merged[-1][3] = e0
        else:
            merged.append([chrom, tx_strand, s0, e0])
    return [(m[0], m[1], int(m[2]), int(m[3])) for m in merged]


def infer_bam_strandedness(
    bam_file: str,
    chrom_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    chrom_alias: Dict[str, str],
    bin_size: int = BIN_SIZE,
    max_informative_reads: int = 25000,
) -> Tuple[str, float, float]:
    """
    Automatically infer library strandedness (``'no'``, ``'yes'``, or ``'reverse'``) from exonic reads.

    Returns:
        Tuple ``(inferred_mode, sense_fraction, antisense_fraction)``.
    """
    if pysam is None:
        raise QuantificationError("pysam is required for PyFeatCount quantifier")
    sense_votes = 0
    antisense_votes = 0

    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam:
            if (
                read.is_unmapped
                or read.is_secondary
                or read.is_supplementary
                or read.is_qcfail
                or read.is_duplicate
                or read.mapping_quality < 10
            ):
                continue
            ref_name = read.reference_name
            if not ref_name:
                continue
            canon_chrom = chrom_alias.get(ref_name)
            if not canon_chrom:
                continue
            bins_for_chrom = chrom_bins.get(canon_chrom)
            if not bins_for_chrom:
                continue

            blocks = read.get_blocks()
            if not blocks:
                continue

            hit_strands: Set[str] = set()
            hit_genes: Set[str] = set()
            for b_s, b_e in blocks:
                if b_e <= b_s:
                    continue
                for b_idx in range(b_s // bin_size, (b_e - 1) // bin_size + 1):
                    entries = bins_for_chrom.get(b_idx)
                    if not entries:
                        continue
                    for ex_s, ex_e, ex_strand, gid in entries:
                        if ex_s >= b_e:
                            break
                        if ex_e > b_s and ex_strand in ("+", "-"):
                            hit_strands.add(ex_strand)
                            hit_genes.add(gid)

            if len(hit_genes) != 1 or len(hit_strands) != 1:
                continue

            gene_strand = next(iter(hit_strands))
            fwd_tx_strand = infer_expected_tx_strand(read, "yes")
            if fwd_tx_strand == gene_strand:
                sense_votes += 1
            else:
                antisense_votes += 1

            if sense_votes + antisense_votes >= max_informative_reads:
                break

    total = sense_votes + antisense_votes
    if total < 20:
        return "no", 0.5, 0.5

    sense_frac = sense_votes / total
    anti_frac = antisense_votes / total
    if sense_frac >= 0.75:
        return "yes", sense_frac, anti_frac
    if anti_frac >= 0.75:
        return "reverse", sense_frac, anti_frac
    return "no", sense_frac, anti_frac


def resolve_blocks_to_genes(
    merged_blocks: List[Tuple[str, str, int, int]],
    chrom_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    chrom_alias: Dict[str, str],
    overlap_mode: str,
    min_overlap: int,
    fraction_overlap: float,
    bin_size: int = BIN_SIZE,
) -> Tuple[Set[str], bool]:
    """
    Evaluate ``Union``, ``IntersectionStrict``, or ``IntersectionNotEmpty`` gene sets for aligned blocks.

    Returns:
        Tuple ``(matched_genes, saw_opposite_strand_only)``.
    """
    if not merged_blocks:
        return set(), False

    total_len = sum(b_e - b_s for _c, _st, b_s, b_e in merged_blocks)
    if total_len <= 0:
        return set(), False

    req_bp = max(int(min_overlap), int(np.ceil(fraction_overlap * total_len)) if fraction_overlap > 0.0 else 1)

    gene_overlap_bp: Dict[str, int] = defaultdict(int)
    candidate_exons_by_block: List[List[Tuple[int, int, str]]] = []
    any_opposite_strand = False

    for raw_chrom, tx_strand, b_s, b_e in merged_blocks:
        canon_chrom = chrom_alias.get(raw_chrom)
        block_exons: List[Tuple[int, int, str]] = []
        if canon_chrom is not None:
            bins_for_chrom = chrom_bins.get(canon_chrom)
            if bins_for_chrom:
                seen_in_block: Set[Tuple[int, int, str]] = set()
                for b_idx in range(b_s // bin_size, (b_e - 1) // bin_size + 1):
                    entries = bins_for_chrom.get(b_idx)
                    if not entries:
                        continue
                    for ex_s, ex_e, ex_strand, gid in entries:
                        if ex_s >= b_e:
                            break
                        if ex_e <= b_s:
                            continue
                        if tx_strand != "*" and ex_strand != "." and ex_strand != tx_strand:
                            any_opposite_strand = True
                            continue
                        key = (ex_s, ex_e, gid)
                        if key in seen_in_block:
                            continue
                        seen_in_block.add(key)
                        ov = min(b_e, ex_e) - max(b_s, ex_s)
                        if ov > 0:
                            gene_overlap_bp[gid] += ov
                            block_exons.append((max(b_s, ex_s), min(b_e, ex_e), gid))
        candidate_exons_by_block.append(block_exons)

    if not gene_overlap_bp:
        return set(), any_opposite_strand

    if overlap_mode == OverlapMode.UNION.value:
        matched = {gid for gid, bp in gene_overlap_bp.items() if bp >= req_bp}
        return matched, (not matched and any_opposite_strand)

    if overlap_mode == OverlapMode.INTERSECTION_STRICT.value:
        matched = {gid for gid, bp in gene_overlap_bp.items() if bp >= total_len and bp >= req_bp}
        return matched, (not matched and any_opposite_strand)

    eligible_genes = {gid for gid, bp in gene_overlap_bp.items() if bp >= req_bp}
    if len(gene_overlap_bp) == 1:
        only_gid = next(iter(gene_overlap_bp))
        return ({only_gid} if only_gid in eligible_genes else set()), False

    running_intersection: Optional[Set[str]] = None
    for (_chrom, _tx_strand, b_s, b_e), clipped_exons in zip(merged_blocks, candidate_exons_by_block):
        if not clipped_exons:
            continue
        cut_set: Set[int] = {b_s, b_e}
        for c_s, c_e, _gid in clipped_exons:
            cut_set.add(c_s)
            cut_set.add(c_e)
        cuts = sorted(cut_set)
        for idx in range(len(cuts) - 1):
            seg_s, seg_e = cuts[idx], cuts[idx + 1]
            if seg_e <= seg_s:
                continue
            active = {gid for c_s, c_e, gid in clipped_exons if c_s <= seg_s and c_e >= seg_e}
            if not active:
                continue
            if running_intersection is None:
                running_intersection = set(active)
            else:
                running_intersection &= active
                if not running_intersection:
                    return set(), False

    if not running_intersection:
        return set(), False
    return (running_intersection & eligible_genes), False


def quantify_bam_single_pass(
    bam_file: str,
    gene_ids: Sequence[str],
    gene_lengths: Dict[str, int],
    chrom_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    chrom_alias: Dict[str, str],
    overlap_mode: str,
    filter_strategy: str,
    stranded: str,
    min_mapping_quality: int,
    min_overlap: int,
    fraction_overlap: float,
    multi_mapping_mode: str,
    bin_size: int = BIN_SIZE,
) -> Tuple[Dict[str, int], Dict[str, Any]]:
    """Quantify all genes in ``bam_file`` in a single sequential pass over BAM alignments."""
    if pysam is None:
        raise QuantificationError("pysam is required for PyFeatCount quantifier")
    if not os.path.exists(bam_file):
        raise QuantificationError(f"BAM file not found: {bam_file}")

    annotated_chroms = set(chrom_bins.keys())
    with pysam.AlignmentFile(bam_file, "rb") as header_bam:
        bam_refs = [str(ref) for ref in (header_bam.references or ())]
    matched_bam_refs = [ref for ref in bam_refs if chrom_alias.get(ref) in annotated_chroms]
    matched_ann_chroms = {chrom_alias[ref] for ref in matched_bam_refs if ref in chrom_alias}
    if bam_refs and annotated_chroms and not matched_bam_refs:
        bam_preview = ", ".join(bam_refs[:5])
        ann_preview = ", ".join(sorted(annotated_chroms)[:5])
        raise QuantificationError(
            f"Incompatible BAM and annotation contigs for '{bam_file}': zero shared contigs after alias resolution "
            f"(BAM @SQ examples: [{bam_preview}]; annotation examples: [{ann_preview}])."
        )
    contig_meta = {
        "Shared_Contigs": len(matched_ann_chroms),
        "BAM_Contigs_Total": len(bam_refs),
        "BAM_Contigs_Unannotated": max(0, len(bam_refs) - len(matched_bam_refs)),
        "Annotation_Contigs_Total": len(annotated_chroms),
        "Annotation_Contigs_Missing_In_BAM": max(0, len(annotated_chroms - matched_ann_chroms)),
    }

    strict_mode = filter_strategy == "strict"
    eff_stranded = stranded
    sense_frac = 0.5
    anti_frac = 0.5
    if strict_mode and stranded == "auto":
        eff_stranded, sense_frac, anti_frac = infer_bam_strandedness(
            bam_file=bam_file,
            chrom_bins=chrom_bins,
            chrom_alias=chrom_alias,
            bin_size=bin_size,
        )
    elif not strict_mode:
        eff_stranded = "no"

    eff_mm_mode = multi_mapping_mode if strict_mode else "all"

    counts: Dict[str, float] = {gid: 0.0 for gid in gene_ids}
    summary: Dict[str, int] = {k: 0 for k in SUMMARY_KEYS}
    equiv_classes: Counter = Counter()

    pending_mates: Dict[str, List[Tuple[str, str, int, int]]] = {}
    pending_nh: Dict[str, int] = {}
    pending_has_nh: Dict[str, bool] = {}
    pending_mapq: Dict[str, int] = {}
    multimap_genes: Dict[str, Set[str]] = defaultdict(set)
    nhless_primaries: Dict[str, Tuple[Set[str], bool, int]] = {}

    def _assign_unique_genes(matched_genes: Set[str], wrong_strand_only: bool) -> None:
        """Record count and summary assignment for a single-locus primary fragment."""
        if not matched_genes:
            if wrong_strand_only:
                summary["Unassigned_WrongStrand"] += 1
            else:
                summary["Unassigned_NoFeatures"] += 1
            return

        if len(matched_genes) == 1:
            gid = next(iter(matched_genes))
            counts[gid] += 1.0
            summary["Assigned"] += 1
            return

        if eff_mm_mode == "all":
            for gid in matched_genes:
                counts[gid] += 1.0
            summary["Assigned"] += 1
        elif eff_mm_mode == "fractional":
            share = 1.0 / len(matched_genes)
            for gid in matched_genes:
                counts[gid] += share
            summary["Assigned"] += 1
        elif eff_mm_mode == "em":
            equiv_classes[tuple(sorted(matched_genes))] += 1
            summary["Assigned"] += 1
        else:
            summary["Unassigned_Ambiguity"] += 1

    def _score_primary_fragment(
        raw_blocks: List[Tuple[str, str, int, int]],
        nh_val: int,
        frag_mapq: int,
        qname: Optional[str] = None,
        has_nh: bool = True,
    ) -> None:
        """Assign or classify one assembled primary read or paired-end fragment."""
        can_defer_nhless = bool(not has_nh and nh_val <= 1 and eff_mm_mode in ("fractional", "em") and qname is not None)
        if strict_mode and not can_defer_nhless:
            if nh_val > 1 and eff_mm_mode == "none":
                summary["Unassigned_MultiMapping"] += 1
                return
            if nh_val == 1 and frag_mapq < min_mapping_quality:
                summary["Unassigned_LowQual"] += 1
                return

        merged_blocks = merge_stranded_blocks(raw_blocks)
        matched_genes, wrong_strand_only = resolve_blocks_to_genes(
            merged_blocks=merged_blocks,
            chrom_bins=chrom_bins,
            chrom_alias=chrom_alias,
            overlap_mode=overlap_mode,
            min_overlap=min_overlap,
            fraction_overlap=fraction_overlap,
            bin_size=bin_size,
        )

        if nh_val > 1 and eff_mm_mode in ("fractional", "em") and qname is not None:
            if matched_genes:
                multimap_genes[qname].update(matched_genes)
            else:
                multimap_genes.setdefault(qname, set())
            return

        if can_defer_nhless and qname is not None:
            if qname in multimap_genes:
                multimap_genes[qname].update(matched_genes)
            else:
                nhless_primaries[qname] = (matched_genes, wrong_strand_only, frag_mapq)
            return

        _assign_unique_genes(matched_genes, wrong_strand_only)

    with pysam.AlignmentFile(bam_file, "rb") as bam:
        for read in bam:
            if read.is_qcfail or read.is_duplicate or read.is_supplementary:
                summary["Unassigned_Secondary_Supplementary"] += 1
                continue

            if read.is_secondary:
                if eff_mm_mode == "none":
                    summary["Unassigned_Secondary_Supplementary"] += 1
                    continue
                if read.is_unmapped or not read.reference_name:
                    continue
                tx_strand = infer_expected_tx_strand(read, eff_stranded)
                sec_blocks = [(read.reference_name, tx_strand, s0, e0) for s0, e0 in read.get_blocks() if e0 > s0]
                if not sec_blocks:
                    continue
                sec_genes, _ = resolve_blocks_to_genes(
                    merged_blocks=merge_stranded_blocks(sec_blocks),
                    chrom_bins=chrom_bins,
                    chrom_alias=chrom_alias,
                    overlap_mode=overlap_mode,
                    min_overlap=min_overlap,
                    fraction_overlap=fraction_overlap,
                    bin_size=bin_size,
                )
                if eff_mm_mode == "all":
                    for gid in sec_genes:
                        counts[gid] += 1.0
                elif eff_mm_mode in ("fractional", "em") and read.query_name:
                    if sec_genes:
                        multimap_genes[read.query_name].update(sec_genes)
                    else:
                        multimap_genes.setdefault(read.query_name, set())
                continue

            if read.is_unmapped or not read.reference_name:
                if read.is_paired and not read.mate_is_unmapped:
                    continue
                summary["Unassigned_Unmapped"] += 1
                continue

            qname = read.query_name or ""
            has_nh = bool(read.has_tag("NH"))
            nh_val = int(read.get_tag("NH")) if has_nh else 1
            if nh_val <= 1 and eff_mm_mode in ("fractional", "em") and qname and qname in multimap_genes:
                nh_val = 2
            tx_strand = infer_expected_tx_strand(read, eff_stranded)
            r_blocks = [(read.reference_name, tx_strand, s0, e0) for s0, e0 in read.get_blocks() if e0 > s0]

            if not read.is_paired or read.mate_is_unmapped or not qname:
                _score_primary_fragment(
                    r_blocks,
                    nh_val,
                    int(read.mapping_quality),
                    qname=qname or None,
                    has_nh=has_nh,
                )
                continue

            prev_blocks = pending_mates.pop(qname, None)
            if prev_blocks is None:
                pending_mates[qname] = r_blocks
                pending_nh[qname] = nh_val
                pending_has_nh[qname] = has_nh
                pending_mapq[qname] = int(read.mapping_quality)
            else:
                mate_nh = max(nh_val, pending_nh.pop(qname, 1))
                mate_has_nh = bool(has_nh or pending_has_nh.pop(qname, False))
                if mate_nh <= 1 and eff_mm_mode in ("fractional", "em") and qname in multimap_genes:
                    mate_nh = 2
                mate_mapq = min(int(read.mapping_quality), pending_mapq.pop(qname, int(read.mapping_quality)))
                _score_primary_fragment(
                    prev_blocks + r_blocks,
                    mate_nh,
                    mate_mapq,
                    qname=qname,
                    has_nh=mate_has_nh,
                )

    for qname, leftover_blocks in pending_mates.items():
        leftover_nh = pending_nh.get(qname, 1)
        if leftover_nh <= 1 and eff_mm_mode in ("fractional", "em") and qname in multimap_genes:
            leftover_nh = 2
        _score_primary_fragment(
            leftover_blocks,
            leftover_nh,
            pending_mapq.get(qname, 0),
            qname=qname,
            has_nh=pending_has_nh.get(qname, False),
        )
    pending_mates.clear()
    pending_nh.clear()
    pending_has_nh.clear()
    pending_mapq.clear()

    if nhless_primaries:
        for qname, (p_genes, p_wrong_strand, p_mapq) in nhless_primaries.items():
            if qname in multimap_genes:
                multimap_genes[qname].update(p_genes)
            elif strict_mode and p_mapq < min_mapping_quality:
                summary["Unassigned_LowQual"] += 1
            else:
                _assign_unique_genes(p_genes, p_wrong_strand)
        nhless_primaries.clear()

    if eff_mm_mode in ("fractional", "em") and multimap_genes:
        for _qname, gset in multimap_genes.items():
            if not gset:
                summary["Unassigned_NoFeatures"] += 1
            elif len(gset) == 1:
                counts[next(iter(gset))] += 1.0
                summary["Assigned"] += 1
            elif eff_mm_mode == "fractional":
                share = 1.0 / len(gset)
                for gid in gset:
                    counts[gid] += share
                summary["Assigned"] += 1
            else:
                equiv_classes[tuple(sorted(gset))] += 1
                summary["Assigned"] += 1

    if eff_mm_mode == "em" and equiv_classes:
        int_counts = run_em_rescue(counts, equiv_classes, gene_lengths)
    else:
        int_counts = round_counts_preserving_total(counts)

    denom = sum(
        summary[k]
        for k in (
            "Assigned",
            "Unassigned_NoFeatures",
            "Unassigned_Ambiguity",
            "Unassigned_MultiMapping",
            "Unassigned_LowQual",
            "Unassigned_WrongStrand",
            "Unassigned_Unmapped",
        )
    )
    meta: Dict[str, Any] = {
        **summary,
        "Assigned_Pct": round(100.0 * summary["Assigned"] / denom, 2) if denom > 0 else 0.0,
        "Inferred_Strand": eff_stranded,
        "Sense_Fraction": round(sense_frac, 4),
        "Antisense_Fraction": round(anti_frac, 4),
        **contig_meta,
    }
    return int_counts, meta


def init_pyfeatcount_worker(
    gene_ids: List[str],
    gene_lengths: Dict[str, int],
    chrom_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    chrom_alias: Dict[str, str],
    overlap_mode: str,
    filter_strategy: str,
    stranded: str,
    min_mapping_quality: int,
    min_overlap: int,
    fraction_overlap: float,
    multi_mapping_mode: str,
) -> None:
    """Initialize shared 4,096 bp genomic bin state inside a ``ProcessPoolExecutor`` worker."""
    _PF_WORKER_STATE.clear()
    _PF_WORKER_STATE.update(
        {
            "gene_ids": gene_ids,
            "gene_lengths": gene_lengths,
            "chrom_bins": chrom_bins,
            "chrom_alias": chrom_alias,
            "overlap_mode": overlap_mode,
            "filter_strategy": filter_strategy,
            "stranded": stranded,
            "min_mapping_quality": min_mapping_quality,
            "min_overlap": min_overlap,
            "fraction_overlap": fraction_overlap,
            "multi_mapping_mode": multi_mapping_mode,
        }
    )


def quantify_sample_bam_worker(sample_id: str, bam_file: str) -> Tuple[str, Dict[str, int], Dict[str, Any]]:
    """Quantify a single sample BAM inside a ``ProcessPoolExecutor`` worker."""
    counts, summary_meta = quantify_bam_single_pass(
        bam_file=bam_file,
        gene_ids=_PF_WORKER_STATE["gene_ids"],
        gene_lengths=_PF_WORKER_STATE["gene_lengths"],
        chrom_bins=_PF_WORKER_STATE["chrom_bins"],
        chrom_alias=_PF_WORKER_STATE["chrom_alias"],
        overlap_mode=_PF_WORKER_STATE["overlap_mode"],
        filter_strategy=_PF_WORKER_STATE["filter_strategy"],
        stranded=_PF_WORKER_STATE["stranded"],
        min_mapping_quality=_PF_WORKER_STATE["min_mapping_quality"],
        min_overlap=_PF_WORKER_STATE["min_overlap"],
        fraction_overlap=_PF_WORKER_STATE["fraction_overlap"],
        multi_mapping_mode=_PF_WORKER_STATE["multi_mapping_mode"],
    )
    return sample_id, counts, summary_meta


__author__ = "Naveen Duhan"
