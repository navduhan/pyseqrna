#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Annotation Loader and 4,096 bp Sorted Genomic Bin Lookup.

Parses GTF, GFF3, and ``.gz`` annotations into merged exonic union intervals per gene
(with gene-span fallback) and performs CIGAR-aware, strand-aware genomic bin overlap
queries for BAM alignment records.

:Created: April 11, 2025
:Updated: November 10, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import defaultdict
import gzip
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Tuple

from .exceptions import PyMMGError

TRANSCRIPT_TYPES = {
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
    "unconfirmed_transcript",
    "V_gene_segment",
    "C_gene_segment",
    "D_gene_segment",
    "J_gene_segment",
    "scRNA",
    "vault_RNA",
    "Y_RNA",
}
GENE_TYPES = {
    "gene",
    "ncRNA_gene",
    "pseudogene",
    "transposable_element_gene",
    "miRNA_gene",
    "rRNA_gene",
    "tRNA_gene",
    "snoRNA_gene",
    "snRNA_gene",
}
_GENE_TYPES_LOWER = {g.lower() for g in GENE_TYPES}
_SUBEXON_TYPES_LOWER = {
    "exon",
    "cds",
    "five_prime_utr",
    "three_prime_utr",
    "intron",
    "start_codon",
    "stop_codon",
}


def extract_attribute(attributes: str, keys: List[str]) -> Optional[str]:
    """Extract the first matching GFF3 (``key=value``) or GTF (``key "value"``) attribute."""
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


def clean_mmg_gene_id(gene_id: str) -> str:
    """Strip common GFF3/GTF ontology prefixes while preserving internal hyphens (e.g. ``HLA-A``)."""
    cleaned = str(gene_id).strip()
    for prefix in ("gene:", "gene-", "GeneID:", "transcript:", "rna:", "rna-"):
        if cleaned.startswith(prefix):
            cleaned = cleaned[len(prefix) :]
    return cleaned


def load_mmg_gene_intervals(
    gff_file: str | Path,
    feature: str = "exon",
    bin_size: int = 4096,
    logger: Optional[Any] = None,
) -> Tuple[
    Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    Dict[str, Tuple[str, int, int, str]],
    Dict[str, List[Tuple[str, int, int, str]]],
]:
    """
    Load gene loci and merged exonic intervals from GTF/GFF3/``.gz`` into sorted genomic bins.

    Returns ``(gene_bins, gene_loci, gene_exons)``.
    """
    gff_path = Path(gff_file)
    if not gff_path.exists():
        raise PyMMGError(f"Annotation file not found: {gff_file}")

    if logger is not None:
        logger.info("Loading PyMMG annotation intervals (mode=%s) from: %s", feature, gff_file)

    transcript_to_gene: Dict[str, str] = {}
    parent_map: Dict[str, List[str]] = {}
    raw_exons_by_tx: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    raw_exons_by_gene: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    gene_loci: Dict[str, Tuple[str, int, int, str]] = {}
    custom_feature_intervals: List[Tuple[str, int, int, str, str]] = []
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
                ftype_low = ftype.lower()
                try:
                    s1 = int(fields[3])
                    e1 = int(fields[4])
                except ValueError:
                    continue
                if e1 < s1:
                    s1, e1 = e1, s1
                start0 = max(0, s1 - 1)
                end0 = e1
                strand = fields[6]
                attrs = fields[8]
                if end0 <= start0:
                    continue

                raw_feat_id = extract_attribute(attrs, ["ID"])
                raw_parent_attr = extract_attribute(attrs, ["Parent"])
                if raw_feat_id and raw_parent_attr:
                    parents_list = [p.strip() for p in raw_parent_attr.split(",") if p.strip()]
                    if parents_list:
                        parent_map[raw_feat_id.strip()] = parents_list
                        parent_map[clean_mmg_gene_id(raw_feat_id)] = [clean_mmg_gene_id(p) for p in parents_list]

                if ftype_low in _GENE_TYPES_LOWER:
                    gid = extract_attribute(attrs, ["gene_id", "ID", "Name", "gene_name"])
                    if gid:
                        gid = clean_mmg_gene_id(gid)
                        if gid in gene_loci:
                            prev_c, prev_s, prev_e, prev_st = gene_loci[gid]
                            gene_loci[gid] = (prev_c, min(prev_s, start0), max(prev_e, end0), prev_st)
                        else:
                            gene_loci[gid] = (chrom, start0, end0, strand)
                elif ftype in TRANSCRIPT_TYPES or ftype_low not in _SUBEXON_TYPES_LOWER:
                    tid = extract_attribute(attrs, ["transcript_id", "ID"])
                    parent_gid = extract_attribute(attrs, ["gene_id", "Parent", "gene"])
                    if tid and parent_gid:
                        first_parent = parent_gid.split(",")[0].strip()
                        clean_gid = clean_mmg_gene_id(first_parent)
                        for raw_t in tid.split(","):
                            raw_t_s = raw_t.strip()
                            if raw_t_s:
                                transcript_to_gene[raw_t_s] = first_parent
                                transcript_to_gene[clean_mmg_gene_id(raw_t_s)] = clean_gid
                if ftype_low == "exon":
                    direct_gid = extract_attribute(attrs, ["gene_id"])
                    parent_ref = extract_attribute(attrs, ["Parent", "transcript_id"])
                    if direct_gid:
                        raw_exons_by_gene[clean_mmg_gene_id(direct_gid)].append((chrom, start0, end0, strand))
                    elif parent_ref:
                        for parent_token in parent_ref.split(","):
                            raw_exons_by_tx[parent_token.strip()].append((chrom, start0, end0, strand))

                if ftype == feature and feature not in {"exon", "exons", "auto", "gene"}:
                    cid = extract_attribute(attrs, ["gene_id", "ID", "Name", "Parent"])
                    if cid:
                        custom_feature_intervals.append((chrom, start0, end0, clean_mmg_gene_id(cid), strand))

        def _resolve_tx_to_root_gene(tx_key: str) -> str:
            """Walk GFF3/GTF transcript-to-parent chains up to the root gene identifier."""
            cur = tx_key.strip()
            visited: set[str] = set()
            last_clean = clean_mmg_gene_id(cur)
            while cur and cur not in visited:
                visited.add(cur)
                clean_cur = clean_mmg_gene_id(cur)
                if clean_cur:
                    last_clean = clean_cur
                if clean_cur in gene_loci:
                    return clean_cur
                nxt = transcript_to_gene.get(cur) or transcript_to_gene.get(clean_cur)
                if not nxt:
                    anc = parent_map.get(cur) or parent_map.get(clean_cur)
                    nxt = anc[0] if anc else None
                if not nxt:
                    break
                cur = nxt
            if last_clean in gene_loci:
                return last_clean
            return last_clean.rsplit(".", 1)[0] if ("." in last_clean and cur == tx_key.strip()) else last_clean

        for tx_key, exon_list in raw_exons_by_tx.items():
            mapped_gene = _resolve_tx_to_root_gene(tx_key)
            for chrom, s0, e0, strand in exon_list:
                raw_exons_by_gene[mapped_gene].append((chrom, s0, e0, strand))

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

        raw_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = defaultdict(lambda: defaultdict(list))
        interval_count = 0

        def _bin_interval(chrom: str, s0: int, e0: int, gid: str, strand: str) -> None:
            """Insert one 0-based half-open interval into all overlapping genomic bins."""
            nonlocal interval_count
            iv = (s0, e0, gid, strand)
            s_bin = s0 // bin_size
            e_bin = max(s_bin, (e0 - 1) // bin_size)
            for b_idx in range(s_bin, e_bin + 1):
                raw_bins[chrom][b_idx].append(iv)
            interval_count += 1

        if feature in {"exon", "exons", "auto"}:
            for gid in sorted(set(gene_loci.keys()) | set(merged_exons_by_gene.keys())):
                exons = merged_exons_by_gene.get(gid)
                if exons:
                    for chrom, s0, e0, strand in exons:
                        _bin_interval(chrom, s0, e0, gid, strand)
                elif gid in gene_loci:
                    chrom, s0, e0, strand = gene_loci[gid]
                    _bin_interval(chrom, s0, e0, gid, strand)
        elif feature == "gene":
            for gid, (chrom, s0, e0, strand) in sorted(gene_loci.items()):
                _bin_interval(chrom, s0, e0, gid, strand)
        else:
            for chrom, s0, e0, gid, strand in custom_feature_intervals:
                _bin_interval(chrom, s0, e0, gid, strand)

        sorted_bins = {
            chrom: {b_idx: sorted(ivs, key=lambda iv: (iv[0], iv[1])) for b_idx, ivs in bins.items()}
            for chrom, bins in raw_bins.items()
        }
        if logger is not None:
            logger.info(
                "Loaded %d %s interval(s) across %d gene(s) and %d contig(s)",
                interval_count,
                feature,
                len(gene_loci) or len(merged_exons_by_gene),
                len(sorted_bins),
            )
        return sorted_bins, gene_loci, merged_exons_by_gene
    except Exception as exc:
        raise PyMMGError(f"Failed to load annotation intervals: {exc}") from exc


def read_reference_blocks_standalone(read: Any) -> List[Tuple[int, int]]:
    """Extract aligned 0-based half-open reference coordinate blocks for a BAM read."""
    try:
        blocks = read.get_blocks()
    except Exception:
        blocks = []
    if blocks:
        return blocks
    if read.reference_start is None or read.reference_end is None:
        return []
    return [(read.reference_start, read.reference_end)]


def read_matches_strand(read: Any, feature_strand: str, stranded: str) -> bool:
    """Evaluate strand compatibility between a BAM alignment and ``feature_strand``."""
    if stranded == "no" or feature_strand not in {"+", "-"}:
        return True
    is_rev = bool(read.is_reverse)
    is_read2 = bool(getattr(read, "is_paired", False) and getattr(read, "is_read2", False))
    if stranded == "yes":
        inferred = ("+" if is_rev else "-") if is_read2 else ("-" if is_rev else "+")
    elif stranded == "reverse":
        inferred = ("-" if is_rev else "+") if is_read2 else ("+" if is_rev else "-")
    else:
        return True
    return inferred == feature_strand


def genes_overlapping_read_binned(
    read: Any,
    gene_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]],
    bin_size: int,
    min_overlap: int,
    fraction_overlap: float,
    stranded: str = "no",
) -> Dict[str, int]:
    """Identify genes overlapped by an aligned read using sorted 4,096 bp genomic bins."""
    ref_name = getattr(read, "reference_name", None)
    if not ref_name:
        return {}
    if ref_name not in gene_bins:
        alt = ref_name[3:] if ref_name.startswith("chr") else f"chr{ref_name}"
        if alt in gene_bins:
            ref_name = alt
        elif ref_name == "chrM" and "MT" in gene_bins:
            ref_name = "MT"
        elif ref_name == "MT" and "chrM" in gene_bins:
            ref_name = "chrM"
        else:
            return {}
    read_blocks = read_reference_blocks_standalone(read)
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

    chrom_bins = gene_bins[ref_name]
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
                if stranded != "no" and not read_matches_strand(read, gene_strand, stranded):
                    continue
                ov = min(read_end, gene_end) - max(read_start, gene_start)
                if ov > 0:
                    genes[gene_id] = genes.get(gene_id, 0) + ov
            min_req = max(min_overlap, fraction_overlap * read_aligned_length)
            return {gid: ov for gid, ov in genes.items() if ov >= min_req}
        touched_bins = list(range(start_bin, end_bin + 1))
    else:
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
            if stranded != "no" and not read_matches_strand(read, gene_strand, stranded):
                continue

            overlap = 0
            for block_start, block_end in read_blocks:
                if block_end > gene_start and block_start < gene_end:
                    overlap += min(block_end, gene_end) - max(block_start, gene_start)
            if overlap > 0:
                genes[gene_id] = genes.get(gene_id, 0) + overlap

    min_req = max(min_overlap, fraction_overlap * read_aligned_length)
    return {gid: ov for gid, ov in genes.items() if ov >= min_req}


__author__ = "Naveen Duhan"
