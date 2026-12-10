#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Annotation Parsing, Exon Union Merging, and 4,096 bp Genomic Bin Indexing for ``PyFeatCount``.

Parses GTF, Ensembl GFF3, NCBI RefSeq GFF3, StringTie merged GTFs, and ``.gz`` compressed
annotations into per-gene merged exonic intervals, effective gene lengths, and ``chr``-aware
4,096 bp sorted interval bins.

:Created: March 19, 2025
:Updated: October 29, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import defaultdict
import gzip
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Set, TextIO, Tuple

from ..base import QuantificationError
from .models import BIN_SIZE


def clean_gene_id_str(gene_id: str) -> str:
    """Strip common GFF3 prefixes (``gene:``, ``gene-``) from a stable gene identifier."""
    text = str(gene_id).strip()
    for prefix in ("gene:", "gene-"):
        if text.startswith(prefix):
            return text[len(prefix) :]
    return text


def parse_gff_gtf_attributes(attrs: str) -> Dict[str, str]:
    """Parse GFF3 ``key=value`` or GTF ``key "value"`` attributes from column 9."""
    attr_dict: Dict[str, str] = {}
    for raw_pair in attrs.split(";"):
        pair = raw_pair.strip()
        if not pair:
            continue
        eq_idx = pair.find("=")
        ws_match = re.search(r"\s", pair)
        ws_idx = ws_match.start() if ws_match else -1
        if eq_idx != -1 and (ws_idx == -1 or eq_idx < ws_idx):
            k, v = pair.split("=", 1)
            attr_dict[k.strip()] = v.strip().strip('"')
        elif ws_idx != -1:
            k, v = pair.split(None, 1)
            attr_dict[k.strip()] = v.strip().strip('"')
    return attr_dict


def open_annotation(path: Path) -> TextIO:
    """Open plain-text or ``.gz`` compressed GTF/GFF3 annotation files."""
    if path.suffix.lower() == ".gz":
        return gzip.open(path, "rt", encoding="utf-8", errors="replace")  # type: ignore[return-value]
    return open(path, "r", encoding="utf-8", errors="replace")


def merge_exons_1based(exons: List[Tuple[str, int, int, str]]) -> List[Tuple[str, int, int, str]]:
    """Merge overlapping or adjacent 1-based inclusive exons per chromosome and strand."""
    if not exons:
        return []
    sorted_exons = sorted(exons, key=lambda exon: (exon[0], exon[3], exon[1], exon[2]))
    merged: List[List[Any]] = []
    for chrom, start, end, strand in sorted_exons:
        if not merged:
            merged.append([chrom, start, end, strand])
            continue
        last = merged[-1]
        if chrom == last[0] and strand == last[3] and start <= last[2] + 1:
            last[2] = max(last[2], end)
        else:
            merged.append([chrom, start, end, strand])
    return [(m[0], int(m[1]), int(m[2]), m[3]) for m in merged]


def build_chrom_bin_index(
    gene_exons_0based: Dict[str, List[Tuple[str, int, int, str]]],
    bin_size: int = BIN_SIZE,
) -> Tuple[Dict[str, Dict[int, List[Tuple[int, int, str, str]]]], Dict[str, str]]:
    """
    Build a ``4,096 bp`` genomic bin index and ``chr``-prefix alias table over 0-based half-open exons.

    Returns:
        Tuple ``(chrom_bins, chrom_alias)`` where ``chrom_bins[chrom][bin_id]`` is sorted by ``start0``
        of ``(start0, end0, strand, gene_id)``.
    """
    raw_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = defaultdict(lambda: defaultdict(list))
    canonical_chroms: Set[str] = set()

    for gene_id, intervals in gene_exons_0based.items():
        for chrom, start0, end0, strand in intervals:
            if end0 <= start0:
                continue
            canonical_chroms.add(chrom)
            first_bin = start0 // bin_size
            last_bin = (end0 - 1) // bin_size
            entry = (start0, end0, strand, gene_id)
            for b_idx in range(first_bin, last_bin + 1):
                raw_bins[chrom][b_idx].append(entry)

    chrom_bins: Dict[str, Dict[int, List[Tuple[int, int, str, str]]]] = {}
    for chrom, by_bin in raw_bins.items():
        chrom_bins[chrom] = {b_idx: sorted(entries, key=lambda item: (item[0], item[1])) for b_idx, entries in by_bin.items()}

    chrom_alias: Dict[str, str] = {}
    for chrom in canonical_chroms:
        chrom_alias[chrom] = chrom
        if chrom.startswith("chr"):
            short = chrom[3:]
            if short not in canonical_chroms:
                chrom_alias[short] = chrom
        else:
            prefixed = f"chr{chrom}"
            if prefixed not in canonical_chroms:
                chrom_alias[prefixed] = chrom
        if chrom == "MT" and "chrM" not in canonical_chroms:
            chrom_alias["chrM"] = "MT"
        elif chrom == "chrM" and "MT" not in canonical_chroms:
            chrom_alias["MT"] = "chrM"

    return chrom_bins, chrom_alias


def parse_annotation_features(
    annotation_file: str,
    feature_type: str = "exon",
    logger: Optional[Any] = None,
) -> Tuple[
    Dict[str, Dict[str, Any]],
    Dict[str, Dict[str, Any]],
    Dict[str, List[str]],
    Dict[str, List[Tuple[str, int, int, str]]],
    int,
]:
    """
    Parse GTF/GFF3/StringTie/RefSeq annotations (including ``.gz``) into gene and exon structures.

    Returns:
        Tuple ``(genes, transcripts, gene_to_transcripts, transcript_to_exons, interval_count)``.
    """
    annotation_path = Path(annotation_file)
    if not annotation_path.exists():
        raise QuantificationError(f"Annotation file not found: {annotation_file}")

    genes: Dict[str, Dict[str, Any]] = {}
    transcripts: Dict[str, Dict[str, Any]] = {}
    gene_to_transcripts: Dict[str, List[str]] = defaultdict(list)
    transcript_to_exons: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)

    gene_feature_types = {
        "gene",
        "pseudogene",
        "ncrna_gene",
        "mirna_gene",
        "rrna_gene",
        "trna_gene",
        "snorna_gene",
        "snrna_gene",
        "transposable_element_gene",
    }
    parent_map: Dict[str, List[str]] = {}
    gene_spans: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)
    cds_records: List[Tuple[str, int, int, str, Dict[str, str]]] = []
    raw_exons: List[Tuple[str, int, int, str, Dict[str, str]]] = []
    target_feature = feature_type.lower()

    with open_annotation(annotation_path) as handle:
        for line_num, line in enumerate(handle, 1):
            if not line or line.startswith("#"):
                continue
            stripped = line.strip()
            if not stripped:
                continue
            fields = stripped.split("\t")
            if len(fields) < 9:
                continue

            try:
                chrom, _source, feature, start_s, end_s, _score, strand, _phase, attrs = fields[:9]
                start = int(start_s)
                end = int(end_s)
                if end < start:
                    start, end = end, start
            except ValueError:
                if logger is not None:
                    logger.warning("Skipping malformed coordinates on line %d of %s", line_num, annotation_path)
                continue

            feat_low = feature.lower()
            attr_dict = parse_gff_gtf_attributes(attrs)
            feat_id = attr_dict.get("ID", "")
            raw_parents = [p.strip() for p in attr_dict.get("Parent", "").split(",") if p.strip()]
            if feat_id and raw_parents:
                parent_map[feat_id] = raw_parents

            if feat_low in gene_feature_types:
                gid = attr_dict.get("ID") or attr_dict.get("gene_id") or attr_dict.get("Name") or ""
                if gid:
                    genes.setdefault(
                        gid,
                        {
                            "chrom": chrom,
                            "strand": strand,
                            "transcripts": [],
                            "name": attr_dict.get("Name") or attr_dict.get("gene_name") or gid,
                        },
                    )
                    gene_spans[gid].append((chrom, start, end, strand))
            elif feat_id and (raw_parents or "transcript_id" in attr_dict or "gene_id" in attr_dict):
                if feat_low not in ("exon", "cds", "five_prime_utr", "three_prime_utr", "intron"):
                    tx_id = feat_id or attr_dict.get("transcript_id", "")
                    parent_gene = raw_parents[0] if raw_parents else attr_dict.get("gene_id", "")
                    if tx_id:
                        transcripts.setdefault(
                            tx_id,
                            {
                                "gene": parent_gene,
                                "chrom": chrom,
                                "strand": strand,
                                "exons": [],
                            },
                        )

            if feat_low == target_feature:
                raw_exons.append((chrom, start, end, strand, attr_dict))
            elif feat_low == "cds":
                cds_records.append((chrom, start, end, strand, attr_dict))

    def _resolve_root_genes(attr_dict: Dict[str, str]) -> List[Tuple[str, str]]:
        """
        Resolve ``[(gene_id, transcript_id), ...]`` for an exon/CDS attribute dictionary.

        Prioritizes explicit GFF3 ``Parent`` hierarchy traversal so RefSeq-style GFF3 exons
        carrying both ``Parent=rna-...`` and a ``gene=SYMBOL`` tag resolve to the root gene
        ``ID`` rather than creating a disconnected symbol-keyed gene entry.
        """
        explicit_tx = attr_dict.get("transcript_id") or ""
        parents = [p.strip() for p in attr_dict.get("Parent", "").split(",") if p.strip()]

        if not parents:
            explicit_gene = attr_dict.get("gene_id") or attr_dict.get("gene") or ""
            if explicit_gene:
                tx = explicit_tx or f"{explicit_gene}.tx1"
                return [(explicit_gene, tx)]
            if explicit_tx:
                parents = [explicit_tx]

        resolved: List[Tuple[str, str]] = []
        for p_id in parents:
            if p_id in genes:
                resolved.append((p_id, explicit_tx or f"{p_id}.tx1"))
                continue
            cur = p_id
            visited: Set[str] = set()
            root_gene: Optional[str] = None
            while cur and cur not in visited:
                visited.add(cur)
                if cur in genes:
                    root_gene = cur
                    break
                tx_entry = transcripts.get(cur)
                if tx_entry and tx_entry.get("gene"):
                    cand = tx_entry["gene"]
                    if cand in genes or cand not in parent_map:
                        root_gene = cand
                        break
                    cur = cand
                    continue
                ancestors = parent_map.get(cur, [])
                cur = ancestors[0] if ancestors else ""

            if not root_gene:
                explicit_gene_id = attr_dict.get("gene_id") or ""
                if explicit_gene_id:
                    resolved_gene = explicit_gene_id
                else:
                    m = re.match(r"^(.+?)(?:\.\d+|-[RT][A-Z0-9]+|_T\d+)$", p_id)
                    resolved_gene = str(m.group(1)) if (m and m.group(1)) else p_id
            else:
                resolved_gene = root_gene
            resolved.append((resolved_gene, p_id))
        return resolved

    records_to_use = raw_exons if raw_exons else cds_records
    interval_count = 0
    gene_direct_exons: Dict[str, List[Tuple[str, int, int, str]]] = defaultdict(list)

    for chrom, start, end, strand, attr_dict in records_to_use:
        pairs = _resolve_root_genes(attr_dict)
        if not pairs:
            direct_id = attr_dict.get("ID", "")
            if direct_id:
                pairs = [(direct_id, f"{direct_id}.tx1")]
        for gid, tid in pairs:
            if not gid:
                continue
            genes.setdefault(
                gid,
                {
                    "chrom": chrom,
                    "strand": strand,
                    "transcripts": [],
                    "name": attr_dict.get("gene_name") or attr_dict.get("Name") or gid,
                },
            )
            transcripts.setdefault(
                tid,
                {
                    "gene": gid,
                    "chrom": chrom,
                    "strand": strand,
                    "exons": [],
                },
            )
            if tid not in gene_to_transcripts[gid]:
                gene_to_transcripts[gid].append(tid)
            exon_tuple = (chrom, start, end, strand)
            transcripts[tid]["exons"].append(exon_tuple)
            transcript_to_exons[tid].append(exon_tuple)
            gene_direct_exons[gid].append(exon_tuple)
            interval_count += 1

    for gid, spans in gene_spans.items():
        if gid not in gene_direct_exons and spans:
            fallback_tid = f"{gid}.gene_span"
            transcripts.setdefault(
                fallback_tid,
                {
                    "gene": gid,
                    "chrom": spans[0][0],
                    "strand": spans[0][3],
                    "exons": list(spans),
                },
            )
            gene_to_transcripts[gid].append(fallback_tid)
            transcript_to_exons[fallback_tid].extend(spans)
            interval_count += len(spans)

    return genes, transcripts, gene_to_transcripts, transcript_to_exons, interval_count


__author__ = "Naveen Duhan"
