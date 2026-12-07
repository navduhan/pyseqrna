#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl GFF3/GTF Header Inspector and Single-Pass Structural Feature Parser

This module inspects ``#!`` assembly/genebuild header directives in Ensembl GFF3/GTF
files and performs single-pass structural extraction of gene biotypes, coordinates,
isoform counts, canonical transcripts, and merged union exon lengths.

Features:
    - Fast ``#!genome-build-accession``, ``#!genome-version``, and ``#!genebuild-last-updated``
      directive detection from plain or compressed GFF3/GTF files
    - Single-pass gene, transcript, and exon parser computing exact merged union exon lengths
    - URL-unquoted description cleaning stripping trailing ``[Source:...]`` tags

Configuration:
    Configured via GFF3/GTF file paths passed to ``inspect_gff_genome_headers`` and
    ``parse_gff_gene_features``.

Dependencies:
    - pandas
    - Internal modules: ``pyseqrna.modules.annotation.core``,
      ``pyseqrna.modules.annotation.ensembl.catalog``

Classes / Functions / Exceptions:
    - inspect_gff_genome_headers: Read ``#!`` assembly/version metadata from GFF3/GTF headers.
    - parse_gff_gene_features: Extract gene biotypes, coordinates, isoforms, and union exon lengths.

:Created: April 4, 2026
:Updated: September 26, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple
from urllib.parse import unquote

import pandas as pd

from ..core import normalize_gene_id
from .catalog import EnsemblFTPError

_DESC_SOURCE_STRIP_RE = re.compile(r"\s*\[Source:[^\]]*\]\s*$")


def _clean_description(raw_desc: str) -> str:
    """URL-unquote a raw GFF/xref description string and strip trailing ``[Source:...]`` tags."""
    if not raw_desc:
        return ""
    txt = unquote(str(raw_desc)).strip()
    txt = _DESC_SOURCE_STRIP_RE.sub("", txt).strip()
    return txt


def inspect_gff_genome_headers(gff_path: Optional[str | Path]) -> Dict[str, str]:
    """
    Inspect the ``#!`` header directives of an Ensembl GFF3/GTF file to detect
    ``genome-build-accession`` (e.g. ``GCA_000001735.1``), ``genome-version`` (``TAIR10``),
    and ``genebuild-last-updated`` (``2010-09`` -> ``2010_09``).
    """
    info: Dict[str, str] = {}
    if not gff_path:
        return info
    path = Path(gff_path)
    if not path.exists() or not path.is_file():
        return info

    opener = gzip.open if path.name.endswith((".gz", ".bgz")) else open
    try:
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            for idx, line in enumerate(fh):
                if idx > 300:
                    break
                if line.startswith("#!"):
                    body = line[2:].strip()
                    parts = body.split(None, 1)
                    if len(parts) == 2:
                        key, val = parts[0].strip().lower(), parts[1].strip()
                        if key == "genome-build-accession":
                            info["assembly_accession"] = val
                        elif key == "genome-version":
                            info["assembly_name"] = val
                        elif key == "genebuild-last-updated":
                            info["version"] = val.replace("-", "_")
                elif not line.startswith("#") and line.strip():
                    break
    except Exception:
        return info
    return info


def _parse_attr_dict(attr_field: str) -> Dict[str, str]:
    """Parse semicolon-delimited GFF3 ``key=value`` or GTF ``key "value"`` attributes."""
    attrs: Dict[str, str] = {}
    for item in attr_field.strip().strip(";").split(";"):
        item = item.strip()
        if not item:
            continue
        if "=" in item:
            k, v = item.split("=", 1)
            attrs[k.strip()] = v.strip().strip('"')
        elif " " in item:
            k, v = item.split(" ", 1)
            attrs[k.strip()] = v.strip().strip('"')
    return attrs


def _merge_intervals_length(intervals: List[Tuple[int, int]]) -> int:
    """Compute the total 1-based inclusive union length of overlapping or adjacent intervals."""
    if not intervals:
        return 0
    sorted_iv = sorted(intervals, key=lambda x: x[0])
    cur_s, cur_e = sorted_iv[0]
    total = 0
    for s, e in sorted_iv[1:]:
        if s <= cur_e + 1:
            if e > cur_e:
                cur_e = e
        else:
            total += max(0, cur_e - cur_s + 1)
            cur_s, cur_e = s, e
    total += max(0, cur_e - cur_s + 1)
    return total


def parse_gff_gene_features(gff_path: str | Path) -> pd.DataFrame:
    """
    Stream a GFF3 or GTF file (plain or ``.gz``) in a single pass and return rich
    gene-level structural and biotype metadata:

    Columns:
        ``Gene``, ``GFF_Name``, ``GFF_Description``, ``Biotype``, ``Chromosome``,
        ``Start``, ``End``, ``Strand``, ``Locus``, ``Gene_Span_bp``,
        ``Exon_Length_bp``, ``Isoform_Count``, ``Canonical_Transcript``,
        ``Exon_Count``, ``Entrez_From_GFF``
    """
    path = Path(gff_path)
    if not path.exists():
        raise EnsemblFTPError(f"GFF/GTF file not found: {path}")

    gene_records: Dict[str, Dict[str, Any]] = {}
    tx_to_gene: Dict[str, str] = {}
    gene_transcripts: Dict[str, Set[str]] = defaultdict(set)
    gene_exon_intervals: Dict[str, Dict[str, List[Tuple[int, int]]]] = defaultdict(lambda: defaultdict(list))
    gene_exon_count: Dict[str, int] = defaultdict(int)
    gene_canonical_tx: Dict[str, str] = {}

    gene_feature_types = {
        "gene",
        "ncrna_gene",
        "pseudogene",
        "transposable_element_gene",
        "mirna_gene",
        "trna_gene",
        "rrna_gene",
        "snorna_gene",
        "snrna_gene",
    }
    tx_feature_types = {
        "mrna",
        "transcript",
        "lnc_rna",
        "mirna",
        "trna",
        "rrna",
        "snorna",
        "snrna",
        "ncrna",
        "pseudogenic_transcript",
        "primary_transcript",
    }

    opener = gzip.open if path.name.endswith((".gz", ".bgz")) else open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            cols = line.rstrip("\r\n").split("\t")
            if len(cols) < 9:
                continue

            seqid, _, ftype_raw, start_s, end_s, _, strand, _, attr_s = cols[:9]
            ftype = ftype_raw.lower()
            try:
                start_i = int(start_s)
                end_i = int(end_s)
            except ValueError:
                continue
            if end_i < start_i:
                start_i, end_i = end_i, start_i

            attrs = _parse_attr_dict(attr_s)

            if ftype in gene_feature_types:
                raw_gid = attrs.get("gene_id") or attrs.get("ID") or attrs.get("Name") or ""
                gid = normalize_gene_id(raw_gid, strip_version=False)
                if not gid:
                    continue
                biotype = (
                    attrs.get("biotype")
                    or attrs.get("gene_biotype")
                    or attrs.get("gene_type")
                    or ("protein_coding" if ftype == "gene" else ftype_raw)
                )
                entrez_val = ""
                dbxref = attrs.get("Dbxref") or attrs.get("db_xref") or ""
                if "GeneID:" in dbxref:
                    m = re.search(r"GeneID:(\d+)", dbxref)
                    if m:
                        entrez_val = m.group(1)
                desc_raw = attrs.get("description") or attrs.get("Note") or ""
                if not entrez_val and "Acc:" in unquote(desc_raw):
                    m_acc = re.search(r"Entrezgene[^\]]*Acc:(\d+)", unquote(desc_raw))
                    if m_acc:
                        entrez_val = m_acc.group(1)

                gene_records[gid] = {
                    "Gene": gid,
                    "GFF_Name": attrs.get("Name") or attrs.get("gene_name") or "",
                    "GFF_Description": _clean_description(desc_raw),
                    "Biotype": biotype,
                    "Chromosome": seqid,
                    "Start": start_i,
                    "End": end_i,
                    "Strand": strand,
                    "Entrez_From_GFF": entrez_val,
                }

            elif ftype in tx_feature_types:
                raw_tid = attrs.get("transcript_id") or attrs.get("ID") or ""
                tid = re.sub(r"^(transcript|rna|mrna):", "", raw_tid, flags=re.IGNORECASE).strip()
                parent_raw = attrs.get("Parent") or attrs.get("gene_id") or ""
                gid = normalize_gene_id(parent_raw.split(",")[0], strip_version=False)
                if gid and tid:
                    tx_to_gene[tid] = gid
                    tx_to_gene[tid.upper()] = gid
                    gene_transcripts[gid].add(tid)
                    tag_val = attrs.get("tag", "")
                    if "Ensembl_canonical" in tag_val or gid not in gene_canonical_tx:
                        gene_canonical_tx[gid] = tid
                    if gid not in gene_records:
                        biotype = (
                            attrs.get("biotype")
                            or attrs.get("gene_biotype")
                            or attrs.get("transcript_biotype")
                            or ftype_raw
                        )
                        gene_records[gid] = {
                            "Gene": gid,
                            "GFF_Name": attrs.get("gene_name") or "",
                            "GFF_Description": _clean_description(attrs.get("description", "")),
                            "Biotype": biotype,
                            "Chromosome": seqid,
                            "Start": start_i,
                            "End": end_i,
                            "Strand": strand,
                            "Entrez_From_GFF": "",
                        }
                    else:
                        rec = gene_records[gid]
                        if rec["Chromosome"] == seqid:
                            rec["Start"] = min(rec["Start"], start_i)
                            rec["End"] = max(rec["End"], end_i)
                        if rec["Biotype"] in {"gene", "ncRNA_gene"} and attrs.get("biotype"):
                            rec["Biotype"] = attrs["biotype"]

            elif ftype == "exon":
                gid = ""
                if "gene_id" in attrs:
                    gid = normalize_gene_id(attrs["gene_id"], strip_version=False)
                elif "Parent" in attrs:
                    first_parent = re.sub(
                        r"^(transcript|rna|mrna):",
                        "",
                        attrs["Parent"].split(",")[0].strip(),
                        flags=re.IGNORECASE,
                    )
                    gid = (
                        tx_to_gene.get(first_parent)
                        or tx_to_gene.get(first_parent.upper())
                        or normalize_gene_id(first_parent, strip_version=True)
                    )

                if gid:
                    gene_exon_intervals[gid][seqid].append((start_i, end_i))
                    gene_exon_count[gid] += 1
                    if gid not in gene_records:
                        gene_records[gid] = {
                            "Gene": gid,
                            "GFF_Name": attrs.get("gene_name") or "",
                            "GFF_Description": "",
                            "Biotype": attrs.get("gene_biotype") or attrs.get("gene_type") or "protein_coding",
                            "Chromosome": seqid,
                            "Start": start_i,
                            "End": end_i,
                            "Strand": strand,
                            "Entrez_From_GFF": "",
                        }
                    else:
                        rec = gene_records[gid]
                        if rec["Chromosome"] == seqid:
                            rec["Start"] = min(rec["Start"], start_i)
                            rec["End"] = max(rec["End"], end_i)

    rows = []
    for gid, rec in gene_records.items():
        span = max(1, int(rec["End"]) - int(rec["Start"]) + 1)
        exon_len = sum(_merge_intervals_length(ivs) for ivs in gene_exon_intervals.get(gid, {}).values())
        if exon_len <= 0:
            exon_len = span
        isoforms = len(gene_transcripts.get(gid, ())) or 1
        rows.append(
            {
                "Gene": gid,
                "GFF_Name": rec["GFF_Name"],
                "GFF_Description": rec["GFF_Description"],
                "Biotype": rec["Biotype"],
                "Chromosome": rec["Chromosome"],
                "Start": rec["Start"],
                "End": rec["End"],
                "Strand": rec["Strand"],
                "Locus": f"{rec['Chromosome']}:{rec['Start']}-{rec['End']}({rec['Strand']})",
                "Gene_Span_bp": span,
                "Exon_Length_bp": exon_len,
                "Isoform_Count": isoforms,
                "Canonical_Transcript": gene_canonical_tx.get(gid, ""),
                "Exon_Count": gene_exon_count.get(gid, 0),
                "Entrez_From_GFF": rec["Entrez_From_GFF"],
            }
        )

    cols_order = [
        "Gene",
        "GFF_Name",
        "GFF_Description",
        "Biotype",
        "Chromosome",
        "Start",
        "End",
        "Strand",
        "Locus",
        "Gene_Span_bp",
        "Exon_Length_bp",
        "Isoform_Count",
        "Canonical_Transcript",
        "Exon_Count",
        "Entrez_From_GFF",
    ]
    return pd.DataFrame(rows, columns=cols_order)


__author__ = "Naveen Duhan"

__all__ = [
    "_DESC_SOURCE_STRIP_RE",
    "_clean_description",
    "inspect_gff_genome_headers",
    "_parse_attr_dict",
    "_merge_intervals_length",
    "parse_gff_gene_features",
]
