#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl FTP (``ensemblorganisms``) Xref and Rich GFF/GTF Annotation Provider

This module replaces the discontinued Ensembl BioMart service with official Ensembl FTP
``xref.tsv.gz`` and GFF3/GTF annotations across plants, vertebrates, fungi, protists,
and metazoa, providing assembly/version resolution, local disk caching, and single-pass
cross-reference extraction.

Features:
    - Four-tier assembly and geneset version resolution (explicit ``--xref-file``, automatic
      GFF3/GTF ``#!`` header matching, explicit ``--ensembl-assembly`` / ``--ensembl-version``,
      interactive ``ask`` prompt, or canonical reference default)
    - Bundled compact catalog (``ensembl_organisms_catalog.json``) for instant species resolution
      plus dynamic ``species.json`` caching for 17,000+ Ensembl organisms
    - Single-pass streaming parser for ``xref.tsv.gz`` extracting gene symbols, synonyms,
      descriptions, Entrez GeneIDs, UniProt Swiss-Prot/TrEMBL, RefSeq, PDB, miRBase, RNAcentral,
      BioGRID, MEROPS, ChEMBL, Expression Atlas, GO + evidence codes, Reactome, InterPro, and PO
    - Automatic ``go-basic.obo`` retrieval and caching for ``BP``/``MF``/``CC`` namespaces
    - Single-pass GFF3/GTF parser for ``Biotype``, genomic coordinates, isoform counts, and
      merged union exon lengths alongside DEG biotype distribution summaries and plots

Configuration:
    Configured via ``EnsemblFTPResolver`` and ``load_ensembl_xref_bundle`` arguments
    (``species``, ``organism_type``, ``taxid``, ``ensembl_assembly``, ``ensembl_version``,
    ``xref_file``, ``gff_path``, ``cache_dir``, and ``use_cache``).

Dependencies:
    - pandas
    - matplotlib
    - requests (via ``enrichment_base``)
    - Internal modules: ``pyseqrna.utils.supported_species``, ``pyseqrna.modules.annotation.enrichment_base``

Classes / Functions / Exceptions:
    - EnsemblFTPError: Custom exception for Ensembl FTP resolution, download, or parsing errors.
    - EnsemblReleaseSpec: Resolved Ensembl FTP geneset release metadata container.
    - EnsemblXrefBundle: Parsed functional and cross-reference datasets from ``xref.tsv.gz``.
    - EnsemblFTPResolver: Resolves species, assembly, provider, and geneset version.
    - inspect_gff_genome_headers: Reads ``#!`` assembly/version metadata from Ensembl GFF3/GTF headers.
    - parse_gff_gene_features: Extracts gene biotypes, coordinates, isoforms, and merged exon lengths.
    - summarize_deg_biotypes: Exports per-comparison DEG biotype tables and stacked barplots.
    - ensure_go_obo: Downloads or loads cached ``go-basic.obo`` hierarchy definitions.
    - parse_xref_tsv_file: Streams an Ensembl ``xref.tsv.gz`` into structured DataFrames.
    - build_go_terms_from_xref: Builds GO term DataFrames with OBO namespaces and evidence filters.
    - load_ensembl_xref_bundle: Resolves, downloads, caches, and parses Ensembl xref bundles.
    - build_gene_master_annotation: Merges GFF structural features with Ensembl xref annotations.

:Created: December 5, 2026
:Updated: December 5, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import os
import re
import shutil
import sys
from collections import defaultdict
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, Iterable, List, Optional, Set, Tuple
from urllib.parse import unquote

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ...utils.supported_species import resolve_species_info
from .enrichment_base import (
    HTTP_TIMEOUT_SECONDS,
    AnnotationCache,
    create_http_session,
    normalize_gene_id,
    parse_go_obo,
)

ENSEMBL_ORGANISMS_BASE_URL = "https://ftp.ebi.ac.uk/pub/ensemblorganisms/"
ENSEMBL_SPECIES_JSON_URL = "https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json"
GO_BASIC_OBO_URL = "https://current.geneontology.org/ontology/go-basic.obo"

EXPERIMENTAL_GO_EVIDENCE: Set[str] = {
    "EXP",
    "IDA",
    "IPI",
    "IMP",
    "IGI",
    "IEP",
    "HTP",
    "HDA",
    "HMP",
    "HGI",
    "HEP",
}

ALL_KNOWN_GO_EVIDENCE: Set[str] = EXPERIMENTAL_GO_EVIDENCE | {
    "IBA",
    "IBD",
    "IKR",
    "IRD",
    "ISS",
    "ISO",
    "ISA",
    "ISM",
    "IGC",
    "RCA",
    "TAS",
    "NAS",
    "IC",
    "ND",
    "IEA",
}

# Priority order for selecting the canonical primary gene symbol from xref db_name
_SYMBOL_DB_PRIORITY: Dict[str, int] = {
    "HGNC": 100,
    "HGNC Symbol": 100,
    "MGI": 98,
    "MGI Symbol": 98,
    "RGD": 96,
    "ZFIN_ID": 95,
    "SGD": 95,
    "FlyBaseName_gene": 95,
    "FlyBase": 94,
    "WormBase_gene": 94,
    "WormBase": 93,
    "Xenbase": 92,
    "RAP-DB": 91,
    "NCBI gene (formerly Entrezgene)": 90,
    "EntrezGene": 90,
    "Gramene": 88,
    "TAIR Gene Name": 84,
    "UniProtKB Gene Name": 80,
    "WikiGene": 75,
    "miRBase": 72,
    "EntrezGene transcript name": 50,
}

_DESC_SOURCE_STRIP_RE = re.compile(r"\s*\[Source:[^\]]*\]\s*$")
_INTERPRO_SOURCE_RE = re.compile(r"InterPro:(IPR\d{6})")
_TRANSCRIPT_SUFFIX_RE = re.compile(r"-\d{3}$")


class EnsemblFTPError(Exception):
    """Raised when Ensembl FTP catalog lookup, download, or parsing fails."""


@dataclass
class EnsemblReleaseSpec:
    """Resolved Ensembl FTP geneset release metadata."""

    species_slug: str
    assembly_accession: str
    assembly_name: str
    level: str
    provider: str
    version: str
    xref_url: str
    gff_url: str = ""
    selection_reason: str = "default_canonical"

    def to_provenance(self) -> Dict[str, Any]:
        """Serialize release specification fields into a provenance dictionary."""
        return asdict(self)


@dataclass
class EnsemblXrefBundle:
    """Parsed functional and cross-reference datasets from an Ensembl ``xref.tsv.gz``."""

    release: EnsemblReleaseSpec
    gene_master_df: pd.DataFrame
    go_records_df: pd.DataFrame
    reactome_terms_df: pd.DataFrame
    interpro_terms_df: pd.DataFrame
    anatomy_terms_df: pd.DataFrame
    ensembl_to_entrez: Dict[str, List[str]] = field(default_factory=dict)
    ensembl_to_uniprot: Dict[str, List[str]] = field(default_factory=dict)


def _BundledCatalogPath() -> Path:
    return Path(__file__).resolve().parents[2] / "param" / "ensembl_organisms_catalog.json"


def _clean_description(raw_desc: str) -> str:
    if not raw_desc:
        return ""
    txt = unquote(str(raw_desc)).strip()
    txt = _DESC_SOURCE_STRIP_RE.sub("", txt).strip()
    return txt


def _looks_like_accession_not_symbol(label: str, gene_id: str) -> bool:
    if not label:
        return True
    up = label.strip().upper()
    g_up = gene_id.strip().upper()
    if up == g_up or up == f"{g_up}-TAIR-G":
        return True
    if up.startswith(("GO:", "PO:", "SO:", "HP:", "IPR", "UPI0", "URS0", "CHEMBL", "NM_", "NP_", "NR_", "XM_", "XP_")):
        return True
    if up.isdigit():
        return True
    return False


def _heuristic_go_namespace(term_name: str) -> str:
    """Offline fallback GO namespace classifier when ``go-basic.obo`` is unavailable."""
    low = str(term_name or "").lower()
    mf_keywords = (
        "activity",
        "binding",
        "transporter",
        "catalytic",
        "receptor",
        "channel",
        "transferase",
        "kinase",
        "hydrolase",
        "oxidoreductase",
        "ligase",
        "isomerase",
        "lyase",
        "peptidase",
    )
    cc_keywords = (
        "membrane",
        "nucleus",
        "cytoplasm",
        "cytosol",
        "ribosome",
        "mitochondri",
        "chloroplast",
        "plastid",
        "endoplasmic reticulum",
        "golgi",
        "vacuole",
        "peroxisome",
        "extracellular",
        "cell wall",
        "chromatin",
        "chromosome",
        "nucleolus",
        "complex",
        "vesicle",
        "apoplast",
        "plasmodesma",
        "thylakoid",
    )
    if any(k in low for k in mf_keywords):
        return "MF"
    if any(k in low for k in cc_keywords):
        return "CC"
    return "BP"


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
    gene_exon_intervals: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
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
                        biotype = attrs.get("biotype") or attrs.get("gene_biotype") or attrs.get("transcript_biotype") or ftype_raw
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
                    gid = tx_to_gene.get(first_parent) or tx_to_gene.get(first_parent.upper()) or normalize_gene_id(first_parent, strip_version=True)

                if gid:
                    gene_exon_intervals[gid].append((start_i, end_i))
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
                        rec["Start"] = min(rec["Start"], start_i)
                        rec["End"] = max(rec["End"], end_i)

    rows = []
    for gid, rec in gene_records.items():
        span = max(1, int(rec["End"]) - int(rec["Start"]) + 1)
        exon_len = _merge_intervals_length(gene_exon_intervals.get(gid, []))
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


def summarize_deg_biotypes(
    filtered_results: Dict[str, Any],
    gff_df: pd.DataFrame,
    out_dir: str | Path,
    gene_column: str = "Gene",
) -> List[str]:
    """
    Build per-comparison Up / Down / Total DEG counts stratified by GFF ``Biotype``
    (e.g. ``protein_coding``, ``lncRNA``, ``miRNA``, ``pseudogene``) and export
    ``DEG_Biotype_Summary.tsv``, ``DEG_Biotype_Summary.xlsx``, and stacked barplots.
    """
    if gff_df is None or gff_df.empty or "Biotype" not in gff_df.columns:
        return []

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    biotype_map: Dict[str, str] = {}
    for _, r in gff_df[["Gene", "Biotype"]].iterrows():
        g = str(r["Gene"]).strip()
        bt = str(r["Biotype"] or "unknown").strip() or "unknown"
        biotype_map[g] = bt
        biotype_map[normalize_gene_id(g, strip_version=False)] = bt
        biotype_map[normalize_gene_id(g, strip_version=True)] = bt

    def _lookup_bt(gene_val: Any) -> str:
        raw = str(gene_val).strip()
        return (
            biotype_map.get(raw)
            or biotype_map.get(normalize_gene_id(raw, strip_version=False))
            or biotype_map.get(normalize_gene_id(raw, strip_version=True))
            or "unknown"
        )

    records = []
    up_dict = filtered_results.get("filteredup", {})
    down_dict = filtered_results.get("filtereddown", {})
    all_comps = list(dict.fromkeys(list(up_dict.keys()) + list(down_dict.keys())))

    for comp in all_comps:
        up_df = up_dict.get(comp)
        down_df = down_dict.get(comp)
        up_counts: Dict[str, int] = defaultdict(int)
        down_counts: Dict[str, int] = defaultdict(int)

        if isinstance(up_df, pd.DataFrame) and not up_df.empty and gene_column in up_df.columns:
            for gv in up_df[gene_column]:
                up_counts[_lookup_bt(gv)] += 1
        if isinstance(down_df, pd.DataFrame) and not down_df.empty and gene_column in down_df.columns:
            for gv in down_df[gene_column]:
                down_counts[_lookup_bt(gv)] += 1

        for bt in sorted(set(up_counts.keys()) | set(down_counts.keys())):
            u = up_counts.get(bt, 0)
            d = down_counts.get(bt, 0)
            records.append(
                {
                    "Comparison": comp,
                    "Biotype": bt,
                    "Up_DEGs": u,
                    "Down_DEGs": d,
                    "Total_DEGs": u + d,
                }
            )

    if not records:
        return []

    summary_df = pd.DataFrame(records).sort_values(["Comparison", "Total_DEGs"], ascending=[True, False]).reset_index(drop=True)
    written: List[str] = []

    tsv_file = out_path / "DEG_Biotype_Summary.tsv"
    summary_df.to_csv(tsv_file, sep="\t", index=False)
    written.append(str(tsv_file))

    xlsx_file = out_path / "DEG_Biotype_Summary.xlsx"
    try:
        summary_df.to_excel(xlsx_file, index=False)
        written.append(str(xlsx_file))
    except Exception:
        pass

    # Render publication-grade stacked horizontal barplot of DEG biotype composition
    try:
        pivot = summary_df.pivot_table(index="Comparison", columns="Biotype", values="Total_DEGs", aggfunc="sum", fill_value=0)
        if not pivot.empty:
            top_biotypes = pivot.sum(axis=0).sort_values(ascending=False).index.tolist()
            if len(top_biotypes) > 7:
                keep = top_biotypes[:6]
                other_sum = pivot[top_biotypes[6:]].sum(axis=1)
                pivot = pivot[keep].copy()
                pivot["other"] = other_sum
            else:
                pivot = pivot[top_biotypes]

            palette = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#999999"]
            fig_h = max(3.6, 0.7 * len(pivot) + 1.8)
            fig, ax = plt.subplots(figsize=(9.5, fig_h))
            pivot.plot(kind="barh", stacked=True, ax=ax, color=palette[: pivot.shape[1]], edgecolor="white", linewidth=0.6)
            ax.set_xlabel("Total Differentially Expressed Genes (DEGs)", fontsize=11, fontweight="bold")
            ax.set_ylabel("Comparison", fontsize=11, fontweight="bold")
            ax.set_title("DEG Distribution by Gene Biotype", fontsize=13, fontweight="bold", pad=10)
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.legend(title="Biotype", bbox_to_anchor=(1.02, 1), loc="upper left", frameon=False)
            fig.tight_layout()
            png_path = out_path / "DEG_Biotype_Distribution.png"
            pdf_path = out_path / "DEG_Biotype_Distribution.pdf"
            fig.savefig(png_path, dpi=300, bbox_inches="tight")
            fig.savefig(pdf_path, bbox_inches="tight")
            plt.close(fig)
            written.extend([str(png_path), str(pdf_path)])
    except Exception:
        plt.close("all")

    return written


class EnsemblFTPResolver:
    """
    Resolves species and optional assembly/version filters into an ``EnsemblReleaseSpec``
    using bundled and cached Ensembl ``species.json`` catalogs.

    Attributes:
        logger (logging.Logger): Logger instance for recording resolution and download events.
        cache (AnnotationCache): Persistent disk cache manager.
        session: Retry-configured HTTP session.
    """

    def __init__(
        self,
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
        logger: Optional[logging.Logger] = None,
    ):
        """
        Initialize the Ensembl FTP release resolver.

        Args:
            cache_dir: Optional custom directory for cached Ensembl index and xref files.
            use_cache: Whether persistent disk caching is enabled.
            logger: Optional logger instance.
        """
        self.logger = logger or logging.getLogger(__name__)
        self.cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self.session = create_http_session()
        self._bundled_catalog: Optional[Dict[str, Any]] = None

    def _load_bundled_catalog(self) -> Dict[str, Any]:
        if self._bundled_catalog is not None:
            return self._bundled_catalog
        cat_path = _BundledCatalogPath()
        if cat_path.exists():
            try:
                self._bundled_catalog = json.loads(cat_path.read_text(encoding="utf-8"))
                return self._bundled_catalog
            except Exception as exc:
                self.logger.debug(f"Failed to read bundled Ensembl catalog: {exc}")
        self._bundled_catalog = {"base_url": ENSEMBL_ORGANISMS_BASE_URL, "species": {}}
        return self._bundled_catalog

    def _fetch_live_species_index(self, force_refresh: bool = False) -> Dict[str, Any]:
        cache_file = self.cache.cache_dir / "ensembl_ftp" / "species_index.json.gz"
        if self.cache.enabled and not force_refresh and cache_file.exists() and cache_file.stat().st_size > 0:
            try:
                with gzip.open(cache_file, "rt", encoding="utf-8") as fh:
                    return json.load(fh)
            except Exception:
                pass

        self.logger.info(f"Downloading Ensembl organisms species index from {ENSEMBL_SPECIES_JSON_URL} ...")
        resp = self.session.get(ENSEMBL_SPECIES_JSON_URL, timeout=max(HTTP_TIMEOUT_SECONDS, 120))
        resp.raise_for_status()
        data = resp.json()
        if self.cache.enabled:
            cache_file.parent.mkdir(parents=True, exist_ok=True)
            tmp_file = cache_file.with_suffix(".tmp.gz")
            with gzip.open(tmp_file, "wt", encoding="utf-8") as fh:
                json.dump(data, fh, separators=(",", ":"))
            os.replace(tmp_file, cache_file)
        return data

    def list_releases_for_species(
        self,
        species: str,
        organism_type: Optional[str] = None,
        taxid: Optional[str] = None,
        allow_network_index: bool = True,
        force_refresh_index: bool = False,
    ) -> List[EnsemblReleaseSpec]:
        """Return candidate ``EnsemblReleaseSpec`` entries for a species."""
        catalog = self._load_bundled_catalog()
        base_url = catalog.get("base_url", ENSEMBL_ORGANISMS_BASE_URL).rstrip("/") + "/"
        sp_map = catalog.get("species", {})

        info = resolve_species_info(species=species, organism_type=organism_type, taxid=taxid, allow_network=False)
        ens_code = info.ensembl_code
        resolved_taxid = str(taxid or info.taxid or "").strip()

        raw_entries: List[Dict[str, Any]] = []
        if not force_refresh_index:
            if ens_code in sp_map:
                raw_entries = list(sp_map[ens_code].get("releases", []))
            elif resolved_taxid:
                for entry in sp_map.values():
                    if str(entry.get("taxid", "")) == resolved_taxid:
                        raw_entries.extend(entry.get("releases", []))
            if not raw_entries:
                q_low = str(species).strip().lower().replace("_", " ")
                for entry in sp_map.values():
                    if str(entry.get("scientific_name", "")).lower() == q_low:
                        raw_entries.extend(entry.get("releases", []))
                    for rel in entry.get("releases", []):
                        if str(rel.get("assembly_accession", "")).lower() == str(species).strip().lower():
                            raw_entries.append(rel)

        if not raw_entries and allow_network_index:
            live = self._fetch_live_species_index(force_refresh=force_refresh_index)
            live_species = live.get("species", live)
            q_slug = str(species).strip().replace(" ", "_").lower()
            q_sci = str(species).strip().replace("_", " ").lower()
            q_gca = str(species).strip().upper()

            matched_dicts = []
            for slug, d in live_species.items():
                if (
                    slug.lower() == q_slug
                    or str(d.get("scientific_name", "")).lower() == q_sci
                    or (resolved_taxid and str(d.get("taxid", "")) == resolved_taxid)
                    or (resolved_taxid and str(d.get("species_taxonomy_id", "")) == resolved_taxid)
                    or q_gca in d.get("assemblies", {})
                ):
                    matched_dicts.append((slug, d))

            for slug, d in matched_dicts:
                for acc, ainfo in d.get("assemblies", {}).items():
                    if q_gca.startswith("GCA_") and acc.upper() != q_gca:
                        continue
                    aname = str(ainfo.get("name") or "")
                    level = str(ainfo.get("level") or "")
                    for prov, vmap in ainfo.get("genebuild_providers", {}).items():
                        for ver, vdata in vmap.items():
                            ann = (
                                vdata.get("paths", {})
                                .get("genebuild", {})
                                .get("files", {})
                                .get("annotations", {})
                            )
                            xref_rel = ann.get("xref.tsv.gz")
                            gff_rel = ann.get("genes.gff3.gz") or ann.get("genes.gtf.gz") or ""
                            if xref_rel:
                                raw_entries.append(
                                    {
                                        "species_slug": slug,
                                        "assembly_accession": acc,
                                        "assembly_name": aname,
                                        "level": level,
                                        "provider": prov,
                                        "version": ver,
                                        "xref_path": xref_rel,
                                        "gff_path": gff_rel,
                                    }
                                )

            raw_entries.sort(
                key=lambda e: (
                    0 if ".alt." in e["assembly_name"].lower() else 1,
                    {"complete genome": 4, "chromosome": 3, "supercontig": 2, "scaffold": 1}.get(e["level"].lower(), 1),
                    2 if (e["provider"] == "ensembl" or e["provider"].startswith("community")) else 1,
                    e["version"],
                ),
                reverse=True,
            )

        specs: List[EnsemblReleaseSpec] = []
        seen_urls: Set[str] = set()
        for r in raw_entries:
            xref_p = str(r.get("xref_path", "")).lstrip("/")
            gff_p = str(r.get("gff_path", "")).lstrip("/")
            xref_url = xref_p if xref_p.startswith(("http://", "https://")) else (base_url + xref_p)
            gff_url = "" if not gff_p else (gff_p if gff_p.startswith(("http://", "https://")) else (base_url + gff_p))
            if xref_url in seen_urls:
                continue
            seen_urls.add(xref_url)
            specs.append(
                EnsemblReleaseSpec(
                    species_slug=str(r.get("species_slug", ens_code)),
                    assembly_accession=str(r.get("assembly_accession", "")),
                    assembly_name=str(r.get("assembly_name", "")),
                    level=str(r.get("level", "")),
                    provider=str(r.get("provider", "")),
                    version=str(r.get("version", "")),
                    xref_url=xref_url,
                    gff_url=gff_url,
                )
            )
        return specs

    def resolve_release(
        self,
        species: Optional[str] = None,
        organism_type: Optional[str] = None,
        taxid: Optional[str] = None,
        ensembl_assembly: Optional[str] = None,
        ensembl_version: Optional[str] = "default",
        xref_file: Optional[str] = None,
        gff_path: Optional[str] = None,
        interactive: Optional[bool] = None,
        input_fn: Callable[[str], str] = input,
    ) -> EnsemblReleaseSpec:
        """
        Resolve the exact ``EnsemblReleaseSpec`` using the 4-tier priority order:
        1. ``xref_file`` direct local file or URL override
        2. Auto-match against ``#!genome-build-accession`` / ``#!genebuild-last-updated`` in ``gff_path``
        3. Explicit ``ensembl_assembly`` and/or ``ensembl_version`` filter
        4. Interactive prompt (``ensembl_version='ask'``) or canonical reference default
        """
        if xref_file:
            xref_str = str(xref_file).strip()
            if not xref_str.startswith(("http://", "https://")) and not Path(xref_str).exists():
                raise EnsemblFTPError(f"Custom Ensembl xref file not found: {xref_str}")
            return EnsemblReleaseSpec(
                species_slug=str(species or "custom"),
                assembly_accession=str(ensembl_assembly or "custom"),
                assembly_name=str(ensembl_assembly or "custom"),
                level="custom",
                provider="user_supplied",
                version=str(ensembl_version or "custom"),
                xref_url=xref_str,
                gff_url=str(gff_path or ""),
                selection_reason="xref_file_override",
            )

        if not species:
            raise EnsemblFTPError("Species identifier is required unless --xref-file is provided.")

        ver_req = str(ensembl_version or "default").strip()
        ver_low = ver_req.lower()
        asm_req = str(ensembl_assembly or "").strip()
        force_refresh = ver_low == "refresh"
        if force_refresh:
            ver_low = "default"

        releases = self.list_releases_for_species(
            species=species,
            organism_type=organism_type,
            taxid=taxid,
            allow_network_index=True,
            force_refresh_index=force_refresh,
        )
        if not releases:
            raise EnsemblFTPError(
                f"No Ensembl FTP xref releases found for species='{species}'. "
                "Provide --xref-file pointing to a local or remote xref.tsv.gz."
            )

        # Tier 2: Auto-detect from user's GFF/GTF header when user hasn't pinned version/assembly
        if gff_path and not asm_req and ver_low in {"default", "auto", ""}:
            gff_hdr = inspect_gff_genome_headers(gff_path)
            gff_acc = gff_hdr.get("assembly_accession", "").upper()
            gff_ver = gff_hdr.get("version", "")
            gff_aname = gff_hdr.get("assembly_name", "").lower()

            if gff_acc or gff_aname:
                matched_gff = [
                    r
                    for r in releases
                    if (gff_acc and r.assembly_accession.upper() == gff_acc)
                    or (gff_aname and r.assembly_name.lower() == gff_aname)
                ]
                if matched_gff:
                    exact_ver = [r for r in matched_gff if gff_ver and r.version == gff_ver]
                    chosen = exact_ver[0] if exact_ver else matched_gff[0]
                    chosen.selection_reason = "gff_header_match"
                    self.logger.info(
                        f"Auto-matched Ensembl FTP release from GFF header: "
                        f"{chosen.assembly_name} ({chosen.assembly_accession}, {chosen.provider}, {chosen.version})"
                    )
                    return chosen

        # Tier 3: Filter by explicit --ensembl-assembly and/or --ensembl-version
        candidates = list(releases)
        if asm_req:
            asm_low = asm_req.lower()
            candidates = [
                r
                for r in candidates
                if r.assembly_accession.lower() == asm_low
                or r.assembly_name.lower() == asm_low
                or asm_low in r.assembly_name.lower()
                or r.provider.lower() == asm_low
            ]
            if not candidates:
                avail = ", ".join(f"{r.assembly_name} ({r.assembly_accession})" for r in releases[:6])
                raise EnsemblFTPError(
                    f"Assembly '{asm_req}' not found for '{species}'. Available assemblies: {avail}"
                )

        if ver_low not in {"default", "auto", "latest", "ask", ""}:
            norm_ver = ver_low.replace("-", "_")
            ver_matches = [
                r
                for r in candidates
                if r.version.lower() == norm_ver
                or f"{r.provider.lower()}/{r.version.lower()}" == norm_ver
                or r.provider.lower() == norm_ver
                or r.assembly_name.lower() == norm_ver
                or r.assembly_accession.lower() == norm_ver
            ]
            if not ver_matches:
                avail_v = ", ".join(f"{r.assembly_name}:{r.provider}/{r.version}" for r in candidates[:8])
                raise EnsemblFTPError(
                    f"Ensembl version '{ver_req}' not found for '{species}'. Available versions: {avail_v}"
                )
            chosen = ver_matches[0]
            chosen.selection_reason = "explicit_version"
            return chosen

        # Tier 4: Interactive prompt when requested ('ask')
        can_prompt = interactive if interactive is not None else (ver_low == "ask" and sys.stdin.isatty())
        if ver_low == "ask" and can_prompt and len(candidates) > 1:
            print(f"\nAvailable Ensembl FTP gene-set releases for '{species}':")
            for idx, r in enumerate(candidates, start=1):
                tag = " [Recommended Default]" if idx == 1 else ""
                print(
                    f"  [{idx}] {r.assembly_name} ({r.assembly_accession}) | "
                    f"provider={r.provider} | version={r.version}{tag}"
                )
            try:
                ans = input_fn(f"Select release [1-{len(candidates)}] (press Enter for 1): ").strip()
                if ans:
                    sel_idx = int(ans)
                    if 1 <= sel_idx <= len(candidates):
                        chosen = candidates[sel_idx - 1]
                        chosen.selection_reason = "interactive_prompt"
                        return chosen
            except (EOFError, ValueError):
                pass
            chosen = candidates[0]
            chosen.selection_reason = "default_after_prompt"
            return chosen

        if ver_low == "latest":
            latest_sorted = sorted(candidates, key=lambda r: (r.version, r.assembly_accession), reverse=True)
            chosen = latest_sorted[0]
            chosen.selection_reason = "latest_version"
            return chosen

        chosen = candidates[0]
        chosen.selection_reason = "default_canonical" if not asm_req else "explicit_assembly"
        return chosen


def ensure_cached_file(url_or_path: str, cache_subdir: Path, session: Any, logger: logging.Logger) -> Path:
    """Return local ``Path`` for ``url_or_path``, downloading & caching once if it is an HTTP(S) URL."""
    if not str(url_or_path).startswith(("http://", "https://")):
        p = Path(url_or_path)
        if not p.exists():
            raise EnsemblFTPError(f"Local annotation file not found: {p}")
        return p

    url_hash = hashlib.sha256(url_or_path.encode("utf-8")).hexdigest()[:16]
    fname = Path(url_or_path.split("?", 1)[0]).name or "downloaded_file"
    dest = cache_subdir / f"{url_hash}_{fname}"
    if dest.exists() and dest.stat().st_size > 0:
        return dest

    cache_subdir.mkdir(parents=True, exist_ok=True)
    tmp_dest = dest.with_suffix(dest.suffix + ".part")
    logger.info(f"Downloading {url_or_path} -> {dest}")
    with session.get(url_or_path, stream=True, timeout=max(HTTP_TIMEOUT_SECONDS, 120)) as resp:
        resp.raise_for_status()
        with open(tmp_dest, "wb") as out_fh:
            shutil.copyfileobj(resp.raw, out_fh)
    os.replace(tmp_dest, dest)
    return dest


def ensure_go_obo(
    obo_file: Optional[str],
    cache: AnnotationCache,
    session: Any,
    logger: logging.Logger,
    auto_download: bool = True,
) -> Tuple[Optional[Dict[str, Tuple[str, str]]], Optional[Dict[str, Set[str]]]]:
    """
    Load ``go-basic.obo`` from explicit ``obo_file`` or persistent cache, automatically
    downloading ``https://current.geneontology.org/ontology/go-basic.obo`` once if needed.
    Falls back cleanly to ``(None, None)`` when offline.
    """
    if obo_file and Path(obo_file).exists():
        return parse_go_obo(obo_file)

    obo_cache_dir = cache.cache_dir / "obo"
    cached_obo = obo_cache_dir / "go-basic.obo"
    if cache.enabled and cached_obo.exists() and cached_obo.stat().st_size > 0:
        try:
            return parse_go_obo(cached_obo)
        except Exception as exc:
            logger.debug(f"Cached go-basic.obo unreadable ({exc}); re-fetching if online.")

    if not auto_download:
        return None, None

    try:
        obo_cache_dir.mkdir(parents=True, exist_ok=True)
        tmp_obo = obo_cache_dir / "go-basic.obo.part"
        logger.info(f"Downloading Gene Ontology hierarchy ({GO_BASIC_OBO_URL}) into local cache ...")
        with session.get(GO_BASIC_OBO_URL, stream=True, timeout=max(HTTP_TIMEOUT_SECONDS, 120)) as resp:
            resp.raise_for_status()
            with open(tmp_obo, "wb") as out_fh:
                shutil.copyfileobj(resp.raw, out_fh)
        if cache.enabled:
            os.replace(tmp_obo, cached_obo)
            return parse_go_obo(cached_obo)
        parsed = parse_go_obo(tmp_obo)
        tmp_obo.unlink(missing_ok=True)
        return parsed
    except Exception as exc:
        logger.warning(f"Could not download go-basic.obo ({exc}); using offline GO term names and heuristic namespaces.")
        return None, None


def parse_xref_tsv_file(
    xref_path: str | Path,
    release: Optional[EnsemblReleaseSpec] = None,
) -> EnsemblXrefBundle:
    """
    Stream an Ensembl ``xref.tsv.gz`` (or uncompressed ``.tsv``) file in a single pass
    and construct ``EnsemblXrefBundle`` containing:
    - ``gene_master_df``: Rich cross-reference table per gene
    - ``go_records_df``: Gene Ontology annotations with extracted GO evidence codes
    - ``reactome_terms_df``: Reactome / Plant Reactome pathway gene sets
    - ``interpro_terms_df``: InterPro / Pfam protein domain gene sets
    - ``anatomy_terms_df``: Plant Structure Ontology (``PO:``) / Uberon / HPO gene sets
    - ``ensembl_to_entrez`` & ``ensembl_to_uniprot`` crosswalk dictionaries
    """
    p = Path(xref_path)
    if not p.exists():
        raise EnsemblFTPError(f"Xref TSV file not found: {p}")

    rel = release or EnsemblReleaseSpec(
        species_slug="custom",
        assembly_accession="custom",
        assembly_name="custom",
        level="custom",
        provider="local",
        version="local",
        xref_url=str(p),
    )

    best_symbol: Dict[str, Tuple[int, str]] = {}
    synonyms_by_gene: Dict[str, Set[str]] = defaultdict(set)
    best_desc: Dict[str, Tuple[int, str]] = {}

    entrez_by_gene: Dict[str, Set[str]] = defaultdict(set)
    swissprot_by_gene: Dict[str, Set[str]] = defaultdict(set)
    trembl_by_gene: Dict[str, Set[str]] = defaultdict(set)
    refseq_mrna_by_gene: Dict[str, Set[str]] = defaultdict(set)
    refseq_pep_by_gene: Dict[str, Set[str]] = defaultdict(set)
    refseq_ncrna_by_gene: Dict[str, Set[str]] = defaultdict(set)
    pdb_by_gene: Dict[str, Set[str]] = defaultdict(set)
    mirbase_by_gene: Dict[str, Set[str]] = defaultdict(set)
    rnacentral_by_gene: Dict[str, Set[str]] = defaultdict(set)
    biogrid_by_gene: Dict[str, Set[str]] = defaultdict(set)
    merops_by_gene: Dict[str, Set[str]] = defaultdict(set)
    chembl_by_gene: Dict[str, Set[str]] = defaultdict(set)
    atlas_by_gene: Dict[str, Set[str]] = defaultdict(set)
    interpro_by_gene: Dict[str, Set[str]] = defaultdict(set)
    reactome_by_gene: Dict[str, Set[str]] = defaultdict(set)

    all_seen_genes: Set[str] = set()

    # Functional enrichment accumulators
    # (gene_id, go_id) -> [term_desc, set_of_evidence_codes, info_type]
    go_map: Dict[Tuple[str, str], List[Any]] = {}

    reactome_genes: Dict[str, Set[str]] = defaultdict(set)
    reactome_names: Dict[str, str] = {}

    interpro_genes: Dict[str, Set[str]] = defaultdict(set)
    interpro_names: Dict[str, str] = {}

    anatomy_genes: Dict[str, Set[str]] = defaultdict(set)
    anatomy_meta: Dict[str, Tuple[str, str]] = {}  # term_id -> (term_name, ontology_code)

    opener = gzip.open if p.name.endswith((".gz", ".bgz")) else open
    with opener(p, "rt", encoding="utf-8", errors="replace") as fh:
        header_line = fh.readline()
        if not header_line:
            empty_cols = ["ID", "Term", "Gene", "Gene_length"]
            return EnsemblXrefBundle(
                release=rel,
                gene_master_df=pd.DataFrame(columns=["Gene", "Name", "Description"]),
                go_records_df=pd.DataFrame(columns=["Gene", "GO_ID", "Term", "Evidence", "Info_Type"]),
                reactome_terms_df=pd.DataFrame(columns=empty_cols),
                interpro_terms_df=pd.DataFrame(columns=empty_cols),
                anatomy_terms_df=pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]),
            )

        for line in fh:
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) < 7:
                continue

            gene_raw = parts[0].strip()
            if not gene_raw:
                continue
            gene_id = normalize_gene_id(gene_raw, strip_version=False)
            if not gene_id:
                continue
            all_seen_genes.add(gene_id)

            xref_id = parts[3].strip()
            xref_label = parts[4].strip()
            desc = parts[5].strip()
            db_name = parts[6].strip()
            info_type = parts[7].strip() if len(parts) > 7 else ""
            source_col = parts[8].strip() if len(parts) > 8 else ""
            db_low = db_name.lower()

            # Extract embedded InterPro domain tags from source column (e.g. 'InterPro:IPR003441:IEA')
            if "InterPro:IPR" in source_col:
                for ipr_id in _INTERPRO_SOURCE_RE.findall(source_col):
                    interpro_genes[ipr_id].add(gene_id)
                    interpro_by_gene[gene_id].add(ipr_id)
                    interpro_names.setdefault(ipr_id, f"InterPro domain {ipr_id}")

            # 1. Gene Ontology
            if db_name == "GO" or xref_id.startswith("GO:"):
                go_id = xref_id if xref_id.startswith("GO:") else xref_label
                if go_id.startswith("GO:"):
                    ev_codes: Set[str] = set()
                    if source_col:
                        for chunk in source_col.split(";"):
                            tok = chunk.strip().rsplit(":", 1)[-1].strip().upper()
                            if tok in ALL_KNOWN_GO_EVIDENCE:
                                ev_codes.add(tok)
                    key = (gene_id, go_id)
                    if key not in go_map:
                        go_map[key] = [desc or go_id, set(ev_codes), info_type]
                    else:
                        if not go_map[key][0] and desc:
                            go_map[key][0] = desc
                        go_map[key][1].update(ev_codes)
                continue

            # 2. Plant Structure / Anatomy / Phenotype Ontologies
            if (
                "plant structure ontology" in db_low
                or "plant ontology" in db_low
                or xref_id.startswith("PO:")
                or "uberon" in db_low
                or xref_id.startswith("UBERON:")
                or "human phenotype" in db_low
                or xref_id.startswith("HP:")
            ):
                ont_tag = (
                    "PO"
                    if (xref_id.startswith("PO:") or "plant" in db_low)
                    else ("UBERON" if xref_id.startswith("UBERON:") or "uberon" in db_low else "HPO")
                )
                term_id = xref_id or xref_label
                term_desc = desc or (xref_label if xref_label != term_id else term_id)
                if term_id:
                    anatomy_genes[term_id].add(gene_id)
                    anatomy_meta.setdefault(term_id, (term_desc, ont_tag))
                continue

            # 3. Reactome / Plant Reactome Pathways
            if ("reactome" in db_low and "reaction" not in db_low) or (
                xref_id.startswith("R-") and "reaction" not in db_low
            ):
                pid = xref_id
                pname = xref_label if (xref_label and xref_label != pid) else (desc or pid)
                if pid:
                    reactome_genes[pid].add(gene_id)
                    reactome_names.setdefault(pid, pname)
                    reactome_by_gene[gene_id].add(pid)
                continue

            # 4. Direct InterPro / Pfam / PANTHER Domain rows
            if db_low in {"interpro", "pfam", "panther", "smart", "prosite", "prints", "supfam"} or xref_id.startswith("IPR"):
                dom_id = xref_id
                dom_name = desc or (xref_label if xref_label != dom_id else dom_id)
                if dom_id:
                    interpro_genes[dom_id].add(gene_id)
                    interpro_names[dom_id] = dom_name
                    if dom_id.startswith("IPR"):
                        interpro_by_gene[gene_id].add(dom_id)
                continue

            # 5. Symbol & Description Priority Extraction
            sym_prio = _SYMBOL_DB_PRIORITY.get(db_name, 0)
            if sym_prio > 0 and xref_label:
                cand_sym = _TRANSCRIPT_SUFFIX_RE.sub("", xref_label) if db_name == "EntrezGene transcript name" else xref_label
                if not _looks_like_accession_not_symbol(cand_sym, gene_id):
                    synonyms_by_gene[gene_id].add(cand_sym)
                    prev = best_symbol.get(gene_id)
                    if prev is None or sym_prio > prev[0]:
                        best_symbol[gene_id] = (sym_prio, cand_sym)

            if desc:
                clean_d = _clean_description(desc)
                # Deprioritize noisy species-prefixed mRNA lines when clean gene descriptions exist
                desc_prio = 0
                if db_name in {"NCBI gene (formerly Entrezgene)", "HGNC", "MGI", "TAIR", "SGD", "ZFIN_ID", "FlyBase"}:
                    desc_prio = 95
                elif db_name == "UniProtKB/Swiss-Prot":
                    desc_prio = 90
                elif "locus" in db_low or "transcript name" in db_low:
                    desc_prio = 75
                elif db_name == "UniProtKB/TrEMBL" and "hypothetical" not in clean_d.lower():
                    desc_prio = 60
                elif "refseq" in db_low:
                    desc_prio = 40
                if clean_d and desc_prio > 0:
                    prev_d = best_desc.get(gene_id)
                    if prev_d is None or desc_prio > prev_d[0]:
                        best_desc[gene_id] = (desc_prio, clean_d)

            # 6. Cross-Reference IDs
            if db_name in {"NCBI gene (formerly Entrezgene)", "EntrezGene"} and xref_id:
                entrez_by_gene[gene_id].add(xref_id)
            elif db_name == "UniProtKB/Swiss-Prot" and xref_id:
                swissprot_by_gene[gene_id].add(xref_id)
            elif db_name == "UniProtKB/TrEMBL" and xref_id:
                trembl_by_gene[gene_id].add(xref_id)
            elif db_name in {"RefSeq mRNA", "RefSeq DNA"} and xref_id:
                refseq_mrna_by_gene[gene_id].add(xref_id)
            elif db_name == "RefSeq peptide" and xref_id:
                refseq_pep_by_gene[gene_id].add(xref_id)
            elif db_name == "RefSeq ncRNA" and xref_id:
                refseq_ncrna_by_gene[gene_id].add(xref_id)
            elif db_name == "PDB" and xref_id:
                pdb_by_gene[gene_id].add(xref_id)
            elif db_name == "miRBase" and (xref_label or xref_id):
                mirbase_by_gene[gene_id].add(xref_label or xref_id)
            elif db_name == "RNAcentral" and xref_id:
                rnacentral_by_gene[gene_id].add(xref_id)
            elif db_low.startswith("biogrid") and xref_id:
                biogrid_by_gene[gene_id].add(xref_id)
            elif db_low.startswith("merops") and xref_id:
                merops_by_gene[gene_id].add(xref_id)
            elif db_name == "ChEMBL" and xref_id:
                chembl_by_gene[gene_id].add(xref_id)
            elif db_name == "Expression Atlas" and xref_id:
                atlas_by_gene[gene_id].add(xref_id)

    # Assemble Master Gene DataFrame
    master_rows = []
    ens_to_entrez: Dict[str, List[str]] = {}
    ens_to_uniprot: Dict[str, List[str]] = {}

    for gid in sorted(all_seen_genes):
        primary_sym = best_symbol[gid][1] if gid in best_symbol else ""
        syns = sorted(s for s in synonyms_by_gene.get(gid, set()) if s and s != primary_sym)
        desc_txt = best_desc[gid][1] if gid in best_desc else ""
        ent_list = sorted(entrez_by_gene.get(gid, set()))
        sp_list = sorted(swissprot_by_gene.get(gid, set()))
        tr_list = sorted(trembl_by_gene.get(gid, set()))
        if ent_list:
            ens_to_entrez[gid] = ent_list
        if sp_list or tr_list:
            ens_to_uniprot[gid] = sp_list + tr_list[:2]

        master_rows.append(
            {
                "Gene": gid,
                "Name": primary_sym,
                "Synonyms": ";".join(syns[:5]),
                "Description": desc_txt,
                "Entrez_ID": ";".join(ent_list[:3]),
                "UniProt_SwissProt": ";".join(sp_list[:3]),
                "UniProt_TrEMBL": ";".join(tr_list[:2]) if not sp_list else "",
                "RefSeq_mRNA": ";".join(sorted(refseq_mrna_by_gene.get(gid, set()))[:3]),
                "RefSeq_Peptide": ";".join(sorted(refseq_pep_by_gene.get(gid, set()))[:3]),
                "RefSeq_ncRNA": ";".join(sorted(refseq_ncrna_by_gene.get(gid, set()))[:3]),
                "InterPro_Domains": ";".join(sorted(interpro_by_gene.get(gid, set()))[:8]),
                "Reactome_Pathways": ";".join(sorted(reactome_by_gene.get(gid, set()))[:6]),
                "PDB_IDs": ";".join(sorted(pdb_by_gene.get(gid, set()))[:5]),
                "miRBase_ID": ";".join(sorted(mirbase_by_gene.get(gid, set()))[:3]),
                "RNAcentral_ID": ";".join(sorted(rnacentral_by_gene.get(gid, set()))[:2]),
                "BioGRID_ID": ";".join(sorted(biogrid_by_gene.get(gid, set()))[:2]),
                "MEROPS_ID": ";".join(sorted(merops_by_gene.get(gid, set()))[:2]),
                "ChEMBL_ID": ";".join(sorted(chembl_by_gene.get(gid, set()))[:2]),
                "Expression_Atlas": ";".join(sorted(atlas_by_gene.get(gid, set()))[:1]),
            }
        )

    master_cols = [
        "Gene",
        "Name",
        "Synonyms",
        "Description",
        "Entrez_ID",
        "UniProt_SwissProt",
        "UniProt_TrEMBL",
        "RefSeq_mRNA",
        "RefSeq_Peptide",
        "RefSeq_ncRNA",
        "InterPro_Domains",
        "Reactome_Pathways",
        "PDB_IDs",
        "miRBase_ID",
        "RNAcentral_ID",
        "BioGRID_ID",
        "MEROPS_ID",
        "ChEMBL_ID",
        "Expression_Atlas",
    ]
    gene_master_df = pd.DataFrame(master_rows, columns=master_cols)

    # Assemble GO records DataFrame
    go_rows = [
        [gid, go_id, meta[0], ";".join(sorted(meta[1])), meta[2]]
        for (gid, go_id), meta in go_map.items()
    ]
    go_records_df = pd.DataFrame(go_rows, columns=["Gene", "GO_ID", "Term", "Evidence", "Info_Type"])

    # Assemble Reactome terms DataFrame
    react_rows = [
        [pid, reactome_names.get(pid, pid), sorted(gset), len(gset)]
        for pid, gset in sorted(reactome_genes.items())
    ]
    reactome_terms_df = pd.DataFrame(react_rows, columns=["ID", "Term", "Gene", "Gene_length"])

    # Assemble InterPro terms DataFrame
    ipr_rows = [
        [did, interpro_names.get(did, did), sorted(gset), len(gset)]
        for did, gset in sorted(interpro_genes.items())
    ]
    interpro_terms_df = pd.DataFrame(ipr_rows, columns=["ID", "Term", "Gene", "Gene_length"])

    # Assemble Anatomy / Plant Structure Ontology terms DataFrame
    anat_rows = [
        [tid, anatomy_meta[tid][0], anatomy_meta[tid][1], sorted(gset), len(gset)]
        for tid, gset in sorted(anatomy_genes.items())
    ]
    anatomy_terms_df = pd.DataFrame(anat_rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"])

    return EnsemblXrefBundle(
        release=rel,
        gene_master_df=gene_master_df,
        go_records_df=go_records_df,
        reactome_terms_df=reactome_terms_df,
        interpro_terms_df=interpro_terms_df,
        anatomy_terms_df=anatomy_terms_df,
        ensembl_to_entrez=ens_to_entrez,
        ensembl_to_uniprot=ens_to_uniprot,
    )


def build_go_terms_from_xref(
    go_records_df: pd.DataFrame,
    obo_terms: Optional[Dict[str, Tuple[str, str]]] = None,
    evidence_filter: str = "all",
) -> Tuple[pd.DataFrame, int]:
    """
    Convert ``go_records_df`` from ``EnsemblXrefBundle`` into the canonical
    ``(ID, Term, Ontology, Gene, Gene_length)`` DataFrame used by ``GeneOntology``,
    applying ``go-basic.obo`` ``BP``/``MF``/``CC`` namespaces and optional evidence-code filtering.
    """
    if go_records_df is None or go_records_df.empty:
        return pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 0

    df = go_records_df.copy()
    ev_mode = str(evidence_filter or "all").strip().lower()
    if ev_mode in {"experimental", "exp"}:
        mask = df["Evidence"].astype(str).apply(
            lambda s: bool({c.strip() for c in s.split(";") if c.strip()} & EXPERIMENTAL_GO_EVIDENCE)
        )
        df = df[mask]
    elif ev_mode in {"curated", "no_iea", "non_iea"}:
        def _has_non_iea(s: str) -> bool:
            codes = {c.strip() for c in str(s).split(";") if c.strip()}
            return bool(codes - {"IEA"})

        df = df[df["Evidence"].astype(str).apply(_has_non_iea)]

    if df.empty:
        return pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 0

    bg_count = int(df["Gene"].nunique())
    grouped = df.groupby("GO_ID")["Gene"].apply(lambda s: sorted(set(s)))
    first_desc = df.drop_duplicates(subset=["GO_ID"]).set_index("GO_ID")["Term"].to_dict()

    rows = []
    for go_id, genes in grouped.items():
        if obo_terms and go_id in obo_terms:
            term_name, ont = obo_terms[go_id]
        else:
            term_name = first_desc.get(go_id) or go_id
            ont = _heuristic_go_namespace(term_name)
        rows.append([go_id, term_name, ont, genes, len(genes)])

    return pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), bg_count


# In-process memory LRU of parsed bundles to avoid re-reading across GO + KEGG + Reactome + DE in one run
_BUNDLE_MEM_CACHE: Dict[str, EnsemblXrefBundle] = {}


def load_ensembl_xref_bundle(
    species: Optional[str] = None,
    organism_type: Optional[str] = None,
    taxid: Optional[str] = None,
    ensembl_assembly: Optional[str] = None,
    ensembl_version: Optional[str] = "default",
    xref_file: Optional[str] = None,
    gff_path: Optional[str] = None,
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    interactive: Optional[bool] = None,
    logger: Optional[logging.Logger] = None,
) -> EnsemblXrefBundle:
    """
    High-level entry point: resolves the Ensembl FTP release, downloads & caches
    ``xref.tsv.gz`` once, parses it into an ``EnsemblXrefBundle``, and caches the
    parsed tables both on disk and in memory for instant reuse across modules.
    """
    log = logger or logging.getLogger(__name__)
    resolver = EnsemblFTPResolver(cache_dir=cache_dir, use_cache=use_cache, logger=log)
    spec = resolver.resolve_release(
        species=species,
        organism_type=organism_type,
        taxid=taxid,
        ensembl_assembly=ensembl_assembly,
        ensembl_version=ensembl_version,
        xref_file=xref_file,
        gff_path=gff_path,
        interactive=interactive,
    )

    local_xref = ensure_cached_file(
        spec.xref_url,
        resolver.cache.cache_dir / "ensembl_ftp" / "xref",
        resolver.session,
        log,
    )
    stat_sig = f"{local_xref.stat().st_size}:{local_xref.stat().st_mtime_ns}"
    mem_key = f"{spec.xref_url}::{stat_sig}"
    if mem_key in _BUNDLE_MEM_CACHE:
        return _BUNDLE_MEM_CACHE[mem_key]

    disk_key = hashlib.sha256(mem_key.encode("utf-8")).hexdigest()[:20]
    bundle_cache_file = resolver.cache.cache_dir / "ensembl_ftp" / f"bundle_{disk_key}.json.gz"
    if use_cache and resolver.cache.enabled and bundle_cache_file.exists():
        try:
            with gzip.open(bundle_cache_file, "rt", encoding="utf-8") as fh:
                payload = json.load(fh)
            bundle = EnsemblXrefBundle(
                release=spec,
                gene_master_df=pd.DataFrame(payload["gene_master"]),
                go_records_df=pd.DataFrame(payload["go_records"]),
                reactome_terms_df=pd.DataFrame(payload["reactome_terms"]),
                interpro_terms_df=pd.DataFrame(payload["interpro_terms"]),
                anatomy_terms_df=pd.DataFrame(payload["anatomy_terms"]),
                ensembl_to_entrez=payload.get("ensembl_to_entrez", {}),
                ensembl_to_uniprot=payload.get("ensembl_to_uniprot", {}),
            )
            _BUNDLE_MEM_CACHE[mem_key] = bundle
            return bundle
        except Exception:
            pass

    log.info(
        f"Parsing Ensembl xref annotations ({spec.assembly_name}, provider={spec.provider}, version={spec.version}) "
        f"from {local_xref.name}"
    )
    bundle = parse_xref_tsv_file(local_xref, release=spec)

    if use_cache and resolver.cache.enabled:
        try:
            bundle_cache_file.parent.mkdir(parents=True, exist_ok=True)
            tmp_bundle = bundle_cache_file.with_suffix(".tmp.gz")
            payload = {
                "provenance": spec.to_provenance(),
                "gene_master": bundle.gene_master_df.to_dict(orient="records"),
                "go_records": bundle.go_records_df.to_dict(orient="records"),
                "reactome_terms": bundle.reactome_terms_df.to_dict(orient="records"),
                "interpro_terms": bundle.interpro_terms_df.to_dict(orient="records"),
                "anatomy_terms": bundle.anatomy_terms_df.to_dict(orient="records"),
                "ensembl_to_entrez": bundle.ensembl_to_entrez,
                "ensembl_to_uniprot": bundle.ensembl_to_uniprot,
            }
            with gzip.open(tmp_bundle, "wt", encoding="utf-8") as fh:
                json.dump(payload, fh, separators=(",", ":"))
            os.replace(tmp_bundle, bundle_cache_file)
        except OSError:
            pass
    _BUNDLE_MEM_CACHE[mem_key] = bundle
    return bundle


def build_gene_master_annotation(
    genes: Optional[Iterable[str]] = None,
    gff_path: Optional[str | Path] = None,
    xref_bundle: Optional[EnsemblXrefBundle] = None,
) -> pd.DataFrame:
    """
    Combine structural GFF3/GTF features (``Biotype``, ``Locus``, ``Exon_Length_bp``,
    ``Isoform_Count``) with Ensembl ``xref.tsv.gz`` functional cross-references into a
    single unified ``Gene_Master_Annotation`` DataFrame.
    """
    gff_df = parse_gff_gene_features(gff_path) if (gff_path and Path(gff_path).exists()) else pd.DataFrame()
    xref_df = xref_bundle.gene_master_df.copy() if xref_bundle is not None else pd.DataFrame()

    if gff_df.empty and xref_df.empty:
        return pd.DataFrame(columns=["Gene", "Name", "Description", "Biotype"])

    if not gff_df.empty and not xref_df.empty:
        merged = pd.merge(gff_df, xref_df, on="Gene", how="outer")
        merged["Name"] = merged["Name"].fillna("").astype(str)
        mask_no_name = merged["Name"].str.strip() == ""
        merged.loc[mask_no_name, "Name"] = merged.loc[mask_no_name, "GFF_Name"].fillna("").astype(str)

        merged["Description"] = merged["Description"].fillna("").astype(str)
        mask_no_desc = merged["Description"].str.strip() == ""
        merged.loc[mask_no_desc, "Description"] = merged.loc[mask_no_desc, "GFF_Description"].fillna("").astype(str)

        if "Entrez_ID" in merged.columns and "Entrez_From_GFF" in merged.columns:
            merged["Entrez_ID"] = merged["Entrez_ID"].fillna("").astype(str)
            mask_no_ent = merged["Entrez_ID"].str.strip() == ""
            merged.loc[mask_no_ent, "Entrez_ID"] = merged.loc[mask_no_ent, "Entrez_From_GFF"].fillna("").astype(str)

        merged = merged.drop(columns=[c for c in ("GFF_Name", "GFF_Description", "Entrez_From_GFF") if c in merged.columns])
    elif not gff_df.empty:
        merged = gff_df.rename(
            columns={"GFF_Name": "Name", "GFF_Description": "Description", "Entrez_From_GFF": "Entrez_ID"}
        )
    else:
        merged = xref_df.copy()

    if genes is not None:
        wanted_norm = {normalize_gene_id(g, strip_version=False) for g in genes if normalize_gene_id(g, strip_version=False)}
        wanted_unver = {normalize_gene_id(g, strip_version=True) for g in genes if normalize_gene_id(g, strip_version=True)}
        keep_mask = merged["Gene"].map(lambda g: g in wanted_norm or normalize_gene_id(g, strip_version=True) in wanted_unver)
        merged = merged[keep_mask].copy()

    # Reorder primary columns cleanly at front
    front = [
        c
        for c in (
            "Gene",
            "Name",
            "Synonyms",
            "Biotype",
            "Description",
            "Locus",
            "Chromosome",
            "Start",
            "End",
            "Strand",
            "Gene_Span_bp",
            "Exon_Length_bp",
            "Isoform_Count",
            "Exon_Count",
            "Canonical_Transcript",
            "Entrez_ID",
            "UniProt_SwissProt",
            "UniProt_TrEMBL",
        )
        if c in merged.columns
    ]
    rest = [c for c in merged.columns if c not in front]
    merged = merged[front + rest].fillna("")
    return merged.reset_index(drop=True)


__author__ = "Naveen Duhan"
