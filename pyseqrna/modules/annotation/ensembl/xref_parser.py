#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Single-Pass Ensembl ``xref.tsv.gz`` Cross-Reference Streaming Parser

This module streams Ensembl FTP ``xref.tsv.gz`` (or plain ``.tsv``) cross-reference
tables in a single pass to populate ``EnsemblXrefBundle`` master gene tables,
GO annotations with extracted evidence codes, Reactome / Plant Reactome pathways,
InterPro protein domains, and Plant Structure / Uberon / HPO anatomy ontologies.

Features:
    - Priority-weighted canonical gene symbol and description selection across 20+ authorities
    - Single-pass extraction of Entrez GeneIDs, UniProt Swiss-Prot/TrEMBL, RefSeq, PDB,
      miRBase, RNAcentral, BioGRID, MEROPS, ChEMBL, and Expression Atlas cross-references
    - Extraction of embedded ``InterPro:IPR######`` domain annotations from GO source columns
    - Evidence-code extraction for Gene Ontology rows across experimental and curated codes

Configuration:
    Configured via ``xref_path`` and optional ``EnsemblReleaseSpec`` arguments passed
    to ``parse_xref_tsv_file``.

Dependencies:
    - pandas
    - Internal modules: ``pyseqrna.modules.annotation.core``,
      ``pyseqrna.modules.annotation.ensembl.catalog``,
      ``pyseqrna.modules.annotation.ensembl.gff_inspector``

Classes / Functions / Exceptions:
    - EXPERIMENTAL_GO_EVIDENCE: Set of experimental GO evidence codes.
    - ALL_KNOWN_GO_EVIDENCE: Set of all recognized GO Consortium evidence codes.
    - parse_xref_tsv_file: Stream an Ensembl ``xref.tsv.gz`` into an ``EnsemblXrefBundle``.

:Created: April 18, 2026
:Updated: October 30, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import pandas as pd

from ..core import normalize_gene_id
from .catalog import EnsemblFTPError, EnsemblReleaseSpec, EnsemblXrefBundle
from .gff_inspector import _clean_description

EXPERIMENTAL_GO_EVIDENCE: Set[str] = {
    "EXP", "IDA", "IPI", "IMP", "IGI", "IEP", "HTP", "HDA", "HMP", "HGI", "HEP",
}

ALL_KNOWN_GO_EVIDENCE: Set[str] = EXPERIMENTAL_GO_EVIDENCE | {
    "IBA", "IBD", "IKR", "IRD", "ISS", "ISO", "ISA", "ISM", "IGC", "RCA", "TAS", "NAS", "IC", "ND", "IEA",
}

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

_INTERPRO_SOURCE_RE = re.compile(r"InterPro:(IPR\d{6})")
_TRANSCRIPT_SUFFIX_RE = re.compile(r"-\d{3}$")


def _looks_like_accession_not_symbol(label: str, gene_id: str) -> bool:
    """Return True if ``label`` resembles a database accession or stable ID rather than a gene symbol."""
    if not label:
        return True
    up = label.strip().upper()
    g_up = gene_id.strip().upper()
    if up == g_up or up == f"{g_up}-TAIR-G":
        return True
    if up.startswith(
        ("GO:", "PO:", "SO:", "HP:", "IPR", "UPI0", "URS0", "CHEMBL", "NM_", "NP_", "NR_", "XM_", "XP_")
    ):
        return True
    if up.isdigit():
        return True
    return False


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
    go_map: Dict[Tuple[str, str], List[Any]] = {}

    reactome_genes: Dict[str, Set[str]] = defaultdict(set)
    reactome_names: Dict[str, str] = {}

    interpro_genes: Dict[str, Set[str]] = defaultdict(set)
    interpro_names: Dict[str, str] = {}

    anatomy_genes: Dict[str, Set[str]] = defaultdict(set)
    anatomy_meta: Dict[str, Tuple[str, str]] = {}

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

            if "InterPro:IPR" in source_col:
                for ipr_id in _INTERPRO_SOURCE_RE.findall(source_col):
                    interpro_genes[ipr_id].add(gene_id)
                    interpro_by_gene[gene_id].add(ipr_id)
                    interpro_names.setdefault(ipr_id, f"InterPro domain {ipr_id}")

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

            if db_low in {"interpro", "pfam", "panther", "smart", "prosite", "prints", "supfam"} or xref_id.startswith(
                "IPR"
            ):
                dom_id = xref_id
                dom_name = desc or (xref_label if xref_label != dom_id else dom_id)
                if dom_id:
                    interpro_genes[dom_id].add(gene_id)
                    interpro_names[dom_id] = dom_name
                    if dom_id.startswith("IPR"):
                        interpro_by_gene[gene_id].add(dom_id)
                continue

            sym_prio = _SYMBOL_DB_PRIORITY.get(db_name, 0)
            if sym_prio > 0 and xref_label:
                cand_sym = (
                    _TRANSCRIPT_SUFFIX_RE.sub("", xref_label) if db_name == "EntrezGene transcript name" else xref_label
                )
                if not _looks_like_accession_not_symbol(cand_sym, gene_id):
                    synonyms_by_gene[gene_id].add(cand_sym)
                    prev = best_symbol.get(gene_id)
                    if prev is None or sym_prio > prev[0]:
                        best_symbol[gene_id] = (sym_prio, cand_sym)

            if desc:
                clean_d = _clean_description(desc)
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

    go_rows = [
        [gid, go_id, meta[0], ";".join(sorted(meta[1])), meta[2]] for (gid, go_id), meta in go_map.items()
    ]
    go_records_df = pd.DataFrame(go_rows, columns=["Gene", "GO_ID", "Term", "Evidence", "Info_Type"])

    react_rows = [
        [pid, reactome_names.get(pid, pid), sorted(gset), len(gset)] for pid, gset in sorted(reactome_genes.items())
    ]
    reactome_terms_df = pd.DataFrame(react_rows, columns=["ID", "Term", "Gene", "Gene_length"])

    ipr_rows = [
        [did, interpro_names.get(did, did), sorted(gset), len(gset)] for did, gset in sorted(interpro_genes.items())
    ]
    interpro_terms_df = pd.DataFrame(ipr_rows, columns=["ID", "Term", "Gene", "Gene_length"])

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


__author__ = "Naveen Duhan"

__all__ = [
    "EXPERIMENTAL_GO_EVIDENCE",
    "ALL_KNOWN_GO_EVIDENCE",
    "_SYMBOL_DB_PRIORITY",
    "_INTERPRO_SOURCE_RE",
    "_TRANSCRIPT_SUFFIX_RE",
    "_looks_like_accession_not_symbol",
    "parse_xref_tsv_file",
]
