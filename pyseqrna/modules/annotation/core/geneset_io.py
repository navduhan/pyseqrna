#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Gene-Set I/O, GFF ID Mapping, and Gene Ontology OBO DAG Parsers

This module implements streaming parsers and ontology graph utilities for local
annotation files used by PySeqRNA's functional enrichment analyses, including
DEG gene list tables, GFF3/GTF Entrez/symbol crosswalks, GMT gene-set files,
Gene Ontology GAF 2.x files, and ``go-basic.obo`` True-Path ancestor propagation.

Features:
    - Transparent plain-text and ``.gz`` file reading
    - Extraction of ``(Gene, entrez, symbol)`` mappings from Ensembl and RefSeq GFF3/GTF files
    - Flexible DEG query input loading from CSV, TSV, Excel, Series, DataFrame, or iterables
    - Standard GMT and Gene Ontology GAF 2.x parsers with negated ``NOT`` filtering
    - ``go-basic.obo`` parser with cycle-safe transitive ``is_a`` / ``part_of`` ancestor closure
    - True-Path Rule propagation of direct GO annotations to ancestor terms

Configuration:
    Configured via file paths and options passed directly to ``parse_gff_id_mapping``,
    ``read_gene_list_input``, ``read_gmt_file``, ``read_gaf_file``, ``parse_go_obo``,
    and ``propagate_go_annotations``.

Dependencies:
    - pandas
    - Internal modules: ``pyseqrna.modules.annotation.core.result_models``

Classes / Functions / Exceptions:
    - parse_gff_id_mapping: Extract Gene-to-Entrez and symbol mappings from GFF3/GTF files.
    - read_gene_list_input: Load clean DEG query gene lists from files or in-memory objects.
    - read_gmt_file: Parse GMT gene-set files into canonical enrichment DataFrames.
    - read_gaf_file: Parse Gene Ontology GAF 2.x files.
    - parse_go_obo: Parse ``go-basic.obo`` terms, namespaces, and ancestor closures.
    - propagate_go_annotations: Propagate direct GO annotations up True-Path ancestors.

:Created: December 8, 2025
:Updated: September 19, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import re
from collections import defaultdict
from pathlib import Path
from typing import Dict, Iterable, List, Optional, Set, Tuple, TextIO, Union

import pandas as pd

from .result_models import normalize_gene_id


def _open_text_maybe_gzip(path: Union[str, Path]) -> TextIO:
    """Open a plain-text or ``.gz``/``.bgz`` compressed file in UTF-8 text mode."""
    p = Path(path)
    if p.name.lower().endswith((".gz", ".bgz")):
        return gzip.open(p, "rt", encoding="utf-8", errors="replace")
    return open(p, "r", encoding="utf-8", errors="replace")


def parse_gff_id_mapping(gff_file: Union[str, Path]) -> pd.DataFrame:
    """
    Extract ``(Gene, entrez, symbol)`` mappings from Ensembl GTF, Ensembl GFF3,
    or NCBI RefSeq GFF3/GTF files (plain or ``.gz``).
    """
    records: List[Dict[str, str]] = []
    seen_pairs: Set[Tuple[str, str]] = set()

    entrez_re = re.compile(r"GeneID[:=](\d+)", re.IGNORECASE)
    gtf_attr_re = re.compile(r'([A-Za-z0-9_.-]+)\s+"([^"]+)"')

    with _open_text_maybe_gzip(gff_file) as handle:
        for line in handle:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue

            attr_text = parts[8]
            if "geneid" not in attr_text.lower():
                continue

            entrez_match = entrez_re.search(attr_text)
            if not entrez_match:
                continue
            entrez_id = entrez_match.group(1).strip()

            attrs: Dict[str, str] = {}
            for token in attr_text.split(";"):
                token = token.strip()
                if not token:
                    continue
                if "=" in token:
                    k, v = token.split("=", 1)
                    attrs[k.strip()] = v.strip().strip('"')
            for k, v in gtf_attr_re.findall(attr_text):
                attrs.setdefault(k.strip(), v.strip())

            symbol = attrs.get("gene_name") or attrs.get("gene") or attrs.get("Name") or attrs.get("locus_tag") or ""

            candidate_ids = []
            for key in ("gene_id", "ID", "Name", "locus_tag", "gene"):
                val = attrs.get(key)
                if val:
                    norm_val = normalize_gene_id(val, strip_version=False)
                    if norm_val and norm_val not in candidate_ids:
                        candidate_ids.append(norm_val)
                    unver = normalize_gene_id(val, strip_version=True)
                    if unver and unver not in candidate_ids:
                        candidate_ids.append(unver)

            for cand in candidate_ids:
                pair = (cand, entrez_id)
                if pair not in seen_pairs:
                    seen_pairs.add(pair)
                    records.append({"Gene": cand, "entrez": entrez_id, "symbol": symbol})

    if not records:
        return pd.DataFrame(columns=["Gene", "entrez", "symbol"])
    return pd.DataFrame(records)


def read_gene_list_input(
    source: Union[str, Path, Iterable[str], pd.DataFrame, pd.Series],
    error_cls: type[Exception] = ValueError,
) -> pd.DataFrame:
    """Read DEG gene IDs from a file path, DataFrame, Series, or iterable of strings."""
    if isinstance(source, pd.DataFrame):
        df = source.copy()
        if "Gene" not in df.columns:
            if len(df.columns) == 0:
                if not isinstance(df.index, pd.RangeIndex) and len(df.index) > 0:
                    genes = pd.Series(df.index, dtype=str)
                else:
                    raise error_cls("No valid Gene column found in empty DataFrame")
            else:
                first_col = df.columns[0]
                df = df.rename(columns={first_col: "Gene"})
                genes = df["Gene"]
        else:
            genes = df["Gene"]
    elif isinstance(source, pd.Series):
        genes = source.copy()
    elif isinstance(source, (str, Path)):
        path = Path(source)
        if not path.exists():
            raise error_cls(f"Gene list file not found: {path}")
        suffix = path.suffix.lower()
        try:
            if suffix in {".xlsx", ".xls"}:
                table = pd.read_excel(path)
                if "Gene" not in table.columns and not table.empty:
                    table = table.rename(columns={table.columns[0]: "Gene"})
            elif suffix == ".tsv":
                table = pd.read_csv(path, sep="\t", comment="#")
                if "Gene" not in table.columns:
                    table = pd.read_csv(path, sep="\t", comment="#", header=None, names=["Gene"])
            else:
                table = pd.read_csv(path, comment="#")
                if "Gene" not in table.columns:
                    table = pd.read_csv(path, comment="#", header=None, names=["Gene"])
        except pd.errors.EmptyDataError as exc:
            raise error_cls(f"Gene list file is empty: {path}") from exc
        if "Gene" not in table.columns:
            raise error_cls(f"No valid Gene column found in {path}")
        genes = table["Gene"]
    elif isinstance(source, Iterable):
        genes = pd.Series(list(source), dtype=str)
    else:
        raise error_cls(f"Unsupported gene list input type: {type(source).__name__}")

    clean = pd.Series(genes).dropna().astype(str).str.strip()
    clean = clean[(clean != "") & (clean.str.lower() != "nan")].drop_duplicates()
    if clean.empty:
        raise error_cls(f"No valid gene IDs found in {source}")
    return pd.DataFrame({"Gene": clean.values})


def read_gmt_file(gmt_path: Union[str, Path], default_ontology: str = "CUSTOM") -> Tuple[pd.DataFrame, int]:
    """
    Load a standard GMT gene-set file (``term_id \\t description \\t gene1 \\t gene2 ...``).

    Returns ``(terms_df, background_gene_count)`` matching PySeqRNA's annotation schema.
    """
    rows = []
    all_genes: Set[str] = set()
    with _open_text_maybe_gzip(gmt_path) as handle:
        for line in handle:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) < 3:
                continue
            term_id = parts[0].strip()
            term_desc = parts[1].strip() or term_id
            ontology = default_ontology
            if term_id.upper().startswith("GO:"):
                for prefix, code in (("GOBP_", "BP"), ("GOMF_", "MF"), ("GOCC_", "CC")):
                    if term_desc.upper().startswith(prefix):
                        ontology = code
                        break
            genes = sorted({normalize_gene_id(g) for g in parts[2:] if normalize_gene_id(g)})
            if not genes:
                continue
            all_genes.update(genes)
            rows.append([term_id, term_desc, ontology, genes, len(genes)])

    df = pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"])
    return df, len(all_genes)


def read_gaf_file(
    gaf_path: Union[str, Path],
    go_terms: Optional[Dict[str, Tuple[str, str]]] = None,
    use_symbol: bool = False,
) -> Tuple[pd.DataFrame, int]:
    """
    Parse a Gene Ontology Consortium GAF 2.x annotation file (``.gaf`` or ``.gaf.gz``).

    Args:
        gaf_path: Path to GAF file.
        go_terms: Optional dict mapping ``GO_ID -> (term_name, namespace_code)`` from ``parse_go_obo``.
        use_symbol: If True, index by column 2 (DB Object Symbol) instead of column 1 (DB Object ID).
    """
    aspect_map = {"P": "BP", "F": "MF", "C": "CC"}
    term_genes: Dict[str, Set[str]] = defaultdict(set)
    term_aspect: Dict[str, str] = {}
    all_genes: Set[str] = set()

    gene_col_idx = 2 if use_symbol else 1
    with _open_text_maybe_gzip(gaf_path) as handle:
        for line in handle:
            if not line or line.startswith("!"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            qualifier = parts[3].strip().upper()
            if "NOT" in qualifier.split("|"):
                continue
            gene_id = normalize_gene_id(parts[gene_col_idx])
            go_id = parts[4].strip()
            aspect = aspect_map.get(parts[8].strip().upper(), "BP")
            if not gene_id or not go_id.startswith("GO:"):
                continue
            term_genes[go_id].add(gene_id)
            term_aspect.setdefault(go_id, aspect)
            all_genes.add(gene_id)

    rows = []
    for go_id, genes in term_genes.items():
        term_name = go_id
        ont = term_aspect.get(go_id, "BP")
        if go_terms and go_id in go_terms:
            term_name, obo_ont = go_terms[go_id]
            ont = obo_ont or ont
        gene_list = sorted(genes)
        rows.append([go_id, term_name, ont, gene_list, len(gene_list)])

    df = pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"])
    return df, len(all_genes)


def parse_go_obo(obo_path: Union[str, Path]) -> Tuple[Dict[str, Tuple[str, str]], Dict[str, Set[str]]]:
    """
    Parse ``go-basic.obo`` (or ``.obo.gz``) into:
        1. ``term_info``: ``{go_id: (name, 'BP'|'MF'|'CC')}``
        2. ``parents``: ``{go_id: {parent_go_id, ...}}`` over ``is_a`` and ``part_of`` relations
    """
    ns_map = {
        "biological_process": "BP",
        "molecular_function": "MF",
        "cellular_component": "CC",
    }
    term_info: Dict[str, Tuple[str, str]] = {}
    direct_parents: Dict[str, Set[str]] = defaultdict(set)

    current_id: Optional[str] = None
    current_name: str = ""
    current_ns: str = ""
    is_obsolete = False
    in_term = False
    cur_parents: Set[str] = set()

    def _commit() -> None:
        """Store the currently accumulated non-obsolete OBO term into ``term_info``."""
        if in_term and current_id and not is_obsolete:
            ont = ns_map.get(current_ns, current_ns or "BP")
            term_info[current_id] = (current_name or current_id, ont)
            if cur_parents:
                direct_parents[current_id].update(cur_parents)

    with _open_text_maybe_gzip(obo_path) as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if line == "[Term]":
                _commit()
                in_term = True
                current_id = None
                current_name = ""
                current_ns = ""
                is_obsolete = False
                cur_parents = set()
                continue
            if line.startswith("[") and line.endswith("]"):
                _commit()
                in_term = False
                continue
            if not in_term or not line:
                continue

            if line.startswith("id: "):
                current_id = line[4:].split("!")[0].strip()
            elif line.startswith("name: "):
                current_name = line[6:].strip()
            elif line.startswith("namespace: "):
                current_ns = line[11:].strip()
            elif line.startswith("is_obsolete: true"):
                is_obsolete = True
            elif line.startswith("is_a: "):
                parent_id = line[6:].split("!")[0].strip()
                if parent_id.startswith("GO:"):
                    cur_parents.add(parent_id)
            elif line.startswith("relationship: part_of "):
                parent_id = line[len("relationship: part_of ") :].split("!")[0].strip()
                if parent_id.startswith("GO:"):
                    cur_parents.add(parent_id)
    _commit()

    ancestors_cache: Dict[str, Set[str]] = {}

    def _ancestors(go_id: str, visiting: Set[str]) -> Set[str]:
        """Recursively compute transitive same-namespace GO ancestor terms."""
        if go_id in ancestors_cache:
            return ancestors_cache[go_id]
        acc: Set[str] = set()
        my_ont = term_info.get(go_id, ("", ""))[1]
        for parent in direct_parents.get(go_id, ()):
            if parent in visiting:
                continue
            parent_ont = term_info.get(parent, ("", my_ont))[1]
            if my_ont and parent_ont and my_ont != parent_ont:
                continue
            acc.add(parent)
            acc.update(_ancestors(parent, visiting | {parent}))
        ancestors_cache[go_id] = acc
        return acc

    for tid in list(term_info.keys()):
        _ancestors(tid, {tid})

    return term_info, ancestors_cache


def propagate_go_annotations(
    go_df: pd.DataFrame,
    term_info: Dict[str, Tuple[str, str]],
    ancestors_map: Dict[str, Set[str]],
) -> Tuple[pd.DataFrame, int]:
    """
    Propagate direct gene-to-GO annotations up ``is_a`` and ``part_of`` ancestors
    according to the Gene Ontology True-Path Rule.
    """
    propagated: Dict[str, Set[str]] = defaultdict(set)
    meta: Dict[str, Tuple[str, str]] = {}
    all_genes: Set[str] = set()

    for _, row in go_df.iterrows():
        go_id = str(row["ID"]).strip()
        genes = {normalize_gene_id(g) for g in row["Gene"] if normalize_gene_id(g)}
        if not genes:
            continue
        all_genes.update(genes)
        propagated[go_id].update(genes)
        meta[go_id] = (str(row["Term"]), str(row["Ontology"]))
        for anc in ancestors_map.get(go_id, ()):
            propagated[anc].update(genes)
            if anc not in meta and anc in term_info:
                meta[anc] = term_info[anc]

    rows = []
    for go_id, genes in propagated.items():
        if go_id not in meta:
            continue
        term_name, ont = meta[go_id]
        gene_list = sorted(genes)
        rows.append([go_id, term_name, ont, gene_list, len(gene_list)])

    out_df = pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"])
    return out_df, len(all_genes)


__author__ = "Naveen Duhan"

__all__ = [
    "_open_text_maybe_gzip",
    "parse_gff_id_mapping",
    "read_gene_list_input",
    "read_gmt_file",
    "read_gaf_file",
    "parse_go_obo",
    "propagate_go_annotations",
]
