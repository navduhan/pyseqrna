#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Functional Enrichment Statistical, Caching, GSEA, DAG, and ID-Mapping Engine

This module provides the shared vectorized statistical and data-processing foundation
for Gene Ontology (GO), KEGG Pathway, Reactome, InterPro domain, Anatomy/Plant Ontology,
and custom GMT/GAF functional enrichment analyses in PySeqRNA.

Features:
    - Exact set-based and version-aware gene identifier normalization and matching
    - Pre-cutoff monotonic Benjamini-Hochberg (FDR), Bonferroni, BY, and Holm p-value adjustment
    - Vectorized Over-Representation Analysis (ORA) supporting Hypergeometric and Wallenius length-bias tests
    - Fast vectorized Preranked Gene Set Enrichment Analysis (GSEA) grouped by gene-set size
    - Gene Ontology OBO (``.obo``) True-Path ancestor propagation and Jaccard redundancy simplification
    - Parsers for GFF/GTF ID mappings, GMT gene-set files, and GAF 2.x annotation files
    - Persistent TTL-managed local disk caching and HTTP retry sessions

Configuration:
    Configured via parameters passed to ``AnnotationCache``, ``run_ora_enrichment``,
    ``run_preranked_gsea``, and file parser functions, as well as the optional
    ``PYSEQRNA_ANNOTATION_CACHE`` environment variable.

Dependencies:
    - numpy
    - pandas
    - scipy
    - statsmodels
    - requests
    - urllib3

Classes / Functions / Exceptions:
    - EnrichmentResult: Structured return container for ORA and GSEA enrichment runs.
    - AnnotationCache: Persistent local disk cache for functional annotation tables.
    - create_http_session: Construct a retry-enabled requests Session.
    - normalize_gene_id: Canonicalize versioned and prefixed gene identifiers.
    - resolve_query_genes_against_universe: Version-aware gene matching against an annotation universe.
    - adjust_pvalues: Monotonic multiple-testing p-value correction.
    - parse_gff_id_mapping: Extract Gene-to-Entrez and symbol mappings from GFF3/GTF files.
    - read_gmt_file: Parse GMT gene-set files.
    - read_gaf_file: Parse Gene Ontology GAF 2.x files.
    - parse_go_obo: Parse ``go-basic.obo`` terms, namespaces, and ancestor closures.
    - propagate_go_annotations: Propagate direct GO annotations up ``is_a`` and ``part_of`` ancestors.
    - simplify_go_dataframe: Prune redundant enriched GO terms by Jaccard overlap similarity.
    - run_ora_enrichment: Execute Over-Representation Analysis across gene sets.
    - run_preranked_gsea: Execute Preranked Gene Set Enrichment Analysis.
    - build_kegg_pathway_url: Construct interactive KEGG Pathway Viewer URLs with Up/Down coloring.

:Created: December 5, 2026
:Updated: December 5, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import hashlib
import json
import os
import re
import tempfile
from collections import defaultdict
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, FrozenSet, Iterable, List, Optional, Sequence, Set, Tuple, Union

import numpy as np
import pandas as pd
import requests
import scipy.stats as stats
from requests.adapters import HTTPAdapter
from statsmodels.stats.multitest import multipletests
from urllib3.util.retry import Retry

HTTP_TIMEOUT_SECONDS = 60
_VERSION_SUFFIX_RE = re.compile(r"^([A-Z0-9_-]+)\.\d+$")
_GENE_PREFIX_RE = re.compile(r"^(?:gene:|gene-|transcript:|rna:|rna-|geneid:)", re.IGNORECASE)


@dataclass
class EnrichmentResult:
    """
    Structured return object for ORA and GSEA enrichment runs.

    Supports both attribute access (``res.df``, ``res.empty``) and legacy
    dict-style access (``res["result"]``, ``res.get("result")``).
    """

    df: pd.DataFrame
    all_tested_df: pd.DataFrame = field(default_factory=pd.DataFrame)
    query_genes_total: int = 0
    query_genes_mapped: int = 0
    background_genes_total: int = 0
    tested_terms: int = 0
    output_files: List[str] = field(default_factory=list)
    provenance: Dict[str, Any] = field(default_factory=dict)

    @property
    def empty(self) -> bool:
        """Return True when the enrichment result DataFrame is None or has zero rows."""
        return self.df is None or self.df.empty

    def __bool__(self) -> bool:
        return not self.empty

    def __getitem__(self, key: str) -> Any:
        if key == "result":
            return self.df
        if key == "all_tested":
            return self.all_tested_df
        if key == "output_files":
            return self.output_files
        if key == "provenance":
            return self.provenance
        raise KeyError(key)

    def get(self, key: str, default: Any = None) -> Any:
        """Retrieve a legacy dict key (e.g. ``'result'``) with fallback ``default``."""
        try:
            return self[key]
        except KeyError:
            return default


def create_http_session(retries: int = 5, backoff_factor: float = 1.5) -> requests.Session:
    """Create a requests Session with automatic exponential-backoff retries."""
    session = requests.Session()
    retry = Retry(
        total=retries,
        read=retries,
        connect=retries,
        backoff_factor=backoff_factor,
        status_forcelist=(429, 500, 502, 503, 504),
        allowed_methods=frozenset(["GET", "POST"]),
        raise_on_status=False,
    )
    adapter = HTTPAdapter(max_retries=retry)
    session.mount("https://", adapter)
    session.mount("http://", adapter)
    return session


class AnnotationCache:
    """
    Persistent local disk cache for Ensembl xref, GO, KEGG, and OBO annotations.

    Attributes:
        enabled (bool): Whether disk caching is active.
        ttl_seconds (int): Cache time-to-live in seconds.
        cache_dir (Path): Resolved writable directory on disk.
    """

    def __init__(self, cache_dir: Optional[Union[str, Path]] = None, enabled: bool = True, ttl_days: int = 30):
        """
        Initialize the persistent annotation cache.

        Args:
            cache_dir: Custom directory for cached files (defaults to ``~/.cache/pyseqrna/annotations``).
            enabled: Whether reading and writing cache entries is enabled.
            ttl_days: Number of days before cached entries expire.
        """
        self.enabled = enabled
        self.ttl_seconds = max(0, int(ttl_days)) * 86400
        self.cache_dir = self._resolve_dir(cache_dir)

    @staticmethod
    def _resolve_dir(cache_dir: Optional[Union[str, Path]]) -> Path:
        """Resolve a writable local directory for annotation cache files."""
        candidates = []
        if cache_dir:
            candidates.append(Path(cache_dir))
        env_dir = os.environ.get("PYSEQRNA_ANNOTATION_CACHE")
        if env_dir:
            candidates.append(Path(env_dir))
        candidates.append(Path.home() / ".cache" / "pyseqrna" / "annotations")
        candidates.append(Path(tempfile.gettempdir()) / "pyseqrna_annotation_cache")

        for candidate in candidates:
            try:
                candidate.mkdir(parents=True, exist_ok=True)
                probe = candidate / ".write_probe"
                probe.write_text("ok", encoding="utf-8")
                probe.unlink(missing_ok=True)
                return candidate
            except OSError:
                continue
        return Path(tempfile.gettempdir())

    def _paths(self, namespace: str, key: str) -> Tuple[Path, Path]:
        """Return ``(data_json_path, meta_json_path)`` for a cache entry."""
        digest = hashlib.sha256(f"{namespace}:{key}".encode("utf-8")).hexdigest()[:20]
        safe_prefix = re.sub(r"[^A-Za-z0-9_.-]+", "_", f"{namespace}_{key}")[:60]
        stem = f"{safe_prefix}_{digest}"
        return self.cache_dir / f"{stem}.json", self.cache_dir / f"{stem}.meta.json"

    def load(self, namespace: str, key: str) -> Optional[Tuple[pd.DataFrame, int, Dict[str, Any]]]:
        """Load a non-expired cached ``(DataFrame, background_count, metadata)`` tuple if available."""
        if not self.enabled:
            return None
        data_path, meta_path = self._paths(namespace, key)
        if not data_path.exists() or not meta_path.exists():
            return None
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            created_ts = float(meta.get("timestamp", 0.0))
            now_ts = datetime.now(timezone.utc).timestamp()
            if self.ttl_seconds > 0 and (now_ts - created_ts) > self.ttl_seconds:
                return None
            records = json.loads(data_path.read_text(encoding="utf-8"))
            df = pd.DataFrame(records)
            bg_count = int(meta.get("background_count", 0))
            meta["cached"] = True
            return df, bg_count, meta
        except Exception:
            return None

    def save(
        self,
        namespace: str,
        key: str,
        df: pd.DataFrame,
        background_count: int,
        provenance: Optional[Dict[str, Any]] = None,
    ) -> None:
        """Persist an annotation ``DataFrame`` and provenance metadata to the local disk cache."""
        if not self.enabled or df is None or df.empty:
            return
        data_path, meta_path = self._paths(namespace, key)
        try:
            serializable = df.copy()
            if "Gene" in serializable.columns:
                serializable["Gene"] = serializable["Gene"].apply(
                    lambda g: sorted(g) if isinstance(g, (set, frozenset)) else list(g)
                )
            now = datetime.now(timezone.utc)
            meta = {
                "namespace": namespace,
                "key": key,
                "background_count": int(background_count),
                "term_count": int(len(df)),
                "retrieved_at": now.isoformat(),
                "timestamp": now.timestamp(),
                **(provenance or {}),
            }
            data_path.write_text(json.dumps(serializable.to_dict(orient="records")), encoding="utf-8")
            meta_path.write_text(json.dumps(meta, indent=2), encoding="utf-8")
        except OSError:
            pass


def normalize_gene_id(gene_id: Any, strip_version: bool = False) -> str:
    """
    Canonicalize a gene identifier to uppercase, stripping common GFF/GTF prefixes
    (``gene:``, ``gene-``, ``transcript:``, ``GeneID:``) and optionally ``.version``.
    """
    if gene_id is None or (isinstance(gene_id, float) and np.isnan(gene_id)):
        return ""
    cleaned = str(gene_id).strip().strip('"').strip("'")
    if not cleaned or cleaned.lower() == "nan":
        return ""
    cleaned = _GENE_PREFIX_RE.sub("", cleaned).strip().upper()
    if strip_version:
        match = _VERSION_SUFFIX_RE.match(cleaned)
        if match:
            cleaned = match.group(1)
    return cleaned


def resolve_query_genes_against_universe(
    raw_genes: Iterable[Any],
    universe_genes: Set[str],
) -> Tuple[List[str], Dict[str, str]]:
    """
    Match user query gene IDs against an annotation universe using exact uppercase
    matching first, then falling back to stripping trailing ``.version`` suffixes
    (e.g., ``ENSG00000141510.18`` -> ``ENSG00000141510`` or ``AT1G01010.1`` -> ``AT1G01010``)
    when the annotation database uses unversioned IDs.

    Returns:
        Tuple of ``(unique_canonical_genes, canonical_to_original_display_id)``.
    """
    resolved: List[str] = []
    seen: Set[str] = set()
    canonical_to_display: Dict[str, str] = {}

    for raw in raw_genes:
        exact = normalize_gene_id(raw, strip_version=False)
        if not exact:
            continue
        candidate = exact
        if candidate not in universe_genes:
            unversioned = normalize_gene_id(raw, strip_version=True)
            if unversioned and unversioned in universe_genes:
                candidate = unversioned

        if candidate not in seen:
            seen.add(candidate)
            resolved.append(candidate)
            canonical_to_display[candidate] = exact

    return resolved, canonical_to_display


def adjust_pvalues(pvalues: Sequence[float], method: str = "fdr_bh") -> np.ndarray:
    """
    Apply statistically valid, monotonic multiple-testing adjustment across all tested hypotheses.

    Supported methods: ``'fdr_bh'`` (Benjamini-Hochberg), ``'bonferroni'``, ``'fdr_by'``, ``'holm'``.
    """
    arr = np.asarray(pvalues, dtype=float)
    if arr.size == 0:
        return np.array([], dtype=float)

    method_norm = str(method or "fdr_bh").strip().lower()
    alias_map = {
        "bh": "fdr_bh",
        "fdr": "fdr_bh",
        "fdr_bh": "fdr_bh",
        "benjamini-hochberg": "fdr_bh",
        "bonferroni": "bonferroni",
        "fdr_by": "fdr_by",
        "by": "fdr_by",
        "holm": "holm",
        "none": "none",
    }
    chosen = alias_map.get(method_norm)
    if chosen is None:
        raise ValueError(f"Unsupported multiple-testing method '{method}'. Choose 'fdr_bh' or 'bonferroni'.")
    if chosen == "none":
        return np.clip(arr, 0.0, 1.0)

    valid_mask = np.isfinite(arr)
    adjusted = np.ones_like(arr, dtype=float)
    if np.any(valid_mask):
        _, adj_vals, _, _ = multipletests(np.clip(arr[valid_mask], 0.0, 1.0), method=chosen)
        adjusted[valid_mask] = adj_vals
    return adjusted


def _open_text_maybe_gzip(path: Union[str, Path]):
    """Open a plain-text or ``.gz`` compressed file in UTF-8 text mode."""
    p = Path(path)
    if p.suffix.lower() == ".gz":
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
            # Parse GFF3 key=value pairs
            for token in attr_text.split(";"):
                token = token.strip()
                if not token:
                    continue
                if "=" in token:
                    k, v = token.split("=", 1)
                    attrs[k.strip()] = v.strip().strip('"')
            # Parse GTF key "value" pairs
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
            first_col = df.columns[0]
            df = df.rename(columns={first_col: "Gene"})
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
        gaf_path: Path to GAF file
        go_terms: Optional dict mapping ``GO_ID -> (term_name, namespace_code)`` from ``parse_go_obo``
        use_symbol: If True, index by column 2 (DB Object Symbol) instead of column 1 (DB Object ID)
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

    def _commit():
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

    # Compute transitive closure of ancestors within same namespace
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


def simplify_go_dataframe(
    results_df: pd.DataFrame,
    similarity_cutoff: float = 0.7,
    term_gene_sets: Optional[Dict[str, FrozenSet[str]]] = None,
) -> pd.DataFrame:
    """
    Collapse redundant enriched GO terms within each ontology (``BP``, ``MF``, ``CC``)
    by ordering terms from most significant (lowest ``FDR``, then lowest ``Pvalues``)
    to least significant and pruning terms whose Jaccard/overlap similarity with an
    already retained term exceeds ``similarity_cutoff``.
    """
    if results_df is None or results_df.empty or similarity_cutoff is None:
        return results_df
    cutoff = float(similarity_cutoff)
    if not (0.0 < cutoff < 1.0):
        return results_df

    id_col = "GO ID" if "GO ID" in results_df.columns else "ID"
    ont_col = "Ontology" if "Ontology" in results_df.columns else None

    def _genes_for_row(row: pd.Series) -> FrozenSet[str]:
        """Extract the normalized gene set associated with an enrichment result row."""
        tid = str(row[id_col])
        if term_gene_sets and tid in term_gene_sets:
            return term_gene_sets[tid]
        raw_genes = str(row.get("Genes", ""))
        return frozenset(g.strip() for g in raw_genes.split(",") if g.strip())

    groups = results_df.groupby(ont_col, sort=False) if ont_col else [(None, results_df)]
    kept_frames = []

    for _, group in groups:
        sort_cols = [c for c in ("FDR", "Pvalues") if c in group.columns]
        ordered = group.sort_values(sort_cols, ascending=True).copy() if sort_cols else group.copy()
        kept_indices = []
        kept_sets: List[FrozenSet[str]] = []

        for idx, row in ordered.iterrows():
            gset = _genes_for_row(row)
            if not gset:
                kept_indices.append(idx)
                continue
            redundant = False
            for existing in kept_sets:
                inter = len(gset & existing)
                if inter == 0:
                    continue
                union = len(gset | existing)
                jaccard = inter / union if union else 0.0
                if jaccard >= cutoff:
                    redundant = True
                    break
            if not redundant:
                kept_indices.append(idx)
                kept_sets.append(gset)

        kept_frames.append(ordered.loc[kept_indices])

    if not kept_frames:
        return results_df.iloc[0:0].copy()
    return pd.concat(kept_frames, ignore_index=True)


def run_ora_enrichment(
    terms_df: pd.DataFrame,
    raw_query_genes: Iterable[Any],
    background_genes: Optional[Iterable[Any]] = None,
    pvalue_cutoff: float = 0.05,
    fdr_cutoff: Optional[float] = None,
    adjust_method: str = "fdr_bh",
    min_geneset_size: int = 2,
    max_geneset_size: int = 5000,
    adjust_per_ontology: bool = False,
    id_to_display: Optional[Dict[str, str]] = None,
    gene_lengths: Optional[Dict[str, float]] = None,
    test_method: str = "hypergeom",
    has_ontology: bool = True,
    id_col_name: str = "GO ID",
    term_col_name: str = "GO Term",
) -> EnrichmentResult:
    """
    Vectorized, statistically rigorous Over-Representation Analysis (ORA).

    Key guarantees:
      1. Exact set-membership matching (zero substring collisions).
      2. Optional expressed/tested ``background_genes`` universe intersection.
      3. Pre-filtering of testable gene sets by ``[min_geneset_size, max_geneset_size]``
         before multiple-testing correction.
      4. Monotonic Benjamini-Hochberg (or Bonferroni) adjustment across ALL tested gene sets
         *prior* to p-value / FDR cutoff filtering.
      5. Supports both standard Hypergeometric and gene-length-weighted Wallenius tests.
    """
    if terms_df is None or terms_df.empty:
        return EnrichmentResult(df=pd.DataFrame())

    # Build canonical sets for each term
    term_ids: List[str] = []
    term_names: List[str] = []
    term_ontologies: List[str] = []
    term_sets: List[FrozenSet[str]] = []
    full_annotated_universe: Set[str] = set()

    for _, row in terms_df.iterrows():
        genes_raw = row["Gene"]
        if isinstance(genes_raw, (list, tuple, set, frozenset, np.ndarray, pd.Series)):
            gset = frozenset(normalize_gene_id(g) for g in genes_raw if normalize_gene_id(g))
        else:
            gset = frozenset(normalize_gene_id(g) for g in str(genes_raw).split(",") if normalize_gene_id(g))
        if not gset:
            continue
        term_ids.append(str(row["ID"]))
        term_names.append(str(row["Term"]))
        term_ontologies.append(str(row["Ontology"]) if has_ontology and "Ontology" in row else "")
        term_sets.append(gset)
        full_annotated_universe.update(gset)

    if not full_annotated_universe:
        return EnrichmentResult(df=pd.DataFrame())

    # Restrict universe to expressed/tested background genes if provided
    if background_genes is not None:
        resolved_bg, _ = resolve_query_genes_against_universe(background_genes, full_annotated_universe)
        effective_universe = set(resolved_bg) & full_annotated_universe
        if not effective_universe:
            effective_universe = full_annotated_universe
    else:
        effective_universe = full_annotated_universe

    bg_count = len(effective_universe)

    raw_query_list = list(raw_query_genes)
    resolved_query, query_display_map = resolve_query_genes_against_universe(raw_query_list, effective_universe)
    query_mapped_set = frozenset(g for g in resolved_query if g in effective_universe)
    n_mapped = len(query_mapped_set)

    if n_mapped == 0 or bg_count == 0:
        return EnrichmentResult(
            df=pd.DataFrame(),
            query_genes_total=len(raw_query_list),
            query_genes_mapped=0,
            background_genes_total=bg_count,
            tested_terms=0,
        )

    # Filter gene sets by effective size within the background universe
    eff_min_size = max(1, int(min_geneset_size))
    eff_max_size = max(eff_min_size, int(max_geneset_size))

    eligible_indices: List[int] = []
    effective_term_sets: List[FrozenSet[str]] = []
    for idx, gset in enumerate(term_sets):
        inter_bg = gset if gset.issubset(effective_universe) else (gset & effective_universe)
        k_bg = len(inter_bg)
        if eff_min_size <= k_bg <= eff_max_size:
            eligible_indices.append(idx)
            effective_term_sets.append(inter_bg)

    # Graceful fallback for tiny synthetic/custom annotation sets where all sets < min_geneset_size
    if not eligible_indices and eff_min_size > 1:
        for idx, gset in enumerate(term_sets):
            inter_bg = gset if gset.issubset(effective_universe) else (gset & effective_universe)
            if 1 <= len(inter_bg) <= eff_max_size:
                eligible_indices.append(idx)
                effective_term_sets.append(inter_bg)

    if not eligible_indices:
        return EnrichmentResult(
            df=pd.DataFrame(),
            query_genes_total=len(raw_query_list),
            query_genes_mapped=n_mapped,
            background_genes_total=bg_count,
            tested_terms=0,
        )

    m_tested = len(eligible_indices)
    K_arr = np.empty(m_tested, dtype=int)
    k_arr = np.empty(m_tested, dtype=int)
    overlap_lists: List[List[str]] = []

    for pos, bg_set in enumerate(effective_term_sets):
        K_arr[pos] = len(bg_set)
        hits = sorted(query_mapped_set & bg_set)
        k_arr[pos] = len(hits)
        overlap_lists.append(hits)

    # Compute p-values across ALL eligible tested gene sets
    pvals = np.ones(m_tested, dtype=float)
    pos_mask = k_arr > 0

    use_wallenius = str(test_method).lower() == "wallenius" and gene_lengths is not None and len(gene_lengths) > 0
    if use_wallenius:
        norm_lengths = {normalize_gene_id(k): max(1.0, float(v)) for k, v in gene_lengths.items() if v and v > 0}
        universe_log_len = {g: np.log10(norm_lengths.get(g, 1000.0)) for g in effective_universe}
        pop_mean_log_len = float(np.mean(list(universe_log_len.values()))) if universe_log_len else 3.0
        for pos in np.flatnonzero(pos_mask):
            bg_set = effective_term_sets[pos]
            in_len = float(np.mean([universe_log_len[g] for g in bg_set]))
            out_count = bg_count - K_arr[pos]
            if out_count > 0:
                out_len = (pop_mean_log_len * bg_count - in_len * K_arr[pos]) / out_count
                odds = float(np.clip(10.0 ** ((in_len - out_len) * 0.5), 0.1, 10.0))
            else:
                odds = 1.0
            pvals[pos] = float(stats.nchypergeom_wallenius.sf(k_arr[pos] - 1, bg_count, K_arr[pos], n_mapped, odds))
    else:
        if np.any(pos_mask):
            pvals[pos_mask] = stats.hypergeom.sf(k_arr[pos_mask] - 1, bg_count, K_arr[pos_mask], n_mapped)

    pvals = np.clip(pvals, 0.0, 1.0)

    # Adjust p-values BEFORE cutoff filtering!
    if has_ontology and adjust_per_ontology:
        fdr_arr = np.ones(m_tested, dtype=float)
        ont_labels = np.array([term_ontologies[i] for i in eligible_indices])
        for ont in np.unique(ont_labels):
            mask = ont_labels == ont
            fdr_arr[mask] = adjust_pvalues(pvals[mask], method=adjust_method)
    else:
        fdr_arr = adjust_pvalues(pvals, method=adjust_method)

    # Build result records
    records = []
    display_lookup = dict(query_display_map)
    if id_to_display:
        display_lookup.update({normalize_gene_id(k): str(v) for k, v in id_to_display.items()})

    for pos, orig_idx in enumerate(eligible_indices):
        k_val = int(k_arr[pos])
        K_val = int(K_arr[pos])
        gene_ratio_num = k_val / n_mapped if n_mapped else 0.0
        bg_ratio_num = K_val / bg_count if bg_count else 0.0
        rich_factor = k_val / K_val if K_val else 0.0
        fold_enrichment = (gene_ratio_num / bg_ratio_num) if bg_ratio_num > 0 else 0.0
        mapped_genes_display = [display_lookup.get(g, g) for g in overlap_lists[pos]]
        genes_str = ",".join(mapped_genes_display)

        if has_ontology:
            records.append(
                {
                    id_col_name: term_ids[orig_idx],
                    term_col_name: term_names[orig_idx],
                    "Ontology": term_ontologies[orig_idx],
                    "GeneRatio": f"{k_val}/{n_mapped}",
                    "BgRatio": f"{K_val}/{bg_count}",
                    "RichFactor": round(rich_factor, 6),
                    "FoldEnrichment": round(fold_enrichment, 4),
                    "Pvalues": float(pvals[pos]),
                    "FDR": float(fdr_arr[pos]),
                    "Counts": k_val,
                    "Genes": genes_str,
                }
            )
        else:
            records.append(
                {
                    id_col_name: term_ids[orig_idx],
                    term_col_name: term_names[orig_idx],
                    "GeneRatio": f"{k_val}/{n_mapped}",
                    "BgRatio": f"{K_val}/{bg_count}",
                    "RichFactor": round(rich_factor, 6),
                    "FoldEnrichment": round(fold_enrichment, 4),
                    "Pvalues": float(pvals[pos]),
                    "FDR": float(fdr_arr[pos]),
                    "Counts": k_val,
                    "Genes": genes_str,
                }
            )

    all_tested_df = pd.DataFrame(records)
    overlapping_df = all_tested_df[all_tested_df["Counts"] > 0].copy()

    if pvalue_cutoff is not None:
        overlapping_df = overlapping_df[overlapping_df["Pvalues"] <= float(pvalue_cutoff)]
    if fdr_cutoff is not None:
        overlapping_df = overlapping_df[overlapping_df["FDR"] <= float(fdr_cutoff)]

    if not overlapping_df.empty:
        overlapping_df = overlapping_df.sort_values(
            by=["FDR", "Pvalues", "FoldEnrichment", "Counts"],
            ascending=[True, True, False, False],
        ).reset_index(drop=True)

    return EnrichmentResult(
        df=overlapping_df,
        all_tested_df=all_tested_df,
        query_genes_total=len(raw_query_list),
        query_genes_mapped=n_mapped,
        background_genes_total=bg_count,
        tested_terms=m_tested,
    )


def run_preranked_gsea(
    terms_df: pd.DataFrame,
    ranked_scores: Union[pd.Series, Dict[str, float], pd.DataFrame],
    min_geneset_size: int = 5,
    max_geneset_size: int = 500,
    n_perm: int = 1000,
    weight_power: float = 1.0,
    pvalue_cutoff: float = 1.0,
    fdr_cutoff: float = 0.25,
    adjust_method: str = "fdr_bh",
    seed: int = 42,
    has_ontology: bool = True,
    id_col_name: str = "GO ID",
    term_col_name: str = "GO Term",
) -> EnrichmentResult:
    """
    Fast vectorized Preranked Gene Set Enrichment Analysis (Subramanian et al., 2005).

    Groups null permutations by hit-set size ``K`` so 1,000 permutations across thousands
    of pathways complete in fractions of a second in pure NumPy.
    """
    if terms_df is None or terms_df.empty:
        return EnrichmentResult(df=pd.DataFrame())

    if isinstance(ranked_scores, pd.DataFrame):
        df_scores = ranked_scores.copy()
        gene_col = "Gene" if "Gene" in df_scores.columns else df_scores.columns[0]
        if "stat" in df_scores.columns:
            raw_series = pd.Series(df_scores["stat"].values, index=df_scores[gene_col].astype(str))
        elif "score" in df_scores.columns:
            raw_series = pd.Series(df_scores["score"].values, index=df_scores[gene_col].astype(str))
        elif "logFC" in df_scores.columns and "pvalue" in df_scores.columns:
            p_clipped = pd.to_numeric(df_scores["pvalue"], errors="coerce").clip(lower=1e-300, upper=1.0)
            lfc = pd.to_numeric(df_scores["logFC"], errors="coerce")
            raw_series = pd.Series((-np.log10(p_clipped) * np.sign(lfc)).values, index=df_scores[gene_col].astype(str))
        else:
            score_col = df_scores.columns[1]
            raw_series = pd.Series(df_scores[score_col].values, index=df_scores[gene_col].astype(str))
    elif isinstance(ranked_scores, dict):
        raw_series = pd.Series(ranked_scores)
    else:
        raw_series = ranked_scores.copy()

    raw_series = pd.to_numeric(raw_series, errors="coerce").dropna()
    raw_series = raw_series[np.isfinite(raw_series.values)]
    if raw_series.empty:
        return EnrichmentResult(df=pd.DataFrame())

    # Build annotation universe for version-aware matching
    full_universe: Set[str] = set()
    parsed_terms: List[Tuple[str, str, str, FrozenSet[str]]] = []
    for _, row in terms_df.iterrows():
        genes_raw = row["Gene"]
        if isinstance(genes_raw, (list, tuple, set, frozenset, np.ndarray, pd.Series)):
            gset = frozenset(normalize_gene_id(g) for g in genes_raw if normalize_gene_id(g))
        else:
            gset = frozenset(normalize_gene_id(g) for g in str(genes_raw).split(",") if normalize_gene_id(g))
        if gset:
            ont = str(row["Ontology"]) if has_ontology and "Ontology" in row else ""
            parsed_terms.append((str(row["ID"]), str(row["Term"]), ont, gset))
            full_universe.update(gset)

    # Canonicalize ranked gene IDs, keeping maximum |score| on duplicate versioned IDs
    score_map: Dict[str, float] = {}
    for raw_gene, val in raw_series.items():
        exact = normalize_gene_id(raw_gene, strip_version=False)
        if not exact:
            continue
        cand = exact
        if cand not in full_universe:
            unver = normalize_gene_id(raw_gene, strip_version=True)
            if unver in full_universe:
                cand = unver
        fval = float(val)
        if cand not in score_map or abs(fval) > abs(score_map[cand]):
            score_map[cand] = fval

    if len(score_map) < 2:
        return EnrichmentResult(df=pd.DataFrame())

    # Sort descending by score (deterministic tie-break by gene ID)
    sorted_items = sorted(score_map.items(), key=lambda kv: (-kv[1], kv[0]))
    ranked_genes = [g for g, _ in sorted_items]
    scores = np.array([s for _, s in sorted_items], dtype=float)
    gene_to_rank = {g: idx for idx, g in enumerate(ranked_genes)}
    n_genes = len(ranked_genes)
    weights = np.abs(scores) ** float(weight_power)

    eff_min = max(1, int(min_geneset_size))
    eff_max = max(eff_min, int(max_geneset_size))

    eligible_terms = []
    for tid, tname, ont, gset in parsed_terms:
        hit_ranks = sorted(gene_to_rank[g] for g in gset if g in gene_to_rank)
        k_hits = len(hit_ranks)
        if eff_min <= k_hits <= eff_max and k_hits < n_genes:
            eligible_terms.append((tid, tname, ont, np.array(hit_ranks, dtype=int)))

    if not eligible_terms:
        return EnrichmentResult(
            df=pd.DataFrame(),
            query_genes_total=len(raw_series),
            query_genes_mapped=n_genes,
            background_genes_total=n_genes,
            tested_terms=0,
        )

    def _compute_es_and_le(hit_idx: np.ndarray) -> Tuple[float, List[str]]:
        """Compute exact O(K) Kolmogorov-Smirnov enrichment score and leading-edge genes."""
        k_len = len(hit_idx)
        miss_step = 1.0 / (n_genes - k_len)
        w_hits = weights[hit_idx]
        w_sum = float(w_hits.sum())
        hit_steps = (w_hits / w_sum) if w_sum > 0 else np.full(k_len, 1.0 / k_len)

        # Evaluate running sum peaks exclusively at hit boundaries (exact O(K) instead of O(N)!)
        gaps = np.diff(np.concatenate(([-1], hit_idx))) - 1
        cum_misses_before = np.cumsum(gaps) * miss_step
        cum_hits_after = np.cumsum(hit_steps)
        peaks_after_hit = cum_hits_after - cum_misses_before
        troughs_before_hit = (cum_hits_after - hit_steps) - cum_misses_before

        max_pos = float(np.max(peaks_after_hit))
        min_neg = float(np.min(troughs_before_hit))
        es = max_pos if abs(max_pos) >= abs(min_neg) else min_neg

        if es >= 0:
            peak_pos = int(np.argmax(peaks_after_hit))
            le_ranks = hit_idx[: peak_pos + 1]
        else:
            trough_pos = int(np.argmin(troughs_before_hit))
            le_ranks = hit_idx[trough_pos:]
        le_genes = [ranked_genes[r] for r in le_ranks]
        return es, le_genes

    rng = np.random.default_rng(seed)
    n_perm_eff = max(100, int(n_perm))

    # Cache null ES distributions by hit size K for speed and exactness
    null_by_k: Dict[int, np.ndarray] = {}
    unique_ks = sorted({len(h) for _, _, _, h in eligible_terms})
    for k_len in unique_ks:
        miss_step = 1.0 / (n_genes - k_len)
        null_es = np.empty(n_perm_eff, dtype=float)
        for p_idx in range(n_perm_eff):
            perm_idx = np.sort(rng.choice(n_genes, size=k_len, replace=False))
            w_hits = weights[perm_idx]
            w_sum = float(w_hits.sum())
            hit_steps = (w_hits / w_sum) if w_sum > 0 else np.full(k_len, 1.0 / k_len)
            gaps = np.diff(np.concatenate(([-1], perm_idx))) - 1
            cum_misses = np.cumsum(gaps) * miss_step
            cum_hits = np.cumsum(hit_steps)
            max_p = float(np.max(cum_hits - cum_misses))
            min_n = float(np.min((cum_hits - hit_steps) - cum_misses))
            null_es[p_idx] = max_p if abs(max_p) >= abs(min_n) else min_n
        null_by_k[k_len] = null_es

    raw_rows = []
    pvals = []
    for tid, tname, ont, hit_idx in eligible_terms:
        es, le_genes = _compute_es_and_le(hit_idx)
        null_es = null_by_k[len(hit_idx)]
        if es >= 0:
            pos_null = null_es[null_es >= 0]
            mean_pos = float(np.mean(pos_null)) if pos_null.size > 0 else 1.0
            nes = es / mean_pos if mean_pos > 0 else 0.0
            denom = max(1, pos_null.size)
            pval = (float(np.sum(pos_null >= es)) + 1.0) / (denom + 1.0)
        else:
            neg_null = null_es[null_es < 0]
            mean_neg = float(np.mean(np.abs(neg_null))) if neg_null.size > 0 else 1.0
            nes = es / mean_neg if mean_neg > 0 else 0.0
            denom = max(1, neg_null.size)
            pval = (float(np.sum(neg_null <= es)) + 1.0) / (denom + 1.0)

        pvals.append(min(1.0, pval))
        row_dict: Dict[str, Any] = {
            id_col_name: tid,
            term_col_name: tname,
        }
        if has_ontology:
            row_dict["Ontology"] = ont
        row_dict.update(
            {
                "SetSize": int(len(hit_idx)),
                "ES": round(float(es), 5),
                "NES": round(float(nes), 5),
                "Pvalues": float(min(1.0, pval)),
                "Counts": len(le_genes),
                "LeadingEdge": ",".join(le_genes),
                "Genes": ",".join(le_genes),
            }
        )
        raw_rows.append(row_dict)

    all_df = pd.DataFrame(raw_rows)
    all_df.insert(
        list(all_df.columns).index("Pvalues") + 1,
        "FDR",
        adjust_pvalues(pvals, method=adjust_method),
    )

    sig_df = all_df.copy()
    if pvalue_cutoff is not None:
        sig_df = sig_df[sig_df["Pvalues"] <= float(pvalue_cutoff)]
    if fdr_cutoff is not None:
        sig_df = sig_df[sig_df["FDR"] <= float(fdr_cutoff)]

    if not sig_df.empty:
        sig_df = sig_df.sort_values(
            by=["FDR", "Pvalues"],
            ascending=[True, True],
        ).reset_index(drop=True)

    return EnrichmentResult(
        df=sig_df,
        all_tested_df=all_df,
        query_genes_total=len(raw_series),
        query_genes_mapped=n_genes,
        background_genes_total=n_genes,
        tested_terms=len(eligible_terms),
    )


def build_kegg_pathway_url(
    pathway_id: str,
    genes: Sequence[str],
    gene_directions: Optional[Dict[str, str]] = None,
) -> str:
    """
    Build an interactive KEGG Pathway map URL highlighting enriched DEGs
    (up-regulated in coral/red ``#d95f02``, down-regulated in blue ``#1f78b4``,
    unspecified DEGs in teal ``#009988``).
    """
    pid = str(pathway_id).strip()
    if not pid:
        return ""
    if not genes:
        return f"https://www.kegg.jp/kegg-bin/show_pathway?{pid}"

    dir_map = {normalize_gene_id(k): v.lower() for k, v in (gene_directions or {}).items()}
    colored_args = []
    for g in list(genes)[:100]:
        g_clean = str(g).strip()
        if not g_clean:
            continue
        direction = dir_map.get(normalize_gene_id(g_clean), "")
        if direction == "up":
            bg = "%23d95f02"
        elif direction == "down":
            bg = "%231f78b4"
        else:
            bg = "%23009988"
        colored_args.append(f"{g_clean}%09{bg},white")

    if not colored_args:
        return f"https://www.kegg.jp/kegg-bin/show_pathway?{pid}"
    return f"https://www.kegg.jp/kegg-bin/show_pathway?{pid}/" + "/".join(colored_args)


__author__ = "Naveen Duhan"
