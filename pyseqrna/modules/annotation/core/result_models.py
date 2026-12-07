#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Enrichment Result Containers, Caching, HTTP Transport, and ID Normalization

This module defines the core data structures, persistent disk cache, retry-configured
HTTP session builder, version-aware gene identifier normalization utilities, and
KEGG pathway viewer URL builder shared across PySeqRNA's functional annotation
and enrichment engines.

Features:
    - ``EnrichmentResult`` dataclass supporting both attribute and legacy dict access
    - ``AnnotationCache`` persistent local JSON/metadata cache with configurable TTL
    - ``create_http_session`` exponential-backoff ``requests.Session`` factory
    - Version-aware and prefix-stripping gene ID canonicalization and universe matching
    - Interactive KEGG Pathway map URL builder with Up/Down regulation highlighting

Configuration:
    Configured via constructor arguments on ``AnnotationCache`` (``cache_dir``,
    ``enabled``, ``ttl_days``), the ``PYSEQRNA_ANNOTATION_CACHE`` environment variable,
    and parameters passed to helper functions.

Dependencies:
    - numpy
    - pandas
    - requests
    - urllib3

Classes / Functions / Exceptions:
    - HTTP_TIMEOUT_SECONDS: Default HTTP request timeout in seconds.
    - EnrichmentResult: Structured return container for ORA and GSEA enrichment runs.
    - create_http_session: Construct a retry-enabled requests Session.
    - AnnotationCache: Persistent local disk cache for functional annotation tables.
    - normalize_gene_id: Canonicalize versioned and prefixed gene identifiers.
    - resolve_query_genes_against_universe: Match query gene IDs against an annotation universe.
    - build_kegg_pathway_url: Build interactive KEGG Pathway map URLs with DEG coloring.

:Created: November 19, 2025
:Updated: August 14, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import hashlib
import json
import os
import re
import tempfile
from dataclasses import dataclass, field
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

import numpy as np
import pandas as pd
import requests
from requests.adapters import HTTPAdapter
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
        """Return True when at least one enriched term is present in ``self.df``."""
        return not self.empty

    def __getitem__(self, key: str) -> Any:
        """Provide legacy dictionary-style key lookup over enrichment outputs."""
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
    """
    Create a ``requests.Session`` with automatic exponential-backoff retries.

    Args:
        retries: Maximum number of total, read, and connect retry attempts.
        backoff_factor: Exponential backoff multiplier applied between retry attempts.

    Returns:
        Configured ``requests.Session`` mounted for ``http://`` and ``https://``.
    """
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

__all__ = [
    "HTTP_TIMEOUT_SECONDS",
    "_VERSION_SUFFIX_RE",
    "_GENE_PREFIX_RE",
    "EnrichmentResult",
    "create_http_session",
    "AnnotationCache",
    "normalize_gene_id",
    "resolve_query_genes_against_universe",
    "build_kegg_pathway_url",
]
