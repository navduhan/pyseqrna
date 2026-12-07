#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl FTP Bundle Caching, GO OBO Retrieval, and GO Term Table Service

This module orchestrates downloading, disk caching, and in-memory memoization of
Ensembl FTP ``xref.tsv.gz`` bundles and ``go-basic.obo`` ontology graphs, as well
as converting raw xref GO annotations into namespace-annotated and evidence-filtered
gene-set DataFrames.

Features:
    - Content-addressed HTTP(S) download caching with atomic ``.part`` file replacement
    - Automatic ``go-basic.obo`` retrieval and disk caching with clean offline fallback
    - Evidence-filtered GO gene-set construction (``all``, ``experimental``, ``curated``/``no_iea``)
      with offline heuristic ``BP``/``MF``/``CC`` namespace classification
    - Two-tier caching (in-process ``_BUNDLE_MEM_CACHE`` + compressed ``bundle_<hash>.json.gz``)
      so GO, KEGG, Reactome, InterPro, Anatomy, and DE annotation reuse one parsed bundle

Configuration:
    Configured via species, assembly/version selectors, ``xref_file``, ``gff_path``,
    ``cache_dir``, ``use_cache``, and ``interactive`` parameters passed to
    ``load_ensembl_xref_bundle`` and ``build_go_terms_from_xref``.

Dependencies:
    - pandas
    - Internal modules: ``pyseqrna.modules.annotation.core``,
      ``pyseqrna.modules.annotation.ensembl.catalog``,
      ``pyseqrna.modules.annotation.ensembl.xref_parser``

Classes / Functions / Exceptions:
    - GO_BASIC_OBO_URL: Official Gene Ontology Consortium ``go-basic.obo`` URL.
    - ensure_cached_file: Download and cache a remote HTTP(S) file or validate a local path.
    - ensure_go_obo: Load or download and parse ``go-basic.obo`` into terms and ancestors.
    - build_go_terms_from_xref: Build GO term DataFrames with OBO namespaces and evidence filters.
    - load_ensembl_xref_bundle: Resolve, download, cache, and parse Ensembl xref bundles.

:Created: May 2, 2026
:Updated: November 3, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import hashlib
import json
import logging
import os
import shutil
from pathlib import Path
from typing import Any, Dict, Optional, Set, Tuple

import pandas as pd

from ..core import HTTP_TIMEOUT_SECONDS, AnnotationCache, parse_go_obo
from .catalog import EnsemblFTPError, EnsemblFTPResolver, EnsemblXrefBundle
from .xref_parser import EXPERIMENTAL_GO_EVIDENCE, parse_xref_tsv_file

GO_BASIC_OBO_URL = "https://current.geneontology.org/ontology/go-basic.obo"

_BUNDLE_MEM_CACHE: Dict[str, EnsemblXrefBundle] = {}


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
    try:
        with session.get(url_or_path, stream=True, timeout=max(HTTP_TIMEOUT_SECONDS, 120)) as resp:
            resp.raise_for_status()
            with open(tmp_dest, "wb") as out_fh:
                shutil.copyfileobj(resp.raw, out_fh)
        os.replace(tmp_dest, dest)
    except Exception as exc:
        tmp_dest.unlink(missing_ok=True)
        if isinstance(exc, EnsemblFTPError):
            raise
        raise EnsemblFTPError(f"Failed to download annotation file {url_or_path}: {exc}") from exc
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

    tmp_obo = obo_cache_dir / "go-basic.obo.part"
    try:
        obo_cache_dir.mkdir(parents=True, exist_ok=True)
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
        tmp_obo.unlink(missing_ok=True)
        logger.warning(
            f"Could not download go-basic.obo ({exc}); using offline GO term names and heuristic namespaces."
        )
        return None, None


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

    df: pd.DataFrame = go_records_df.copy()
    ev_mode = str(evidence_filter or "all").strip().lower()
    if ev_mode in {"experimental", "exp"}:
        mask = pd.Series(df["Evidence"]).astype(str).apply(
            lambda s: bool({c.strip() for c in s.split(";") if c.strip()} & EXPERIMENTAL_GO_EVIDENCE)
        )
        df = pd.DataFrame(df.loc[mask]).copy()
    elif ev_mode in {"curated", "no_iea", "non_iea"}:

        def _has_non_iea(s: str) -> bool:
            """Return True when a semicolon-delimited evidence string contains a non-IEA code."""
            codes = {c.strip() for c in str(s).split(";") if c.strip()}
            return bool(codes - {"IEA"})

        df = pd.DataFrame(df.loc[pd.Series(df["Evidence"]).astype(str).apply(_has_non_iea)]).copy()

    if df.empty:
        return pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 0

    bg_count = int(pd.Series(df["Gene"]).nunique())
    grouped = df.groupby("GO_ID")["Gene"].apply(lambda s: sorted(set(s)))
    dedup_df = df.drop_duplicates(subset=["GO_ID"])
    first_desc: Dict[str, str] = {
        str(k): str(v) for k, v in zip(dedup_df["GO_ID"], dedup_df["Term"])
    }

    rows = []
    for raw_go_id, genes in grouped.items():
        go_id = str(raw_go_id)
        if obo_terms and go_id in obo_terms:
            term_name, ont = obo_terms[go_id]
        else:
            term_name = str(first_desc.get(go_id) or go_id)
            ont = _heuristic_go_namespace(term_name)
        rows.append([go_id, term_name, ont, genes, len(genes)])

    return pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), bg_count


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


__author__ = "Naveen Duhan"

__all__ = [
    "GO_BASIC_OBO_URL",
    "_BUNDLE_MEM_CACHE",
    "_heuristic_go_namespace",
    "ensure_cached_file",
    "ensure_go_obo",
    "build_go_terms_from_xref",
    "load_ensembl_xref_bundle",
]
