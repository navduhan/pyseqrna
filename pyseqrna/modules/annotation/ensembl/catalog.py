#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl FTP Release Models, Bundled Species Catalog, and Version Resolver

This module defines the release metadata models (``EnsemblFTPError``,
``EnsemblReleaseSpec``, ``EnsemblXrefBundle``) and ``EnsemblFTPResolver``, which
resolves species names, NCBI Taxonomy IDs, GCA accessions, GFF3/GTF ``#!`` headers,
and interactive user selections against both PySeqRNA's bundled Ensembl organisms
catalog and the live Ensembl ``species.json`` index.

Features:
    - Four-tier assembly and geneset version resolution (explicit ``xref_file``,
      GFF3/GTF ``#!`` header matching, explicit ``ensembl_assembly`` / ``ensembl_version``,
      interactive ``ask`` prompt, or canonical reference default)
    - Instant offline lookup via bundled ``ensembl_organisms_catalog.json``
    - Dynamic fallback and persistent ``species_index.json.gz`` caching for 17,000+ organisms

Configuration:
    Configured via ``EnsemblFTPResolver`` constructor parameters (``cache_dir``,
    ``use_cache``, ``logger``) and ``resolve_release`` arguments.

Dependencies:
    - pandas
    - Internal modules: ``pyseqrna.utils.supported_species``, ``pyseqrna.modules.annotation.core``

Classes / Functions / Exceptions:
    - EnsemblFTPError: Exception raised on catalog lookup, download, or parsing failures.
    - EnsemblReleaseSpec: Resolved Ensembl FTP geneset release metadata container.
    - EnsemblXrefBundle: Parsed functional and cross-reference datasets from ``xref.tsv.gz``.
    - EnsemblFTPResolver: Resolves species, assembly, provider, and geneset version.

:Created: March 22, 2026
:Updated: October 17, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import gzip
import json
import logging
import os
import sys
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Set

import pandas as pd

from ....utils.supported_species import resolve_species_info
from ..core import HTTP_TIMEOUT_SECONDS, AnnotationCache, create_http_session

ENSEMBL_ORGANISMS_BASE_URL = "https://ftp.ebi.ac.uk/pub/ensemblorganisms/"
ENSEMBL_SPECIES_JSON_URL = "https://ftp.ebi.ac.uk/pub/ensemblorganisms/species.json"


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
    requested_version: str = ""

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
    """Return the filesystem path to the bundled ``ensembl_organisms_catalog.json`` file."""
    return Path(__file__).resolve().parents[3] / "param" / "ensembl_organisms_catalog.json"


class EnsemblFTPResolver:
    """
    Resolves species and optional assembly/version filters into an ``EnsemblReleaseSpec``
    using bundled and cached Ensembl ``species.json`` catalogs.
    """

    def __init__(
        self,
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
        logger: Optional[logging.Logger] = None,
    ):
        """Initialize the Ensembl FTP release resolver with cache and retry HTTP session."""
        self.logger = logger or logging.getLogger(__name__)
        self.cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self.session = create_http_session()
        self._bundled_catalog: Optional[Dict[str, Any]] = None

    def _load_bundled_catalog(self) -> Dict[str, Any]:
        """Load and memoize the bundled offline Ensembl organisms JSON catalog."""
        if self._bundled_catalog is not None:
            return self._bundled_catalog
        cat_path = _BundledCatalogPath()
        if cat_path.exists():
            try:
                loaded = json.loads(cat_path.read_text(encoding="utf-8"))
                if isinstance(loaded, dict):
                    self._bundled_catalog = loaded
                    return loaded
            except Exception as exc:
                self.logger.debug(f"Failed to read bundled Ensembl catalog: {exc}")
        self._bundled_catalog = {"base_url": ENSEMBL_ORGANISMS_BASE_URL, "species": {}}
        return self._bundled_catalog

    def _fetch_live_species_index(self, force_refresh: bool = False) -> Dict[str, Any]:
        """Fetch or load the cached global Ensembl ``species.json`` release catalog."""
        cache_file = self.cache.cache_dir / "ensembl_ftp" / "species_index.json.gz"
        if self.cache.enabled and not force_refresh and cache_file.exists() and cache_file.stat().st_size > 0:
            try:
                with gzip.open(cache_file, "rt", encoding="utf-8") as fh:
                    return json.load(fh)
            except Exception:
                pass

        self.logger.info(f"Downloading Ensembl organisms species index from {ENSEMBL_SPECIES_JSON_URL} ...")
        tmp_file = cache_file.with_suffix(".tmp.gz")
        try:
            resp = self.session.get(ENSEMBL_SPECIES_JSON_URL, timeout=max(HTTP_TIMEOUT_SECONDS, 120))
            resp.raise_for_status()
            data = resp.json()
            if not isinstance(data, dict):
                raise EnsemblFTPError("Unexpected non-dict JSON payload from Ensembl species index.")
            if self.cache.enabled:
                cache_file.parent.mkdir(parents=True, exist_ok=True)
                with gzip.open(tmp_file, "wt", encoding="utf-8") as fh:
                    json.dump(data, fh, separators=(",", ":"))
                os.replace(tmp_file, cache_file)
            return data
        except Exception as exc:
            tmp_file.unlink(missing_ok=True)
            if cache_file.exists() and cache_file.stat().st_size > 0:
                try:
                    with gzip.open(cache_file, "rt", encoding="utf-8") as fh:
                        cached_data = json.load(fh)
                    if isinstance(cached_data, dict):
                        self.logger.warning(
                            f"Live Ensembl species index fetch failed ({exc}); falling back to cached {cache_file}."
                        )
                        return cached_data
                except Exception:
                    pass
            if isinstance(exc, EnsemblFTPError):
                raise
            raise EnsemblFTPError(f"Failed to download Ensembl species index from {ENSEMBL_SPECIES_JSON_URL}: {exc}") from exc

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
                            ann = vdata.get("paths", {}).get("genebuild", {}).get("files", {}).get("annotations", {})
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

            level_rank = {"complete genome": 4, "chromosome": 3, "supercontig": 2, "scaffold": 1}
            raw_entries.sort(
                key=lambda e: (
                    0 if ".alt." in e["assembly_name"].lower() else 1,
                    level_rank.get(e["level"].lower(), 1),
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

        if gff_path and not asm_req and ver_low in {"default", "auto", ""}:
            from .gff_inspector import inspect_gff_genome_headers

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
                    chosen.requested_version = gff_ver
                    if gff_ver and not exact_ver:
                        chosen.selection_reason = "gff_assembly_fallback"
                        self.logger.warning(
                            f"GFF header requested geneset version '{gff_ver}' on assembly {chosen.assembly_accession}, "
                            f"which is not in the Ensembl FTP catalog; falling back to assembly match "
                            f"{chosen.assembly_name} ({chosen.provider}, {chosen.version})."
                        )
                    else:
                        chosen.selection_reason = "gff_header_match"
                        self.logger.info(
                            f"Auto-matched Ensembl FTP release from GFF header: "
                            f"{chosen.assembly_name} ({chosen.assembly_accession}, {chosen.provider}, {chosen.version})"
                        )
                    return chosen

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
                raise EnsemblFTPError(f"Assembly '{asm_req}' not found for '{species}'. Available assemblies: {avail}")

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
                raise EnsemblFTPError(f"Ensembl version '{ver_req}' not found for '{species}'. Available versions: {avail_v}")
            chosen = ver_matches[0]
            chosen.selection_reason = "explicit_version"
            return chosen

        can_prompt = interactive if interactive is not None else (ver_low == "ask" and sys.stdin.isatty())
        if ver_low == "ask" and can_prompt and len(candidates) > 1:
            print(f"\nAvailable Ensembl FTP gene-set releases for '{species}':")
            for idx, r in enumerate(candidates, start=1):
                tag = " [Recommended Default]" if idx == 1 else ""
                print(
                    f"  [{idx}] {r.assembly_name} ({r.assembly_accession}) | provider={r.provider} | version={r.version}{tag}"
                )
            try:
                ans = input_fn(f"Select release [1-{len(candidates)}] (press Enter for 1): ").strip()
                if ans and 1 <= int(ans) <= len(candidates):
                    chosen = candidates[int(ans) - 1]
                    chosen.selection_reason = "interactive_prompt"
                    return chosen
            except (EOFError, ValueError):
                pass
            chosen = candidates[0]
            chosen.selection_reason = "default_after_prompt"
            return chosen

        if ver_low == "latest":
            chosen = sorted(candidates, key=lambda r: (r.version, r.assembly_accession), reverse=True)[0]
            chosen.selection_reason = "latest_version"
            return chosen

        chosen = candidates[0]
        chosen.selection_reason = "default_canonical" if not asm_req else "explicit_assembly"
        return chosen


__author__ = "Naveen Duhan"

__all__ = [
    "ENSEMBL_ORGANISMS_BASE_URL",
    "ENSEMBL_SPECIES_JSON_URL",
    "EnsemblFTPError",
    "EnsemblReleaseSpec",
    "EnsemblXrefBundle",
    "_BundledCatalogPath",
    "EnsemblFTPResolver",
]
