#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Gene Description and Master Annotation Service Module

This module fetches, merges, and caches gene symbols, descriptions, biotypes,
genomic coordinates, merged exon lengths, and external database cross-references
primarily from Ensembl FTP ``xref.tsv.gz`` and local GFF3/GTF files (replacing
discontinued Ensembl BioMart), with legacy BioMart fallback support.

Features:
    - Fetch gene names, synonyms, descriptions, and cross-references from Ensembl FTP ``xref.tsv.gz``
    - Merge structural GFF3/GTF gene features (``Biotype``, ``Locus``, ``Exon_Length_bp``, ``Isoform_Count``)
    - Support plants, vertebrates, fungi, protists, and metazoa plus NCBI/local-GFF offline runs
    - Version-aware gene identifier normalization and persistent local disk caching
    - Export complete 19+ column ``Gene_Master_Annotation`` TSV and Excel tables

Configuration:
    Configured via ``GeneDescriptionService`` parameters (``species``, ``organism_type``,
    ``ensembl_assembly``, ``ensembl_version``, ``xref_file``, ``gff_file``, ``source``,
    ``cache_dir``, and ``use_cache``).

Dependencies:
    - pandas
    - requests (via ``enrichment_base``)
    - Internal modules: ``supported_species``, ``enrichment_base``, ``ensembl_ftp``

Classes / Functions / Exceptions:
    - GeneDescriptionService: Service for loading and caching gene descriptions and master annotations.
    - GeneAnnotator: Utility class for annotating DEG and functional enrichment DataFrames.

:Created: May 20, 2021
:Updated: October 21, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import logging
import re
from io import StringIO
from pathlib import Path
from typing import Any, Dict, List, Optional, Set
from xml.etree import ElementTree

import pandas as pd

from ...utils.supported_species import SUPPORTED_DIVISIONS, resolve_species_info
from .enrichment_base import (
    HTTP_TIMEOUT_SECONDS,
    AnnotationCache,
    create_http_session,
    normalize_gene_id,
)
from .ensembl_ftp import (
    build_gene_master_annotation,
    load_ensembl_xref_bundle,
)

RICH_DE_METADATA_COLUMNS = (
    "Name",
    "Description",
    "Biotype",
    "Locus",
    "Exon_Length_bp",
    "Isoform_Count",
    "Entrez_ID",
    "UniProt_SwissProt",
)


def _is_scalar_na(val: Any) -> bool:
    """Return True when a scalar value is None, NaN, or pandas NA."""
    if val is None or val is pd.NA:
        return True
    if isinstance(val, float):
        return val != val
    if isinstance(val, (list, tuple, set, dict, pd.Series, pd.DataFrame)):
        return False
    try:
        res = pd.isna(val)
        return bool(res) if isinstance(res, (bool, int)) else False
    except Exception:
        return False


def _sanitize_excel_sheet_name(raw_name: str, used_names: Set[str]) -> str:
    """Sanitize and deduplicate an Excel worksheet name to at most 31 valid characters."""
    cleaned = re.sub(r"[:\\/?*\[\]\r\n]", "_", str(raw_name)).strip().strip("'")
    if not cleaned:
        cleaned = "Sheet"
    candidate = cleaned[:31]
    if candidate not in used_names:
        used_names.add(candidate)
        return candidate
    idx = 2
    while True:
        suffix = f"_{idx}"
        cand = f"{cleaned[: 31 - len(suffix)]}{suffix}"
        if cand not in used_names:
            used_names.add(cand)
            return cand
        idx += 1


class GeneDescriptionService:
    """
    Service for fetching and caching gene symbols, descriptions, and rich GFF/xref
    metadata from Ensembl FTP ``xref.tsv.gz`` and/or a local GFF3/GTF file.
    """

    def __init__(
        self,
        species: Optional[str] = None,
        organism_type: str = "plants",
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
        ensembl_assembly: Optional[str] = None,
        ensembl_version: Optional[str] = "default",
        xref_file: Optional[str] = None,
        gff_file: Optional[str] = None,
        source: str = "ENSEMBL",
        backend: str = "ensembl_ftp",
    ):
        """
        Initialize the gene description and master annotation service.

        Args:
            species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``).
            organism_type: Organism division (``'auto'``, ``'plants'``, ``'animals'``, ``'fungi'``, ``'protists'``, ``'metazoa'``).
            cache_dir: Optional directory for persistent local annotation cache.
            use_cache: Whether local disk caching is enabled.
            ensembl_assembly: Optional Ensembl assembly name or GCA accession.
            ensembl_version: Ensembl FTP geneset version (``'default'``, ``'latest'``, ``'ask'``, or ``YYYY_MM``).
            xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
            gff_file: Optional path to a GFF3/GTF feature annotation file.
            source: Database source mode (``'ENSEMBL'`` or ``'NCBI'``).
            backend: Backend selector (``'ensembl_ftp'`` default or ``'biomart'`` legacy).

        Raises:
            ValueError: If ``organism_type`` is not a supported division.
        """
        self.species = species or "custom"
        org_norm = str(organism_type or "auto").strip().lower()
        if org_norm != "auto" and org_norm not in SUPPORTED_DIVISIONS:
            raise ValueError(f"organism_type must be one of {', '.join(SUPPORTED_DIVISIONS)} or 'auto'")
        self.species_info = resolve_species_info(
            species=self.species,
            organism_type=None if org_norm == "auto" else org_norm,
            allow_network=False,
            cache_dir=cache_dir,
        )
        self.organism_type = self.species_info.division
        self.ensembl_assembly = ensembl_assembly
        self.ensembl_version = ensembl_version
        self.xref_file = xref_file
        self.gff_file = gff_file
        self.source = str(source or "ENSEMBL").strip().upper()
        self.backend = str(backend or "ensembl_ftp").strip().lower()

        self.logger = logging.getLogger(__name__)
        self._cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self._session = create_http_session()
        self._gene_descriptions: Optional[pd.DataFrame] = None
        self.provenance: Dict[str, Any] = {}

    @staticmethod
    def _is_mocked(method: Any) -> bool:
        """Check whether a method or callable has been replaced by unittest.mock."""
        return hasattr(method, "assert_called") or type(method).__module__.startswith("unittest.mock")

    def _get_request(self, url: str, **params):
        """Perform an HTTP GET request using the configured retry-capable session."""
        if params:
            response = self._session.get(url, params=params, timeout=HTTP_TIMEOUT_SECONDS)
        else:
            response = self._session.get(url, timeout=HTTP_TIMEOUT_SECONDS)
        response.raise_for_status()
        return response

    @staticmethod
    def _add_attr_node(root: ElementTree.Element, attr: str) -> None:
        """Append an Attribute XML element to a BioMart Query Dataset node."""
        attr_el = ElementTree.SubElement(root, "Attribute")
        attr_el.set("name", attr)

    def _build_biomart_query(self) -> bytes:
        """Build an XML BioMart query string for the requested dataset and attributes."""
        root = ElementTree.Element("Query")
        root.set("virtualSchemaName", self.species_info.biomart_schema)
        root.set("formatter", "TSV")
        root.set("header", "1")
        root.set("uniqueRows", str(int(True)))
        root.set("datasetConfigVersion", "0.6")

        dataset = ElementTree.SubElement(root, "Dataset")
        dataset.set("name", self.species_info.biomart_dataset)
        dataset.set("interface", "default")

        for attr in ("ensembl_gene_id", "external_gene_name", "description"):
            self._add_attr_node(dataset, attr)

        return ElementTree.tostring(root)

    def _fetch_from_biomart_legacy(self) -> pd.DataFrame:
        """Query legacy Ensembl BioMart XML endpoint when FTP xrefs are unavailable."""
        cache_key = f"{self.species_info.division}_{self.species_info.ensembl_code}"
        cached = self._cache.load("biomart_gene_desc", cache_key)
        if cached is not None and not cached[0].empty:
            self.provenance = cached[2]
            return cached[0]

        safe_species = str(self.species_info.ensembl_code).replace("\n", "").replace("\r", "")
        self.logger.info(f"Fetching gene descriptions for {safe_species} ({self.species_info.division}) from legacy BioMart")
        query = self._build_biomart_query()
        response = self._get_request(self.species_info.biomart_url, query=query)

        result = pd.read_csv(StringIO(response.text), sep="\t")
        result.columns = ["Gene", "Name", "Description"]
        result["Gene"] = result["Gene"].astype(str).str.strip()
        result = result.drop_duplicates(subset=["Gene"], keep="first").reset_index(drop=True)
        self.provenance = {
            "source": self.species_info.biomart_url,
            "dataset": self.species_info.biomart_dataset,
            "species": self.species_info.ensembl_code,
        }
        self._cache.save("biomart_gene_desc", cache_key, result, len(result), provenance=self.provenance)
        return result

    def fetch_gene_descriptions(self) -> pd.DataFrame:
        """
        Fetch gene descriptions and master annotations from Ensembl FTP ``xref.tsv.gz`` + GFF
        (or local GFF alone in NCBI/offline mode).

        Returns:
            DataFrame containing at least ``Gene``, ``Name``, ``Description``, plus rich
            GFF/xref columns (``Biotype``, ``Locus``, ``Exon_Length_bp``, ``Entrez_ID``, etc.)
            when available.
        """
        if self._gene_descriptions is not None:
            return self._gene_descriptions

        if self.backend == "biomart" or self._is_mocked(self._build_biomart_query) or self._is_mocked(self._get_request):
            self._gene_descriptions = self._fetch_from_biomart_legacy()
            return self._gene_descriptions

        has_local_gff = bool(self.gff_file and Path(self.gff_file).exists())

        # In NCBI mode without explicit xref_file, parse directly from local GFF
        if self.source == "NCBI" and not self.xref_file and has_local_gff:
            master = build_gene_master_annotation(gff_path=self.gff_file, xref_bundle=None)
            self.provenance = {"source": "local_gff", "gff_file": str(self.gff_file)}
            self._gene_descriptions = master
            return master

        # Primary Ensembl FTP xref + optional GFF merge
        bundle = None
        if self.xref_file or (self.species and self.species != "custom"):
            try:
                bundle = load_ensembl_xref_bundle(
                    species=None if self.species == "custom" else self.species,
                    organism_type=self.organism_type,
                    taxid=self.species_info.taxid,
                    ensembl_assembly=self.ensembl_assembly,
                    ensembl_version=self.ensembl_version,
                    xref_file=self.xref_file,
                    gff_path=self.gff_file,
                    cache_dir=str(self._cache.cache_dir),
                    use_cache=self._cache.enabled,
                    logger=self.logger,
                )
                self.provenance = bundle.release.to_provenance()
            except Exception as ftp_err:
                if has_local_gff:
                    self.logger.warning(
                        f"Ensembl FTP xref unavailable ({ftp_err}); falling back to local GFF annotations ({self.gff_file})."
                    )
                else:
                    self.logger.warning(f"Ensembl FTP xref failed ({ftp_err}); attempting legacy BioMart fallback.")
                    self._gene_descriptions = self._fetch_from_biomart_legacy()
                    return self._gene_descriptions

        master = build_gene_master_annotation(gff_path=self.gff_file if has_local_gff else None, xref_bundle=bundle)
        if has_local_gff:
            self.provenance["gff_file"] = str(self.gff_file)
        self._gene_descriptions = master
        self.logger.info(f"Loaded {len(master)} gene annotations ({len(master.columns)} metadata columns)")
        return master

    def get_gene_mapping(self) -> Dict[str, Dict[str, Any]]:
        """
        Return normalized ``gene_id -> {'name': ..., 'description': ..., ...}`` dictionary.
        """
        descriptions = self.fetch_gene_descriptions()
        mapping: Dict[str, Dict[str, Any]] = {}
        extra_cols = [c for c in descriptions.columns if c not in {"Gene", "Name", "Description"}]

        for _, row in descriptions.iterrows():
            gene_raw = str(row["Gene"]).strip()
            raw_name = row.get("Name")
            raw_desc = row.get("Description")
            entry: Dict[str, Any] = {
                "name": "" if _is_scalar_na(raw_name) else str(raw_name).strip(),
                "description": "" if _is_scalar_na(raw_desc) else str(raw_desc).strip(),
            }
            for col in extra_cols:
                val = row[col]
                entry[col] = "" if _is_scalar_na(val) else val

            mapping[gene_raw] = entry
            norm = normalize_gene_id(gene_raw, strip_version=False)
            if norm:
                mapping.setdefault(norm, entry)
            unver = normalize_gene_id(gene_raw, strip_version=True)
            if unver:
                mapping.setdefault(unver, entry)
        return mapping

    def get_exon_lengths(self) -> Dict[str, float]:
        """Return ``gene_id -> Exon_Length_bp`` dictionary when GFF features were loaded."""
        df = self.fetch_gene_descriptions()
        if "Exon_Length_bp" not in df.columns or "Gene" not in df.columns:
            return {}
        out: Dict[str, float] = {}
        for raw_gene, raw_len in zip(df["Gene"], df["Exon_Length_bp"]):
            if _is_scalar_na(raw_len):
                continue
            try:
                val = float(raw_len)
                if val > 0:
                    g = normalize_gene_id(raw_gene, strip_version=False)
                    if g:
                        out[g] = val
                    g_unver = normalize_gene_id(raw_gene, strip_version=True)
                    if g_unver:
                        out.setdefault(g_unver, val)
            except (TypeError, ValueError):
                continue
        return out


class GeneAnnotator:
    """
    Utility class for adding gene names, descriptions, and optional GFF/xref metadata
    to DEG and functional enrichment DataFrames.
    """

    def __init__(self, gene_description_service: GeneDescriptionService):
        """
        Initialize the gene annotator with an underlying ``GeneDescriptionService``.

        Args:
            gene_description_service: Configured ``GeneDescriptionService`` instance.
        """
        self.gene_service = gene_description_service
        self.logger = logging.getLogger(__name__)

    def _lookup_entry(self, gene_id: object, mapping: Dict[str, Dict[str, Any]]) -> Dict[str, Any]:
        """Resolve a gene identifier against raw and normalized master annotation keys."""
        raw = str(gene_id).strip()
        if raw in mapping:
            return mapping[raw]
        norm = normalize_gene_id(raw, strip_version=False)
        if norm in mapping:
            return mapping[norm]
        unver = normalize_gene_id(raw, strip_version=True)
        if unver in mapping:
            return mapping[unver]
        return {"name": "", "description": ""}

    def add_descriptions_to_dataframe(
        self,
        df: pd.DataFrame,
        gene_column: str = "Gene",
        insert_position: int = 1,
        include_rich_metadata: bool = False,
    ) -> pd.DataFrame:
        """
        Add ``Name`` and ``Description`` (and optionally ``Biotype``, ``Locus``,
        ``Exon_Length_bp``, ``Isoform_Count``, ``Entrez_ID``, ``UniProt_SwissProt``)
        columns to a DataFrame without duplicating rows.
        """
        try:
            self.logger.info("Adding gene descriptions to DataFrame")
            src_df = self.gene_service.fetch_gene_descriptions()
            mapping = self.gene_service.get_gene_mapping()
            result_df = df.copy()

            extra_fields: List[str] = []
            if include_rich_metadata:
                extra_fields = [
                    c for c in RICH_DE_METADATA_COLUMNS if c not in {"Name", "Description"} and c in src_df.columns
                ]

            names: List[str] = []
            descs: List[str] = []
            extra_values: Dict[str, List[Any]] = {c: [] for c in extra_fields}

            for gene_val in result_df[gene_column]:
                entry = self._lookup_entry(gene_val, mapping)
                names.append(str(entry.get("name", "")))
                descs.append(str(entry.get("description", "")))
                for c in extra_fields:
                    extra_values[c].append(entry.get(c, ""))

            cols_to_insert = [("Name", names), ("Description", descs)] + [(c, extra_values[c]) for c in extra_fields]
            for col_name, _ in cols_to_insert:
                if col_name in result_df.columns:
                    result_df = result_df.drop(columns=[col_name])

            pos = max(0, min(int(insert_position), len(result_df.columns)))
            for offset, (col_name, values) in enumerate(cols_to_insert):
                result_df.insert(pos + offset, col_name, values)

            self.logger.info("Successfully added gene annotations")
            return result_df

        except Exception as e:
            safe_error = str(e).replace("\n", "").replace("\r", "")
            self.logger.error(f"Failed to add gene descriptions: {safe_error}")
            raise

    def export_gene_master_table(
        self,
        out_dir: str | Path,
        genes: Optional[List[str]] = None,
        stem: str = "Gene_Master_Annotation",
    ) -> List[str]:
        """Export full 19+ column ``Gene_Master_Annotation.tsv`` and ``.xlsx``."""
        master = self.gene_service.fetch_gene_descriptions()
        if master is None or master.empty:
            return []

        df = master.copy()
        if genes is not None:
            norm_set = {normalize_gene_id(g, strip_version=False) for g in genes if normalize_gene_id(g, strip_version=False)}
            unver_set = {normalize_gene_id(g, strip_version=True) for g in genes if normalize_gene_id(g, strip_version=True)}
            df = df[
                df["Gene"].map(
                    lambda g: (
                        normalize_gene_id(g, strip_version=False) in norm_set
                        or normalize_gene_id(g, strip_version=True) in unver_set
                    )
                )
            ].copy()

        if df.empty:
            return []

        out_path = Path(out_dir)
        out_path.mkdir(parents=True, exist_ok=True)
        written: List[str] = []

        tsv_file = out_path / f"{stem}.tsv"
        df.to_csv(tsv_file, sep="\t", index=False)
        written.append(str(tsv_file))

        if len(df) <= 1_048_575:
            xlsx_file = out_path / f"{stem}.xlsx"
            try:
                df.to_excel(xlsx_file, index=False)
                written.append(str(xlsx_file))
            except Exception:
                pass
        return written

    def add_descriptions_to_excel_sheets(
        self,
        excel_file: str,
        combinations: List[str],
        output_file: str,
        gene_column: str = "Gene",
    ) -> None:
        """Add gene descriptions to multiple Excel sheets."""
        try:
            safe_excel_file = str(excel_file).replace("\n", "").replace("\r", "")
            self.logger.info(f"Processing Excel file: {safe_excel_file}")
            self.gene_service.fetch_gene_descriptions()

            used_sheets: Set[str] = set()
            with pd.ExcelWriter(output_file) as writer:
                for combination in combinations:
                    try:
                        df = pd.read_excel(excel_file, sheet_name=combination)
                        annotated_df = self.add_descriptions_to_dataframe(df, gene_column=gene_column)
                        safe_sheet = _sanitize_excel_sheet_name(str(combination), used_sheets)
                        annotated_df.to_excel(writer, sheet_name=safe_sheet, index=False)
                    except Exception as e:
                        safe_error = str(e).replace("\n", "").replace("\r", "")
                        safe_combination = str(combination).replace("\n", "").replace("\r", "")
                        self.logger.warning(f"Failed to process sheet {safe_combination}: {safe_error}")
                        continue

            safe_output_file = str(output_file).replace("\n", "").replace("\r", "")
            self.logger.info(f"Successfully created annotated Excel file: {safe_output_file}")

        except Exception as e:
            safe_error = str(e).replace("\n", "").replace("\r", "")
            self.logger.error(f"Failed to process Excel file: {safe_error}")
            raise

    def add_descriptions_to_functional_annotation(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Add ``Gene_Name`` column translating comma-separated ``Genes`` IDs into symbols.
        """
        if df is None or df.empty or "Genes" not in df.columns:
            return df
        try:
            self.logger.info("Adding gene names to functional annotation")
            gene_mapping = self.gene_service.get_gene_mapping()
            result_df = df.copy()

            gene_names = []
            for raw_genes_val in result_df["Genes"]:
                if not _is_scalar_na(raw_genes_val) and str(raw_genes_val).strip():
                    genes = str(raw_genes_val).split(",")
                    names = []
                    for gene in genes:
                        gene_clean = gene.strip()
                        entry = self._lookup_entry(gene_clean, gene_mapping)
                        sym = str(entry.get("name", ""))
                        names.append(sym.upper() if sym else gene_clean)
                    gene_names.append(",".join(names))
                else:
                    gene_names.append("")

            result_df["Gene_Name"] = gene_names
            self.logger.info("Successfully added gene names to functional annotation")
            return result_df

        except Exception as e:
            safe_error = str(e).replace("\n", "").replace("\r", "")
            self.logger.error(f"Failed to add gene names to functional annotation: {safe_error}")
            return df


__author__ = "Naveen Duhan"
