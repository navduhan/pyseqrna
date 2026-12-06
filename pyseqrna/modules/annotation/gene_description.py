"""
Gene Description Service Module

Fetches and caches gene symbols and descriptions from Ensembl / Ensembl Genomes
BioMart across plants, vertebrates, fungi, protists, and metazoa, with version-aware
identifier matching and persistent local disk caching.
"""

from __future__ import annotations

import logging
from io import StringIO
from typing import Dict, List, Optional
from xml.etree import ElementTree

import pandas as pd

from ...utils.supported_species import SUPPORTED_DIVISIONS, resolve_species_info
from .enrichment_base import (
    HTTP_TIMEOUT_SECONDS,
    AnnotationCache,
    create_http_session,
    normalize_gene_id,
)


class GeneDescriptionService:
    """
    Service for fetching and caching gene names and descriptions from BioMart.
    """

    def __init__(
        self,
        species: str,
        organism_type: str = "plants",
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
    ):
        self.species = species
        org_norm = str(organism_type or "auto").strip().lower()
        if org_norm != "auto" and org_norm not in SUPPORTED_DIVISIONS:
            raise ValueError(f"organism_type must be one of {', '.join(SUPPORTED_DIVISIONS)} or 'auto'")
        self.species_info = resolve_species_info(
            species=species,
            organism_type=None if org_norm == "auto" else org_norm,
            allow_network=False,
            cache_dir=cache_dir,
        )
        self.organism_type = self.species_info.division
        self.logger = logging.getLogger(__name__)
        self._cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self._session = create_http_session()
        self._gene_descriptions: Optional[pd.DataFrame] = None

    def _get_request(self, url: str, **params):
        if params:
            response = self._session.get(url, params=params, timeout=HTTP_TIMEOUT_SECONDS)
        else:
            response = self._session.get(url, timeout=HTTP_TIMEOUT_SECONDS)
        response.raise_for_status()
        return response

    @staticmethod
    def _add_attr_node(root: ElementTree.Element, attr: str) -> None:
        attr_el = ElementTree.SubElement(root, "Attribute")
        attr_el.set("name", attr)

    def _build_biomart_query(self) -> bytes:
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

    def fetch_gene_descriptions(self) -> pd.DataFrame:
        """
        Fetch gene descriptions from cache or BioMart.

        Returns:
            DataFrame with columns ``Gene``, ``Name``, ``Description``.
        """
        if self._gene_descriptions is not None:
            return self._gene_descriptions

        cache_key = f"{self.species_info.division}_{self.species_info.ensembl_code}"
        cached = self._cache.load("biomart_gene_desc", cache_key)
        if cached is not None and not cached[0].empty:
            self._gene_descriptions = cached[0]
            return self._gene_descriptions

        try:
            safe_species = str(self.species_info.ensembl_code).replace("\n", "").replace("\r", "")
            self.logger.info(f"Fetching gene descriptions for {safe_species} ({self.species_info.division}) from BioMart")
            query = self._build_biomart_query()
            response = self._get_request(self.species_info.biomart_url, query=query)

            result = pd.read_csv(StringIO(response.text), sep="\t")
            result.columns = ["Gene", "Name", "Description"]
            result["Gene"] = result["Gene"].astype(str).str.strip()
            result = result.drop_duplicates(subset=["Gene"], keep="first").reset_index(drop=True)

            self._gene_descriptions = result
            self._cache.save(
                "biomart_gene_desc",
                cache_key,
                result,
                len(result),
                provenance={
                    "source": self.species_info.biomart_url,
                    "dataset": self.species_info.biomart_dataset,
                    "species": self.species_info.ensembl_code,
                },
            )
            self.logger.info(f"Successfully fetched {len(result)} gene descriptions")
            return result

        except Exception as e:
            safe_error = str(e).replace("\n", "").replace("\r", "")
            self.logger.error(f"Failed to fetch gene descriptions: {safe_error}")
            raise

    def get_gene_mapping(self) -> Dict[str, Dict[str, str]]:
        """
        Return normalized ``gene_id -> {'name': name, 'description': description}`` dictionary.
        """
        descriptions = self.fetch_gene_descriptions()
        mapping: Dict[str, Dict[str, str]] = {}
        for _, row in descriptions.iterrows():
            gene_raw = str(row["Gene"]).strip()
            entry = {
                "name": "" if pd.isna(row["Name"]) else str(row["Name"]).strip(),
                "description": "" if pd.isna(row["Description"]) else str(row["Description"]).strip(),
            }
            mapping[gene_raw] = entry
            norm = normalize_gene_id(gene_raw, strip_version=False)
            if norm:
                mapping.setdefault(norm, entry)
            unver = normalize_gene_id(gene_raw, strip_version=True)
            if unver:
                mapping.setdefault(unver, entry)
        return mapping


class GeneAnnotator:
    """
    Utility class for adding gene names and descriptions to DEG and enrichment DataFrames.
    """

    def __init__(self, gene_description_service: GeneDescriptionService):
        self.gene_service = gene_description_service
        self.logger = logging.getLogger(__name__)

    def _lookup_entry(self, gene_id: object, mapping: Dict[str, Dict[str, str]]) -> Dict[str, str]:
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
        self, df: pd.DataFrame, gene_column: str = "Gene", insert_position: int = 1
    ) -> pd.DataFrame:
        """
        Add ``Name`` and ``Description`` columns to a DataFrame without duplicating rows
        and with version-aware gene ID matching.
        """
        try:
            self.logger.info("Adding gene descriptions to DataFrame")
            mapping = self.gene_service.get_gene_mapping()
            result_df = df.copy()

            names: List[str] = []
            descs: List[str] = []
            for gene_val in result_df[gene_column]:
                entry = self._lookup_entry(gene_val, mapping)
                names.append(entry["name"])
                descs.append(entry["description"])

            for col_name in ("Name", "Description"):
                if col_name in result_df.columns:
                    result_df = result_df.drop(columns=[col_name])

            pos = max(0, min(int(insert_position), len(result_df.columns)))
            result_df.insert(pos, "Name", names)
            result_df.insert(pos + 1, "Description", descs)

            self.logger.info("Successfully added gene descriptions")
            return result_df

        except Exception as e:
            safe_error = str(e).replace("\n", "").replace("\r", "")
            self.logger.error(f"Failed to add gene descriptions: {safe_error}")
            raise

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

            with pd.ExcelWriter(output_file) as writer:
                for combination in combinations:
                    try:
                        df = pd.read_excel(excel_file, sheet_name=combination)
                        annotated_df = self.add_descriptions_to_dataframe(df, gene_column=gene_column)
                        safe_combination = str(combination).replace("\n", "").replace("\r", "")
                        annotated_df.to_excel(writer, sheet_name=safe_combination, index=False)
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
            for _, row in result_df.iterrows():
                if pd.notna(row["Genes"]) and str(row["Genes"]).strip():
                    genes = str(row["Genes"]).split(",")
                    names = []
                    for gene in genes:
                        gene_clean = gene.strip()
                        entry = self._lookup_entry(gene_clean, gene_mapping)
                        sym = entry.get("name", "")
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
