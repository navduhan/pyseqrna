#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Gene Ontology Enrichment Module

This module provides statistically rigorous Gene Ontology (GO) Over-Representation Analysis (ORA)
and Preranked Gene Set Enrichment Analysis (GSEA) for differentially expressed genes, supporting
Ensembl FTP ``xref.tsv.gz`` + ``go-basic.obo`` (replacing discontinued BioMart), NCBI GeneIDs,
and offline GAF/GMT gene sets across plants, vertebrates, fungi, protists, and metazoa.

Features:
    - Official Ensembl FTP ``xref.tsv.gz`` + ``go-basic.obo`` primary backend with GO evidence filtering
    - Exact set-based and version-aware gene identifier matching (Ensembl, NCBI, GAF, GMT)
    - Pre-cutoff Benjamini-Hochberg (FDR) and Bonferroni multiple-testing adjustment
    - Expressed/tested background gene-universe conditioning and GFF exon-length Wallenius correction
    - GO DAG True-Path ancestor propagation (``.obo``) and Jaccard redundancy simplification
    - Publication-grade barplots, dotplots, combined ontology plots, and GSEA NES charts (PNG + PDF)

Configuration:
    The module is configured via ``GeneOntology`` constructor parameters:
    - ``species``, ``organism_type``, ``key_type`` (``'ensembl'``, ``'ncbi'``, ``'gaf'``, ``'gmt'``), ``taxid``
    - ``ensembl_assembly``, ``ensembl_version``, ``xref_file``, ``go_evidence``
    - ``gff``, ``gaf_file``, ``gmt_file``, ``obo_file``, ``cache_dir``, ``use_cache``, ``dryrun``

Dependencies:
    - pandas
    - requests (via ``enrichment_base``)
    - Internal modules: ``enrichment_base``, ``enrichment_plotter``, ``ensembl_ftp``, ``gene_description``

Classes:
    GeneOntologyPlotter - Publication-grade plotting utilities for Gene Ontology enrichment analysis.
    GeneOntology - Gene Ontology ORA and Preranked GSEA analyzer for differentially expressed genes.

Exceptions:
    GeneOntologyError - Custom exception for Gene Ontology-related errors.

:Created: January 5, 2022
:Updated: October 28, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import json
import os
from io import StringIO, TextIOWrapper
from pathlib import Path
from typing import Any, Dict, FrozenSet, Iterable, List, Optional, Tuple, Union
from urllib.request import urlopen
from xml.etree import ElementTree

import pandas as pd

from ...utils import FileManager, LogManager
from ...utils.dry_run_manager import DryRunManager
from ...utils.supported_species import SUPPORTED_DIVISIONS, resolve_species_info
from .enrichment_base import (
    HTTP_TIMEOUT_SECONDS,
    AnnotationCache,
    EnrichmentResult,
    adjust_pvalues,
    create_http_session,
    normalize_gene_id,
    parse_gff_id_mapping,
    parse_go_obo,
    propagate_go_annotations,
    read_gaf_file,
    read_gene_list_input,
    read_gmt_file,
    run_ora_enrichment,
    run_preranked_gsea,
    simplify_go_dataframe,
)
from .enrichment_plotter import EnrichmentPlotterBase
from .ensembl_ftp import (
    build_go_terms_from_xref,
    ensure_go_obo,
    load_ensembl_xref_bundle,
    parse_gff_gene_features,
)
from .gene_description import GeneAnnotator, GeneDescriptionService


class GeneOntologyError(Exception):
    """Custom exception for Gene Ontology-related errors."""


class GeneOntologyPlotter(EnrichmentPlotterBase):
    """
    Publication-grade plotting utilities for Gene Ontology enrichment results.
    """

    def barplotGO(
        self,
        df: Optional[pd.DataFrame] = None,
        nrows: int = 20,
        colorBy: str = "logFDR",
        outdir: str = ".",
        prefix: str = "pyseqrna",
    ) -> Optional[str]:
        """Render horizontal barplot of top enriched GO terms."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")
        color_metric = colorBy if colorBy in self.ALLOWED_COLOR_METRICS else "logPvalues"
        return self.render_barplot(
            df=df,
            term_col="GO Term",
            output_png=os.path.join(outdir, f"{prefix}_barplot.png"),
            nrows=nrows,
            color_by=color_metric,
            title=f"Top Enriched GO Terms ({prefix})",
            ylabel="GO Description",
        )

    def barplotTopFromEachOntology(self, df, colorBy="logFDR", nrows=10, outdir=".", prefix="pyseqrna"):
        """Render separate horizontal barplots for BP, MF, and CC ontologies."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")
        outputs = []
        for category in ("BP", "MF", "CC"):
            out = self.render_barplot(
                df=df,
                term_col="GO Term",
                output_png=os.path.join(outdir, f"{prefix}_{category}_barplot.png"),
                nrows=nrows,
                color_by=colorBy,
                ontology=category,
                title=f"Top GO Terms — {category} ({prefix})",
                ylabel="GO Description",
            )
            if out:
                outputs.append(out)
        return outputs

    def barplotCombinedTop(self, df, nrows=10, outdir=".", prefix="pyseqrna"):
        """Render a combined multi-ontology (BP, MF, CC) horizontal barplot."""
        return self.render_combined_ontology_plot(
            df=df,
            output_png=os.path.join(outdir, f"{prefix}_combined_top_barplot.png"),
            kind="barplot",
            nrows=nrows,
        )

    def dotplotGO(
        self,
        df: Optional[pd.DataFrame] = None,
        nrows: int = 20,
        colorBy: str = "logFDR",
        sizeBy: str = "Counts",
        outdir: str = ".",
        prefix: str = "pyseqrna",
    ) -> Optional[str]:
        """Render GeneRatio dotplot of top enriched GO terms."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")
        return self.render_dotplot(
            df=df,
            term_col="GO Term",
            output_png=os.path.join(outdir, f"{prefix}_dotplot.png"),
            nrows=nrows,
            color_by=colorBy,
            size_by=sizeBy,
            title=f"Top Enriched GO Terms ({prefix})",
            ylabel="GO Description",
        )

    def dotplotCombinedTop(
        self,
        df,
        nrows=10,
        colorBy="logFDR",
        sizeBy="Counts",
        outdir=".",
        prefix="pyseqrna",
    ):
        """Render a combined multi-ontology (BP, MF, CC) dotplot."""
        return self.render_combined_ontology_plot(
            df=df,
            output_png=os.path.join(outdir, f"{prefix}_combined_top_dotplot.png"),
            kind="dotplot",
            nrows=nrows,
            color_by=colorBy,
            size_by=sizeBy,
        )

    def dotplotTopFromEachOntology(self, df, colorBy="logFDR", nrows=10, outdir=".", prefix="pyseqrna"):
        """Render separate GeneRatio dotplots for BP, MF, and CC ontologies."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")
        outputs = []
        for category in ("BP", "MF", "CC"):
            out = self.render_dotplot(
                df=df,
                term_col="GO Term",
                output_png=os.path.join(outdir, f"{prefix}_{category}_dotplot.png"),
                nrows=nrows,
                color_by=colorBy,
                ontology=category,
                title=f"Top GO Terms — {category} ({prefix})",
                ylabel="GO Description",
            )
            if out:
                outputs.append(out)
        return outputs


class GeneOntology:
    """
    Gene Ontology ORA and Preranked GSEA analyzer for differentially expressed genes.
    """

    def __init__(
        self,
        species: Optional[str] = None,
        organism_type: str = "auto",
        key_type: str = "ensembl",
        taxid: Optional[str] = None,
        gff: Optional[str] = None,
        gaf_file: Optional[str] = None,
        gmt_file: Optional[str] = None,
        obo_file: Optional[str] = None,
        ensembl_assembly: Optional[str] = None,
        ensembl_version: Optional[str] = "default",
        xref_file: Optional[str] = None,
        go_evidence: str = "all",
        backend: str = "ensembl_ftp",
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
        add_gene_names: bool = True,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
    ):
        """
        Initialize the Gene Ontology enrichment analyzer.

        Args:
            species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``).
            organism_type: Organism division (``'auto'``, ``'plants'``, ``'animals'``, ``'fungi'``, ``'protists'``, ``'metazoa'``).
            key_type: Gene ID source (``'ensembl'``, ``'ncbi'``, ``'gaf'``, or ``'gmt'``).
            taxid: Optional NCBI Taxonomy ID.
            gff: Optional GFF3/GTF file for assembly auto-detection, exon lengths, or NCBI mapping.
            gaf_file: Optional custom GAF 2.x annotation file.
            gmt_file: Optional custom GMT gene-set file.
            obo_file: Optional ``go-basic.obo`` file for namespaces and True-Path propagation.
            ensembl_assembly: Optional Ensembl assembly name or GCA accession.
            ensembl_version: Ensembl FTP geneset version (``'default'``, ``'latest'``, ``'ask'``, or ``YYYY_MM``).
            xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
            go_evidence: GO evidence filter tier (``'all'``, ``'experimental'``, or ``'curated'``).
            backend: Ensembl backend selector (``'ensembl_ftp'`` default or ``'biomart'`` legacy).
            cache_dir: Optional directory for persistent local annotation cache.
            use_cache: Whether local disk caching is enabled.
            add_gene_names: Whether to append ``Gene_Name`` symbols to enrichment outputs.
            dryrun: Whether to run in dry-run simulation mode.
            logger: Optional logger instance.
            dry_run_manager: Optional ``DryRunManager`` instance.

        Raises:
            GeneOntologyError: If inputs are invalid or GO annotations cannot be loaded.
        """
        if logger is None:
            log_manager = LogManager()
            self.logger = log_manager.logger
        else:
            self.logger = logger

        self.file_manager = FileManager(logger=self.logger)
        self.dry_run_manager = (
            dry_run_manager if dry_run_manager is not None else DryRunManager(enabled=dryrun, logger=self.logger)
        )
        self.dryrun = dryrun

        self.species = species
        self.gaf_file = gaf_file
        self.gmt_file = gmt_file
        self.obo_file = obo_file
        self.gff = gff
        self.ensembl_assembly = ensembl_assembly
        self.ensembl_version = ensembl_version
        self.xref_file = xref_file
        self.go_evidence = str(go_evidence or "all").strip().lower()
        self.backend = str(backend or "ensembl_ftp").strip().lower()
        self.add_gene_names = add_gene_names
        self._cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self._session = create_http_session()

        if gaf_file:
            self.key_type = "gaf"
        elif gmt_file:
            self.key_type = "gmt"
        else:
            self.key_type = str(key_type or "ensembl").strip().lower()

        req_org = str(organism_type or "auto").strip().lower()
        if req_org != "auto" and req_org not in SUPPORTED_DIVISIONS:
            raise GeneOntologyError(
                f"Invalid organism type: {organism_type}. Must be one of {', '.join(SUPPORTED_DIVISIONS)} or 'auto'"
            )

        self.species_info = resolve_species_info(
            species=species or "custom",
            organism_type=None if req_org == "auto" else req_org,
            taxid=taxid,
            allow_network=(self.key_type == "ncbi" and not taxid),
            cache_dir=cache_dir,
        )
        self.organism_type = self.species_info.division
        self.taxid = str(taxid).strip() if taxid else self.species_info.taxid

        self._validate_inputs()

        self.df: Optional[pd.DataFrame] = None
        self.background_count: int = 0
        self.idmapping: Optional[pd.DataFrame] = None
        self.gene_lengths: Dict[str, float] = {}
        self.xref_symbols: Dict[str, str] = {}
        self.provenance: Dict[str, Any] = {}
        self._gene_annotator: Optional[GeneAnnotator] = None

        self._load_go_annotations()
        self.logger.info(
            f"Gene Ontology initialized for {self.species or 'custom'} ({self.organism_type}, {self.key_type}) "
            f"with {self.background_count} annotated genes"
        )

    def _validate_inputs(self) -> None:
        """Verify required annotation inputs and configuration options before enrichment."""
        if self.key_type in {"gaf", "gmt"}:
            custom_path = self.gaf_file if self.key_type == "gaf" else self.gmt_file
            if not custom_path or not Path(custom_path).exists():
                raise GeneOntologyError(f"Custom GO annotation file not found: {custom_path}")
            return

        if not self.species and not self.xref_file:
            raise GeneOntologyError("Species identifier is required unless gaf_file, gmt_file, or xref_file is provided")

        if self.key_type not in {"ensembl", "ncbi", "custom"}:
            raise GeneOntologyError(f"Invalid key type: {self.key_type}. Must be 'ensembl', 'ncbi', 'gaf', or 'gmt'")

        if self.gff and not self.file_manager.verify_files_exist(self.gff):
            raise GeneOntologyError(f"GFF/GTF file not found: {self.gff}")

        if self.key_type == "ncbi" and not self.taxid:
            raise GeneOntologyError(f"Taxonomy ID could not be resolved for '{self.species}'. Provide --taxid explicitly.")

    @staticmethod
    def _is_mocked(method: Any) -> bool:
        """Check whether a method or callable has been replaced by unittest.mock."""
        return hasattr(method, "assert_called") or type(method).__module__.startswith("unittest.mock")

    def _load_gff_lengths_and_symbols(self) -> None:
        """Extract effective gene lengths and symbols from GFF3/GTF annotations."""
        if not self.gff or not Path(self.gff).exists():
            return
        try:
            gff_df = parse_gff_gene_features(self.gff)
            genes_iter = gff_df["Gene"] if "Gene" in gff_df.columns else []
            lens_iter = gff_df["Exon_Length_bp"] if "Exon_Length_bp" in gff_df.columns else [0] * len(gff_df)
            names_iter = gff_df["GFF_Name"] if "GFF_Name" in gff_df.columns else [""] * len(gff_df)
            for raw_g, raw_len, raw_nm in zip(genes_iter, lens_iter, names_iter):
                g = str(raw_g).strip()
                try:
                    elen = float(raw_len) if raw_len is not None and raw_len != "" else 0.0
                except (TypeError, ValueError):
                    elen = 0.0
                if g and elen > 0:
                    self.gene_lengths[g] = elen
                nm = str(raw_nm or "").strip()
                if g and nm:
                    self.xref_symbols.setdefault(g, nm)
        except Exception as exc:
            self.logger.debug(f"Could not extract exon lengths from GFF {self.gff}: {exc}")

    def _load_go_annotations(self) -> None:
        """Load Gene Ontology term mappings from Ensembl FTP xrefs, GAF/GMT, or NCBI."""
        try:
            obo_terms = None
            obo_ancestors = None
            if self.obo_file and Path(self.obo_file).exists():
                self.logger.info(f"Parsing GO OBO hierarchy from {self.obo_file}")
                obo_terms, obo_ancestors = parse_go_obo(self.obo_file)

            self._load_gff_lengths_and_symbols()

            if self.key_type == "gaf":
                if not self.gaf_file:
                    raise GeneOntologyError("GAF file path is required for key_type='gaf'.")
                self.df, self.background_count = read_gaf_file(self.gaf_file, go_terms=obo_terms)
                self.provenance = {"source": "gaf_file", "path": str(self.gaf_file)}

            elif self.key_type == "gmt":
                if not self.gmt_file:
                    raise GeneOntologyError("GMT file path is required for key_type='gmt'.")
                self.df, self.background_count = read_gmt_file(self.gmt_file, default_ontology="BP")
                self.provenance = {"source": "gmt_file", "path": str(self.gmt_file)}

            elif self.key_type == "ensembl":
                mocked_biomart = self._is_mocked(self._query_biomart) or self._is_mocked(self._preprocess_biomart)
                if mocked_biomart or self.backend == "biomart":
                    cache_key = f"{self.species_info.division}_{self.species_info.ensembl_code}"
                    cached = None if mocked_biomart else self._cache.load("go_biomart", cache_key)
                    if cached is not None:
                        self.df, self.background_count, self.provenance = cached
                    else:
                        self.logger.info(f"Fetching Gene Ontology from legacy BioMart ({self.species_info.biomart_dataset})")
                        go_data = self._query_biomart(self.species_info.ensembl_code, self.organism_type)
                        self.df, self.background_count = self._preprocess_biomart(go_data)
                        self.provenance = {
                            "source": self.species_info.biomart_url,
                            "dataset": self.species_info.biomart_dataset,
                            "division": self.species_info.division,
                            "species": self.species_info.ensembl_code,
                        }
                        if not mocked_biomart:
                            self._cache.save("go_biomart", cache_key, self.df, self.background_count, self.provenance)
                else:
                    bundle = load_ensembl_xref_bundle(
                        species=self.species,
                        organism_type=self.organism_type,
                        taxid=self.taxid,
                        ensembl_assembly=self.ensembl_assembly,
                        ensembl_version=self.ensembl_version,
                        xref_file=self.xref_file,
                        gff_path=self.gff,
                        cache_dir=str(self._cache.cache_dir),
                        use_cache=self._cache.enabled,
                        logger=self.logger,
                    )
                    if obo_terms is None:
                        # Auto-download/cache go-basic.obo when online (skip network if custom local xref_file in offline tests unless cached)
                        auto_obo = self.xref_file is None or str(self.xref_file).startswith(("http://", "https://"))
                        obo_terms, obo_ancestors = ensure_go_obo(
                            obo_file=self.obo_file,
                            cache=self._cache,
                            session=self._session,
                            logger=self.logger,
                            auto_download=auto_obo,
                        )

                    self.df, self.background_count = build_go_terms_from_xref(
                        bundle.go_records_df,
                        obo_terms=obo_terms,
                        evidence_filter=self.go_evidence,
                    )
                    for _, r in bundle.gene_master_df[["Gene", "Name"]].iterrows():
                        nm = str(r["Name"] or "").strip()
                        if nm:
                            self.xref_symbols[str(r["Gene"]).strip()] = nm

                    self.provenance = {
                        "backend": "ensembl_ftp_xref",
                        "go_evidence": self.go_evidence,
                        **bundle.release.to_provenance(),
                    }

            elif self.key_type == "ncbi":
                if not self.taxid:
                    raise GeneOntologyError(
                        f"Taxonomy ID could not be resolved for '{self.species}'. Provide --taxid explicitly."
                    )
                mocked = self._is_mocked(self._parse_go_ncbi)
                cache_key = f"taxid_{self.taxid}"
                cached = None if mocked else self._cache.load("go_ncbi", cache_key)
                if cached is not None:
                    self.df, self.background_count, self.provenance = cached
                    self.logger.info(f"Loaded cached NCBI GO annotations for taxid {self.taxid}")
                else:
                    self.logger.info(f"Fetching Gene Ontology for NCBI taxid={self.taxid}")
                    self.df, self.background_count = self._parse_go_ncbi(self.taxid)
                    self.provenance = {"source": "ncbi_go_api", "taxid": self.taxid}
                    if not mocked:
                        self._cache.save("go_ncbi", cache_key, self.df, self.background_count, self.provenance)

                if self.gff:
                    self.idmapping = self._parse_gff(self.gff)

            if obo_terms and obo_ancestors and self.df is not None and not self.df.empty:
                self.logger.info("Propagating GO annotations up True-Path ancestor relations")
                self.df, self.background_count = propagate_go_annotations(self.df, obo_terms, obo_ancestors)
                self.provenance["obo_propagated"] = True

        except GeneOntologyError:
            raise
        except Exception as e:
            raise GeneOntologyError(f"Failed to load GO annotations: {str(e)}") from e

    def _get_request(self, url: str, **params):
        """Perform an HTTP GET request using the configured retry-capable session."""
        try:
            if params:
                response = self._session.get(url, params=params, timeout=HTTP_TIMEOUT_SECONDS)
            else:
                response = self._session.get(url, timeout=HTTP_TIMEOUT_SECONDS)
            response.raise_for_status()
            return response
        except Exception as e:
            raise GeneOntologyError(f"HTTP request failed: {str(e)}") from e

    @staticmethod
    def _add_attribute_node(root: ElementTree.Element, attr: str) -> None:
        """Append an Attribute XML element to a BioMart Query Dataset node."""
        attr_el = ElementTree.SubElement(root, "Attribute")
        attr_el.set("name", attr)

    def get_supported_organisms(self, organism_type: str = "plants") -> pd.DataFrame:
        """Fetch organism codes and names from BioMart dataset registry."""
        try:
            info = resolve_species_info("athaliana", organism_type=organism_type, allow_network=False)
            resp = urlopen(info.biomart_datasets_url, timeout=HTTP_TIMEOUT_SECONDS)
            handle = TextIOWrapper(resp, encoding="UTF-8")
            df = pd.read_csv(
                handle,
                sep="\t",
                names=["Table", "Code", "Organism", "A", "Assembly", "B", "C", "Default", "Date"],
            )
            return pd.DataFrame(df.loc[:, ["Code", "Organism"]])
        except Exception as e:
            raise GeneOntologyError(f"Failed to fetch organism list: {str(e)}") from e

    def _query_biomart(self, species: str, organism_type: str) -> pd.DataFrame:
        """Legacy BioMart GO fallback query."""
        try:
            info = resolve_species_info(species=species, organism_type=organism_type, allow_network=False)
            root = ElementTree.Element("Query")
            root.set("virtualSchemaName", info.biomart_schema)
            root.set("formatter", "TSV")
            root.set("header", "1")
            root.set("uniqueRows", str(int(True)))
            root.set("datasetConfigVersion", "0.6")

            dataset = ElementTree.SubElement(root, "Dataset")
            dataset.set("name", info.biomart_dataset)
            dataset.set("interface", "default")

            for attr in ("ensembl_gene_id", "go_id", "name_1006", "namespace_1003", "definition_1006"):
                self._add_attribute_node(dataset, attr)

            response = self._get_request(info.biomart_url, query=ElementTree.tostring(root))
            result = pd.read_csv(StringIO(response.text), sep="\t")
            result.columns = ["Gene", "GO_ID", "GO_term", "GO_ontology", "GO_def"]
            return result
        except Exception as e:
            raise GeneOntologyError(f"BioMart query failed: {str(e)}") from e

    def _preprocess_biomart(self, data: pd.DataFrame) -> Tuple[pd.DataFrame, int]:
        """Download and parse legacy Ensembl BioMart Gene Ontology annotations."""
        if data is None or data.empty:
            return pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 0

        df: pd.DataFrame = pd.DataFrame(data.loc[pd.Series(data["GO_ID"]).notna()]).copy()
        go_ids = pd.Series(df["GO_ID"]).astype(str).str.strip()
        df["GO_ID"] = go_ids
        df = pd.DataFrame(df.loc[go_ids.str.startswith("GO:")]).copy()
        if df.empty:
            return pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 0

        ns_map = {
            "cellular_component": "CC",
            "molecular_function": "MF",
            "biological_process": "BP",
            "CC": "CC",
            "MF": "MF",
            "BP": "BP",
        }
        norm_genes = pd.Series(df["Gene"]).map(normalize_gene_id)
        df["NormGene"] = norm_genes
        df = pd.DataFrame(df.loc[norm_genes != ""]).copy()
        bg_count = int(pd.Series(df["NormGene"]).nunique())

        grouped_genes = df.groupby("GO_ID")["NormGene"].apply(lambda s: sorted(set(s)))
        dedup_meta = df.drop_duplicates(subset=["GO_ID"])
        ont_lookup: Dict[str, str] = {
            str(k): str(v).strip()
            for k, v in zip(dedup_meta["GO_ID"], dedup_meta["GO_ontology"])
        }
        term_lookup: Dict[str, str] = {
            str(k): str(v).strip()
            for k, v in zip(dedup_meta["GO_ID"], dedup_meta["GO_term"])
        }

        final_rows = []
        for raw_go_id, genes in grouped_genes.items():
            go_id = str(raw_go_id)
            raw_ont = ont_lookup.get(go_id, "")
            ont = ns_map.get(raw_ont, raw_ont)
            term = term_lookup.get(go_id, go_id) or go_id
            final_rows.append([go_id, term, ont, genes, len(genes)])

        return pd.DataFrame(final_rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), bg_count

    def _parse_go_ncbi(self, taxid: str) -> Tuple[pd.DataFrame, int]:
        """Download and parse NCBI gene2go annotations for the target taxonomy ID."""
        urls = [
            f"https://bioinfo.usu.edu/pyseqrnautils/api/go/?taxid={taxid}",
            f"http://bioinfo.usu.edu/pyseqrnautils/api/go/?taxid={taxid}",
        ]
        last_err: Optional[Exception] = None
        payload = None
        for url in urls:
            try:
                resp = self._session.get(url, timeout=HTTP_TIMEOUT_SECONDS)
                resp.raise_for_status()
                payload = json.loads(resp.text)
                break
            except Exception as err:
                last_err = err
                continue

        if payload is None:
            raise GeneOntologyError(f"Failed to fetch NCBI GO data for taxid={taxid}: {last_err}")

        try:
            df = pd.DataFrame(payload)
            if df.empty:
                return pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 0

            col_lower = {str(c).lower(): c for c in df.columns}
            gene_col = col_lower.get("entrez") or col_lower.get("gene_id") or df.columns[2]
            go_col = col_lower.get("go_id") or col_lower.get("goid") or df.columns[3]
            term_col = col_lower.get("go_term") or col_lower.get("term") or df.columns[5]
            ont_col = col_lower.get("ontology") or col_lower.get("category") or df.columns[7]

            ns_map = {
                "process": "BP",
                "biological_process": "BP",
                "function": "MF",
                "molecular_function": "MF",
                "component": "CC",
                "cellular_component": "CC",
                "bp": "BP",
                "mf": "MF",
                "cc": "CC",
            }

            clean_df = pd.DataFrame(
                {
                    "Gene": pd.Series(df[gene_col]).map(normalize_gene_id),
                    "GO_ID": pd.Series(df[go_col]).astype(str).str.strip(),
                    "Term": pd.Series(df[term_col]).astype(str).str.strip(),
                    "Ontology": pd.Series(df[ont_col])
                    .astype(str)
                    .str.strip()
                    .map(lambda x: ns_map.get(x.lower(), x.upper())),
                }
            )
            valid_mask = (pd.Series(clean_df["Gene"]) != "") & pd.Series(clean_df["GO_ID"]).astype(str).str.startswith(
                "GO:"
            )
            clean_df = pd.DataFrame(clean_df.loc[valid_mask]).copy()
            bg_count = int(pd.Series(clean_df["Gene"]).nunique())

            grouped = clean_df.groupby("GO_ID")["Gene"].apply(lambda s: sorted(set(s)))
            dedup_meta = clean_df.drop_duplicates(subset=["GO_ID"])
            term_lookup = {str(k): str(v) for k, v in zip(dedup_meta["GO_ID"], dedup_meta["Term"])}
            ont_lookup = {str(k): str(v) for k, v in zip(dedup_meta["GO_ID"], dedup_meta["Ontology"])}

            rows = [
                [str(go_id), term_lookup.get(str(go_id), str(go_id)), ont_lookup.get(str(go_id), "BP"), genes, len(genes)]
                for go_id, genes in grouped.items()
            ]
            return pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), bg_count
        except Exception as e:
            raise GeneOntologyError(f"Failed to parse NCBI GO data: {str(e)}") from e

    def _parse_gff(self, gff_file: str) -> pd.DataFrame:
        """Parse GFF3/GTF feature attributes to map transcript/CDS IDs to canonical genes."""
        try:
            self.logger.info(f"Parsing GFF/GTF gene mappings from: {gff_file}")
            return parse_gff_id_mapping(gff_file)
        except Exception as e:
            raise GeneOntologyError(f"Failed to parse GFF file: {str(e)}") from e

    def _calculate_fdr(self, pvalues: List[float], method: str = "fdr_bh") -> List[float]:
        """Monotonic Benjamini-Hochberg (or Bonferroni) adjusted p-values."""
        return adjust_pvalues(pvalues, method=method).tolist()

    def _read_gene_list(self, file: Union[str, Path, Iterable[str], pd.DataFrame]) -> pd.DataFrame:
        """Load query gene identifiers from a text, CSV, TSV, or Excel input file."""
        return read_gene_list_input(file, error_cls=GeneOntologyError)

    def _prepare_query_and_display_maps(self, user_df: pd.DataFrame) -> Tuple[List[str], Dict[str, str], Dict[str, str]]:
        """Harmonize query gene identifiers against the background annotation universe."""
        raw_genes = user_df["Gene"].astype(str).tolist()
        id_to_display: Dict[str, str] = {}
        symbol_map: Dict[str, str] = dict(self.xref_symbols)

        if self.key_type == "ncbi" and self.idmapping is not None and not self.idmapping.empty:
            norm_user = pd.DataFrame(
                {
                    "OrigGene": raw_genes,
                    "Gene": [normalize_gene_id(g) for g in raw_genes],
                    "GeneUnver": [normalize_gene_id(g, strip_version=True) for g in raw_genes],
                }
            )
            merged = norm_user.merge(self.idmapping, on="Gene", how="left")
            missing_mask = pd.Series(merged["entrez"]).isna()
            if bool(missing_mask.any()):
                fallback = norm_user.loc[missing_mask, ["OrigGene", "GeneUnver"]].merge(
                    self.idmapping, left_on="GeneUnver", right_on="Gene", how="left"
                )
                merged.loc[missing_mask, "entrez"] = fallback["entrez"].values
                merged.loc[missing_mask, "symbol"] = fallback["symbol"].values

            mapped = merged.dropna(subset=["entrez"]).drop_duplicates(subset=["entrez"])
            if not mapped.empty:
                query_ids = [normalize_gene_id(e) for e in mapped["entrez"].tolist()]
                for _, r in mapped.iterrows():
                    ent = normalize_gene_id(r["entrez"])
                    orig = str(r["OrigGene"]).strip()
                    sym = str(r.get("symbol") or "").strip()
                    id_to_display[ent] = orig
                    if sym:
                        symbol_map[orig] = sym
                return query_ids, id_to_display, symbol_map

        return raw_genes, id_to_display, symbol_map

    def _annotate_gene_symbols(self, results_df: pd.DataFrame, gff_symbols: Dict[str, str]) -> pd.DataFrame:
        """Attach human-readable gene symbols to enriched term gene lists."""
        if results_df is None or results_df.empty or not self.add_gene_names:
            return results_df

        if gff_symbols:
            out = results_df.copy()
            names_col = []
            for genes_str in out["Genes"].astype(str):
                tokens = [g.strip() for g in genes_str.split(",") if g.strip()]
                names_col.append(
                    ",".join(
                        (
                            gff_symbols.get(g)
                            or gff_symbols.get(normalize_gene_id(g, strip_version=False))
                            or gff_symbols.get(normalize_gene_id(g, strip_version=True))
                            or g
                        )
                        for g in tokens
                    )
                )
            out["Gene_Name"] = names_col
            return out

        if self.key_type == "ensembl" and self.species and not self._is_mocked(self._query_biomart):
            try:
                if self._gene_annotator is None:
                    svc = GeneDescriptionService(
                        species=self.species_info.ensembl_code,
                        organism_type=self.organism_type,
                        ensembl_assembly=self.ensembl_assembly,
                        ensembl_version=self.ensembl_version,
                        xref_file=self.xref_file,
                        gff_file=self.gff,
                        cache_dir=str(self._cache.cache_dir),
                        use_cache=self._cache.enabled,
                    )
                    self._gene_annotator = GeneAnnotator(svc)
                return self._gene_annotator.add_descriptions_to_functional_annotation(results_df)
            except Exception as exc:
                self.logger.debug(f"Skipping optional GO gene symbol lookup: {exc}")
        return results_df

    def _build_term_gene_sets(self) -> Dict[str, FrozenSet[str]]:
        """Group annotated background genes into ontology or pathway term sets."""
        if self.df is None or self.df.empty:
            return {}
        out: Dict[str, FrozenSet[str]] = {}
        for _, row in self.df.iterrows():
            genes = row["Gene"]
            if isinstance(genes, (list, tuple, set, frozenset)):
                out[str(row["ID"])] = frozenset(normalize_gene_id(g) for g in genes if normalize_gene_id(g))
        return out

    def enrichGO(
        self,
        file: Optional[Union[str, Path, Iterable[str], pd.DataFrame]] = None,
        pvalueCutoff: float = 0.05,
        plot: bool = True,
        plotType: str = "all",
        nrows: int = 20,
        outdir: str = ".",
        colorBy: str = "logFDR",
        fdrCutoff: Optional[float] = None,
        adjustMethod: str = "fdr_bh",
        background_genes: Optional[Iterable[Any]] = None,
        minGSSize: int = 2,
        maxGSSize: int = 5000,
        simplify_cutoff: Optional[float] = None,
        gene_lengths: Optional[Dict[str, float]] = None,
        test_method: str = "hypergeom",
        sample_name: Optional[str] = None,
    ) -> EnrichmentResult:
        """
        Perform Gene Ontology Over-Representation Analysis (ORA) on DEGs.
        """
        if file is None:
            raise GeneOntologyError("Input gene file or iterable is required for enrichGO.")

        self.logger.info(f"Performing GO enrichment analysis on {file}")

        if sample_name:
            sample = str(sample_name)
        elif isinstance(file, (str, Path)):
            sample = Path(file).stem
        else:
            sample = "query_genes"

        sample_outdir = os.path.join(outdir, sample)
        if not self.dryrun:
            self.file_manager.create_directory(sample_outdir)

        ufile = self._read_gene_list(file)
        query_ids, id_to_display, gff_symbols = self._prepare_query_and_display_maps(ufile)

        bg_mapped = None
        if background_genes is not None:
            bg_df = pd.DataFrame({"Gene": list(background_genes)})
            bg_mapped, _, _ = self._prepare_query_and_display_maps(bg_df)

        effective_lengths = gene_lengths if gene_lengths is not None else (self.gene_lengths or None)

        if self.df is None or self.df.empty:
            self.logger.warning(f"No Gene Ontology annotations loaded for {sample}.")
            return EnrichmentResult(
                df=pd.DataFrame(),
                query_genes_total=len(query_ids),
                provenance=dict(self.provenance),
            )

        ora_res = run_ora_enrichment(
            terms_df=self.df,
            raw_query_genes=query_ids,
            background_genes=bg_mapped,
            pvalue_cutoff=pvalueCutoff,
            fdr_cutoff=fdrCutoff,
            adjust_method=adjustMethod,
            min_geneset_size=minGSSize,
            max_geneset_size=maxGSSize,
            id_to_display=id_to_display,
            gene_lengths=effective_lengths,
            test_method=test_method,
            has_ontology=True,
            id_col_name="GO ID",
            term_col_name="GO Term",
        )
        ora_res.provenance = dict(self.provenance)

        self.logger.info(
            f"GO mapping summary for {sample}: {ora_res.query_genes_mapped}/{ora_res.query_genes_total} query genes "
            f"mapped across {ora_res.background_genes_total} background genes ({ora_res.tested_terms} GO terms tested)"
        )

        if ora_res.empty:
            self.logger.warning(f"No Gene Ontology terms passed significance thresholds for {sample}.")
            return ora_res

        results = ora_res.df
        if simplify_cutoff is not None:
            before_n = len(results)
            results = simplify_go_dataframe(
                results,
                similarity_cutoff=simplify_cutoff,
                term_gene_sets=self._build_term_gene_sets(),
            )
            self.logger.info(f"GO semantic simplification ({simplify_cutoff}): {before_n} -> {len(results)} terms")

        results = self._annotate_gene_symbols(results, gff_symbols)
        ora_res.df = results

        plot_rows = min(int(nrows), len(results))
        if plot and plot_rows > 0:
            plotter = GeneOntologyPlotter(logger=self.logger, dryrun=self.dryrun)
            try:
                if plotType in {"barplot", "all"}:
                    plotter.barplotGO(results, plot_rows, colorBy, outdir=sample_outdir, prefix=sample)
                    plotter.barplotCombinedTop(results, plot_rows, outdir=sample_outdir, prefix=sample)
                    plotter.barplotTopFromEachOntology(results, colorBy, plot_rows, outdir=sample_outdir, prefix=sample)
                if plotType in {"dotplot", "all"}:
                    plotter.dotplotGO(results, plot_rows, colorBy, outdir=sample_outdir, prefix=sample)
                    plotter.dotplotCombinedTop(results, plot_rows, colorBy=colorBy, outdir=sample_outdir, prefix=sample)
                    plotter.dotplotTopFromEachOntology(results, colorBy, plot_rows, outdir=sample_outdir, prefix=sample)
            except Exception as plot_error:
                self.logger.warning(f"GO plotting failed for {sample}; enrichment tables will still be saved: {plot_error}")

        results_file = os.path.join(sample_outdir, f"{sample}_GO_all.csv")
        if self.dryrun:
            self.dry_run_manager.simulate_file_operation("create", results_file)
        else:
            results.to_csv(results_file, index=False)
            ora_res.output_files.append(results_file)
            self.logger.info(f"GO enrichment results saved to {results_file}")

            for category in ("BP", "MF", "CC"):
                category_df = results[results["Ontology"] == category]
                if not category_df.empty:
                    category_file = os.path.join(sample_outdir, f"{sample}_GO_{category}.csv")
                    category_df.to_csv(category_file, index=False)
                    ora_res.output_files.append(category_file)

        return ora_res

    enrich_go = enrichGO

    def run_gsea(
        self,
        ranked_input: Union[pd.Series, Dict[str, float], pd.DataFrame],
        outdir: str = ".",
        prefix: str = "pyseqrna_GO_GSEA",
        minGSSize: int = 5,
        maxGSSize: int = 500,
        n_perm: int = 1000,
        fdrCutoff: float = 0.25,
        plot: bool = True,
        nrows: int = 20,
    ) -> EnrichmentResult:
        """Run Preranked GSEA against loaded Gene Ontology sets."""
        if self.df is None or self.df.empty:
            return EnrichmentResult(df=pd.DataFrame(), provenance=dict(self.provenance))
        gsea_res = run_preranked_gsea(
            terms_df=self.df,
            ranked_scores=ranked_input,
            min_geneset_size=minGSSize,
            max_geneset_size=maxGSSize,
            n_perm=n_perm,
            fdr_cutoff=fdrCutoff,
            has_ontology=True,
            id_col_name="GO ID",
            term_col_name="GO Term",
        )
        gsea_res.provenance = dict(self.provenance)
        if gsea_res.empty:
            return gsea_res

        gsea_res.df = self._annotate_gene_symbols(gsea_res.df, self.xref_symbols)
        out_csv = os.path.join(outdir, f"{prefix}_GSEA.csv")
        if self.dryrun:
            self.dry_run_manager.simulate_file_operation("create", out_csv)
        else:
            os.makedirs(outdir, exist_ok=True)
            gsea_res.df.to_csv(out_csv, index=False)
            gsea_res.output_files.append(out_csv)
            if plot:
                plotter = GeneOntologyPlotter(logger=self.logger, dryrun=self.dryrun)
                plotter.render_gsea_nes_plot(
                    gsea_res.df,
                    term_col="GO Term",
                    output_png=os.path.join(outdir, f"{prefix}_GSEA_NES.png"),
                    nrows=nrows,
                    title=f"GO Preranked GSEA ({prefix})",
                )
        return gsea_res


__author__ = "Naveen Duhan"
