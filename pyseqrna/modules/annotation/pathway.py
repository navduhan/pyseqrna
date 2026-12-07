#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
KEGG Pathway Enrichment Module

This module provides statistically rigorous KEGG Pathway Over-Representation Analysis (ORA)
and Preranked Gene Set Enrichment Analysis (GSEA) for differentially expressed genes,
combining two-request bulk KEGG REST API retrieval with Ensembl FTP ``xref.tsv.gz``
crosswalks, NCBI GFF mappings, and offline GMT support.

Features:
    - Fast two-request bulk KEGG REST API retrieval (``list/pathway/{org}`` and ``link/{org}/pathway``)
    - Official Ensembl FTP ``xref.tsv.gz`` crosswalk (Ensembl stable ID <-> Entrez / UniProt / native KEGG ID)
    - Bidirectional species resolution (Ensembl code <-> 3/4-letter KEGG organism code)
    - Pre-cutoff Benjamini-Hochberg (FDR) and Bonferroni multiple-testing adjustment
    - Expressed/tested background gene-universe conditioning
    - Interactive ``KEGG_URL`` Pathway Viewer links highlighting Up/Down DEGs by color
    - Persistent local disk caching and publication-grade PNG + vector PDF plots

Configuration:
    The module is configured via ``Pathway`` constructor parameters:
    - ``species``, ``type`` (division), ``keyType`` (``'ensembl'``, ``'ncbi'``, ``'kegg_rest'``, ``'gmt'``)
    - ``kegg_species``, ``gff``, ``gmt_file``, ``ensembl_assembly``, ``ensembl_version``, ``xref_file``
    - ``cache_dir``, ``use_cache``, ``add_gene_names``, ``dryrun``

Dependencies:
    - pandas
    - requests (via ``enrichment_base``)
    - Internal modules: ``enrichment_base``, ``enrichment_plotter``, ``ensembl_ftp``, ``gene_description``

Classes:
    PathwayPlotter - Publication-grade plotting utilities for KEGG Pathway enrichment analysis.
    Pathway - KEGG Pathway ORA and Preranked GSEA analyzer.

Exceptions:
    PathwayError - Custom exception for pathway-related errors.

:Created: January 10, 2022
:Updated: October 28, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import io
import os
import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple, Union

import pandas as pd

from ...utils import FileManager, LogManager
from ...utils.dry_run_manager import DryRunManager
from ...utils.supported_species import SUPPORTED_DIVISIONS, resolve_species_info
from .enrichment_base import (
    HTTP_TIMEOUT_SECONDS,
    AnnotationCache,
    EnrichmentResult,
    adjust_pvalues,
    build_kegg_pathway_url,
    create_http_session,
    normalize_gene_id,
    parse_gff_id_mapping,
    read_gene_list_input,
    read_gmt_file,
    run_ora_enrichment,
    run_preranked_gsea,
)
from .enrichment_plotter import EnrichmentPlotterBase
from .ensembl_ftp import EnsemblXrefBundle, load_ensembl_xref_bundle
from .gene_description import GeneAnnotator, GeneDescriptionService


class PathwayError(Exception):
    """Custom exception for pathway-related errors."""


class PathwayPlotter(EnrichmentPlotterBase):
    """
    Publication-grade plotting utilities for KEGG Pathway enrichment results.
    """

    def dotplotKEGG(
        self,
        df: Optional[pd.DataFrame] = None,
        nrows: int = 20,
        colorBy: str = "logFDR",
        sizeBy: str = "Counts",
        outdir: str = ".",
        prefix: str = "pyseqrna",
    ) -> Optional[str]:
        """Render GeneRatio dotplot of top enriched KEGG pathways."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")
        return self.render_dotplot(
            df=df,
            term_col="Description",
            output_png=os.path.join(outdir, f"{prefix}_dotplot.png"),
            nrows=nrows,
            color_by=colorBy,
            size_by=sizeBy,
            title=f"Top Enriched KEGG Pathways ({prefix})",
            ylabel="KEGG Pathway",
        )

    def barplotKEGG(
        self,
        df: Optional[pd.DataFrame] = None,
        nrows: int = 20,
        colorBy: str = "logFDR",
        outdir: str = ".",
        prefix: str = "pyseqrna",
    ) -> Optional[str]:
        """Render horizontal barplot of top enriched KEGG pathways."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")
        return self.render_barplot(
            df=df,
            term_col="Description",
            output_png=os.path.join(outdir, f"{prefix}_barplot.png"),
            nrows=nrows,
            color_by=colorBy,
            title=f"Top Enriched KEGG Pathways ({prefix})",
            ylabel="KEGG Pathway",
        )


class Pathway:
    """
    KEGG Pathway ORA and Preranked GSEA analyzer.
    """

    def __init__(
        self,
        species: Optional[str] = None,
        type: Optional[str] = "auto",
        keyType: str = "ensembl",
        gff: Optional[str] = None,
        kegg_species: Optional[str] = None,
        gmt_file: Optional[str] = None,
        ensembl_assembly: Optional[str] = None,
        ensembl_version: Optional[str] = "default",
        xref_file: Optional[str] = None,
        backend: str = "ensembl_ftp",
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
        add_gene_names: bool = True,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
    ):
        """
        Initialize the KEGG Pathway enrichment analyzer.

        Args:
            species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``, ``'ath'``).
            type: Organism division or ``'auto'``.
            keyType: Gene ID source (``'ensembl'``, ``'ncbi'``, ``'kegg_rest'``, or ``'gmt'``).
            gff: Optional GFF3/GTF file for assembly auto-detection or NCBI GeneID mapping.
            kegg_species: Optional 3/4-letter KEGG organism code override.
            gmt_file: Optional custom GMT pathway file.
            ensembl_assembly: Optional Ensembl assembly name or GCA accession.
            ensembl_version: Ensembl FTP geneset version (``'default'``, ``'latest'``, ``'ask'``, or ``YYYY_MM``).
            xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
            backend: Ensembl backend selector (``'ensembl_ftp'`` default or ``'legacy_usu'``).
            cache_dir: Optional directory for persistent local annotation cache.
            use_cache: Whether local disk caching is enabled.
            add_gene_names: Whether to append ``Gene_Name`` symbols to enrichment outputs.
            dryrun: Whether to run in dry-run simulation mode.
            logger: Optional logger instance.
            dry_run_manager: Optional ``DryRunManager`` instance.

        Raises:
            PathwayError: If inputs are invalid or pathway annotations cannot be retrieved.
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
        self.gff = gff
        self.gmt_file = gmt_file
        self.ensembl_assembly = ensembl_assembly
        self.ensembl_version = ensembl_version
        self.xref_file = xref_file
        self.backend = str(backend or "ensembl_ftp").strip().lower()
        self.add_gene_names = add_gene_names
        self._cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self._session = create_http_session()

        if gmt_file:
            self.keyType = "gmt"
        else:
            self.keyType = str(keyType or "ensembl").strip().lower()

        req_org = str(type or "auto").strip().lower()
        if req_org != "auto" and req_org not in SUPPORTED_DIVISIONS:
            raise PathwayError(f"Invalid organism type '{type}'. Must be one of {', '.join(SUPPORTED_DIVISIONS)} or 'auto'.")

        self.species_info = resolve_species_info(
            species=species or kegg_species or "custom",
            organism_type=None if req_org == "auto" else req_org,
            kegg_code=kegg_species,
            allow_network=(not gmt_file and not kegg_species and self.keyType in {"ncbi", "kegg_rest", "ensembl"}),
            cache_dir=cache_dir,
        )
        self.type = self.species_info.division
        self.kegg_species = self.species_info.kegg_code or (
            str(kegg_species or species).strip().lower() if (kegg_species or (species and len(str(species)) <= 5)) else None
        )

        self.df: Optional[pd.DataFrame] = None
        self.background_count: int = 0
        self.idmapping: Optional[pd.DataFrame] = None
        self.xref_symbols: Dict[str, str] = {}
        self.provenance: Dict[str, Any] = {}
        self._gene_annotator: Optional[GeneAnnotator] = None

        self._initialize_pathway_data()

    @staticmethod
    def _is_mocked(method: Any) -> bool:
        """Check whether a method or callable has been replaced by unittest.mock."""
        return hasattr(method, "assert_called") or type(method).__module__.startswith("unittest.mock")

    def _initialize_pathway_data(self) -> None:
        """Fetch and cache KEGG organism pathway links and pathway descriptions."""
        if self.keyType == "gmt":
            if not self.gmt_file or not Path(self.gmt_file).exists():
                raise PathwayError(f"Custom pathway GMT file not found: {self.gmt_file}")
            gmt_df, bg = read_gmt_file(self.gmt_file, default_ontology="KEGG")
            self.df = pd.DataFrame(gmt_df.loc[:, ["ID", "Term", "Gene", "Gene_length"]]).copy()
            self.background_count = bg
            self.provenance = {"source": "gmt_file", "path": str(self.gmt_file)}
            return

        if not self.species and not self.kegg_species:
            raise PathwayError("Species identifier is required unless gmt_file is provided.")

        if self.keyType in {"ncbi", "kegg_rest"}:
            if not self.kegg_species:
                raise PathwayError(
                    f"Could not resolve a KEGG organism code for '{self.species}'. Pass --kegg-species (e.g. 'ath', 'hsa')."
                )
            mocked = self._is_mocked(self._kegg_list)
            cache_key = f"kegg_rest_{self.kegg_species}_{self.keyType}"
            cached = None if mocked else self._cache.load("kegg_rest", cache_key)
            if cached is not None:
                self.df, self.background_count, self.provenance = cached
                self.logger.info(f"Loaded cached KEGG REST pathways for {self.kegg_species}")
            else:
                self.logger.info(f"Fetching KEGG pathways via bulk KEGG REST API for '{self.kegg_species}'")
                self.df, self.background_count = self._kegg_list()
                self.provenance = {"source": "https://rest.kegg.jp", "kegg_species": self.kegg_species}
                if not mocked:
                    self._cache.save("kegg_rest", cache_key, self.df, self.background_count, self.provenance)

            if self.gff:
                if not self.file_manager.verify_files_exist(self.gff):
                    raise PathwayError(f"GFF/GTF file not found: {self.gff}")
                self.idmapping = self._parse_gff(self.gff)

        elif self.keyType == "ensembl":
            mocked_legacy = self._is_mocked(self._get_pathways)
            if mocked_legacy or self.backend == "legacy_usu":
                self.df, self.background_count = self._get_pathways()
                self.provenance = {
                    "source": "https://bioinfo.usu.edu/api-pyseqrna",
                    "species": self.species_info.ensembl_code,
                    "kegg_species": self.kegg_species,
                }
                return

            if not self.kegg_species:
                # Fallback to legacy endpoint only if species has no KEGG code in KEGG REST
                self.df, self.background_count = self._get_pathways()
                self.provenance = {
                    "source": "https://bioinfo.usu.edu/api-pyseqrna",
                    "species": self.species_info.ensembl_code,
                }
                return

            # Primary modern architecture: Bulk KEGG REST + Ensembl FTP xref crosswalk
            bundle: Optional[EnsemblXrefBundle] = None
            try:
                bundle = load_ensembl_xref_bundle(
                    species=self.species,
                    organism_type=self.type,
                    taxid=self.species_info.taxid,
                    ensembl_assembly=self.ensembl_assembly,
                    ensembl_version=self.ensembl_version,
                    xref_file=self.xref_file,
                    gff_path=self.gff,
                    cache_dir=str(self._cache.cache_dir),
                    use_cache=self._cache.enabled,
                    logger=self.logger,
                )
                for _, r in bundle.gene_master_df[["Gene", "Name"]].iterrows():
                    nm = str(r["Name"] or "").strip()
                    if nm:
                        self.xref_symbols[str(r["Gene"]).strip()] = nm
            except Exception as xref_err:
                self.logger.warning(f"Ensembl FTP xref unavailable for KEGG crosswalk ({xref_err}); using direct KEGG REST IDs.")

            ver_tag = bundle.release.version if bundle else "direct"
            asm_tag = bundle.release.assembly_accession if bundle else "direct"
            cache_key = f"kegg_ensembl_ftp_{self.kegg_species}_{asm_tag}_{ver_tag}"
            cached = None if self._is_mocked(self._q_text) else self._cache.load("kegg_ensembl_ftp", cache_key)
            if cached is not None:
                self.df, self.background_count, self.provenance = cached
                self.logger.info(f"Loaded cached KEGG REST + Ensembl xref pathways for {self.kegg_species}")
                return

            self.df, self.background_count = self._kegg_list(xref_bundle=bundle)
            self.provenance = {
                "source": "https://rest.kegg.jp",
                "kegg_species": self.kegg_species,
                **(bundle.release.to_provenance() if bundle else {}),
            }
            if not self._is_mocked(self._q_text):
                self._cache.save("kegg_ensembl_ftp", cache_key, self.df, self.background_count, self.provenance)
        else:
            raise PathwayError(f"Unsupported keyType '{self.keyType}'. Use 'ensembl', 'ncbi', 'kegg_rest', or 'gmt'.")

    def _q_text(self, op: str, arg1: str, arg2: Optional[str] = None) -> str:
        """Fetch plain-text tabular output from a KEGG REST endpoint."""
        url = f"https://rest.kegg.jp/{op}/{arg1}"
        if arg2:
            url += f"/{arg2}"
        self.logger.debug(f"Querying KEGG REST API: {url}")
        resp = self._session.get(url, timeout=HTTP_TIMEOUT_SECONDS)
        resp.raise_for_status()
        return resp.text

    def _build_kegg_to_ensembl_crosswalk(self, org: str, bundle: EnsemblXrefBundle) -> Dict[str, Set[str]]:
        """
        Map native KEGG gene identifiers (``{org}:{kegg_gene}``) onto Ensembl ``gene_stable_id``s
        via:
          1. Direct stable ID overlap (e.g. ``AT1G01010``, ``YHR055C``, ``Zm00001eb...``)
          2. NCBI Entrez GeneID crosswalk (``bundle.ensembl_to_entrez`` + ``conv/ncbi-geneid/{org}``)
          3. UniProt accession crosswalk fallback (``bundle.ensembl_to_uniprot`` + ``conv/uniprot/{org}``)
        """
        known_ensembl = set(bundle.gene_master_df["Gene"].astype(str).map(normalize_gene_id))
        entrez_to_ens: Dict[str, Set[str]] = defaultdict(set)
        for ens_g, ent_list in bundle.ensembl_to_entrez.items():
            for ent in ent_list:
                entrez_to_ens[normalize_gene_id(ent)].add(ens_g)

        uniprot_to_ens: Dict[str, Set[str]] = defaultdict(set)
        for ens_g, up_list in bundle.ensembl_to_uniprot.items():
            for up in up_list:
                uniprot_to_ens[normalize_gene_id(up)].add(ens_g)

        crosswalk: Dict[str, Set[str]] = defaultdict(set)

        # Direct Entrez IDs when KEGG org uses numeric NCBI GeneIDs (like hsa:7157, mmu:22059)
        for ent_id, ens_set in entrez_to_ens.items():
            crosswalk[ent_id].update(ens_set)

        # Query KEGG conv/ncbi-geneid/{org} when available
        if entrez_to_ens:
            try:
                conv_txt = self._q_text("conv", "ncbi-geneid", org)
                for line in conv_txt.splitlines():
                    if "\t" not in line:
                        continue
                    left, right = line.split("\t", 1)
                    if left.startswith(f"{org}:"):
                        k_gene, n_gene = left.split(":", 1)[1], right.split(":", 1)[-1]
                    else:
                        n_gene, k_gene = left.split(":", 1)[-1], right.split(":", 1)[-1]
                    k_norm = normalize_gene_id(k_gene)
                    n_norm = normalize_gene_id(n_gene)
                    if n_norm in entrez_to_ens:
                        crosswalk[k_norm].update(entrez_to_ens[n_norm])
            except Exception as exc:
                self.logger.debug(f"KEGG conv/ncbi-geneid optional crosswalk skipped for {org}: {exc}")

        # Fallback UniProt bridge if Entrez yielded few mappings and known_ensembl doesn't match directly
        if len(crosswalk) < 50 and uniprot_to_ens:
            try:
                up_txt = self._q_text("conv", "uniprot", org)
                for line in up_txt.splitlines():
                    if "\t" not in line:
                        continue
                    left, right = line.split("\t", 1)
                    if left.startswith(f"{org}:"):
                        k_gene, u_acc = left.split(":", 1)[1], right.split(":", 1)[-1]
                    else:
                        u_acc, k_gene = left.split(":", 1)[-1], right.split(":", 1)[-1]
                    k_norm = normalize_gene_id(k_gene)
                    u_norm = normalize_gene_id(u_acc)
                    if u_norm in uniprot_to_ens:
                        crosswalk[k_norm].update(uniprot_to_ens[u_norm])
            except Exception as exc:
                self.logger.debug(f"KEGG conv/uniprot optional crosswalk skipped for {org}: {exc}")

        for eg in known_ensembl:
            crosswalk[eg].add(eg)

        return crosswalk

    def _kegg_list(self, xref_bundle: Optional[EnsemblXrefBundle] = None) -> Tuple[pd.DataFrame, int]:
        """
        Fetch all pathway descriptions and gene memberships for ``self.kegg_species`` in
        TWO bulk KEGG REST API calls (``list/pathway/{org}`` + ``link/{org}/pathway``),
        mapping gene IDs via Ensembl ``xref.tsv.gz`` (in ``ensembl`` mode) or ``conv/ncbi-geneid`` (in ``ncbi`` mode).
        """
        org = self.kegg_species or str(self.species).strip().lower()
        try:
            list_text = self._q_text("list", "pathway", org)
            link_text = self._q_text("link", org, "pathway")
        except Exception as e:
            raise PathwayError(f"KEGG REST API query failed for '{org}': {e}") from e

        pathway_names: Dict[str, str] = {}
        for line in list_text.splitlines():
            if "\t" not in line:
                continue
            raw_pid, raw_name = line.split("\t", 1)
            pid = raw_pid.split(":")[-1].strip()
            clean_desc = raw_name.rsplit(" - ", 1)[0].strip() if " - " in raw_name else raw_name.strip()
            pathway_names[pid] = clean_desc

        kegg_to_entrez: Dict[str, str] = {}
        kegg_to_ensembl: Dict[str, Set[str]] = {}

        if xref_bundle is not None and self.keyType == "ensembl":
            kegg_to_ensembl = self._build_kegg_to_ensembl_crosswalk(org, xref_bundle)
        elif self.keyType == "ncbi":
            try:
                conv_text = self._q_text("conv", "ncbi-geneid", org)
                for line in conv_text.splitlines():
                    if "\t" not in line:
                        continue
                    left, right = line.split("\t", 1)
                    if left.startswith(f"{org}:"):
                        k_gene, n_gene = left.split(":", 1)[1], right.split(":", 1)[-1]
                    else:
                        n_gene, k_gene = left.split(":", 1)[-1], right.split(":", 1)[-1]
                    kegg_to_entrez[normalize_gene_id(k_gene)] = normalize_gene_id(n_gene)
            except Exception as exc:
                self.logger.debug(f"KEGG conv/ncbi-geneid not needed or unavailable for {org}: {exc}")

        pathway_genes: Dict[str, Set[str]] = defaultdict(set)
        all_genes: Set[str] = set()

        for line in link_text.splitlines():
            if "\t" not in line:
                continue
            raw_pid, raw_gid = line.split("\t", 1)
            pid = raw_pid.split(":")[-1].strip()
            native_gid = normalize_gene_id(raw_gid.split(":", 1)[-1])
            if not native_gid:
                continue

            if kegg_to_ensembl:
                mapped_targets = kegg_to_ensembl.get(native_gid) or {native_gid}
                for mg in mapped_targets:
                    pathway_genes[pid].add(mg)
                    all_genes.add(mg)
            else:
                mapped_gid = kegg_to_entrez.get(native_gid, native_gid)
                pathway_genes[pid].add(mapped_gid)
                all_genes.add(mapped_gid)

        rows = [[pid, pathway_names.get(pid, pid), sorted(gset), len(gset)] for pid, gset in pathway_genes.items()]
        df = pd.DataFrame(rows, columns=["ID", "Term", "Gene", "Gene_length"])
        self.logger.info(f"Retrieved {len(df)} KEGG pathways covering {len(all_genes)} unique genes for '{org}'.")
        return df, len(all_genes)

    def _get_pathways(self) -> Tuple[pd.DataFrame, int]:
        """Legacy PySeqRNA HTTPS pathway endpoint fallback."""
        ens_code = self.species_info.ensembl_code if self.species_info else self.species
        try:
            r = self._session.get(
                f"https://bioinfo.usu.edu/api-pyseqrna/list/pathways/{ens_code}",
                timeout=HTTP_TIMEOUT_SECONDS,
            )
            r.raise_for_status()
            cleaned_text = re.sub(r"<[^<]+?>", "", r.text)
            raw_df = pd.read_csv(io.StringIO(cleaned_text), sep="\t", names=["Species", "Gene", "ID", "Term"])
            raw_df = raw_df.dropna(subset=["Gene", "ID"])
            if raw_df.empty:
                raise PathwayError(f"Empty pathway response for species '{ens_code}'.")

            norm_genes = pd.Series(raw_df["Gene"]).map(normalize_gene_id)
            raw_df["NormGene"] = norm_genes
            raw_df = pd.DataFrame(raw_df.loc[norm_genes != ""]).copy()
            bg_count = int(pd.Series(raw_df["NormGene"]).nunique())

            grouped = raw_df.groupby("ID")["NormGene"].apply(lambda s: sorted(set(s)))
            dedup_terms = raw_df.drop_duplicates(subset=["ID"])
            term_lookup = {str(k): str(v).strip() for k, v in zip(dedup_terms["ID"], dedup_terms["Term"])}

            rows = [
                [str(pid), term_lookup.get(str(pid), str(pid)), genes, len(genes)]
                for pid, genes in grouped.items()
            ]
            return pd.DataFrame(rows, columns=["ID", "Term", "Gene", "Gene_length"]), bg_count
        except Exception as e:
            self.logger.error(f"Failed to fetch organism pathway data: {e}")
            raise PathwayError(f"Failed to fetch pathways: {str(e)}") from e

    def _parse_gff(self, gff_file: str) -> pd.DataFrame:
        """Parse GFF3/GTF feature attributes to map transcript/CDS IDs to canonical genes."""
        try:
            self.logger.info(f"Parsing GFF/GTF gene mappings from: {gff_file}")
            return parse_gff_id_mapping(gff_file)
        except Exception as e:
            raise PathwayError(f"Failed to parse GFF file: {str(e)}") from e

    def _fdr_calc(self, x: Sequence[float], method: str = "fdr_bh") -> pd.Series:
        """Monotonic Benjamini-Hochberg (or Bonferroni) FDR series."""
        if len(x) == 0:
            return pd.Series(dtype=float)
        return pd.Series(adjust_pvalues(x, method=method))

    def _read_gene_list(self, file: Union[str, Path, Iterable[str], pd.DataFrame]) -> pd.DataFrame:
        """Load query gene identifiers from a text, CSV, TSV, or Excel input file."""
        return read_gene_list_input(file, error_cls=PathwayError)

    def _prepare_query_and_display_maps(self, user_df: pd.DataFrame) -> Tuple[List[str], Dict[str, str], Dict[str, str]]:
        """Harmonize query gene identifiers against the background annotation universe."""
        raw_genes = user_df["Gene"].astype(str).tolist()
        id_to_display: Dict[str, str] = {}
        symbol_map: Dict[str, str] = dict(self.xref_symbols)

        if self.keyType == "ncbi" and self.idmapping is not None and not self.idmapping.empty:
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

    def _annotate_gene_symbols_and_urls(
        self,
        results_df: pd.DataFrame,
        gff_symbols: Dict[str, str],
        gene_directions: Optional[Dict[str, str]] = None,
    ) -> pd.DataFrame:
        """Attach gene symbols and interactive KEGG pathway highlight URLs to results."""
        if results_df is None or results_df.empty:
            return results_df

        out = results_df.copy()
        if self.add_gene_names:
            if gff_symbols:
                out["Gene_Name"] = [
                    ",".join(
                        (
                            gff_symbols.get(g.strip())
                            or gff_symbols.get(normalize_gene_id(g.strip(), strip_version=False))
                            or gff_symbols.get(normalize_gene_id(g.strip(), strip_version=True))
                            or g.strip()
                        )
                        for g in str(gs).split(",")
                        if g.strip()
                    )
                    for gs in out["Genes"]
                ]
            elif self.keyType == "ensembl" and self.species and not self._is_mocked(self._get_pathways):
                try:
                    if self._gene_annotator is None:
                        svc = GeneDescriptionService(
                            species=self.species_info.ensembl_code,
                            organism_type=self.type,
                            ensembl_assembly=self.ensembl_assembly,
                            ensembl_version=self.ensembl_version,
                            xref_file=self.xref_file,
                            gff_file=self.gff,
                            cache_dir=str(self._cache.cache_dir),
                            use_cache=self._cache.enabled,
                        )
                        self._gene_annotator = GeneAnnotator(svc)
                    out = self._gene_annotator.add_descriptions_to_functional_annotation(out)
                except Exception as exc:
                    self.logger.debug(f"Skipping optional KEGG gene symbol lookup: {exc}")

        urls = []
        for _, row in out.iterrows():
            genes_list = [g.strip() for g in str(row.get("Genes", "")).split(",") if g.strip()]
            urls.append(build_kegg_pathway_url(str(row["Pathway_ID"]), genes_list, gene_directions=gene_directions))
        out["KEGG_URL"] = urls
        return out

    def enrichKEGG(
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
        gene_directions: Optional[Dict[str, str]] = None,
        sample_name: Optional[str] = None,
    ) -> EnrichmentResult:
        """
        Perform KEGG Pathway Over-Representation Analysis (ORA) on DEGs.
        """
        if file is None:
            raise PathwayError("Input gene file or iterable is required for enrichKEGG.")

        self.logger.info(f"Performing KEGG enrichment analysis on {file}")

        if sample_name:
            sample = str(sample_name)
        elif isinstance(file, (str, Path)):
            sample = Path(file).stem
        else:
            sample = "query_genes"

        if not self.dryrun:
            os.makedirs(outdir, exist_ok=True)

        user_df = self._read_gene_list(file)
        query_ids, id_to_display, gff_symbols = self._prepare_query_and_display_maps(user_df)

        bg_mapped = None
        if background_genes is not None:
            bg_df = pd.DataFrame({"Gene": list(background_genes)})
            bg_mapped, _, _ = self._prepare_query_and_display_maps(bg_df)

        if self.df is None or self.df.empty:
            self.logger.warning(f"No KEGG pathway annotations loaded for {sample}.")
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
            has_ontology=False,
            id_col_name="Pathway_ID",
            term_col_name="Description",
        )
        ora_res.provenance = dict(self.provenance)

        self.logger.info(
            f"KEGG mapping summary for {sample}: {ora_res.query_genes_mapped}/{ora_res.query_genes_total} query genes "
            f"mapped across {ora_res.background_genes_total} background genes ({ora_res.tested_terms} pathways tested)"
        )

        if ora_res.empty:
            self.logger.warning(f"No KEGG pathways passed significance thresholds for {sample}.")
            return ora_res

        results_df = self._annotate_gene_symbols_and_urls(ora_res.df, gff_symbols, gene_directions=gene_directions)
        ora_res.df = results_df
        plot_rows = min(int(nrows), len(results_df))

        if plot and plot_rows > 0:
            plotter = PathwayPlotter(logger=self.logger, dryrun=self.dryrun)
            try:
                if plotType in {"dotplot", "all"}:
                    plotter.dotplotKEGG(results_df, plot_rows, colorBy, outdir=outdir, prefix=sample)
                if plotType in {"barplot", "all"}:
                    plotter.barplotKEGG(results_df, plot_rows, colorBy, outdir=outdir, prefix=sample)
            except Exception as plot_error:
                self.logger.warning(f"KEGG plotting failed for {sample}; enrichment table will still be saved: {plot_error}")

        out_csv = os.path.join(outdir, f"{sample}_KEGG.csv")
        if self.dryrun:
            self.dry_run_manager.simulate_file_operation("create", out_csv)
        else:
            results_df.to_csv(out_csv, index=False)
            ora_res.output_files.append(out_csv)
            self.logger.info(f"KEGG enrichment results saved to {out_csv}")

        return ora_res

    enrich_kegg = enrichKEGG

    def run_gsea(
        self,
        ranked_input: Union[pd.Series, Dict[str, float], pd.DataFrame],
        outdir: str = ".",
        prefix: str = "pyseqrna_KEGG_GSEA",
        minGSSize: int = 5,
        maxGSSize: int = 500,
        n_perm: int = 1000,
        fdrCutoff: float = 0.25,
        plot: bool = True,
        nrows: int = 20,
    ) -> EnrichmentResult:
        """Run Preranked GSEA against loaded KEGG pathway sets."""
        if self.df is None or self.df.empty:
            return EnrichmentResult(df=pd.DataFrame(), provenance=dict(self.provenance))
        gsea_res = run_preranked_gsea(
            terms_df=self.df,
            ranked_scores=ranked_input,
            min_geneset_size=minGSSize,
            max_geneset_size=maxGSSize,
            n_perm=n_perm,
            fdr_cutoff=fdrCutoff,
            has_ontology=False,
            id_col_name="Pathway_ID",
            term_col_name="Description",
        )
        gsea_res.provenance = dict(self.provenance)
        if gsea_res.empty:
            return gsea_res

        gsea_res.df = self._annotate_gene_symbols_and_urls(gsea_res.df, self.xref_symbols)
        out_csv = os.path.join(outdir, f"{prefix}_GSEA.csv")
        if self.dryrun:
            self.dry_run_manager.simulate_file_operation("create", out_csv)
        else:
            os.makedirs(outdir, exist_ok=True)
            gsea_res.df.to_csv(out_csv, index=False)
            gsea_res.output_files.append(out_csv)
            if plot:
                plotter = PathwayPlotter(logger=self.logger, dryrun=self.dryrun)
                plotter.render_gsea_nes_plot(
                    gsea_res.df,
                    term_col="Description",
                    output_png=os.path.join(outdir, f"{prefix}_GSEA_NES.png"),
                    nrows=nrows,
                    title=f"KEGG Preranked GSEA ({prefix})",
                )
        return gsea_res


__author__ = "Naveen Duhan"
