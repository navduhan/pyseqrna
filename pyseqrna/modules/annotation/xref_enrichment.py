#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl Xref Functional Enrichment Module (Reactome, InterPro Domains, Anatomy/PO Ontology)

This module provides Over-Representation Analysis (ORA) and Preranked Gene Set Enrichment
Analysis (GSEA) directly from Ensembl FTP ``xref.tsv.gz`` cross-references or custom GMT files.

Features:
    - Reactome and Plant Reactome pathway enrichment (``category='reactome'``)
    - InterPro and Pfam protein domain/family enrichment (``category='interpro'``) with automatic
      EBI InterPro entry name hydration
    - Plant Structure Ontology (``PO:``), Uberon, and HPO anatomical enrichment (``category='anatomy'``)
    - Interactive external database deep-links (``Reactome_URL``, ``InterPro_URL``, ``Ontology_URL``)
    - Publication-grade barplots, dotplots, directional dotplots, and GSEA NES charts (PNG + PDF)

Configuration:
    Configured via ``XrefGeneSetEnricher`` constructor parameters (``category``, ``species``,
    ``organism_type``, ``ensembl_assembly``, ``ensembl_version``, ``xref_file``, ``gff``,
    ``gmt_file``, ``cache_dir``, ``use_cache``, ``dryrun``).

Dependencies:
    - pandas
    - Internal modules: ``enrichment_base``, ``enrichment_plotter``, ``ensembl_ftp``

Classes / Functions / Exceptions:
    - XrefEnrichmentError: Custom exception for xref-based enrichment errors.
    - XrefEnrichmentPlotter: Visualization utilities for Reactome, InterPro, and Anatomy enrichment.
    - XrefGeneSetEnricher: Unified ORA and Preranked GSEA analyzer for xref gene-set categories.
    - build_xref_external_url: Constructs external Pathway Browser, InterPro, and Ontology URLs.

:Created: June 3, 2026
:Updated: November 4, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Any, Dict, Iterable, Optional, Tuple, Union

import pandas as pd

from ...utils import FileManager, LogManager
from ...utils.dry_run_manager import DryRunManager
from ...utils.supported_species import SUPPORTED_DIVISIONS, resolve_species_info
from .enrichment_base import (
    AnnotationCache,
    EnrichmentResult,
    create_http_session,
    read_gene_list_input,
    read_gmt_file,
    run_ora_enrichment,
    run_preranked_gsea,
)
from .enrichment_plotter import EnrichmentPlotterBase
from .ensembl_ftp import EnsemblXrefBundle, load_ensembl_xref_bundle


class XrefEnrichmentError(Exception):
    """Raised when Xref-based functional enrichment fails."""


_CATEGORY_META: Dict[str, Tuple[str, str, str, bool, str]] = {
    # category -> (id_col, term_col, display_title, has_ontology, url_col)
    "reactome": ("Pathway_ID", "Description", "Reactome Pathways", False, "Reactome_URL"),
    "interpro": ("Domain_ID", "Description", "InterPro Protein Domains", False, "InterPro_URL"),
    "anatomy": ("Ontology_ID", "Term", "Anatomy / Structure Ontology", True, "Ontology_URL"),
}


def build_xref_external_url(category: str, term_id: str, organism_division: str = "plants") -> str:
    """
    Construct an interactive external browser URL for a Reactome, InterPro, or Anatomy term.

    Args:
        category: Enrichment category (``'reactome'``, ``'interpro'``, or ``'anatomy'``).
        term_id: Identifier of the pathway, protein domain, or ontology term.
        organism_division: Organism division used to distinguish Plant Reactome vs Reactome.

    Returns:
        str: Validated HTTPS URL string (or empty string if ``term_id`` is empty).
    """
    tid = str(term_id or "").strip()
    if not tid:
        return ""
    cat = category.lower()
    if cat == "reactome":
        if organism_division == "plants" and not tid.startswith(("R-HSA-", "R-MMU-", "R-RNO-", "R-DRE-", "R-DME-", "R-CEL-", "R-SCE-")):
            return f"https://plantreactome.gramene.org/PathwayBrowser/#/{tid}"
        return f"https://reactome.org/PathwayBrowser/#/{tid}"
    if cat == "interpro":
        if tid.startswith("IPR"):
            return f"https://www.ebi.ac.uk/interpro/entry/InterPro/{tid}/"
        if tid.startswith("PF"):
            return f"https://www.ebi.ac.uk/interpro/entry/pfam/{tid}/"
        return f"https://www.ebi.ac.uk/interpro/search/text/{tid}/"
    if cat == "anatomy":
        if tid.startswith("PO:"):
            return f"https://browser.planteome.org/amigo/term/{tid}"
        return f"https://www.ebi.ac.uk/ols4/search?q={tid}"
    return ""


class XrefEnrichmentPlotter(EnrichmentPlotterBase):
    """Publication-grade dotplots, barplots, and GSEA NES plots for Reactome, InterPro, and Anatomy sets."""

    def plot_all(
        self,
        df: pd.DataFrame,
        term_col: str,
        title_label: str,
        outdir: str,
        prefix: str,
        nrows: int = 20,
        color_by: str = "logFDR",
        plot_type: str = "all",
    ) -> None:
        """
        Render dotplots and/or barplots (PNG + vector PDF) for enriched xref terms.

        Args:
            df: Enrichment result DataFrame.
            term_col: Column containing term descriptions.
            title_label: Human-readable category title for plot axes and headers.
            outdir: Output directory path.
            prefix: File stem prefix.
            nrows: Maximum top terms to display.
            color_by: Significance color metric.
            plot_type: ``'dotplot'``, ``'barplot'``, or ``'all'``.
        """
        if plot_type in {"dotplot", "all"}:
            self.render_dotplot(
                df=df,
                term_col=term_col,
                output_png=os.path.join(outdir, f"{prefix}_dotplot.png"),
                nrows=nrows,
                color_by=color_by,
                title=f"Top Enriched {title_label} ({prefix})",
                ylabel=title_label,
            )
        if plot_type in {"barplot", "all"}:
            self.render_barplot(
                df=df,
                term_col=term_col,
                output_png=os.path.join(outdir, f"{prefix}_barplot.png"),
                nrows=nrows,
                color_by=color_by,
                title=f"Top Enriched {title_label} ({prefix})",
                ylabel=title_label,
            )


class XrefGeneSetEnricher:
    """
    Unified ORA and Preranked GSEA analyzer for Reactome pathways, InterPro protein domains,
    and Anatomy / Plant Structure Ontology (``PO:``) terms extracted from Ensembl ``xref.tsv.gz``.
    """

    def __init__(
        self,
        category: str,
        species: Optional[str] = None,
        organism_type: str = "auto",
        taxid: Optional[str] = None,
        ensembl_assembly: Optional[str] = None,
        ensembl_version: Optional[str] = "default",
        xref_file: Optional[str] = None,
        gff: Optional[str] = None,
        gmt_file: Optional[str] = None,
        xref_bundle: Optional[EnsemblXrefBundle] = None,
        cache_dir: Optional[str] = None,
        use_cache: bool = True,
        add_gene_names: bool = True,
        resolve_interpro_names: bool = True,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
    ):
        """
        Initialize the Xref gene-set enrichment analyzer.

        Args:
            category: Enrichment category (``'reactome'``, ``'interpro'``, or ``'anatomy'``).
            species: Species code, scientific name, KEGG code, or TaxID.
            organism_type: Organism division (``'auto'``, ``'plants'``, ``'animals'``, ``'fungi'``, ``'protists'``, ``'metazoa'``).
            taxid: Optional NCBI Taxonomy ID.
            ensembl_assembly: Optional Ensembl assembly name or GCA accession.
            ensembl_version: Ensembl FTP geneset version (``'default'``, ``'latest'``, ``'ask'``, or ``YYYY_MM``).
            xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
            gff: Optional GFF3/GTF file for assembly auto-detection.
            gmt_file: Optional custom GMT file override.
            xref_bundle: Optional pre-loaded ``EnsemblXrefBundle`` instance.
            cache_dir: Optional directory for persistent annotation cache.
            use_cache: Whether disk caching is enabled.
            add_gene_names: Whether to append ``Gene_Name`` symbols to enrichment outputs.
            resolve_interpro_names: Whether to query EBI InterPro API for unnamed IPR domain IDs.
            dryrun: Whether to run in dry-run simulation mode.
            logger: Optional logger instance.
            dry_run_manager: Optional DryRunManager instance.

        Raises:
            XrefEnrichmentError: If ``category``, ``organism_type``, or input files are invalid.
        """
        cat = str(category or "").strip().lower()
        if cat not in _CATEGORY_META:
            raise XrefEnrichmentError(f"Unsupported xref enrichment category '{category}'. Choose from {list(_CATEGORY_META)}")
        self.category = cat
        self.id_col, self.term_col, self.title_label, self.has_ontology, self.url_col = _CATEGORY_META[cat]

        if logger is None:
            self.logger = LogManager().logger
        else:
            self.logger = logger

        self.file_manager = FileManager(logger=self.logger)
        self.dry_run_manager = (
            dry_run_manager if dry_run_manager is not None else DryRunManager(enabled=dryrun, logger=self.logger)
        )
        self.dryrun = dryrun
        self.species = species
        self.add_gene_names = add_gene_names
        self.resolve_interpro_names = resolve_interpro_names
        self._cache = AnnotationCache(cache_dir=cache_dir, enabled=use_cache)
        self._session = create_http_session()

        req_org = str(organism_type or "auto").strip().lower()
        if req_org != "auto" and req_org not in SUPPORTED_DIVISIONS:
            raise XrefEnrichmentError(f"Invalid organism_type '{organism_type}'.")

        self.species_info = resolve_species_info(
            species=species or "custom",
            organism_type=None if req_org == "auto" else req_org,
            taxid=taxid,
            allow_network=False,
            cache_dir=cache_dir,
        )
        self.organism_type = self.species_info.division

        self.symbol_map: Dict[str, str] = {}
        self.provenance: Dict[str, Any] = {}
        self.df: pd.DataFrame = pd.DataFrame()
        self.background_count: int = 0

        if gmt_file:
            if not Path(gmt_file).exists():
                raise XrefEnrichmentError(f"GMT file not found: {gmt_file}")
            gmt_df, bg = read_gmt_file(gmt_file, default_ontology=cat.upper())
            self.df = (
                gmt_df.copy()
                if self.has_ontology
                else pd.DataFrame(gmt_df.loc[:, ["ID", "Term", "Gene", "Gene_length"]]).copy()
            )
            self.background_count = bg
            self.provenance = {"source": "gmt_file", "path": str(gmt_file), "category": cat}
        else:
            bundle = xref_bundle or load_ensembl_xref_bundle(
                species=species,
                organism_type=self.organism_type,
                taxid=taxid or self.species_info.taxid,
                ensembl_assembly=ensembl_assembly,
                ensembl_version=ensembl_version,
                xref_file=xref_file,
                gff_path=gff,
                cache_dir=cache_dir,
                use_cache=use_cache,
                logger=self.logger,
            )
            if cat == "reactome":
                self.df = bundle.reactome_terms_df.copy()
            elif cat == "interpro":
                self.df = bundle.interpro_terms_df.copy()
            else:
                self.df = bundle.anatomy_terms_df.copy()

            if not bundle.gene_master_df.empty:
                for _, r in bundle.gene_master_df[["Gene", "Name"]].iterrows():
                    nm = str(r["Name"] or "").strip()
                    if nm:
                        self.symbol_map[str(r["Gene"]).strip()] = nm

            all_g = (
                {
                    g
                    for genes in self.df["Gene"]
                    if isinstance(genes, (list, tuple, set, frozenset))
                    for g in genes
                }
                if (not self.df.empty and "Gene" in self.df.columns)
                else set()
            )
            self.background_count = len(all_g)
            self.provenance = {
                "category": cat,
                **bundle.release.to_provenance(),
            }

    @property
    def available(self) -> bool:
        """Return True when the loaded xref gene-set table contains at least one term."""
        return self.df is not None and not self.df.empty

    def _hydrate_interpro_descriptions(self, results_df: pd.DataFrame) -> pd.DataFrame:
        """Look up human-readable InterPro entry names for enriched IPR accessions when needed."""
        if (
            self.category != "interpro"
            or not self.resolve_interpro_names
            or results_df is None
            or results_df.empty
        ):
            return results_df

        out = results_df.copy()
        needs_lookup = [
            str(r[self.id_col])
            for _, r in out.iterrows()
            if str(r[self.id_col]).startswith("IPR") and str(r[self.term_col]).startswith("InterPro domain IPR")
        ]
        if not needs_lookup:
            return out

        ipr_cache_file = self._cache.cache_dir / "interpro" / "ipr_names.json"
        cached_names: Dict[str, str] = {}
        if self._cache.enabled and ipr_cache_file.exists():
            try:
                cached_names = json.loads(ipr_cache_file.read_text(encoding="utf-8"))
            except Exception:
                cached_names = {}

        updated = False
        for ipr_id in needs_lookup[:50]:
            if ipr_id in cached_names:
                continue
            try:
                resp = self._session.get(f"https://www.ebi.ac.uk/interpro/api/entry/interpro/{ipr_id}", timeout=5)
                if resp.status_code == 200:
                    meta = resp.json().get("metadata", {})
                    name_obj = meta.get("name", {})
                    label = name_obj.get("name") if isinstance(name_obj, dict) else str(name_obj or "")
                    if label:
                        cached_names[ipr_id] = label
                        updated = True
            except Exception:
                break

        if updated and self._cache.enabled:
            ipr_cache_file.parent.mkdir(parents=True, exist_ok=True)
            ipr_cache_file.write_text(json.dumps(cached_names, indent=2), encoding="utf-8")

        if cached_names:
            out[self.term_col] = [
                cached_names.get(str(did), str(desc))
                for did, desc in zip(out[self.id_col], out[self.term_col])
            ]
        return out

    def _decorate_results(self, df: pd.DataFrame) -> pd.DataFrame:
        """Attach gene symbols and ontology metadata columns to enrichment results."""
        if df is None or df.empty:
            return df
        out = self._hydrate_interpro_descriptions(df)
        if self.add_gene_names and self.symbol_map and "Genes" in out.columns:
            out["Gene_Name"] = [
                ",".join(self.symbol_map.get(g.strip(), g.strip()) for g in str(gs).split(",") if g.strip())
                for gs in out["Genes"]
            ]
        out[self.url_col] = [
            build_xref_external_url(self.category, str(tid), organism_division=self.organism_type)
            for tid in out[self.id_col]
        ]
        return out

    def enrich(
        self,
        file: Union[str, Path, Iterable[str], pd.DataFrame],
        pvalueCutoff: float = 0.05,
        fdrCutoff: Optional[float] = 0.05,
        adjustMethod: str = "fdr_bh",
        background_genes: Optional[Iterable[Any]] = None,
        minGSSize: int = 2,
        maxGSSize: int = 5000,
        plot: bool = True,
        plotType: str = "all",
        nrows: int = 20,
        outdir: str = ".",
        colorBy: str = "logFDR",
        sample_name: Optional[str] = None,
    ) -> EnrichmentResult:
        """Perform Over-Representation Analysis (ORA) for the configured xref category."""
        if not self.available:
            self.logger.info(f"No {self.title_label} annotations present in xref source; skipping.")
            return EnrichmentResult(df=pd.DataFrame(), provenance=dict(self.provenance))

        sample = str(sample_name) if sample_name else (Path(file).stem if isinstance(file, (str, Path)) else "query_genes")
        if not self.dryrun:
            os.makedirs(outdir, exist_ok=True)

        user_df = read_gene_list_input(file, error_cls=XrefEnrichmentError)
        raw_genes = user_df["Gene"].astype(str).tolist()

        ora_res = run_ora_enrichment(
            terms_df=self.df,
            raw_query_genes=raw_genes,
            background_genes=background_genes,
            pvalue_cutoff=pvalueCutoff,
            fdr_cutoff=fdrCutoff,
            adjust_method=adjustMethod,
            min_geneset_size=minGSSize,
            max_geneset_size=maxGSSize,
            has_ontology=self.has_ontology,
            id_col_name=self.id_col,
            term_col_name=self.term_col,
        )
        ora_res.provenance = dict(self.provenance)
        if ora_res.empty:
            return ora_res

        ora_res.df = self._decorate_results(ora_res.df)
        suffix = self.category.capitalize()
        prefix = f"{sample}_{suffix}"

        if plot and len(ora_res.df) > 0:
            plotter = XrefEnrichmentPlotter(logger=self.logger, dryrun=self.dryrun)
            try:
                plotter.plot_all(
                    df=ora_res.df,
                    term_col=self.term_col,
                    title_label=self.title_label,
                    outdir=outdir,
                    prefix=prefix,
                    nrows=min(int(nrows), len(ora_res.df)),
                    color_by=colorBy,
                    plot_type=plotType,
                )
            except Exception as exc:
                self.logger.warning(f"{self.title_label} plotting failed for {sample}: {exc}")

        out_csv = os.path.join(outdir, f"{prefix}.csv")
        if self.dryrun:
            self.dry_run_manager.simulate_file_operation("create", out_csv)
        else:
            ora_res.df.to_csv(out_csv, index=False)
            ora_res.output_files.append(out_csv)

        return ora_res

    def run_gsea(
        self,
        ranked_input: Union[pd.Series, Dict[str, float], pd.DataFrame],
        outdir: str = ".",
        prefix: Optional[str] = None,
        minGSSize: int = 5,
        maxGSSize: int = 500,
        n_perm: int = 1000,
        fdrCutoff: float = 0.25,
        plot: bool = True,
        nrows: int = 20,
    ) -> EnrichmentResult:
        """Run Preranked GSEA against the loaded xref gene sets."""
        if not self.available:
            return EnrichmentResult(df=pd.DataFrame(), provenance=dict(self.provenance))

        gsea_res = run_preranked_gsea(
            terms_df=self.df,
            ranked_scores=ranked_input,
            min_geneset_size=minGSSize,
            max_geneset_size=maxGSSize,
            n_perm=n_perm,
            fdr_cutoff=fdrCutoff,
            has_ontology=self.has_ontology,
            id_col_name=self.id_col,
            term_col_name=self.term_col,
        )
        gsea_res.provenance = dict(self.provenance)
        if gsea_res.empty:
            return gsea_res

        gsea_res.df = self._decorate_results(gsea_res.df)
        stem = prefix or f"pyseqrna_{self.category.capitalize()}"
        out_csv = os.path.join(outdir, f"{stem}_GSEA.csv")
        if self.dryrun:
            self.dry_run_manager.simulate_file_operation("create", out_csv)
        else:
            os.makedirs(outdir, exist_ok=True)
            gsea_res.df.to_csv(out_csv, index=False)
            gsea_res.output_files.append(out_csv)
            if plot:
                plotter = XrefEnrichmentPlotter(logger=self.logger, dryrun=self.dryrun)
                plotter.render_gsea_nes_plot(
                    gsea_res.df,
                    term_col=self.term_col,
                    output_png=os.path.join(outdir, f"{stem}_GSEA_NES.png"),
                    nrows=nrows,
                    title=f"{self.title_label} Preranked GSEA ({stem})",
                )
        return gsea_res


__author__ = "Naveen Duhan"
