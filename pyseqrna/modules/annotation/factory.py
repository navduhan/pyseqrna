#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Factory Functions for Gene Annotation Services

This module provides convenient factory functions for creating and initializing gene annotation
services, including gene descriptions and master GFF/xref tables, Gene Ontology (GO) enrichment,
KEGG pathway enrichment, and Ensembl Xref enrichers (Reactome, InterPro domains, Anatomy/PO).
It standardizes species, Ensembl assembly/version, caching, logging, and dry-run propagation.

Features:
    - Factory constructors for ``GeneDescriptionService`` and ``GeneAnnotator`` instances
    - Instantiation of ``GeneOntology`` analyzers supporting Ensembl FTP ``xref.tsv.gz``, NCBI, GAF, and GMT
    - Instantiation of ``Pathway`` KEGG analyzers with Ensembl xref crosswalks and bulk KEGG REST
    - Instantiation of ``XrefGeneSetEnricher`` analyzers for Reactome, InterPro, and Anatomy/PO ontologies
    - Unified propagation of Ensembl assembly/version selectors, cache paths, loggers, and dry-run state

Configuration:
    Configured via parameters passed to individual factory functions (``species``, ``organism_type``,
    ``key_type``, ``taxid``, ``gff``, ``ensembl_assembly``, ``ensembl_version``, ``xref_file``,
    ``cache_dir``, ``dryrun``, ``logger``, and ``dry_run_manager``).

Dependencies:
    - Internal modules: ``ensembl_ftp``, ``gene_description``, ``gene_ontology``, ``pathway``, ``xref_enrichment``

Classes / Functions / Exceptions:
    - create_gene_description_service: Create a gene description and master annotation service.
    - create_gene_annotator: Create a gene annotator with an underlying description service.
    - create_gene_annotator_from_service: Create a gene annotator from an existing service.
    - create_gene_ontology: Create a Gene Ontology ORA and GSEA analyzer.
    - create_pathway: Create a KEGG Pathway ORA and GSEA analyzer.
    - create_xref_enricher: Create a Reactome, InterPro domain, or Anatomy ontology analyzer.

:Created: May 20, 2021
:Updated: October 26, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import logging
from typing import Any, Optional

from .ensembl_ftp import EnsemblXrefBundle
from .gene_description import GeneAnnotator, GeneDescriptionService
from .gene_ontology import GeneOntology
from .pathway import Pathway
from .xref_enrichment import XrefGeneSetEnricher


def create_gene_description_service(
    species: Optional[str],
    organism_type: str = "auto",
    logger: Optional[logging.Logger] = None,
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    ensembl_assembly: Optional[str] = None,
    ensembl_version: Optional[str] = "default",
    xref_file: Optional[str] = None,
    gff_file: Optional[str] = None,
    source: str = "ENSEMBL",
) -> GeneDescriptionService:
    """
    Create and configure a ``GeneDescriptionService`` instance.

    Args:
        species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``).
        organism_type: Organism division (``'auto'``, ``'plants'``, ``'animals'``, ``'fungi'``, ``'protists'``, ``'metazoa'``).
        logger: Optional logger instance.
        cache_dir: Optional directory for persistent annotation cache.
        use_cache: Whether local disk caching is enabled.
        ensembl_assembly: Optional Ensembl assembly name or GCA accession.
        ensembl_version: Ensembl FTP geneset version (``'default'``, ``'latest'``, ``'ask'``, or ``YYYY_MM``).
        xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
        gff_file: Optional path to a GFF3/GTF annotation file.
        source: Annotation source mode (``'ENSEMBL'`` or ``'NCBI'``).

    Returns:
        GeneDescriptionService: Initialized gene description service.
    """
    if logger:
        logger.info(f"Creating gene description service for {species or 'custom'} ({organism_type})")
    return GeneDescriptionService(
        species=species,
        organism_type=organism_type,
        cache_dir=cache_dir,
        use_cache=use_cache,
        ensembl_assembly=ensembl_assembly,
        ensembl_version=ensembl_version,
        xref_file=xref_file,
        gff_file=gff_file,
        source=source,
    )


def create_gene_annotator(
    species: Optional[str],
    organism_type: str = "auto",
    logger: Optional[logging.Logger] = None,
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    ensembl_assembly: Optional[str] = None,
    ensembl_version: Optional[str] = "default",
    xref_file: Optional[str] = None,
    gff_file: Optional[str] = None,
    source: str = "ENSEMBL",
) -> GeneAnnotator:
    """
    Create a ``GeneAnnotator`` backed by a newly initialized ``GeneDescriptionService``.

    Args:
        species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``).
        organism_type: Organism division or ``'auto'``.
        logger: Optional logger instance.
        cache_dir: Optional directory for persistent annotation cache.
        use_cache: Whether local disk caching is enabled.
        ensembl_assembly: Optional Ensembl assembly name or GCA accession.
        ensembl_version: Ensembl FTP geneset version selector.
        xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
        gff_file: Optional path to a GFF3/GTF annotation file.
        source: Annotation source mode (``'ENSEMBL'`` or ``'NCBI'``).

    Returns:
        GeneAnnotator: Initialized gene annotator instance.
    """
    if logger:
        logger.info(f"Creating gene annotator for {species or 'custom'} ({organism_type})")
    service = create_gene_description_service(
        species=species,
        organism_type=organism_type,
        logger=logger,
        cache_dir=cache_dir,
        use_cache=use_cache,
        ensembl_assembly=ensembl_assembly,
        ensembl_version=ensembl_version,
        xref_file=xref_file,
        gff_file=gff_file,
        source=source,
    )
    return GeneAnnotator(service)


def create_gene_annotator_from_service(
    service: GeneDescriptionService, logger: Optional[logging.Logger] = None
) -> GeneAnnotator:
    """
    Create a ``GeneAnnotator`` wrapping an existing ``GeneDescriptionService``.

    Args:
        service: Pre-configured ``GeneDescriptionService`` instance.
        logger: Optional logger instance.

    Returns:
        GeneAnnotator: Initialized gene annotator instance.
    """
    if logger:
        logger.info("Creating gene annotator from existing service")
    return GeneAnnotator(service)


def create_gene_ontology(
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
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    add_gene_names: bool = True,
    dryrun: bool = False,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[Any] = None,
) -> GeneOntology:
    """
    Create and initialize a ``GeneOntology`` ORA and GSEA enrichment analyzer.

    Args:
        species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``).
        organism_type: Organism division or ``'auto'``.
        key_type: Gene identifier source (``'ensembl'``, ``'ncbi'``, ``'gaf'``, or ``'gmt'``).
        taxid: Optional NCBI Taxonomy ID.
        gff: Optional GFF3/GTF file for assembly auto-detection, exon lengths, or NCBI mapping.
        gaf_file: Optional offline GAF 2.x annotation file.
        gmt_file: Optional offline GMT gene-set file.
        obo_file: Optional ``go-basic.obo`` file for namespaces and True-Path propagation.
        ensembl_assembly: Optional Ensembl assembly name or GCA accession.
        ensembl_version: Ensembl FTP geneset version selector.
        xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
        go_evidence: GO evidence filter tier (``'all'``, ``'experimental'``, or ``'curated'``).
        cache_dir: Optional directory for persistent annotation cache.
        use_cache: Whether local disk caching is enabled.
        add_gene_names: Whether to translate DEG IDs to symbols in output tables.
        dryrun: Whether to run in dry-run simulation mode.
        logger: Optional logger instance.
        dry_run_manager: Optional ``DryRunManager`` instance.

    Returns:
        GeneOntology: Initialized Gene Ontology analyzer.
    """
    if logger:
        logger.info(f"Creating Gene Ontology analyzer for {species or 'custom'} ({organism_type}, {key_type})")
    return GeneOntology(
        species=species,
        organism_type=organism_type,
        key_type=key_type,
        taxid=taxid,
        gff=gff,
        gaf_file=gaf_file,
        gmt_file=gmt_file,
        obo_file=obo_file,
        ensembl_assembly=ensembl_assembly,
        ensembl_version=ensembl_version,
        xref_file=xref_file,
        go_evidence=go_evidence,
        cache_dir=cache_dir,
        use_cache=use_cache,
        add_gene_names=add_gene_names,
        dryrun=dryrun,
        logger=logger,
        dry_run_manager=dry_run_manager,
    )


def create_pathway(
    species: Optional[str] = None,
    organism_type: str = "auto",
    key_type: str = "ensembl",
    gff: Optional[str] = None,
    kegg_species: Optional[str] = None,
    gmt_file: Optional[str] = None,
    ensembl_assembly: Optional[str] = None,
    ensembl_version: Optional[str] = "default",
    xref_file: Optional[str] = None,
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    add_gene_names: bool = True,
    dryrun: bool = False,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[Any] = None,
) -> Pathway:
    """
    Create and initialize a ``Pathway`` KEGG ORA and GSEA enrichment analyzer.

    Args:
        species: Species identifier (e.g., ``'athaliana'``, ``'hsapiens'``, ``'ath'``).
        organism_type: Organism division or ``'auto'``.
        key_type: Gene identifier source (``'ensembl'``, ``'ncbi'``, ``'kegg_rest'``, or ``'gmt'``).
        gff: Optional GFF3/GTF file for assembly auto-detection or NCBI GeneID mapping.
        kegg_species: Optional 3/4-letter KEGG organism code override.
        gmt_file: Optional offline GMT pathway file.
        ensembl_assembly: Optional Ensembl assembly name or GCA accession.
        ensembl_version: Ensembl FTP geneset version selector.
        xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
        cache_dir: Optional directory for persistent annotation cache.
        use_cache: Whether local disk caching is enabled.
        add_gene_names: Whether to translate DEG IDs to symbols in output tables.
        dryrun: Whether to run in dry-run simulation mode.
        logger: Optional logger instance.
        dry_run_manager: Optional ``DryRunManager`` instance.

    Returns:
        Pathway: Initialized KEGG Pathway analyzer.
    """
    if logger:
        logger.info(f"Creating KEGG Pathway analyzer for {species or 'custom'} ({organism_type}, {key_type})")
    return Pathway(
        species=species,
        type=organism_type,
        keyType=key_type,
        gff=gff,
        kegg_species=kegg_species,
        gmt_file=gmt_file,
        ensembl_assembly=ensembl_assembly,
        ensembl_version=ensembl_version,
        xref_file=xref_file,
        cache_dir=cache_dir,
        use_cache=use_cache,
        add_gene_names=add_gene_names,
        dryrun=dryrun,
        logger=logger,
        dry_run_manager=dry_run_manager,
    )


def create_xref_enricher(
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
    dry_run_manager: Optional[Any] = None,
) -> XrefGeneSetEnricher:
    """
    Create and initialize an ``XrefGeneSetEnricher`` for Reactome, InterPro, or Anatomy sets.

    Args:
        category: Enrichment category (``'reactome'``, ``'interpro'``, or ``'anatomy'``).
        species: Species identifier.
        organism_type: Organism division or ``'auto'``.
        taxid: Optional NCBI Taxonomy ID.
        ensembl_assembly: Optional Ensembl assembly name or GCA accession.
        ensembl_version: Ensembl FTP geneset version selector.
        xref_file: Optional local path or HTTPS URL to an Ensembl ``xref.tsv.gz`` file.
        gff: Optional GFF3/GTF file for assembly auto-detection.
        gmt_file: Optional custom GMT file override.
        xref_bundle: Optional pre-parsed ``EnsemblXrefBundle``.
        cache_dir: Optional directory for persistent annotation cache.
        use_cache: Whether local disk caching is enabled.
        add_gene_names: Whether to append ``Gene_Name`` symbols to enrichment outputs.
        resolve_interpro_names: Whether to query EBI InterPro API for unnamed IPR IDs.
        dryrun: Whether to run in dry-run simulation mode.
        logger: Optional logger instance.
        dry_run_manager: Optional ``DryRunManager`` instance.

    Returns:
        XrefGeneSetEnricher: Initialized xref enrichment analyzer.
    """
    if logger:
        logger.info(f"Creating {category} Xref analyzer for {species or 'custom'} ({organism_type})")
    return XrefGeneSetEnricher(
        category=category,
        species=species,
        organism_type=organism_type,
        taxid=taxid,
        ensembl_assembly=ensembl_assembly,
        ensembl_version=ensembl_version,
        xref_file=xref_file,
        gff=gff,
        gmt_file=gmt_file,
        xref_bundle=xref_bundle,
        cache_dir=cache_dir,
        use_cache=use_cache,
        add_gene_names=add_gene_names,
        resolve_interpro_names=resolve_interpro_names,
        dryrun=dryrun,
        logger=logger,
        dry_run_manager=dry_run_manager,
    )


__author__ = "Naveen Duhan"

__all__ = [
    "create_gene_annotator",
    "create_gene_annotator_from_service",
    "create_gene_description_service",
    "create_gene_ontology",
    "create_pathway",
    "create_xref_enricher",
]
