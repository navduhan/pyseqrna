#!/usr/bin/env python3

"""
Factory Functions for Gene Annotation Services

Provides factory constructors for GeneDescriptionService, GeneAnnotator,
GeneOntology, and Pathway analyzers with unified species resolution, caching,
custom GMT/GAF/OBO support, and dry-run propagation.
"""

from __future__ import annotations

import logging
from typing import Any, Optional

from .gene_description import GeneAnnotator, GeneDescriptionService
from .gene_ontology import GeneOntology
from .pathway import Pathway


def create_gene_description_service(
    species: str,
    organism_type: str = "auto",
    logger: Optional[logging.Logger] = None,
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
) -> GeneDescriptionService:
    if logger:
        logger.info(f"Creating gene description service for {species} ({organism_type})")
    return GeneDescriptionService(
        species=species,
        organism_type=organism_type,
        cache_dir=cache_dir,
        use_cache=use_cache,
    )


def create_gene_annotator(
    species: str,
    organism_type: str = "auto",
    logger: Optional[logging.Logger] = None,
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
) -> GeneAnnotator:
    if logger:
        logger.info(f"Creating gene annotator for {species} ({organism_type})")
    service = create_gene_description_service(
        species=species,
        organism_type=organism_type,
        logger=logger,
        cache_dir=cache_dir,
        use_cache=use_cache,
    )
    return GeneAnnotator(service)


def create_gene_annotator_from_service(
    service: GeneDescriptionService, logger: Optional[logging.Logger] = None
) -> GeneAnnotator:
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
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    add_gene_names: bool = True,
    dryrun: bool = False,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[Any] = None,
) -> GeneOntology:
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
    cache_dir: Optional[str] = None,
    use_cache: bool = True,
    add_gene_names: bool = True,
    dryrun: bool = False,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[Any] = None,
) -> Pathway:
    if logger:
        logger.info(f"Creating KEGG Pathway analyzer for {species or 'custom'} ({organism_type}, {key_type})")
    return Pathway(
        species=species,
        type=organism_type,
        keyType=key_type,
        gff=gff,
        kegg_species=kegg_species,
        gmt_file=gmt_file,
        cache_dir=cache_dir,
        use_cache=use_cache,
        add_gene_names=add_gene_names,
        dryrun=dryrun,
        logger=logger,
        dry_run_manager=dry_run_manager,
    )


__all__ = [
    "create_gene_annotator",
    "create_gene_annotator_from_service",
    "create_gene_description_service",
    "create_gene_ontology",
    "create_pathway",
]
