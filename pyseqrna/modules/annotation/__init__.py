#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Gene Annotation Module for PySeqRNA
===================================

This module provides comprehensive gene annotation and functional enrichment functionality:
- Ensembl FTP ``xref.tsv.gz`` and GFF3/GTF master gene annotations and version resolution
- Gene Ontology (GO) ORA and Preranked GSEA enrichment with OBO DAG propagation and evidence filters
- KEGG Pathway ORA and Preranked GSEA enrichment via bulk KEGG REST and Ensembl xref crosswalks
- Reactome / Plant Reactome pathway, InterPro protein domain, and Anatomy/PO ontology enrichment
- Custom GMT / GAF / OBO / xref offline functional enrichment

Exceptions:
    AnnotationError - Base exception for annotation module errors.

Functions:
    get_available_annotation_services - Get list of available annotation services.
    get_default_annotation_service - Get the default annotation service name.

:Created: May 20, 2021
:Updated: November 3, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import List

from pyseqrna.__version__ import __version__

from .enrichment_base import EnrichmentResult, adjust_pvalues, simplify_go_dataframe
from .enrichment_plotter import EnrichmentPlotterBase
from .ensembl_ftp import (
    EnsemblFTPError,
    EnsemblFTPResolver,
    EnsemblReleaseSpec,
    EnsemblXrefBundle,
    build_gene_master_annotation,
    inspect_gff_genome_headers,
    load_ensembl_xref_bundle,
    parse_gff_gene_features,
    parse_xref_tsv_file,
    summarize_deg_biotypes,
)
from .factory import (
    create_gene_annotator,
    create_gene_annotator_from_service,
    create_gene_description_service,
    create_gene_ontology,
    create_pathway,
    create_xref_enricher,
)
from .gene_description import GeneAnnotator, GeneDescriptionService
from .gene_ontology import GeneOntology, GeneOntologyError, GeneOntologyPlotter
from .pathway import Pathway, PathwayError, PathwayPlotter
from .xref_enrichment import XrefEnrichmentError, XrefEnrichmentPlotter, XrefGeneSetEnricher


class AnnotationError(Exception):
    """Base exception for annotation module errors."""


AVAILABLE_SERVICES = {
    "gene_description": GeneDescriptionService,
    "gene_annotator": GeneAnnotator,
    "gene_ontology": GeneOntology,
    "pathway": Pathway,
    "xref_enricher": XrefGeneSetEnricher,
}

DEFAULT_SERVICE = "gene_annotator"


def get_available_annotation_services() -> List[str]:
    """Return list of registered annotation service keys."""
    return list(AVAILABLE_SERVICES.keys())


def get_default_annotation_service() -> str:
    """Return the default annotation service key."""
    return DEFAULT_SERVICE


__author__ = "Naveen Duhan"

__all__ = [
    "AnnotationError",
    "EnrichmentResult",
    "EnrichmentPlotterBase",
    "EnsemblFTPError",
    "EnsemblFTPResolver",
    "EnsemblReleaseSpec",
    "EnsemblXrefBundle",
    "GeneDescriptionService",
    "GeneAnnotator",
    "GeneOntology",
    "GeneOntologyError",
    "GeneOntologyPlotter",
    "Pathway",
    "PathwayError",
    "PathwayPlotter",
    "XrefEnrichmentError",
    "XrefEnrichmentPlotter",
    "XrefGeneSetEnricher",
    "adjust_pvalues",
    "build_gene_master_annotation",
    "inspect_gff_genome_headers",
    "load_ensembl_xref_bundle",
    "parse_gff_gene_features",
    "parse_xref_tsv_file",
    "simplify_go_dataframe",
    "summarize_deg_biotypes",
    "create_gene_description_service",
    "create_gene_annotator",
    "create_gene_annotator_from_service",
    "create_gene_ontology",
    "create_pathway",
    "create_xref_enricher",
    "get_available_annotation_services",
    "get_default_annotation_service",
    "AVAILABLE_SERVICES",
    "DEFAULT_SERVICE",
    "__version__",
]
