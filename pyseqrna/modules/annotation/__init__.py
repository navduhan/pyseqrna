#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Gene Annotation Module for PySeqRNA
===================================

Provides:
- Gene descriptions from Ensembl / Ensembl Genomes BioMart
- Gene Ontology (GO) ORA & Preranked GSEA enrichment
- KEGG Pathway ORA & Preranked GSEA enrichment
- Custom GMT / GAF / OBO offline functional enrichment
"""

from typing import List

from pyseqrna.__version__ import __version__

from .enrichment_base import EnrichmentResult, adjust_pvalues, simplify_go_dataframe
from .enrichment_plotter import EnrichmentPlotterBase
from .factory import (
    create_gene_annotator,
    create_gene_annotator_from_service,
    create_gene_description_service,
    create_gene_ontology,
    create_pathway,
)
from .gene_description import GeneAnnotator, GeneDescriptionService
from .gene_ontology import GeneOntology, GeneOntologyError, GeneOntologyPlotter
from .pathway import Pathway, PathwayError, PathwayPlotter


class AnnotationError(Exception):
    """Base exception for annotation module errors."""


AVAILABLE_SERVICES = {
    "gene_description": GeneDescriptionService,
    "gene_annotator": GeneAnnotator,
    "gene_ontology": GeneOntology,
    "pathway": Pathway,
}

DEFAULT_SERVICE = "gene_annotator"


def get_available_annotation_services() -> List[str]:
    return list(AVAILABLE_SERVICES.keys())


def get_default_annotation_service() -> str:
    return DEFAULT_SERVICE


__author__ = "Naveen Duhan"

__all__ = [
    "AnnotationError",
    "EnrichmentResult",
    "EnrichmentPlotterBase",
    "GeneDescriptionService",
    "GeneAnnotator",
    "GeneOntology",
    "GeneOntologyError",
    "GeneOntologyPlotter",
    "Pathway",
    "PathwayError",
    "PathwayPlotter",
    "adjust_pvalues",
    "simplify_go_dataframe",
    "create_gene_description_service",
    "create_gene_annotator",
    "create_gene_annotator_from_service",
    "create_gene_ontology",
    "create_pathway",
    "get_available_annotation_services",
    "get_default_annotation_service",
    "AVAILABLE_SERVICES",
    "DEFAULT_SERVICE",
]
