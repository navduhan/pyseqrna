#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Core Statistical, Caching, Gene-Set I/O, ORA, and GSEA Package for Annotation

This subpackage houses the modular building blocks of PySeqRNA's functional
enrichment foundation:
    - ``result_models``: ``EnrichmentResult``, ``AnnotationCache``, HTTP retries,
      gene ID canonicalization, and KEGG pathway map URL builders
    - ``geneset_io``: GFF/GTF ID crosswalks, DEG gene list loading, GMT/GAF 2.x
      parsers, and ``go-basic.obo`` True-Path ancestor propagation
    - ``pvalues_stats``: Multiple-testing p-value adjustment, Jaccard GO redundancy
      simplification, and Hypergeometric / Wallenius ORA engine
    - ``gsea_math``: Vectorized Preranked Gene Set Enrichment Analysis (GSEA)

:Created: November 19, 2025
:Updated: October 25, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from .geneset_io import (
    _open_text_maybe_gzip,
    parse_gff_id_mapping,
    parse_go_obo,
    propagate_go_annotations,
    read_gaf_file,
    read_gene_list_input,
    read_gmt_file,
)
from .gsea_math import _extract_ranked_score_series, run_preranked_gsea
from .pvalues_stats import adjust_pvalues, run_ora_enrichment, simplify_go_dataframe
from .result_models import (
    HTTP_TIMEOUT_SECONDS,
    _GENE_PREFIX_RE,
    _VERSION_SUFFIX_RE,
    AnnotationCache,
    EnrichmentResult,
    build_kegg_pathway_url,
    create_http_session,
    normalize_gene_id,
    resolve_query_genes_against_universe,
)

__author__ = "Naveen Duhan"

__all__ = [
    "HTTP_TIMEOUT_SECONDS",
    "_VERSION_SUFFIX_RE",
    "_GENE_PREFIX_RE",
    "_open_text_maybe_gzip",
    "_extract_ranked_score_series",
    "EnrichmentResult",
    "AnnotationCache",
    "create_http_session",
    "normalize_gene_id",
    "resolve_query_genes_against_universe",
    "adjust_pvalues",
    "parse_gff_id_mapping",
    "read_gene_list_input",
    "read_gmt_file",
    "read_gaf_file",
    "parse_go_obo",
    "propagate_go_annotations",
    "simplify_go_dataframe",
    "run_ora_enrichment",
    "run_preranked_gsea",
    "build_kegg_pathway_url",
]
