#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Functional Enrichment Statistical, Caching, GSEA, DAG, and ID-Mapping Facade

This module preserves 100% backward compatibility for all public and internal
imports from ``pyseqrna.modules.annotation.enrichment_base`` while delegating
implementation to the single-responsibility modules under
``pyseqrna.modules.annotation.core``:
    - ``core.result_models``: ``EnrichmentResult``, ``AnnotationCache``, HTTP retries,
      gene ID normalization, and KEGG URL generation
    - ``core.geneset_io``: GFF/GTF ID mapping, DEG list loading, GMT/GAF parsers,
      and Gene Ontology OBO DAG propagation
    - ``core.pvalues_stats``: Multiple-testing correction, Jaccard GO simplification,
      and Hypergeometric / Wallenius ORA
    - ``core.gsea_math``: Vectorized Preranked Gene Set Enrichment Analysis (GSEA)

:Created: November 19, 2025
:Updated: October 25, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from .core import (
    HTTP_TIMEOUT_SECONDS,
    _GENE_PREFIX_RE,
    _VERSION_SUFFIX_RE,
    AnnotationCache,
    EnrichmentResult,
    _extract_ranked_score_series,
    _open_text_maybe_gzip,
    adjust_pvalues,
    build_kegg_pathway_url,
    create_http_session,
    normalize_gene_id,
    parse_gff_id_mapping,
    parse_go_obo,
    propagate_go_annotations,
    read_gaf_file,
    read_gene_list_input,
    read_gmt_file,
    resolve_query_genes_against_universe,
    run_ora_enrichment,
    run_preranked_gsea,
    simplify_go_dataframe,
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
