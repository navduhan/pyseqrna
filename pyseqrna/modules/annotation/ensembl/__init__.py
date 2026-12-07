#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl FTP (``ensemblorganisms``) Annotation Resolution and Parsing Subpackage

This subpackage implements PySeqRNA's modular Ensembl FTP annotation system across:
    - ``catalog``: ``EnsemblFTPError``, ``EnsemblReleaseSpec``, ``EnsemblXrefBundle``,
      bundled catalog loading, and 4-tier ``EnsemblFTPResolver``
    - ``gff_inspector``: ``#!`` GFF3/GTF header inspection and single-pass structural
      gene feature extraction
    - ``xref_parser``: Single-pass streaming ``xref.tsv.gz`` cross-reference parser
    - ``service``: File and ``go-basic.obo`` disk caching, GO evidence/OBO gene-set
      builder, and bundle memoization
    - ``biotype_summary``: Unified ``Gene_Master_Annotation`` builder and DEG biotype
      distribution summaries and plots

:Created: March 22, 2026
:Updated: November 3, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from .biotype_summary import build_gene_master_annotation, summarize_deg_biotypes
from .catalog import (
    ENSEMBL_ORGANISMS_BASE_URL,
    ENSEMBL_SPECIES_JSON_URL,
    EnsemblFTPError,
    EnsemblFTPResolver,
    EnsemblReleaseSpec,
    EnsemblXrefBundle,
    _BundledCatalogPath,
)
from .gff_inspector import (
    _DESC_SOURCE_STRIP_RE,
    _clean_description,
    _merge_intervals_length,
    _parse_attr_dict,
    inspect_gff_genome_headers,
    parse_gff_gene_features,
)
from .service import (
    GO_BASIC_OBO_URL,
    _BUNDLE_MEM_CACHE,
    _heuristic_go_namespace,
    build_go_terms_from_xref,
    ensure_cached_file,
    ensure_go_obo,
    load_ensembl_xref_bundle,
)
from .xref_parser import (
    ALL_KNOWN_GO_EVIDENCE,
    EXPERIMENTAL_GO_EVIDENCE,
    _INTERPRO_SOURCE_RE,
    _SYMBOL_DB_PRIORITY,
    _TRANSCRIPT_SUFFIX_RE,
    _looks_like_accession_not_symbol,
    parse_xref_tsv_file,
)

__author__ = "Naveen Duhan"

__all__ = [
    "ENSEMBL_ORGANISMS_BASE_URL",
    "ENSEMBL_SPECIES_JSON_URL",
    "GO_BASIC_OBO_URL",
    "EXPERIMENTAL_GO_EVIDENCE",
    "ALL_KNOWN_GO_EVIDENCE",
    "_SYMBOL_DB_PRIORITY",
    "_DESC_SOURCE_STRIP_RE",
    "_INTERPRO_SOURCE_RE",
    "_TRANSCRIPT_SUFFIX_RE",
    "_BUNDLE_MEM_CACHE",
    "_BundledCatalogPath",
    "_clean_description",
    "_looks_like_accession_not_symbol",
    "_heuristic_go_namespace",
    "_parse_attr_dict",
    "_merge_intervals_length",
    "EnsemblFTPError",
    "EnsemblReleaseSpec",
    "EnsemblXrefBundle",
    "EnsemblFTPResolver",
    "inspect_gff_genome_headers",
    "parse_gff_gene_features",
    "summarize_deg_biotypes",
    "ensure_cached_file",
    "ensure_go_obo",
    "parse_xref_tsv_file",
    "build_go_terms_from_xref",
    "load_ensembl_xref_bundle",
    "build_gene_master_annotation",
]
