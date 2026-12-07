#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Ensembl FTP (``ensemblorganisms``) Xref and Rich GFF/GTF Annotation Facade

This module preserves 100% backward compatibility for all public and internal
imports from ``pyseqrna.modules.annotation.ensembl_ftp`` while delegating
implementation to the modular single-responsibility subpackage
``pyseqrna.modules.annotation.ensembl``:
    - ``ensembl.catalog``: Release specs, bundled/live species catalog, and 4-tier resolver
    - ``ensembl.gff_inspector``: GFF3/GTF ``#!`` header inspection and structural feature parser
    - ``ensembl.xref_parser``: Streaming ``xref.tsv.gz`` cross-reference parser
    - ``ensembl.service``: Download/OBO disk caching, GO evidence builder, and bundle memoization
    - ``ensembl.biotype_summary``: Master gene annotation builder and DEG biotype summaries/plots

:Created: March 22, 2026
:Updated: November 3, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from .ensembl import (
    ALL_KNOWN_GO_EVIDENCE,
    ENSEMBL_ORGANISMS_BASE_URL,
    ENSEMBL_SPECIES_JSON_URL,
    EXPERIMENTAL_GO_EVIDENCE,
    GO_BASIC_OBO_URL,
    _BUNDLE_MEM_CACHE,
    _DESC_SOURCE_STRIP_RE,
    _INTERPRO_SOURCE_RE,
    _SYMBOL_DB_PRIORITY,
    _TRANSCRIPT_SUFFIX_RE,
    EnsemblFTPError,
    EnsemblFTPResolver,
    EnsemblReleaseSpec,
    EnsemblXrefBundle,
    _BundledCatalogPath,
    _clean_description,
    _heuristic_go_namespace,
    _looks_like_accession_not_symbol,
    _merge_intervals_length,
    _parse_attr_dict,
    build_gene_master_annotation,
    build_go_terms_from_xref,
    ensure_cached_file,
    ensure_go_obo,
    inspect_gff_genome_headers,
    load_ensembl_xref_bundle,
    parse_gff_gene_features,
    parse_xref_tsv_file,
    summarize_deg_biotypes,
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
