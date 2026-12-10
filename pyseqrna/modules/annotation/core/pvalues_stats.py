#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Multiple-Testing P-Value Adjustment, GO Redundancy Pruning, and ORA Engine

This module provides PySeqRNA's multiple-hypothesis testing correction, Jaccard
overlap simplification for Gene Ontology enrichment tables, and vectorized
Over-Representation Analysis (ORA) supporting both exact Hypergeometric and
gene-length-weighted Wallenius noncentral hypergeometric tests.

Features:
    - Monotonic Benjamini-Hochberg (FDR), Bonferroni, Benjamini-Yekutieli, and Holm correction
    - Pre-cutoff multiple-testing adjustment across all size-eligible tested gene sets
    - Exact set-membership matching eliminating numeric/prefix substring false positives
    - Optional conditioning on an expressed/tested background gene universe
    - Gene-length bias correction via Wallenius noncentral hypergeometric survival functions
    - Within-ontology Jaccard similarity pruning of redundant enriched GO terms

Configuration:
    Configured via cutoff, background universe, gene-set size bounds, adjustment method,
    and test method parameters passed to ``adjust_pvalues``, ``simplify_go_dataframe``,
    and ``run_ora_enrichment``.

Dependencies:
    - numpy
    - pandas
    - scipy
    - statsmodels
    - Internal modules: ``pyseqrna.modules.annotation.core.result_models``

Classes / Functions / Exceptions:
    - adjust_pvalues: Monotonic multiple-testing p-value correction.
    - simplify_go_dataframe: Prune redundant enriched GO terms by Jaccard overlap similarity.
    - run_ora_enrichment: Execute vectorized Over-Representation Analysis across gene sets.

:Created: January 14, 2026
:Updated: October 12, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import logging
from typing import Any, Dict, FrozenSet, Iterable, List, Optional, Sequence, Set, Union

import numpy as np
import pandas as pd
import scipy.stats as stats
from statsmodels.stats.multitest import multipletests

from .result_models import (
    EnrichmentResult,
    normalize_gene_id,
    resolve_query_genes_against_universe,
)


def adjust_pvalues(
    pvalues: Union[Sequence[float], np.ndarray, Iterable[float]],
    method: str = "fdr_bh",
) -> np.ndarray:
    """
    Apply statistically valid, monotonic multiple-testing adjustment across all tested hypotheses.

    Supported methods: ``'fdr_bh'`` (Benjamini-Hochberg), ``'bonferroni'``, ``'fdr_by'``, ``'holm'``.
    """
    arr = np.asarray(pvalues, dtype=float)
    if arr.size == 0:
        return np.array([], dtype=float)

    method_norm = str(method or "fdr_bh").strip().lower()
    alias_map = {
        "bh": "fdr_bh",
        "fdr": "fdr_bh",
        "fdr_bh": "fdr_bh",
        "benjamini-hochberg": "fdr_bh",
        "bonferroni": "bonferroni",
        "fdr_by": "fdr_by",
        "by": "fdr_by",
        "holm": "holm",
        "none": "none",
    }
    chosen = alias_map.get(method_norm)
    if chosen is None:
        raise ValueError(f"Unsupported multiple-testing method '{method}'. Choose 'fdr_bh' or 'bonferroni'.")
    if chosen == "none":
        return np.clip(arr, 0.0, 1.0)

    valid_mask = np.isfinite(arr)
    adjusted = np.ones_like(arr, dtype=float)
    if np.any(valid_mask):
        _, adj_vals, _, _ = multipletests(np.clip(arr[valid_mask], 0.0, 1.0), method=chosen)
        adjusted[valid_mask] = adj_vals
    return adjusted


def simplify_go_dataframe(
    results_df: pd.DataFrame,
    similarity_cutoff: float = 0.7,
    term_gene_sets: Optional[Dict[str, FrozenSet[str]]] = None,
) -> pd.DataFrame:
    """
    Collapse redundant enriched GO terms within each ontology (``BP``, ``MF``, ``CC``)
    by ordering terms from most significant (lowest ``FDR``, then lowest ``Pvalues``)
    to least significant and pruning terms whose Jaccard/overlap similarity with an
    already retained term exceeds ``similarity_cutoff``.
    """
    if results_df is None or results_df.empty or similarity_cutoff is None:
        return results_df
    cutoff = float(similarity_cutoff)
    if not (0.0 < cutoff < 1.0):
        return results_df

    id_col = "GO ID" if "GO ID" in results_df.columns else "ID"
    ont_col = "Ontology" if "Ontology" in results_df.columns else None

    def _genes_for_row(row: pd.Series) -> FrozenSet[str]:
        """Extract the normalized gene set associated with an enrichment result row."""
        tid = str(row[id_col])
        if term_gene_sets and tid in term_gene_sets:
            return term_gene_sets[tid]
        raw_genes = str(row.get("Genes", ""))
        return frozenset(g.strip() for g in raw_genes.split(",") if g.strip())

    groups = results_df.groupby(ont_col, sort=False) if ont_col else [(None, results_df)]
    kept_frames = []

    for _, group in groups:
        sort_cols = [c for c in ("FDR", "Pvalues") if c in group.columns]
        ordered = group.sort_values(sort_cols, ascending=True).copy() if sort_cols else group.copy()
        kept_indices = []
        kept_sets: List[FrozenSet[str]] = []

        for idx, row in ordered.iterrows():
            gset = _genes_for_row(row)
            if not gset:
                kept_indices.append(idx)
                continue
            redundant = False
            for existing in kept_sets:
                inter = len(gset & existing)
                if inter == 0:
                    continue
                union = len(gset | existing)
                jaccard = inter / union if union else 0.0
                if jaccard >= cutoff:
                    redundant = True
                    break
            if not redundant:
                kept_indices.append(idx)
                kept_sets.append(gset)

        kept_frames.append(ordered.loc[kept_indices])

    if not kept_frames:
        return results_df.iloc[0:0].copy()
    return pd.concat(kept_frames, ignore_index=True)


def run_ora_enrichment(
    terms_df: pd.DataFrame,
    raw_query_genes: Iterable[Any],
    background_genes: Optional[Iterable[Any]] = None,
    pvalue_cutoff: float = 0.05,
    fdr_cutoff: Optional[float] = None,
    adjust_method: str = "fdr_bh",
    min_geneset_size: int = 2,
    max_geneset_size: int = 5000,
    adjust_per_ontology: bool = False,
    id_to_display: Optional[Dict[str, str]] = None,
    gene_lengths: Optional[Dict[str, float]] = None,
    test_method: str = "hypergeom",
    has_ontology: bool = True,
    id_col_name: str = "GO ID",
    term_col_name: str = "GO Term",
) -> EnrichmentResult:
    """
    Vectorized, statistically rigorous Over-Representation Analysis (ORA).

    Key guarantees:
      1. Exact set-membership matching (zero substring collisions).
      2. Optional expressed/tested ``background_genes`` universe intersection.
      3. Pre-filtering of testable gene sets by ``[min_geneset_size, max_geneset_size]``
         before multiple-testing correction.
      4. Monotonic Benjamini-Hochberg (or Bonferroni) adjustment across ALL tested gene sets
         *prior* to p-value / FDR cutoff filtering.
      5. Supports both standard Hypergeometric and gene-length-weighted Wallenius tests.
    """
    if terms_df is None or terms_df.empty:
        return EnrichmentResult(df=pd.DataFrame())

    term_ids: List[str] = []
    term_names: List[str] = []
    term_ontologies: List[str] = []
    term_sets: List[FrozenSet[str]] = []
    full_annotated_universe: Set[str] = set()

    for _, row in terms_df.iterrows():
        genes_raw = row["Gene"]
        if isinstance(genes_raw, (list, tuple, set, frozenset, np.ndarray, pd.Series)):
            gset = frozenset(normalize_gene_id(g) for g in genes_raw if normalize_gene_id(g))
        else:
            gset = frozenset(normalize_gene_id(g) for g in str(genes_raw).split(",") if normalize_gene_id(g))
        if not gset:
            continue
        term_ids.append(str(row["ID"]))
        term_names.append(str(row["Term"]))
        term_ontologies.append(str(row["Ontology"]) if has_ontology and "Ontology" in row else "")
        term_sets.append(gset)
        full_annotated_universe.update(gset)

    if not full_annotated_universe:
        return EnrichmentResult(df=pd.DataFrame())

    raw_query_list = list(raw_query_genes)
    if background_genes is not None:
        raw_bg_list = list(background_genes)
        resolved_bg, _ = resolve_query_genes_against_universe(raw_bg_list, full_annotated_universe)
        effective_universe = set(resolved_bg) & full_annotated_universe
        if not effective_universe:
            logging.getLogger(__name__).warning(
                "Explicit ORA background (%d supplied IDs) had zero overlap with annotated gene sets (%d IDs); "
                "returning 0 mapped background genes instead of substituting the full annotation universe.",
                len(raw_bg_list),
                len(full_annotated_universe),
            )
            return EnrichmentResult(
                df=pd.DataFrame(),
                query_genes_total=len(raw_query_list),
                query_genes_mapped=0,
                background_genes_total=0,
                tested_terms=0,
            )
    else:
        effective_universe = full_annotated_universe

    bg_count = len(effective_universe)

    resolved_query, query_display_map = resolve_query_genes_against_universe(raw_query_list, effective_universe)
    query_mapped_set = frozenset(g for g in resolved_query if g in effective_universe)
    n_mapped = len(query_mapped_set)

    if n_mapped == 0 or bg_count == 0:
        return EnrichmentResult(
            df=pd.DataFrame(),
            query_genes_total=len(raw_query_list),
            query_genes_mapped=0,
            background_genes_total=bg_count,
            tested_terms=0,
        )

    eff_min_size = max(1, int(min_geneset_size))
    eff_max_size = max(eff_min_size, int(max_geneset_size))

    eligible_indices: List[int] = []
    effective_term_sets: List[FrozenSet[str]] = []
    for idx, gset in enumerate(term_sets):
        inter_bg = gset if gset.issubset(effective_universe) else (gset & effective_universe)
        k_bg = len(inter_bg)
        if eff_min_size <= k_bg <= eff_max_size:
            eligible_indices.append(idx)
            effective_term_sets.append(inter_bg)

    if not eligible_indices and eff_min_size > 1:
        for idx, gset in enumerate(term_sets):
            inter_bg = gset if gset.issubset(effective_universe) else (gset & effective_universe)
            if 1 <= len(inter_bg) <= eff_max_size:
                eligible_indices.append(idx)
                effective_term_sets.append(inter_bg)

    if not eligible_indices:
        return EnrichmentResult(
            df=pd.DataFrame(),
            query_genes_total=len(raw_query_list),
            query_genes_mapped=n_mapped,
            background_genes_total=bg_count,
            tested_terms=0,
        )

    m_tested = len(eligible_indices)
    K_arr = np.empty(m_tested, dtype=int)
    k_arr = np.empty(m_tested, dtype=int)
    overlap_lists: List[List[str]] = []

    for pos, bg_set in enumerate(effective_term_sets):
        K_arr[pos] = len(bg_set)
        hits = sorted(query_mapped_set & bg_set)
        k_arr[pos] = len(hits)
        overlap_lists.append(hits)

    pvals = np.ones(m_tested, dtype=float)
    pos_mask = k_arr > 0

    norm_lengths: Dict[str, float] = {}
    if str(test_method).lower() == "wallenius" and gene_lengths is not None and len(gene_lengths) > 0:
        for k, raw_v in gene_lengths.items():
            if raw_v is None:
                continue
            try:
                fv = float(raw_v)
            except (TypeError, ValueError):
                continue
            if np.isfinite(fv) and fv > 0:
                gk = normalize_gene_id(k)
                if gk:
                    norm_lengths[gk] = max(1.0, fv)

    if norm_lengths:
        universe_log_len = {g: float(np.log10(norm_lengths.get(g, 1000.0))) for g in effective_universe}
        pop_mean_log_len = float(np.mean(list(universe_log_len.values()))) if universe_log_len else 3.0
        for pos in np.flatnonzero(pos_mask):
            bg_set = effective_term_sets[pos]
            in_len = float(np.mean([universe_log_len[g] for g in bg_set]))
            out_count = bg_count - K_arr[pos]
            if out_count > 0:
                out_len = (pop_mean_log_len * bg_count - in_len * K_arr[pos]) / out_count
                odds = float(np.clip(10.0 ** ((in_len - out_len) * 0.5), 0.1, 10.0))
            else:
                odds = 1.0
            sf_val = float(stats.nchypergeom_wallenius.sf(k_arr[pos] - 1, bg_count, K_arr[pos], n_mapped, odds))
            if not np.isfinite(sf_val):
                sf_val = float(stats.hypergeom.sf(k_arr[pos] - 1, bg_count, K_arr[pos], n_mapped))
            pvals[pos] = sf_val
    else:
        if np.any(pos_mask):
            pvals[pos_mask] = stats.hypergeom.sf(k_arr[pos_mask] - 1, bg_count, K_arr[pos_mask], n_mapped)

    pvals = np.where(np.isfinite(pvals), np.clip(pvals, 0.0, 1.0), 1.0)

    if has_ontology and adjust_per_ontology:
        fdr_arr = np.ones(m_tested, dtype=float)
        ont_labels = np.array([term_ontologies[i] for i in eligible_indices])
        for ont in np.unique(ont_labels):
            mask = ont_labels == ont
            fdr_arr[mask] = adjust_pvalues(pvals[mask], method=adjust_method)
    else:
        fdr_arr = adjust_pvalues(pvals, method=adjust_method)

    records = []
    display_lookup = dict(query_display_map)
    if id_to_display:
        display_lookup.update({normalize_gene_id(k): str(v) for k, v in id_to_display.items()})

    for pos, orig_idx in enumerate(eligible_indices):
        k_val = int(k_arr[pos])
        K_val = int(K_arr[pos])
        gene_ratio_num = k_val / n_mapped if n_mapped else 0.0
        bg_ratio_num = K_val / bg_count if bg_count else 0.0
        rich_factor = k_val / K_val if K_val else 0.0
        fold_enrichment = (gene_ratio_num / bg_ratio_num) if bg_ratio_num > 0 else 0.0
        mapped_genes_display = [display_lookup.get(g, g) for g in overlap_lists[pos]]
        genes_str = ",".join(mapped_genes_display)

        row_record: Dict[str, Any] = {
            id_col_name: term_ids[orig_idx],
            term_col_name: term_names[orig_idx],
        }
        if has_ontology:
            row_record["Ontology"] = term_ontologies[orig_idx]
        row_record.update(
            {
                "GeneRatio": f"{k_val}/{n_mapped}",
                "BgRatio": f"{K_val}/{bg_count}",
                "RichFactor": round(rich_factor, 6),
                "FoldEnrichment": round(fold_enrichment, 4),
                "Pvalues": float(pvals[pos]),
                "FDR": float(fdr_arr[pos]),
                "Counts": k_val,
                "Genes": genes_str,
            }
        )
        records.append(row_record)

    all_tested_df = pd.DataFrame(records)
    overlapping_df: pd.DataFrame = pd.DataFrame(all_tested_df.loc[all_tested_df["Counts"] > 0]).copy()

    if pvalue_cutoff is not None:
        overlapping_df = pd.DataFrame(overlapping_df.loc[overlapping_df["Pvalues"] <= float(pvalue_cutoff)]).copy()
    if fdr_cutoff is not None:
        overlapping_df = pd.DataFrame(overlapping_df.loc[overlapping_df["FDR"] <= float(fdr_cutoff)]).copy()

    if not overlapping_df.empty:
        overlapping_df = overlapping_df.sort_values(
            by=["FDR", "Pvalues", "FoldEnrichment", "Counts"],
            ascending=[True, True, False, False],
        ).reset_index(drop=True)

    return EnrichmentResult(
        df=overlapping_df,
        all_tested_df=all_tested_df,
        query_genes_total=len(raw_query_list),
        query_genes_mapped=n_mapped,
        background_genes_total=bg_count,
        tested_terms=m_tested,
    )


__author__ = "Naveen Duhan"

__all__ = [
    "adjust_pvalues",
    "simplify_go_dataframe",
    "run_ora_enrichment",
]
