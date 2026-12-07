#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Preranked Gene Set Enrichment Analysis (GSEA) Mathematical Engine

This module implements PySeqRNA's fast vectorized Preranked Gene Set Enrichment
Analysis (Subramanian et al., 2005). It evaluates weighted Kolmogorov-Smirnov
running-sum statistics in ``O(K)`` time at hit boundaries and caches empirical
null Enrichment Score (ES) distributions grouped by gene-set hit count ``K``.

Features:
    - Flexible ranked input extraction from DataFrames (``stat``, ``score``, or signed ``-log10(p)``),
      dictionaries, or pandas Series
    - Version-aware gene identifier matching with maximum ``|score|`` deduplication
    - Exact ``O(K)`` running-sum peak/trough evaluation and Leading-Edge subset extraction
    - Hit-size-grouped NumPy permutation null distributions for Normalized Enrichment Scores (NES)
    - Monotonic multiple-testing FDR adjustment prior to significance filtering

Configuration:
    Configured via ``min_geneset_size``, ``max_geneset_size``, ``n_perm``,
    ``weight_power``, ``pvalue_cutoff``, ``fdr_cutoff``, ``adjust_method``, and
    ``seed`` parameters passed to ``run_preranked_gsea``.

Dependencies:
    - numpy
    - pandas
    - Internal modules: ``pyseqrna.modules.annotation.core.result_models``,
      ``pyseqrna.modules.annotation.core.pvalues_stats``

Classes / Functions / Exceptions:
    - run_preranked_gsea: Execute vectorized Preranked Gene Set Enrichment Analysis.

:Created: February 9, 2026
:Updated: October 25, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from typing import Any, Dict, FrozenSet, List, Set, Tuple, Union

import numpy as np
import pandas as pd

from .pvalues_stats import adjust_pvalues
from .result_models import EnrichmentResult, normalize_gene_id


def _extract_ranked_score_series(
    ranked_scores: Union[pd.Series, Dict[str, float], pd.DataFrame],
) -> pd.Series:
    """
    Convert a ranked input DataFrame, dictionary, or Series into a finite numeric ``pd.Series``.

    When ``ranked_scores`` is a DataFrame, prioritizes ``stat``, then ``score``, then
    ``-log10(pvalue) * sign(logFC)``, falling back to the first numeric score column.
    Supports gene IDs either in an explicit gene column or in ``ranked_scores.index``.
    """
    if isinstance(ranked_scores, pd.DataFrame):
        if ranked_scores.empty or len(ranked_scores.columns) == 0:
            return pd.Series(dtype=float)
        df_scores = ranked_scores.copy()
        gene_col: Any = None
        for cand_col in ("Gene", "Genes", "gene", "gene_id", "GeneID", "ID"):
            if cand_col in df_scores.columns:
                gene_col = cand_col
                break
        if gene_col is None and len(df_scores.columns) > 1:
            first_col = df_scores.columns[0]
            known_metric_cols = {
                "stat",
                "score",
                "logfc",
                "log2fc",
                "log2foldchange",
                "unshrunk_logfc",
                "unshrunk_log2fc",
                "pvalue",
                "pvalues",
                "p_value",
                "padj",
                "fdr",
                "basemean",
                "logcpm",
                "lfcse",
            }
            if str(first_col).strip().lower() not in known_metric_cols and not pd.api.types.is_numeric_dtype(
                df_scores.iloc[:, 0]
            ):
                gene_col = first_col

        gene_index = (
            pd.Index(df_scores[gene_col].astype(str))
            if gene_col is not None
            else pd.Index(df_scores.index.astype(str))
        )

        lfc_col = next(
            (c for c in ("logFC", "log2FC", "log2FoldChange") if c in df_scores.columns and c != gene_col),
            None,
        )
        pval_col = next(
            (c for c in ("pvalue", "PValue", "Pvalues", "p_value") if c in df_scores.columns and c != gene_col),
            None,
        )

        if "stat" in df_scores.columns and gene_col != "stat":
            raw_vals = pd.Series(df_scores["stat"]).to_numpy()
            raw_series = pd.Series(raw_vals, index=gene_index)
        elif "score" in df_scores.columns and gene_col != "score":
            raw_vals = pd.Series(df_scores["score"]).to_numpy()
            raw_series = pd.Series(raw_vals, index=gene_index)
        elif lfc_col is not None and pval_col is not None:
            p_num = pd.Series(pd.to_numeric(pd.Series(df_scores[pval_col]), errors="coerce")).to_numpy(dtype=float)
            p_clipped = np.clip(p_num, 1e-300, 1.0)
            lfc_num = pd.Series(pd.to_numeric(pd.Series(df_scores[lfc_col]), errors="coerce")).to_numpy(dtype=float)
            signed_scores = -np.log10(p_clipped) * np.sign(lfc_num)
            raw_series = pd.Series(signed_scores, index=gene_index)
        else:
            candidate_cols = [c for c in df_scores.columns if c != gene_col]
            if not candidate_cols:
                return pd.Series(dtype=float)
            score_col = next(
                (c for c in candidate_cols if pd.api.types.is_numeric_dtype(df_scores[c])),
                candidate_cols[0],
            )
            raw_series = pd.Series(pd.Series(df_scores[score_col]).to_numpy(), index=gene_index)
    elif isinstance(ranked_scores, dict):
        raw_series = pd.Series(ranked_scores)
    else:
        raw_series = pd.Series(ranked_scores.copy())

    numeric_series = pd.Series(pd.to_numeric(raw_series, errors="coerce"), index=raw_series.index).dropna()
    arr = numeric_series.to_numpy(dtype=float)
    finite_mask = np.isfinite(arr)
    return pd.Series(arr[finite_mask], index=numeric_series.index[finite_mask], dtype=float)


def run_preranked_gsea(
    terms_df: pd.DataFrame,
    ranked_scores: Union[pd.Series, Dict[str, float], pd.DataFrame],
    min_geneset_size: int = 5,
    max_geneset_size: int = 500,
    n_perm: int = 1000,
    weight_power: float = 1.0,
    pvalue_cutoff: float = 1.0,
    fdr_cutoff: float = 0.25,
    adjust_method: str = "fdr_bh",
    seed: int = 42,
    has_ontology: bool = True,
    id_col_name: str = "GO ID",
    term_col_name: str = "GO Term",
) -> EnrichmentResult:
    """
    Fast vectorized Preranked Gene Set Enrichment Analysis (Subramanian et al., 2005).

    Groups null permutations by hit-set size ``K`` so 1,000 permutations across thousands
    of pathways complete in fractions of a second in pure NumPy.
    """
    if terms_df is None or terms_df.empty:
        return EnrichmentResult(df=pd.DataFrame())

    raw_series = _extract_ranked_score_series(ranked_scores)
    if raw_series.empty:
        return EnrichmentResult(df=pd.DataFrame())

    full_universe: Set[str] = set()
    parsed_terms: List[Tuple[str, str, str, FrozenSet[str]]] = []
    for _, row in terms_df.iterrows():
        genes_raw = row["Gene"]
        if isinstance(genes_raw, (list, tuple, set, frozenset, np.ndarray, pd.Series)):
            gset = frozenset(normalize_gene_id(g) for g in genes_raw if normalize_gene_id(g))
        else:
            gset = frozenset(normalize_gene_id(g) for g in str(genes_raw).split(",") if normalize_gene_id(g))
        if gset:
            ont = str(row["Ontology"]) if has_ontology and "Ontology" in row else ""
            parsed_terms.append((str(row["ID"]), str(row["Term"]), ont, gset))
            full_universe.update(gset)

    score_map: Dict[str, float] = {}
    for raw_gene, val in raw_series.items():
        exact = normalize_gene_id(raw_gene, strip_version=False)
        if not exact:
            continue
        cand = exact
        if cand not in full_universe:
            unver = normalize_gene_id(raw_gene, strip_version=True)
            if unver in full_universe:
                cand = unver
        fval = float(val)
        if cand not in score_map or abs(fval) > abs(score_map[cand]):
            score_map[cand] = fval

    if len(score_map) < 2:
        return EnrichmentResult(df=pd.DataFrame())

    sorted_items = sorted(score_map.items(), key=lambda kv: (-kv[1], kv[0]))
    ranked_genes = [g for g, _ in sorted_items]
    scores = np.array([s for _, s in sorted_items], dtype=float)
    gene_to_rank = {g: idx for idx, g in enumerate(ranked_genes)}
    n_genes = len(ranked_genes)
    with np.errstate(divide="ignore", invalid="ignore"):
        weights = np.abs(scores) ** float(weight_power)
    weights = np.where(np.isfinite(weights), weights, 0.0)

    eff_min = max(1, int(min_geneset_size))
    eff_max = max(eff_min, int(max_geneset_size))

    eligible_terms = []
    for tid, tname, ont, gset in parsed_terms:
        hit_ranks = sorted(gene_to_rank[g] for g in gset if g in gene_to_rank)
        k_hits = len(hit_ranks)
        if eff_min <= k_hits <= eff_max and k_hits < n_genes:
            eligible_terms.append((tid, tname, ont, np.array(hit_ranks, dtype=int)))

    if not eligible_terms:
        return EnrichmentResult(
            df=pd.DataFrame(),
            query_genes_total=len(raw_series),
            query_genes_mapped=n_genes,
            background_genes_total=n_genes,
            tested_terms=0,
        )

    def _compute_es_and_le(hit_idx: np.ndarray) -> Tuple[float, List[str]]:
        """Compute exact O(K) Kolmogorov-Smirnov enrichment score and leading-edge genes."""
        k_len = len(hit_idx)
        miss_step = 1.0 / (n_genes - k_len)
        w_hits = weights[hit_idx]
        w_sum = float(w_hits.sum())
        hit_steps = (w_hits / w_sum) if w_sum > 0 else np.full(k_len, 1.0 / k_len)

        gaps = np.diff(np.concatenate(([-1], hit_idx))) - 1
        cum_misses_before = np.cumsum(gaps) * miss_step
        cum_hits_after = np.cumsum(hit_steps)
        peaks_after_hit = cum_hits_after - cum_misses_before
        troughs_before_hit = (cum_hits_after - hit_steps) - cum_misses_before

        max_pos = float(np.max(peaks_after_hit))
        min_neg = float(np.min(troughs_before_hit))
        es = max_pos if abs(max_pos) >= abs(min_neg) else min_neg

        if es >= 0:
            peak_pos = int(np.argmax(peaks_after_hit))
            le_ranks = hit_idx[: peak_pos + 1]
        else:
            trough_pos = int(np.argmin(troughs_before_hit))
            le_ranks = hit_idx[trough_pos:]
        le_genes = [ranked_genes[r] for r in le_ranks]
        return es, le_genes

    rng = np.random.default_rng(seed)
    n_perm_eff = max(100, int(n_perm))

    null_by_k: Dict[int, np.ndarray] = {}
    unique_ks = sorted({len(h) for _, _, _, h in eligible_terms})
    for k_len in unique_ks:
        miss_step = 1.0 / (n_genes - k_len)
        null_es = np.empty(n_perm_eff, dtype=float)
        for p_idx in range(n_perm_eff):
            perm_idx = np.sort(rng.choice(n_genes, size=k_len, replace=False))
            w_hits = weights[perm_idx]
            w_sum = float(w_hits.sum())
            hit_steps = (w_hits / w_sum) if w_sum > 0 else np.full(k_len, 1.0 / k_len)
            gaps = np.diff(np.concatenate(([-1], perm_idx))) - 1
            cum_misses = np.cumsum(gaps) * miss_step
            cum_hits = np.cumsum(hit_steps)
            max_p = float(np.max(cum_hits - cum_misses))
            min_n = float(np.min((cum_hits - hit_steps) - cum_misses))
            null_es[p_idx] = max_p if abs(max_p) >= abs(min_n) else min_n
        null_by_k[k_len] = null_es

    raw_rows = []
    pvals = []
    for tid, tname, ont, hit_idx in eligible_terms:
        es, le_genes = _compute_es_and_le(hit_idx)
        if not np.isfinite(es):
            es = 0.0
        null_es = null_by_k[len(hit_idx)]
        if es >= 0:
            pos_null = null_es[null_es >= 0]
            mean_pos = float(np.mean(pos_null)) if pos_null.size > 0 else 1.0
            nes = es / mean_pos if (np.isfinite(mean_pos) and mean_pos > 0) else 0.0
            denom = max(1, pos_null.size)
            pval = (float(np.sum(pos_null >= es)) + 1.0) / (denom + 1.0)
        else:
            neg_null = null_es[null_es < 0]
            mean_neg = float(np.mean(np.abs(neg_null))) if neg_null.size > 0 else 1.0
            nes = es / mean_neg if (np.isfinite(mean_neg) and mean_neg > 0) else 0.0
            denom = max(1, neg_null.size)
            pval = (float(np.sum(neg_null <= es)) + 1.0) / (denom + 1.0)

        if not np.isfinite(nes):
            nes = 0.0
        if not np.isfinite(pval):
            pval = 1.0

        pvals.append(min(1.0, pval))
        row_dict: Dict[str, Any] = {
            id_col_name: tid,
            term_col_name: tname,
        }
        if has_ontology:
            row_dict["Ontology"] = ont
        row_dict.update(
            {
                "SetSize": int(len(hit_idx)),
                "ES": round(float(es), 5),
                "NES": round(float(nes), 5),
                "Pvalues": float(min(1.0, pval)),
                "Counts": len(le_genes),
                "LeadingEdge": ",".join(le_genes),
                "Genes": ",".join(le_genes),
            }
        )
        raw_rows.append(row_dict)

    all_df = pd.DataFrame(raw_rows)
    all_df.insert(
        list(all_df.columns).index("Pvalues") + 1,
        "FDR",
        adjust_pvalues(pvals, method=adjust_method),
    )

    sig_df: pd.DataFrame = all_df.copy()
    if pvalue_cutoff is not None:
        sig_df = pd.DataFrame(sig_df.loc[sig_df["Pvalues"] <= float(pvalue_cutoff)]).copy()
    if fdr_cutoff is not None:
        sig_df = pd.DataFrame(sig_df.loc[sig_df["FDR"] <= float(fdr_cutoff)]).copy()

    if not sig_df.empty:
        sig_df = sig_df.sort_values(
            by=["FDR", "Pvalues"],
            ascending=[True, True],
        ).reset_index(drop=True)

    return EnrichmentResult(
        df=sig_df,
        all_tested_df=all_df,
        query_genes_total=len(raw_series),
        query_genes_mapped=n_genes,
        background_genes_total=n_genes,
        tested_terms=len(eligible_terms),
    )


__author__ = "Naveen Duhan"

__all__ = [
    "_extract_ranked_score_series",
    "run_preranked_gsea",
]
