#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Support-Gated Inverted-Index Subgroup Collapsing and Cohort Filtering.

Collapses nested multi-mapped subgroups in $O(G \\cdot \\bar{d})$ time while protecting
high-abundance paralog pairs from 1-read chimeric supergroup artifacts, and filters
groups by minimum count and cohort recurrence.

:Created: November 4, 2021
:Updated: October 24, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import Counter, defaultdict
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import pandas as pd


def normalize_group_key(key: Union[Tuple[str, ...], List[str], str], delimiter: str = ";") -> Tuple[str, ...]:
    """Normalize a group tuple or delimiter-joined string into a canonical sorted ``Tuple[str, ...]``."""
    if isinstance(key, (tuple, list)):
        return tuple(sorted({str(g).strip() for g in key if g is not None and str(g).strip()}))
    text = str(key).strip()
    if not text:
        return ()
    if delimiter and delimiter in text:
        parts = text.split(delimiter)
    elif "|" in text:
        parts = text.split("|")
    elif delimiter == "-" and "-" in text:
        parts = text.split("-")
    else:
        parts = [text]
    return tuple(sorted({p.strip() for p in parts if p.strip()}))


def format_group_key(group: Tuple[str, ...], delimiter: str = ";") -> str:
    """Serialize a canonical sorted gene-ID tuple using ``delimiter`` (default ``';'``)."""
    return delimiter.join(group)


def collapse_mmg_subgroups(
    group_counts_by_sample: Dict[str, Counter],
    collapse_enabled: bool = True,
    min_count: int = 100,
    percent_sample: float = 0.5,
    delimiter: str = ";",
    logger: Optional[Any] = None,
) -> Dict[str, Counter]:
    """
    Collapse observed subgroups into minimal supported containing parent groups via an inverted index.
    """
    normalized_by_sample: Dict[str, Counter] = {}
    for sample, counts in group_counts_by_sample.items():
        norm_counter: Counter = Counter()
        for raw_key, cnt in counts.items():
            g_tuple = normalize_group_key(raw_key, delimiter=delimiter)
            if len(g_tuple) > 1 and cnt > 0:
                norm_counter[g_tuple] += int(cnt)
        normalized_by_sample[sample] = norm_counter

    if not collapse_enabled:
        return normalized_by_sample

    all_groups: Set[Tuple[str, ...]] = {g for counts in normalized_by_sample.values() for g in counts}
    if len(all_groups) <= 1:
        return normalized_by_sample

    sample_names = list(normalized_by_sample.keys())
    required_samples = len(sample_names) * percent_sample if sample_names else 1.0
    min_parent_reads = max(1, min_count)

    eligible_parents: List[Tuple[str, ...]] = []
    for group in all_groups:
        if len(group) < 3:
            continue
        samples_meeting = sum(1 for s in sample_names if normalized_by_sample[s].get(group, 0) >= min_parent_reads)
        if samples_meeting >= required_samples:
            eligible_parents.append(group)

    if not eligible_parents:
        return normalized_by_sample

    gene_to_parents: Dict[str, Set[Tuple[str, ...]]] = defaultdict(set)
    for parent in eligible_parents:
        for gene in parent:
            gene_to_parents[gene].add(parent)

    parent_map: Dict[Tuple[str, ...], Tuple[str, ...]] = {g: g for g in all_groups}
    for group in all_groups:
        g_len = len(group)
        if g_len == 0:
            continue
        postings: List[Set[Tuple[str, ...]]] = []
        missing_gene = False
        for gene in group:
            gene_parents = gene_to_parents.get(gene)
            if not gene_parents:
                missing_gene = True
                break
            postings.append(gene_parents)
        if missing_gene or not postings:
            continue
        postings_sorted = sorted(postings, key=len)
        candidates = set(postings_sorted[0])
        for next_posting in postings_sorted[1:]:
            candidates &= next_posting
            if not candidates:
                break
        strict_supersets = [cand for cand in candidates if len(cand) > g_len]
        if strict_supersets:
            parent_map[group] = min(strict_supersets, key=lambda cand: (len(cand), cand))

    changed = False
    for group in list(parent_map.keys()):
        target = parent_map[group]
        visited = {group}
        while parent_map.get(target, target) != target and parent_map[target] not in visited:
            visited.add(target)
            target = parent_map[target]
        if target != group:
            changed = True
        parent_map[group] = target

    if not changed:
        return normalized_by_sample

    collapsed_counts: Dict[str, Counter] = {}
    for sample, counts in normalized_by_sample.items():
        merged: Counter = Counter()
        for group, cnt in counts.items():
            merged[parent_map[group]] += cnt
        collapsed_counts[sample] = merged

    if logger is not None:
        collapsed_total = len({parent_map[g] for g in all_groups})
        logger.info("Collapsed contained multimapped groups from %d to %d", len(all_groups), collapsed_total)
    return collapsed_counts


def filter_mmg_by_sample_support(
    mmg_df: pd.DataFrame,
    min_count: int = 100,
    percent_sample: float = 0.5,
    delimiter: str = ";",
    logger: Optional[Any] = None,
) -> pd.DataFrame:
    """Filter MMG DataFrame by ``min_count`` and ``percent_sample`` and assign ``MMG_1..MMG_N`` IDs."""
    if mmg_df.empty or "Gene" not in mmg_df.columns:
        return mmg_df.copy()

    sample_cols = [col for col in mmg_df.columns if col not in ("MMG", "Gene", "Total_Counts", "Samples_Detected")]
    has_multi = pd.Series(
        [len(normalize_group_key(val, delimiter=delimiter)) > 1 for val in mmg_df["Gene"].astype(str)],
        index=mmg_df.index,
        dtype=bool,
    )
    filtered_df: pd.DataFrame = pd.DataFrame(mmg_df.loc[has_multi]).copy()

    if sample_cols and not filtered_df.empty:
        required_samples = len(sample_cols) * percent_sample
        sample_block = pd.DataFrame(filtered_df[sample_cols])
        above_threshold = (sample_block >= min_count).sum(axis=1)
        filtered_df = pd.DataFrame(filtered_df.loc[above_threshold >= required_samples]).copy()
        if not filtered_df.empty:
            sample_block_kept = pd.DataFrame(filtered_df[sample_cols])
            filtered_df["Total_Counts"] = sample_block_kept.sum(axis=1).astype(int)
            filtered_df["Samples_Detected"] = (sample_block_kept > 0).sum(axis=1).astype(int)
            filtered_df = filtered_df.sort_values(
                by=["Total_Counts", "Samples_Detected", "Gene"],
                ascending=[False, False, True],
            )

    if "MMG" in filtered_df.columns:
        filtered_df = filtered_df.drop(columns=["MMG"])
    filtered_df.insert(0, "MMG", [f"MMG_{i + 1}" for i in range(len(filtered_df))])
    filtered_df = filtered_df.drop(columns=["Total_Counts", "Samples_Detected"], errors="ignore")
    if logger is not None:
        logger.info("Filtered from %d to %d multimapped groups", len(mmg_df), len(filtered_df))
    return filtered_df.reset_index(drop=True)


__author__ = "Naveen Duhan"
