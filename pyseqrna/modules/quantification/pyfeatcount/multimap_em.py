#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Two-Stage Expectation-Maximization Multi-Mapper Allocation Solver for ``PyFeatCount``.

Allocates multi-mapped and multi-gene equivalence classes proportionally to length-scaled
gene abundance estimates (:math:`\\theta_g = \\text{count}_g / L_g`) initialized from unambiguous
unique fragment counts, and converts fractional allocations to integers via deterministic
total-preserving largest-remainder rounding.

:Created: August 7, 2025
:Updated: November 17, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import Counter
import math
from typing import Dict, Mapping, Set


def round_counts_preserving_total(float_counts: Mapping[str, float]) -> Dict[str, int]:
    """
    Convert non-negative fractional gene counts to integers while conserving total mass.

    Uses the deterministic Hamilton / largest-remainder method with lexicographic gene-ID
    tie-breaking so fractional splits (such as ``0.5 + 0.5``) sum to the rounded total
    fragment count instead of collapsing to ``0 + 0`` under independent bankers' rounding.

    Args:
        float_counts: Mapping of ``gene_id -> non-negative float count``.

    Returns:
        Dict[str, int]: Integer count dictionary with conserved total count.
    """
    floored: Dict[str, int] = {}
    remainders: list[tuple[float, str]] = []
    total_mass = 0.0
    floor_sum = 0

    for gid, raw_val in float_counts.items():
        val = max(0.0, float(raw_val))
        base = int(math.floor(val + 1e-12))
        rem = max(0.0, val - float(base))
        floored[gid] = base
        floor_sum += base
        total_mass += val
        if rem > 1e-12:
            remainders.append((round(rem, 12), gid))

    target_total = int(math.floor(total_mass + 0.5))
    deficit = target_total - floor_sum
    if deficit > 0 and remainders:
        remainders.sort(key=lambda item: (-item[0], item[1]))
        for _rem, gid in remainders[:deficit]:
            floored[gid] += 1
    return floored


def run_em_rescue(
    unique_counts: Dict[str, float],
    equiv_classes: Counter,
    gene_lengths: Dict[str, int],
    max_iter: int = 100,
    tol: float = 1e-6,
) -> Dict[str, int]:
    """
    Allocate multi-mapped / multi-gene equivalence classes via length-scaled Expectation-Maximization.

    Args:
        unique_counts: Unambiguous unique fragment counts per gene.
        equiv_classes: ``Counter`` mapping sorted ``tuple(gene_ids)`` to shared fragment counts.
        gene_lengths: Effective merged exonic length (bp) per gene.
        max_iter: Maximum EM iterations.
        tol: Relative :math:`L_1` convergence tolerance on abundance weights.

    Returns:
        Dict[str, int]: Integer-rounded total expected counts per gene.
    """
    totals: Dict[str, float] = {gid: float(val) for gid, val in unique_counts.items()}
    if not equiv_classes:
        return round_counts_preserving_total(totals)

    active_genes: Set[str] = set()
    for gtuple in equiv_classes:
        active_genes.update(gtuple)

    inv_len = {gid: 1.0 / max(float(gene_lengths.get(gid, 1000)), 1.0) for gid in active_genes}
    prior = 1e-3

    current = {gid: totals.get(gid, 0.0) for gid in active_genes}
    for gtuple, mult in equiv_classes.items():
        share = float(mult) / len(gtuple)
        for gid in gtuple:
            current[gid] += share

    for _ in range(max_iter):
        updated = {gid: totals.get(gid, 0.0) for gid in active_genes}
        for gtuple, mult in equiv_classes.items():
            weights = [(current[gid] + prior) * inv_len[gid] for gid in gtuple]
            w_sum = sum(weights)
            if w_sum <= 0.0:
                share = float(mult) / len(gtuple)
                for gid in gtuple:
                    updated[gid] += share
            else:
                scale = float(mult) / w_sum
                for gid, w in zip(gtuple, weights):
                    updated[gid] += w * scale

        diff = sum(abs(updated[gid] - current[gid]) for gid in active_genes)
        norm = max(sum(updated.values()), 1.0)
        current = updated
        if diff / norm < tol:
            break

    for gid, val in current.items():
        totals[gid] = val
    return round_counts_preserving_total(totals)


__author__ = "Naveen Duhan"
