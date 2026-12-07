#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Multiple-testing correction and abundance-based independent filtering for pydiffexp.

Features:
    - Implements Benjamini-Hochberg (`'bh'`), Benjamini-Yekutieli (`'by'`), Bonferroni
      (`'bonferroni'`), and Storey $\\hat{\\pi}_0$ $q$-value (`'storey_q'`) p-value adjustments.
    - Implements smoothed quantile-grid independent filtering (Bourgon, Gentleman & Huber, 2010;
      Love, Huber & Anders, 2014) maximizing discoveries at target `alpha` with a conservative
      1-standard-deviation anti-overfitting rule.

Configuration:
    - Applied automatically in `DiffExpModel.results()` or standalone via `adjust_pvalues` /
      `independent_filtering`.

Dependencies:
    - numpy.

Classes / Functions / Exceptions:
    - adjust_pvalues: Compute multiple-testing adjusted p-values / q-values.
    - independent_filtering: Optimize low-abundance filter cutoff to maximize FDR-controlled discoveries.

References:
    - Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical
      and powerful approach to multiple testing. Journal of the Royal Statistical Society:
      Series B, 57(1), 289-300.
    - Storey, J. D., & Tibshirani, R. (2003). Statistical significance for genomewide studies.
      Proceedings of the National Academy of Sciences, 100(16), 9440-9445.
    - Bourgon, R., Gentleman, R., & Huber, W. (2010). Independent filtering increases detection
      power for high-throughput experiments. Proceedings of the National Academy of Sciences,
      107(21), 9546-9551.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: December 4, 2025
:Updated: September 25, 2026
:Author: Naveen Duhan
:Version: 0.6.0
"""

from __future__ import annotations

from typing import Tuple

import numpy as np

from ..exceptions import DataValidationError
from ..testing.base import bh_fdr_adjust

__author__ = "Naveen Duhan"


def adjust_pvalues(p_values: np.ndarray, method: str = "bh") -> np.ndarray:
    """Adjust raw p-values for multiple hypothesis testing while preserving NaNs.

    Args:
        p_values: 1D array of raw p-values in `[0, 1]`.
        method: Correction procedure (`'bh'`, `'by'`, `'bonferroni'`, `'storey_q'`, or `'none'`).

    Returns:
        1D array of adjusted p-values / q-values with NaNs preserved.
    """
    m_key = str(method).strip().lower()
    p = np.asarray(p_values, dtype=np.float64)
    if m_key in {"bh", "fdr", "fdr_bh"}:
        return bh_fdr_adjust(p)
    if m_key == "none":
        return p.copy()

    out = np.full(p.shape, np.nan, dtype=np.float64)
    valid = np.isfinite(p)
    m = int(np.sum(valid))
    if m == 0:
        return out
    pv = np.clip(p[valid], 0.0, 1.0)

    if m_key == "bonferroni":
        out[valid] = np.minimum(1.0, pv * float(m))
        return out

    if m_key in {"by", "fdr_by"}:
        harmonic = float(np.sum(1.0 / np.arange(1, m + 1, dtype=np.float64)))
        out[valid] = np.minimum(1.0, bh_fdr_adjust(pv) * harmonic)
        return out

    if m_key in {"storey_q", "qvalue"}:
        # Storey & Tibshirani (2003) grid estimate of true-null proportion pi0
        lambdas = np.linspace(0.1, 0.85, 16)
        pi0_ests = [np.mean(pv > lam) / (1.0 - lam) for lam in lambdas if np.any(pv > lam)]
        pi0 = float(np.clip(np.min(pi0_ests) if pi0_ests else 1.0, 0.05, 1.0))
        out[valid] = np.clip(bh_fdr_adjust(pv) * pi0, 0.0, 1.0)
        return out

    raise DataValidationError(
        f"Unknown p-value adjustment method '{method}'. Choose from 'bh', 'by', 'bonferroni', 'storey_q', 'none'."
    )


def independent_filtering(
    p_values: np.ndarray,
    filter_stat: np.ndarray,
    alpha: float = 0.05,
    method: str = "bh",
    n_quantiles: int = 40,
    max_quantile: float = 0.80,
) -> Tuple[np.ndarray, float, float]:
    """Perform abundance-based independent filtering to maximize discoveries at FDR `alpha`.

    Evaluates candidate thresholds across quantiles `[0, max_quantile]` of `filter_stat`
    (e.g., `base_mean`), smooths the rejection curve with a 3-point moving average, and selects
    the lowest quantile achieving within 1 binomial SE of the peak discovery count
    (Bourgon, Gentleman & Huber, 2010; Love, Huber & Anders, 2014).

    Args:
        p_values: 1D array of raw p-values.
        filter_stat: 1D array of independent abundance statistics (e.g., `base_mean`) of equal length.
        alpha: Target FDR level for optimizing discoveries (default 0.05).
        method: Multiple-testing correction method passed to `adjust_pvalues` (default `'bh'`).
        n_quantiles: Number of candidate quantiles evaluated.
        max_quantile: Upper bound on the fraction of genes eligible for filtering.

    Returns:
        Tuple `(padj, chosen_quantile, chosen_stat_cutoff)` where filtered genes have `padj = np.nan`.
    """
    p = np.asarray(p_values, dtype=np.float64)
    stat = np.asarray(filter_stat, dtype=np.float64)
    valid = np.isfinite(p) & np.isfinite(stat)
    if np.sum(valid) < 20:
        return adjust_pvalues(p, method=method), 0.0, 0.0

    p_v = p[valid]
    s_v = stat[valid]
    q_grid = np.linspace(0.0, max_quantile, n_quantiles)
    cutoffs = np.quantile(s_v, q_grid)
    rejections = np.zeros(n_quantiles, dtype=np.float64)

    for idx, cut in enumerate(cutoffs):
        keep = s_v >= cut
        if np.sum(keep) < 5:
            rejections[idx] = 0.0
            continue
        adj_sub = adjust_pvalues(p_v[keep], method=method)
        rejections[idx] = float(np.sum(adj_sub <= alpha))

    # Smooth rejection counts with 3-point kernel and apply 1-SE conservative threshold
    kernel = np.array([0.25, 0.50, 0.25])
    smoothed = np.convolve(np.pad(rejections, (1, 1), mode="edge"), kernel, mode="valid")
    peak_idx = int(np.argmax(smoothed))
    peak_val = float(smoothed[peak_idx])

    if peak_val <= float(rejections[0]):
        return adjust_pvalues(p, method=method), 0.0, float(cutoffs[0])

    # Residual SD between raw and smoothed rejection counts
    resid_sd = float(np.sqrt(np.mean((rejections - smoothed) ** 2)))
    conservative_target = peak_val - max(resid_sd, 1.0)
    eligible = np.flatnonzero(smoothed >= conservative_target)
    chosen_idx = int(eligible[0]) if eligible.size > 0 else 0

    chosen_q = float(q_grid[chosen_idx])
    chosen_cut = float(cutoffs[chosen_idx])
    if chosen_idx == 0:
        return adjust_pvalues(p, method=method), 0.0, chosen_cut

    out = np.full(p.shape, np.nan, dtype=np.float64)
    pass_mask = valid & (stat >= chosen_cut)
    out[pass_mask] = adjust_pvalues(p[pass_mask], method=method)
    return out, chosen_q, chosen_cut
