#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Unified contrast test result container, Cook's outlier helpers, and base tester interface.

Features:
    - Defines `ContrastTestResult`, exposing a single consistent schema (`base_mean`,
      `ave_log_cpm`, `log2_fc`, `lfc_se`, `stat`, `p_value`, `padj`, plus optional
      `shrunk_log2_fc`, `shrunk_lfc_se`, and `s_value`) across Wald, LRT, QLF, and TREAT tests.
    - Implements Cook's distance single-sample outlier masking and trimmed-mean replacement
      when replicate counts reach `min_replicates_for_replace`.
    - Stabilizes genes whose counts are identically zero across all samples participating in
      a specific pairwise contrast.

Configuration:
    - Inherited by `WaldTester`, `LRTTester`, `QLFTester`, and `TreatTester`.

Dependencies:
    - numpy, pandas, scipy.

Classes / Functions / Exceptions:
    - ContrastTestResult: Standardized per-contrast differential expression result bundle.
    - BaseHypothesisTester: Abstract base class for GLM contrast testers.
    - bh_fdr_adjust: Monotonic Benjamini-Hochberg false discovery rate adjustment.
    - detect_contrast_all_zero: Identify genes with zero counts in both compared groups.

References:
    - Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical
      and powerful approach to multiple testing. Journal of the Royal Statistical Society:
      Series B, 57(1), 289-300.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: August 19, 2025
:Updated: July 27, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

from __future__ import annotations

from abc import ABC, abstractmethod
from dataclasses import dataclass
from typing import List, Optional, Tuple

import numpy as np
import pandas as pd
from scipy.stats import f as f_dist, trim_mean

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec
from ..dispersion.base import DispersionResult
from ..glm import NBGLMFit, fit_nb_glm
from ..normalization.base import NormalizationResult

__author__ = "Naveen Duhan"


def bh_fdr_adjust(p_values: np.ndarray) -> np.ndarray:
    """Compute Benjamini-Hochberg FDR-adjusted p-values while preserving NaN entries.

    Args:
        p_values: 1D array of raw p-values in `[0, 1]` (may include NaNs).

    Returns:
        1D array of BH-adjusted p-values with NaNs preserved in place.
    """
    p = np.asarray(p_values, dtype=np.float64)
    out = np.full(p.shape, np.nan, dtype=np.float64)
    valid = np.isfinite(p)
    m = int(np.sum(valid))
    if m == 0:
        return out
    pv = np.clip(p[valid], 0.0, 1.0)
    order = np.argsort(pv)
    ranks = np.arange(1, m + 1, dtype=np.float64)
    adj_sorted = pv[order] * (float(m) / ranks)
    adj_sorted = np.minimum.accumulate(adj_sorted[::-1])[::-1]
    adj_sorted = np.clip(adj_sorted, 0.0, 1.0)
    inv_order = np.empty(m, dtype=int)
    inv_order[order] = np.arange(m)
    out[valid] = adj_sorted[inv_order]
    return out


def detect_contrast_all_zero(
    dataset: DiffExpDataset,
    design: DesignSpec,
    contrast: ContrastSpec,
) -> np.ndarray:
    """Identify genes with zero total counts across all samples participating in `contrast`.

    Args:
        dataset: Validated DiffExpDataset.
        design: Compiled DesignSpec.
        contrast: Resolved ContrastSpec.

    Returns:
        Boolean 1D mask of length `dataset.n_genes` marking contrast-silent genes.
    """
    counts = dataset.counts
    if contrast.factor and contrast.numerator and contrast.denominator:
        if contrast.factor in dataset.sample_metadata.columns:
            fac_vals = dataset.sample_metadata[contrast.factor].astype(str).to_numpy()
            in_groups = np.isin(fac_vals, [contrast.numerator, contrast.denominator])
            if np.any(in_groups):
                return np.sum(counts[in_groups, :], axis=0) == 0.0

    c_vec = contrast.vector
    if c_vec.ndim == 1 and np.any(c_vec > 0) and np.any(c_vec < 0):
        nz_coef = (np.abs(c_vec) > 1e-12).astype(np.float64)
        active_samples = np.abs(design.matrix @ nz_coef) > 1e-12
        if np.any(active_samples) and not np.all(active_samples):
            return np.sum(counts[active_samples, :], axis=0) == 0.0
    return np.sum(counts, axis=0) == 0.0


def extract_contrast_lfc_and_se(
    glm_fit: NBGLMFit,
    contrast: ContrastSpec,
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute log2 fold-change $c^T \\hat{\\beta} / \\ln 2$ and its sandwich SE for 1-df or multi-df contrasts.

    For multi-df contrasts ($C \\in \\mathbb{R}^{K \\times q}$), returns the first column's log2FC and SE
    for summary display while the test statistic uses the full $q$-df quadratic form.

    Args:
        glm_fit: Fitted NBGLMFit bundle.
        contrast: Resolved ContrastSpec.

    Returns:
        Tuple `(log2_fc, lfc_se)` each of shape `(n_genes,)`.
    """
    log2_e = float(np.log2(np.e))
    c_vec = contrast.vector[:, 0] if contrast.is_multi_df else contrast.vector
    lfc = (glm_fit.beta @ c_vec) * log2_e
    var_nat = np.einsum("i,mij,j->m", c_vec, glm_fit.covariance, c_vec)
    se = np.sqrt(np.maximum(var_nat, 0.0)) * log2_e
    return lfc, se


def apply_cooks_outlier_policy(
    dataset: DiffExpDataset,
    design: DesignSpec,
    normalization: NormalizationResult,
    dispersion: DispersionResult,
    full_fit: NBGLMFit,
    cooks_cutoff: bool = True,
    cooks_quantile: float = 0.99,
    min_replicates_for_replace: int = 7,
) -> Tuple[NBGLMFit, np.ndarray, np.ndarray]:
    """Evaluate Cook's outlier threshold, optionally replace spikes in large groups, and flag outliers.

    Follows Love, Huber & Anders (2014): compares max per-gene Cook's distance against
    $F_{\\text{quantile}}(K, N - K)$ when at least one cell group has $\\ge 3$ replicates. If a
    sample belongs to a replicate group of size $\\ge \\text{min\\_replicates\\_for\\_replace}$, its
    count is replaced by `scale_ij * trimmed_mean(normalized_counts_group)` and refitted.

    Args:
        dataset: Input DiffExpDataset.
        design: Compiled DesignSpec.
        normalization: Unified NormalizationResult.
        dispersion: Fitted DispersionResult.
        full_fit: Initial NBGLMFit on raw counts.
        cooks_cutoff: Whether to flag unresolved Cook's outliers so their p-values become NaN.
        cooks_quantile: F-distribution quantile defining the Cook's cutoff (default 0.99).
        min_replicates_for_replace: Minimum group size enabling trimmed-mean count replacement (default 7).

    Returns:
        Tuple `(updated_fit, effective_counts, cooks_mask)` where `cooks_mask` marks genes whose
        p-values should be masked to NaN.
    """
    eff_counts = dataset.counts.copy()
    n_genes = dataset.n_genes
    cooks_mask = np.zeros(n_genes, dtype=bool)
    if not cooks_cutoff or design.df_residual < 1:
        return full_fit, eff_counts, cooks_mask

    # Group samples by identical design rows
    row_keys = [tuple(np.round(design.matrix[i], 8)) for i in range(design.n_samples)]
    unique_rows: dict[tuple[float, ...], list[int]] = {}
    for idx, key in enumerate(row_keys):
        unique_rows.setdefault(key, []).append(idx)
    max_group_size = max(len(v) for v in unique_rows.values())
    if max_group_size < 3:
        return full_fit, eff_counts, cooks_mask

    threshold = float(f_dist.ppf(cooks_quantile, design.n_params, design.df_residual))
    if not np.isfinite(threshold):
        return full_fit, eff_counts, cooks_mask

    # Compute MAD-based robust within-group method-of-moments dispersion (Love, Huber & Anders, 2014)
    # so a single extreme count spike cannot inflate its own dispersion and mask its Cook's distance.
    norm_c = normalization.normalized_counts
    grp_medians = np.zeros_like(norm_c)
    for sample_indices in unique_rows.values():
        grp_idx = np.array(sample_indices, dtype=int)
        grp_medians[grp_idx, :] = np.median(norm_c[grp_idx, :], axis=0, keepdims=True)
    abs_dev = np.abs(norm_c - grp_medians)
    # Scale median absolute deviation by 1.4826 * sqrt(n / (n - p)) for small-sample bias correction
    dof_scale = np.sqrt(float(dataset.n_samples) / float(max(1, design.df_residual)))
    rob_sd = 1.4826 * dof_scale * np.median(abs_dev, axis=0)
    rob_var = rob_sd**2
    rob_mean = np.maximum(np.median(norm_c, axis=0), 1.0)
    inv_s_bar = float(np.mean(1.0 / normalization.scale_matrix))
    robust_alpha = np.maximum((rob_var - inv_s_bar * rob_mean) / (rob_mean**2), 0.01)

    mu_f = full_fit.mu
    # Recompute hat diagonals under robust_alpha so leverages are not distorted by inflated alpha
    w_rob = mu_f / (1.0 + robust_alpha[None, :] * mu_f)
    valid_g = np.all(np.isfinite(mu_f), axis=0)
    hat_rob = full_fit.hat_diagonals.copy()
    if np.any(valid_g):
        vg_idx = np.flatnonzero(valid_g)
        a_rob = np.einsum("ni,nm,nj->mij", design.matrix, w_rob[:, vg_idx], design.matrix)
        b_rob = np.linalg.inv(a_rob + 1e-6 * np.eye(design.n_params)[None, :, :])
        hat_rob[:, vg_idx] = np.clip(
            w_rob[:, vg_idx] * np.einsum("ni,mij,nj->nm", design.matrix, b_rob, design.matrix),
            0.0,
            1.0 - 1e-7,
        )

    nb_var_rob = mu_f + robust_alpha[None, :] * (mu_f**2)
    pearson_sq = ((eff_counts - mu_f) ** 2) / np.maximum(nb_var_rob, 1e-12)
    cooks_mat = (pearson_sq / float(design.n_params)) * (hat_rob / np.maximum((1.0 - hat_rob) ** 2, 1e-12))

    exceed = np.isfinite(cooks_mat) & (cooks_mat > threshold)
    if not np.any(exceed):
        return full_fit, eff_counts, cooks_mask

    replaced_genes = np.zeros(n_genes, dtype=bool)
    if max_group_size >= min_replicates_for_replace:
        norm_c = normalization.normalized_counts
        for sample_indices in unique_rows.values():
            if len(sample_indices) < min_replicates_for_replace:
                continue
            grp_arr = np.array(sample_indices, dtype=int)
            grp_exceed = exceed[grp_arr, :]
            if not np.any(grp_exceed):
                continue
            affected_genes = np.flatnonzero(np.any(grp_exceed, axis=0))
            for g_idx in affected_genes:
                trimmed_val = float(trim_mean(norm_c[grp_arr, g_idx], proportiontocut=0.2))
                for s_idx in grp_arr[grp_exceed[:, g_idx]]:
                    eff_counts[s_idx, g_idx] = np.round(normalization.scale_matrix[s_idx, g_idx] * trimmed_val)
                replaced_genes[g_idx] = True

    updated_fit = full_fit
    if np.any(replaced_genes):
        rep_idx = np.flatnonzero(replaced_genes)
        sub_fit = fit_nb_glm(
            counts=eff_counts[:, rep_idx],
            design=design.matrix,
            log_offsets=normalization.log_offsets[:, rep_idx],
            dispersions=robust_alpha[rep_idx],
            compute_diagnostics=True,
        )
        updated_fit.beta[rep_idx] = sub_fit.beta
        updated_fit.se[rep_idx] = sub_fit.se
        updated_fit.covariance[rep_idx] = sub_fit.covariance
        updated_fit.mu[:, rep_idx] = sub_fit.mu
        updated_fit.deviance[rep_idx] = sub_fit.deviance
        updated_fit.loglik[rep_idx] = sub_fit.loglik
        updated_fit.hat_diagonals[:, rep_idx] = sub_fit.hat_diagonals
        updated_fit.cooks_distance[:, rep_idx] = sub_fit.cooks_distance

    # Remaining outliers in groups with 3 <= size < min_replicates_for_replace get masked
    protect_rows = np.zeros(dataset.n_samples, dtype=bool)
    for sample_indices in unique_rows.values():
        if 3 <= len(sample_indices) < min_replicates_for_replace:
            protect_rows[sample_indices] = True

    if np.any(protect_rows):
        rem_cooks = cooks_mat[protect_rows, :]
        cooks_mask = np.any(np.isfinite(rem_cooks) & (rem_cooks > threshold), axis=0)

    return updated_fit, eff_counts, cooks_mask


@dataclass
class ContrastTestResult:
    """Standardized differential expression result bundle for one contrast.

    Args:
        contrast_name: Contrast label (e.g., `'KO-WT'`).
        test_method: Hypothesis test identifier (`'wald'`, `'lrt'`, `'qlf'`, or `'treat'`).
        gene_names: Ordered feature names of length `n_genes`.
        base_mean: Mean normalized count per gene.
        ave_log_cpm: Moderated average log2-CPM per gene.
        log2_fc: Estimated log2 fold change (`c^T beta / ln 2`).
        lfc_se: Estimated log2 fold-change standard error.
        stat: Test statistic per gene (`z`, `LR`, `F`, or `t_treat`).
        stat_name: Symbol of the test statistic.
        p_value: Raw p-value per gene (`NaN` for filtered/all-zero/Cook's outlier features).
        padj: Adjusted p-value per gene (FDR by default).
        cooks_outlier: Boolean mask indicating Cook's distance outliers.
        df_test: Numerator degrees of freedom.
        df_denom: Optional denominator degrees of freedom per gene (used in QLF / t-tests).
        shrunk_log2_fc: Optional Empirical Bayes moderated log2 fold change.
        shrunk_lfc_se: Optional posterior SD of moderated log2 fold change.
        s_value: Optional local false sign rate (`svalue`) from fold-change shrinkage.
    """

    contrast_name: str
    test_method: str
    gene_names: List[str]
    base_mean: np.ndarray
    ave_log_cpm: np.ndarray
    log2_fc: np.ndarray
    lfc_se: np.ndarray
    stat: np.ndarray
    stat_name: str
    p_value: np.ndarray
    padj: np.ndarray
    cooks_outlier: np.ndarray
    df_test: int = 1
    df_denom: Optional[np.ndarray] = None
    shrunk_log2_fc: Optional[np.ndarray] = None
    shrunk_lfc_se: Optional[np.ndarray] = None
    s_value: Optional[np.ndarray] = None

    def to_dataframe(
        self,
        use_shrunk_lfc: bool = True,
        legacy_columns: bool = False,
    ) -> pd.DataFrame:
        """Export contrast results as a tidy pandas DataFrame.

        Args:
            use_shrunk_lfc: If True and `shrunk_log2_fc` is present, expose shrunk values in the
                primary `log2FC` column while keeping `unshrunk_log2FC` alongside it.
            legacy_columns: If True, rename `log2FC -> logFC`, `pvalue -> pvalue`, `padj -> FDR`
                for direct drop-in compatibility with external pipeline filters.

        Returns:
            DataFrame with one row per gene.
        """
        primary_lfc = self.shrunk_log2_fc if (use_shrunk_lfc and self.shrunk_log2_fc is not None) else self.log2_fc
        primary_se = self.shrunk_lfc_se if (use_shrunk_lfc and self.shrunk_lfc_se is not None) else self.lfc_se

        if legacy_columns:
            data = {
                "Gene": self.gene_names,
                "baseMean": self.base_mean,
                "AveLogCPM": self.ave_log_cpm,
                "logFC": primary_lfc,
                "lfcSE": primary_se,
                "stat": self.stat,
                "pvalue": self.p_value,
                "FDR": self.padj,
            }
        else:
            data = {
                "Gene": self.gene_names,
                "baseMean": self.base_mean,
                "AveLogCPM": self.ave_log_cpm,
                "log2FC": primary_lfc,
                "lfcSE": primary_se,
                "stat": self.stat,
                "pvalue": self.p_value,
                "padj": self.padj,
            }
            if self.shrunk_log2_fc is not None and use_shrunk_lfc:
                data["unshrunk_log2FC"] = self.log2_fc
            if self.s_value is not None:
                data["svalue"] = self.s_value
            data["cooks_outlier"] = self.cooks_outlier

        return pd.DataFrame(data)


class BaseHypothesisTester(ABC):
    """Abstract base class for Negative Binomial and Quasi-Likelihood GLM contrast testers."""

    method_name: str = "base"

    @abstractmethod
    def test_contrast(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
        dispersion: DispersionResult,
        contrast: ContrastSpec,
        full_fit: Optional[NBGLMFit] = None,
    ) -> ContrastTestResult:
        """Evaluate hypothesis test for `contrast` given fitted offsets and dispersions.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled full-rank DesignSpec.
            normalization: Unified NormalizationResult.
            dispersion: Fitted DispersionResult.
            contrast: Resolved ContrastSpec.
            full_fit: Optional pre-computed full-design NBGLMFit to avoid redundant refitting
                across multiple contrasts.

        Returns:
            Populated ContrastTestResult.
        """
