#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Negative Binomial GLM Wald contrast tester (`wald`) for pydiffexp.

Features:
    - Evaluates 1-df two-sided Wald $z$-tests (or Student-$t$ tests when `use_t=True`) and
      multi-df generalized Wald $\\chi^2_q$ quadratic-form tests using exact ridge sandwich
      covariance matrices.
    - Integrates Cook's outlier masking and automatic trimmed-mean count replacement for large
      replicate cohorts.

Configuration:
    - Instantiated directly or via `create_tester('wald', cooks_cutoff=True, use_t=False)`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - WaldTester: Vectorized Negative Binomial GLM Wald test implementation.

References:
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: September 8, 2025
:Updated: September 30, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.stats import chi2, norm, t as t_dist

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec
from ..dispersion.base import DispersionResult
from ..glm import NBGLMFit, fit_nb_glm
from ..normalization.base import NormalizationResult
from .base import (
    BaseHypothesisTester,
    ContrastTestResult,
    apply_cooks_outlier_policy,
    bh_fdr_adjust,
    detect_contrast_all_zero,
    extract_contrast_lfc_and_se,
)

__author__ = "Naveen Duhan"


class WaldTester(BaseHypothesisTester):
    """Negative Binomial GLM Wald hypothesis tester for 1-df and multi-df contrasts.

    Computes $z_j = (c^T \\hat{\\beta}_j) / \\sqrt{c^T \\hat{\\Sigma}_j c}$ for 1-df contrasts and
    $(C^T \\hat{\\beta}_j)^T (C^T \\hat{\\Sigma}_j C)^{-1} (C^T \\hat{\\beta}_j)$ for $q$-df contrasts
    (Love, Huber & Anders, 2014).

    Args:
        cooks_cutoff: Whether to apply Cook's distance outlier detection and replacement.
        use_t: If True, evaluate 1-df p-values under Student-$t$ with `df_residual` (or QL total df
            when paired with `'ql'` dispersions) instead of asymptotic Normal.
        ridge_beta_prior: Natural-log ridge penalty applied to GLM coefficients (default 1e-6).
    """

    method_name = "wald"

    def __init__(
        self,
        cooks_cutoff: bool = True,
        use_t: bool = False,
        ridge_beta_prior: float = 1e-6,
    ) -> None:
        """Initialize estimator configuration."""
        self.cooks_cutoff = bool(cooks_cutoff)
        self.use_t = bool(use_t)
        self.ridge_beta_prior = float(ridge_beta_prior)

    def test_contrast(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
        dispersion: DispersionResult,
        contrast: ContrastSpec,
        full_fit: Optional[NBGLMFit] = None,
    ) -> ContrastTestResult:
        """Run Wald contrast test across all genes.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled DesignSpec.
            normalization: Unified NormalizationResult.
            dispersion: Fitted DispersionResult.
            contrast: Resolved ContrastSpec.
            full_fit: Optional pre-fitted full NBGLMFit.

        Returns:
            Populated ContrastTestResult.
        """
        lam = np.full(design.n_params, self.ridge_beta_prior, dtype=np.float64)
        fit = (
            full_fit
            if full_fit is not None
            else fit_nb_glm(
                counts=dataset.counts,
                design=design.matrix,
                log_offsets=normalization.log_offsets,
                dispersions=dispersion.dispersions,
                ridge_lambda=lam,
                compute_diagnostics=True,
            )
        )
        fit, _, cooks_mask = apply_cooks_outlier_policy(
            dataset=dataset,
            design=design,
            normalization=normalization,
            dispersion=dispersion,
            full_fit=fit,
            cooks_cutoff=self.cooks_cutoff,
        )

        lfc, se = extract_contrast_lfc_and_se(fit, contrast)
        # If paired with QL dispersion, scale SE by sqrt(ql_s2_post) when available
        if dispersion.ql_s2_post is not None:
            ql_s2_arr = dispersion.ql_s2_post
            ql_scale = np.sqrt(np.where(np.isfinite(ql_s2_arr), np.maximum(ql_s2_arr, 1e-8), 1.0))
            se = se * ql_scale

        n_genes = dataset.n_genes
        stat = np.full(n_genes, np.nan, dtype=np.float64)
        pval = np.full(n_genes, np.nan, dtype=np.float64)
        df_denom_vec: Optional[np.ndarray] = None

        if not contrast.is_multi_df:
            valid = np.isfinite(lfc) & np.isfinite(se) & (se > 1e-12)
            stat[valid] = lfc[valid] / se[valid]
            if self.use_t and design.df_residual >= 1:
                tot_df = float(design.df_residual) + float(dispersion.ql_df_prior or 0.0)
                df_denom_vec = np.full(n_genes, tot_df, dtype=np.float64)
                pval[valid] = 2.0 * t_dist.sf(np.abs(stat[valid]), df=tot_df)
                stat_label = "t"
            else:
                pval[valid] = 2.0 * norm.sf(np.abs(stat[valid]))
                stat_label = "z"
        else:
            c_mat = contrast.vector  # (K, q)
            q = contrast.df_test
            cb = fit.beta @ c_mat  # (M, q)
            ccovc = np.einsum("ik,mij,jl->mkl", c_mat, fit.covariance, c_mat)
            if dispersion.ql_s2_post is not None:
                ql_s2_arr = dispersion.ql_s2_post
                s2_scale = np.where(np.isfinite(ql_s2_arr), np.maximum(ql_s2_arr, 1e-8), 1.0)
                ccovc = ccovc * s2_scale[:, None, None]
            valid = np.all(np.isfinite(cb), axis=1) & np.all(np.isfinite(ccovc), axis=(1, 2))
            if np.any(valid):
                v_idx = np.flatnonzero(valid)
                inv_c = np.linalg.pinv(ccovc[v_idx])
                quad = np.einsum("mi,mij,mj->m", cb[v_idx], inv_c, cb[v_idx])
                stat[v_idx] = np.maximum(quad, 0.0)
                pval[v_idx] = chi2.sf(stat[v_idx], df=q)
            stat_label = "wald_chi2"

        # Stabilize genes identically zero in the compared groups (when expressed elsewhere)
        all_zero_global = np.sum(dataset.counts, axis=0) == 0.0
        contrast_zero = detect_contrast_all_zero(dataset, design, contrast) & (~all_zero_global)
        if np.any(contrast_zero):
            lfc[contrast_zero] = 0.0
            stat[contrast_zero] = 0.0
            pval[contrast_zero] = 1.0

        if np.any(cooks_mask):
            pval[cooks_mask] = np.nan

        padj = bh_fdr_adjust(pval)
        return ContrastTestResult(
            contrast_name=contrast.name,
            test_method="wald",
            gene_names=dataset.gene_names,
            base_mean=normalization.base_mean.copy(),
            ave_log_cpm=normalization.ave_log_cpm.copy(),
            log2_fc=lfc,
            lfc_se=se,
            stat=stat,
            stat_name=stat_label,
            p_value=pval,
            padj=padj,
            cooks_outlier=cooks_mask,
            df_test=contrast.df_test,
            df_denom=df_denom_vec,
        )
