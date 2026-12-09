#!/usr/bin/env python3
# -*- coding: utf-8 -*-
r"""
Composite Fold-Change Threshold Hypothesis Tester (``treat``) for ``pydiffexp``.

Features:
    - Formally tests the composite biological null hypothesis
      :math:`H_0: |\log_2 \text{FC}_j| \le \tau` against
      :math:`H_1: |\log_2 \text{FC}_j| > \tau` (``lfc_threshold > 0``), providing calibrated FDR
      control for minimum-effect-size discovery instead of ad-hoc post-filtering.
    - Automatically uses a Student-:math:`t` reference distribution with Empirical Bayes total
      degrees of freedom :math:`d_0 + \text{df}_{\text{resid}}` when paired with ``'ql'``
      dispersions, or an asymptotic Normal reference distribution otherwise.

Configuration:
    - Instantiated via ``create_tester('treat', lfc_threshold=0.585, cooks_cutoff=True)``.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - TreatTester: Composite interval-null fold-change threshold tester.

References:
    - McCarthy, D. J., & Smyth, G. K. (2009). Testing significance relative to a fold-change
      threshold is a TREAT. Bioinformatics, 25(6), 765-771.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: November 11, 2025
:Updated: October 9, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.stats import norm, t as t_dist

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec
from ..dispersion.base import DispersionResult
from ..exceptions import DataValidationError, DesignMatrixError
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


class TreatTester(BaseHypothesisTester):
    r"""Composite thresholded fold-change tester (``treat``, :math:`H_0: |\log_2 \text{FC}| \le \tau`).

    Evaluates exact two-point boundary tail probabilities

    .. math::

        p_j = S\!\left(\frac{|\hat{\delta}_j| - \tau}{\text{SE}_j}\right)
            + S\!\left(\frac{|\hat{\delta}_j| + \tau}{\text{SE}_j}\right)

    where :math:`S` is the survival function of :math:`t_{d_0 + d}` (under ``'ql'``) or
    :math:`\mathcal{N}(0, 1)` (McCarthy & Smyth, 2009).

    Args:
        lfc_threshold: Non-negative log2 fold-change threshold :math:`\tau`
            (default :math:`\log_2(1.5) \approx 0.585`).
        cooks_cutoff: Whether to apply Cook's distance outlier protection (default True).
        prior_count: Optional prior count for fold-change stabilization (default 0.0).
    """

    method_name = "treat"

    def __init__(
        self,
        lfc_threshold: float = float(np.log2(1.5)),
        cooks_cutoff: bool = True,
        prior_count: float = 0.0,
    ) -> None:
        """Initialize estimator configuration."""
        if lfc_threshold < 0 or not np.isfinite(lfc_threshold):
            raise DataValidationError("lfc_threshold must be a non-negative finite float")
        self.lfc_threshold = float(lfc_threshold)
        self.cooks_cutoff = bool(cooks_cutoff)
        self.prior_count = float(prior_count)

    def test_contrast(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
        dispersion: DispersionResult,
        contrast: ContrastSpec,
        full_fit: Optional[NBGLMFit] = None,
    ) -> ContrastTestResult:
        """Run composite thresholded fold-change hypothesis test for a 1-df contrast.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled DesignSpec.
            normalization: Unified NormalizationResult.
            dispersion: Fitted DispersionResult.
            contrast: Resolved 1-df ContrastSpec.
            full_fit: Optional pre-fitted full NBGLMFit.

        Returns:
            Populated ContrastTestResult.

        Raises:
            DesignMatrixError: If `contrast` is multi-df (`df_test > 1`).
        """
        if contrast.is_multi_df:
            raise DesignMatrixError("Thresholded 'treat' test requires a 1-df contrast vector")

        fit = (
            full_fit
            if (full_fit is not None and self.prior_count == 0.0)
            else fit_nb_glm(
                counts=dataset.counts,
                design=design.matrix,
                log_offsets=normalization.log_offsets,
                dispersions=dispersion.dispersions,
                prior_count=self.prior_count,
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
        if dispersion.ql_s2_post is not None and dispersion.ql_df_prior is not None and design.df_residual >= 1:
            use_ql_t = True
            ql_s2_arr = dispersion.ql_s2_post
            ql_df_p = float(dispersion.ql_df_prior)
            s2_scale = np.sqrt(np.where(np.isfinite(ql_s2_arr), np.maximum(ql_s2_arr, 1e-8), 1.0))
            se = se * s2_scale
            df_res_arr = (
                np.asarray(dispersion.ql_df_residual_vec, dtype=np.float64)
                if dispersion.ql_df_residual_vec is not None and len(dispersion.ql_df_residual_vec) == dataset.n_genes
                else np.full(dataset.n_genes, float(design.df_residual), dtype=np.float64)
            )
            df_denom: Optional[np.ndarray] = np.maximum(df_res_arr + ql_df_p, 1e-6)
        else:
            use_ql_t = False
            df_denom = None

        n_genes = dataset.n_genes
        stat = np.full(n_genes, np.nan, dtype=np.float64)
        pval = np.full(n_genes, np.nan, dtype=np.float64)

        valid = np.isfinite(lfc) & np.isfinite(se) & (se > 1e-12)
        abs_lfc = np.abs(lfc[valid])
        se_v = se[valid]
        tau = self.lfc_threshold

        t_minus = (abs_lfc - tau) / se_v
        t_plus = (abs_lfc + tau) / se_v
        # Signed shifted statistic preserving fold-change direction
        stat[valid] = np.sign(lfc[valid]) * np.maximum(0.0, t_minus)

        if tau == 0.0:
            if use_ql_t and df_denom is not None:
                pval[valid] = 2.0 * t_dist.sf(abs_lfc / se_v, df=df_denom[valid])
            else:
                pval[valid] = 2.0 * norm.sf(abs_lfc / se_v)
        else:
            if use_ql_t and df_denom is not None:
                p_raw = t_dist.sf(t_minus, df=df_denom[valid]) + t_dist.sf(t_plus, df=df_denom[valid])
            else:
                p_raw = norm.sf(t_minus) + norm.sf(t_plus)
            pval[valid] = np.clip(p_raw, 0.0, 1.0)

        all_zero_global = np.sum(dataset.counts, axis=0) == 0.0
        contrast_zero = detect_contrast_all_zero(dataset, design, contrast) & (~all_zero_global)
        if np.any(contrast_zero):
            lfc[contrast_zero] = 0.0
            stat[contrast_zero] = 0.0
            pval[contrast_zero] = 1.0

        if np.any(cooks_mask):
            pval[cooks_mask] = np.nan

        return ContrastTestResult(
            contrast_name=contrast.name,
            test_method="treat",
            gene_names=dataset.gene_names,
            base_mean=normalization.base_mean.copy(),
            ave_log_cpm=normalization.ave_log_cpm.copy(),
            log2_fc=lfc,
            lfc_se=se,
            stat=stat,
            stat_name="t_treat" if use_ql_t else "z_treat",
            p_value=pval,
            padj=bh_fdr_adjust(pval),
            cooks_outlier=cooks_mask,
            df_test=1,
            df_denom=df_denom,
        )
