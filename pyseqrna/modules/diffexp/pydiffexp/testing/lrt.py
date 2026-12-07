#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Negative Binomial GLM Likelihood Ratio Tester (`lrt`) for pydiffexp.

Features:
    - Supports both exact contrast-specific 1-df / $q$-df Likelihood Ratio Tests via orthogonal
      null-space design projection ($X_0 = X N_c$) under arbitrary multi-factor designs
      (`~ batch + condition`) AND omnibus reduced-formula comparisons (`reduced_formula='~ batch'`).
    - Computes prior-count moderated GLM fold changes (`prior_count=0.125`) so zero-count
      groups produce clean, design-adjusted finite `log2FC` values instead of diverging.

Configuration:
    - Instantiated directly or via `create_tester('lrt', reduced_formula=None, prior_count=0.125)`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - LRTTester: Vectorized Negative Binomial GLM Likelihood Ratio Test implementation.

References:
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: September 29, 2025
:Updated: September 18, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.stats import chi2

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec, build_design_matrix, build_null_design
from ..dispersion.base import DispersionResult
from ..exceptions import DesignMatrixError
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


class LRTTester(BaseHypothesisTester):
    """Vectorized Negative Binomial GLM Likelihood Ratio Tester (`lrt`).

    Compares the unpenalized Negative Binomial log-likelihood of the full design $X$ against
    either the contrast-projected null subspace $X_0 = X N_c$ (testing $H_0: C^T \\beta = 0$)
    or an explicit `reduced_formula` design matrix (McCarthy, Chen & Smyth, 2012).

    Args:
        reduced_formula: Optional Wilkinson formula for omnibus nested model comparison (e.g., `'~ 1'`
            or `'~ batch'`). When `None`, constructs the exact null design for each `contrast`.
        prior_count: Average prior count used to compute moderated GLM `log2FC` values (default 0.125).
        cooks_cutoff: Whether to mask extreme Cook's distance outliers (default False for classic LRT).
    """

    method_name = "lrt"

    def __init__(
        self,
        reduced_formula: Optional[str] = None,
        prior_count: float = 0.125,
        cooks_cutoff: bool = False,
    ) -> None:
        """Initialize estimator configuration."""
        self.reduced_formula = reduced_formula
        self.prior_count = float(prior_count)
        self.cooks_cutoff = bool(cooks_cutoff)

    def test_contrast(
        self,
        dataset: DiffExpDataset,
        design: DesignSpec,
        normalization: NormalizationResult,
        dispersion: DispersionResult,
        contrast: ContrastSpec,
        full_fit: Optional[NBGLMFit] = None,
    ) -> ContrastTestResult:
        """Run vectorized Likelihood Ratio Test for `contrast` or `reduced_formula`.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled full DesignSpec.
            normalization: Unified NormalizationResult.
            dispersion: Fitted DispersionResult.
            contrast: Resolved ContrastSpec.
            full_fit: Optional pre-fitted unpenalized full NBGLMFit.

        Returns:
            Populated ContrastTestResult with `LR` statistic and $\\chi^2$ p-values.
        """
        tiny_lam = np.full(design.n_params, 1e-10, dtype=np.float64)
        fit_full = (
            full_fit
            if full_fit is not None
            else fit_nb_glm(
                counts=dataset.counts,
                design=design.matrix,
                log_offsets=normalization.log_offsets,
                dispersions=dispersion.dispersions,
                ridge_lambda=tiny_lam,
                min_mu=1e-4,
                compute_diagnostics=True,
            )
        )
        fit_full, eff_counts, cooks_mask = apply_cooks_outlier_policy(
            dataset=dataset,
            design=design,
            normalization=normalization,
            dispersion=dispersion,
            full_fit=fit_full,
            cooks_cutoff=self.cooks_cutoff,
        )

        if self.reduced_formula is not None:
            red_spec = build_design_matrix(dataset.sample_metadata, self.reduced_formula)
            if red_spec.n_params >= design.n_params:
                raise DesignMatrixError(
                    f"reduced_formula '{self.reduced_formula}' ({red_spec.n_params} params) must have strictly "
                    f"fewer parameters than full design '{design.formula}' ({design.n_params} params)"
                )
            x_null = red_spec.matrix
            df_test = design.n_params - red_spec.n_params
        else:
            x_null = build_null_design(design.matrix, contrast.vector)
            df_test = design.n_params - x_null.shape[1]

        null_lam = np.full(x_null.shape[1], 1e-10, dtype=np.float64)
        fit_null = fit_nb_glm(
            counts=eff_counts,
            design=x_null,
            log_offsets=normalization.log_offsets,
            dispersions=dispersion.dispersions,
            ridge_lambda=null_lam,
            min_mu=1e-4,
            compute_diagnostics=False,
        )

        # Compute prior-count moderated GLM fold changes for stable zero-group reporting
        if self.prior_count > 0.0:
            mod_fit = fit_nb_glm(
                counts=eff_counts,
                design=design.matrix,
                log_offsets=normalization.log_offsets,
                dispersions=dispersion.dispersions,
                prior_count=self.prior_count,
                min_mu=1e-4,
                compute_diagnostics=True,
            )
            lfc, se = extract_contrast_lfc_and_se(mod_fit, contrast)
        else:
            lfc, se = extract_contrast_lfc_and_se(fit_full, contrast)

        n_genes = dataset.n_genes
        lr = np.full(n_genes, np.nan, dtype=np.float64)
        pval = np.full(n_genes, np.nan, dtype=np.float64)

        valid = np.isfinite(fit_full.loglik) & np.isfinite(fit_null.loglik)
        lr[valid] = np.maximum(0.0, 2.0 * (fit_full.loglik[valid] - fit_null.loglik[valid]))
        pval[valid] = chi2.sf(lr[valid], df=max(1, df_test))

        all_zero_global = np.sum(dataset.counts, axis=0) == 0.0
        if self.reduced_formula is None:
            contrast_zero = detect_contrast_all_zero(dataset, design, contrast) & (~all_zero_global)
            if np.any(contrast_zero):
                lfc[contrast_zero] = 0.0
                lr[contrast_zero] = 0.0
                pval[contrast_zero] = 1.0

        if np.any(cooks_mask):
            pval[cooks_mask] = np.nan

        return ContrastTestResult(
            contrast_name=contrast.name,
            test_method="lrt",
            gene_names=dataset.gene_names,
            base_mean=normalization.base_mean.copy(),
            ave_log_cpm=normalization.ave_log_cpm.copy(),
            log2_fc=lfc,
            lfc_se=se,
            stat=lr,
            stat_name="LR",
            p_value=pval,
            padj=bh_fdr_adjust(pval),
            cooks_outlier=cooks_mask,
            df_test=max(1, df_test),
        )
