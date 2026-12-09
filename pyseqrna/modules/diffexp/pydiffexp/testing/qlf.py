#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Quasi-Likelihood F-Tester (`qlf`) for pydiffexp.

Features:
    - Evaluates exact Quasi-Likelihood $F$-tests comparing residual Negative Binomial deviances
      of the full design $X$ and null design $X_0$, scaled by Empirical Bayes squeezed posterior
      quasi-dispersions $\\tilde{s}_j^2$ against $F(q, d_0 + \\text{df}_{\\text{resid}})$.
    - Automatically computes Smyth (2004) `squeeze_var` posterior quasi-dispersions on the fly
      if paired with a non-QL dispersion estimator (`map`, `tagwise`, `trended`, `common`),
      preserving 100% interchangeability across all dispersion strategies.

Configuration:
    - Instantiated directly or via `create_tester('qlf', reduced_formula=None, prior_count=0.125)`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - QLFTester: Vectorized Quasi-Likelihood F-test implementation.

References:
    - Smyth, G. K. (2004). Linear models and empirical bayes methods for assessing differential
      expression in microarray experiments. Statistical Applications in Genetics and Molecular
      Biology, 3(1), Article 3.
    - Lun, A. T. L., Chen, Y., & Smyth, G. K. (2016). It's DE-licious: A recipe for differential
      expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR.
      Methods in Molecular Biology, 1418, 391-416.
    - Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K. (2025). edgeR v4:
      powerful differential analysis of sequencing data with expanded functionality and
      improved support for small counts and larger datasets. Nucleic Acids Research, 53(2), gkaf018.

:Created: October 20, 2025
:Updated: October 16, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

from __future__ import annotations

from typing import Optional

import numpy as np
from scipy.stats import f as f_dist

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec, build_design_matrix, build_null_design
from ..dispersion.base import DispersionResult
from ..dispersion.quasi_likelihood import squeeze_var
from ..exceptions import DesignMatrixError
from ..glm import NBGLMFit, fit_nb_glm
from ..normalization.base import NormalizationResult
from .base import (
    BaseHypothesisTester,
    ContrastTestResult,
    bh_fdr_adjust,
    detect_contrast_all_zero,
    extract_contrast_lfc_and_se,
)

__author__ = "Naveen Duhan"


class QLFTester(BaseHypothesisTester):
    """Vectorized Quasi-Likelihood F-Tester (`qlf`).

    Computes $F_j = \\frac{(D_{\\text{null}, j} - D_{\\text{full}, j}) / q}{\\tilde{s}_j^2}$ and evaluates
    upper-tail p-values under $F(q, d_0 + \\text{df}_{\\text{resid}})$, accounting for gene-specific
    dispersion uncertainty (Lun, Chen & Smyth, 2016; Chen et al., 2025).

    Args:
        reduced_formula: Optional nested Wilkinson formula for multi-df omnibus F-tests.
        prior_count: Average prior count for moderated GLM `log2FC` reporting (default 0.125).
    """

    method_name = "qlf"

    def __init__(
        self,
        reduced_formula: Optional[str] = None,
        prior_count: float = 0.125,
    ) -> None:
        """Initialize estimator configuration."""
        self.reduced_formula = reduced_formula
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
        """Run vectorized Quasi-Likelihood F-test across all genes.

        Args:
            dataset: Validated DiffExpDataset.
            design: Compiled full DesignSpec (`df_residual >= 1`).
            normalization: Unified NormalizationResult.
            dispersion: Fitted DispersionResult.
            contrast: Resolved ContrastSpec.
            full_fit: Optional pre-fitted unpenalized full NBGLMFit.

        Returns:
            Populated ContrastTestResult with `F` statistic and F-distribution p-values.
        """
        if design.df_residual < 1:
            raise DesignMatrixError("Quasi-likelihood F-test ('qlf') requires biological replicates (df_residual >= 1)")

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

        # Obtain or dynamically compute squeezed quasi-dispersions for universal interchangeability
        n_genes = dataset.n_genes
        if dispersion.ql_s2_post is not None and dispersion.ql_df_prior is not None:
            s2_post = dispersion.ql_s2_post
            df_prior = float(dispersion.ql_df_prior)
            df_res_vec = (
                np.asarray(dispersion.ql_df_residual_vec, dtype=np.float64)
                if dispersion.ql_df_residual_vec is not None and len(dispersion.ql_df_residual_vec) == n_genes
                else np.full(n_genes, float(design.df_residual), dtype=np.float64)
            )
        else:
            s2_post = np.full(n_genes, np.nan, dtype=np.float64)
            df_res_vec = np.full(n_genes, float(design.df_residual), dtype=np.float64)
            v_mask = np.isfinite(fit_full.deviance)
            v_idx = np.flatnonzero(v_mask)
            if v_idx.size > 0:
                zerofit = (fit_full.mu[:, v_idx] <= 2e-4) & (dataset.counts[:, v_idx] < 1e-4)
                df_eff = np.full(v_idx.size, float(design.df_residual), dtype=np.float64)
                if np.any(zerofit):
                    for lg in np.flatnonzero(np.any(zerofit, axis=0)):
                        alive = ~zerofit[:, lg]
                        n_alive = int(np.sum(alive))
                        df_eff[lg] = (
                            0.0
                            if n_alive == 0
                            else float(max(0, n_alive - int(np.linalg.matrix_rank(design.matrix[alive, :]))))
                        )
                s2_raw = np.where(df_eff > 0.0, fit_full.deviance[v_idx] / np.maximum(df_eff, 1.0), 0.0)
                s2_sq, _, df_prior = squeeze_var(s2_raw, df_eff, covariate=normalization.ave_log_cpm[v_idx])
                s2_post[v_idx] = s2_sq
                df_res_vec[v_idx] = df_eff
            else:
                df_prior = 0.0

        if self.reduced_formula is not None:
            red_spec = build_design_matrix(dataset.sample_metadata, self.reduced_formula)
            if red_spec.n_params >= design.n_params:
                raise DesignMatrixError(
                    f"reduced_formula '{self.reduced_formula}' must have fewer columns than '{design.formula}'"
                )
            x_null = red_spec.matrix
            df_test = design.n_params - red_spec.n_params
        else:
            x_null = build_null_design(design.matrix, contrast.vector)
            df_test = design.n_params - x_null.shape[1]

        null_lam = np.full(x_null.shape[1], 1e-10, dtype=np.float64)
        fit_null = fit_nb_glm(
            counts=dataset.counts,
            design=x_null,
            log_offsets=normalization.log_offsets,
            dispersions=dispersion.dispersions,
            ridge_lambda=null_lam,
            min_mu=1e-4,
            compute_diagnostics=False,
        )

        if self.prior_count > 0.0:
            mod_fit = fit_nb_glm(
                counts=dataset.counts,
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

        se = se * np.sqrt(np.where(np.isfinite(s2_post), np.maximum(s2_post, 1e-8), 1.0))

        df_total_vec = np.maximum(df_res_vec + df_prior, 1e-6)
        f_stat = np.full(n_genes, np.nan, dtype=np.float64)
        pval = np.full(n_genes, np.nan, dtype=np.float64)

        valid = np.isfinite(fit_full.deviance) & np.isfinite(fit_null.deviance) & np.isfinite(s2_post) & (s2_post > 0)
        lr_dev = np.maximum(0.0, fit_null.deviance[valid] - fit_full.deviance[valid])
        f_stat[valid] = (lr_dev / float(max(1, df_test))) / s2_post[valid]
        pval[valid] = f_dist.sf(f_stat[valid], dfn=max(1, df_test), dfd=df_total_vec[valid])

        all_zero_global = np.sum(dataset.counts, axis=0) == 0.0
        if self.reduced_formula is None:
            contrast_zero = detect_contrast_all_zero(dataset, design, contrast) & (~all_zero_global)
            if np.any(contrast_zero):
                lfc[contrast_zero] = 0.0
                f_stat[contrast_zero] = 0.0
                pval[contrast_zero] = 1.0

        return ContrastTestResult(
            contrast_name=contrast.name,
            test_method="qlf",
            gene_names=dataset.gene_names,
            base_mean=normalization.base_mean.copy(),
            ave_log_cpm=normalization.ave_log_cpm.copy(),
            log2_fc=lfc,
            lfc_se=se,
            stat=f_stat,
            stat_name="F",
            p_value=pval,
            padj=bh_fdr_adjust(pval),
            cooks_outlier=np.zeros(n_genes, dtype=bool),
            df_test=max(1, df_test),
            df_denom=df_total_vec,
        )
