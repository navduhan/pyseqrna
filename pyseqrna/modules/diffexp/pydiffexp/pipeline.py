#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
High-level multi-contrast `DiffExpModel` orchestrator and statistical presets for pydiffexp.

Features:
    - Unifies all 7+1 normalizations, 6 dispersion estimators, 4 GLM hypothesis tests,
      2 fold-change shrinkage priors, CPM expression pre-filtering, and abundance-based
      independent filtering behind one composable `DiffExpModel` class and `fit_diffexp` helper.
    - Provides purely methodological workflow presets (`'median_map_wald'`, `'tmm_ql_ftest'`,
      `'tmm_tagwise_lrt'`, `'sparse_map_lrt'`, `'tmmwsp_ql_ftest'`) where every component can
      still be freely overridden.
    - Reuses the fitted full-model NB-GLM across multiple contrasts and exports both tidy
      per-contrast tables and combined wide multi-contrast matrices.

Configuration:
    - Primary user-facing modeling API of `pydiffexp`.

Dependencies:
    - numpy, scipy, pandas.

Classes / Functions / Exceptions:
    - WORKFLOW_PRESETS: Registry of named statistical configuration profiles.
    - available_presets: List supported statistical workflow preset identifiers.
    - DiffExpModel: Stateful composable differential expression estimator and contrast extractor.
    - fit_diffexp: One-call functional entry point returning a fitted `DiffExpModel`.

References:
    - Robinson, M. D., & Oshlack, A. (2010). Genome Biology, 11(3), R25.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Genome Biology, 15(12), 550.
    - Lun, A. T. L., Chen, Y., & Smyth, G. K. (2016). Methods in Molecular Biology, 1418, 391-416.
    - Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Bioinformatics, 35(12), 2084-2092.

:Created: March 10, 2026
:Updated: November 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from dataclasses import replace
from pathlib import Path
from typing import Any, Dict, List, Literal, Optional, Sequence, Union, overload

import numpy as np
import pandas as pd

from .citations import format_bibtex, generate_methods_text, get_citations
from .dataset import DiffExpDataset, filter_by_expr
from .design import ContrastSpec, DesignSpec, build_design_matrix, resolve_contrast
from .dispersion import DispersionResult, estimate_dispersions
from .exceptions import DataValidationError, PyDiffExpError
from .glm import NBGLMFit, fit_nb_glm
from .normalization import NormalizationResult, normalize_counts
from .postprocess import (
    adjust_pvalues,
    independent_filtering,
    moderated_log_cpm,
    rlog,
    shrink_contrast_lfc,
    vst,
)
from .testing import ContrastTestResult, run_contrast_test

__author__ = "Naveen Duhan"

WORKFLOW_PRESETS: Dict[str, Dict[str, Any]] = {
    "median_map_wald": {
        "normalization": "median_ratio",
        "dispersion": "map",
        "test": "wald",
        "lfc_shrink": None,
        "independent_filtering": True,
        "cooks_cutoff": True,
        "filter_expr": False,
    },
    "tmm_ql_ftest": {
        "normalization": "tmm",
        "dispersion": "ql",
        "test": "qlf",
        "lfc_shrink": None,
        "independent_filtering": False,
        "cooks_cutoff": False,
        "filter_expr": True,
    },
    "tmm_tagwise_lrt": {
        "normalization": "tmm",
        "dispersion": "tagwise",
        "test": "lrt",
        "lfc_shrink": None,
        "independent_filtering": False,
        "cooks_cutoff": False,
        "filter_expr": True,
    },
    "sparse_map_lrt": {
        "normalization": "poscounts",
        "dispersion": "map",
        "test": "lrt",
        "lfc_shrink": "cauchy",
        "independent_filtering": True,
        "cooks_cutoff": False,
        "filter_expr": False,
    },
    "tmmwsp_ql_ftest": {
        "normalization": "tmmwsp",
        "dispersion": "ql",
        "test": "qlf",
        "lfc_shrink": "cauchy",
        "independent_filtering": False,
        "cooks_cutoff": False,
        "filter_expr": False,
    },
}


def available_presets() -> List[str]:
    """Return ordered list of canonical statistical workflow preset names.

    Returns:
        List of preset identifier strings.
    """
    return list(WORKFLOW_PRESETS.keys())


class DiffExpModel:
    """Unified composable differential expression model with interchangeable components.

    Args:
        dataset: DiffExpDataset instance (or raw count DataFrame/path if `sample_metadata` is supplied).
        sample_metadata: Optional sample metadata DataFrame/path when `dataset` is a raw count matrix.
        design: Wilkinson design formula (default `'~ condition'`).
        reference_levels: Optional mapping of categorical column names to baseline reference levels.
        preset: Base statistical workflow preset (`'median_map_wald'`, `'tmm_ql_ftest'`,
            `'tmm_tagwise_lrt'`, `'sparse_map_lrt'`, or `'tmmwsp_ql_ftest'`). Any explicit keyword
            below overrides the preset default.
        normalization: Optional override for normalization method.
        abundance: Mean abundance summary covariate used for abundance-based independent
            filtering (`'base_mean'` or `'ave_log_cpm'`, default `'base_mean'`).
        dispersion: Optional override for dispersion method.
        test: Optional override for hypothesis test method.
        lfc_shrink: Optional override for fold-change shrinkage (`'cauchy'`, `'normal'`, or `None`).
        independent_filtering: Optional override for abundance-based independent filtering.
        cooks_cutoff: Optional override for Cook's outlier masking/replacement.
        filter_expr: Optional override for pre-fit CPM expression filtering (`filter_by_expr`).
        keep_filtered_genes_as_na: If True and `filter_expr=True`, preserve excluded low-count genes
            in exported tables with `NaN` statistics/p-values so output row order matches input genes.
        alpha: Default target FDR significance threshold (default 0.05).
        padj_method: Default multiple-testing adjustment (`'bh'`, `'by'`, `'bonferroni'`, `'storey_q'`).
        normalization_kwargs: Optional dict forwarded to normalizer.
        dispersion_kwargs: Optional dict forwarded to dispersion estimator.
        test_kwargs: Optional dict forwarded to hypothesis tester.
    """

    def __init__(
        self,
        dataset: Union[DiffExpDataset, pd.DataFrame, np.ndarray, str, Path],
        sample_metadata: Optional[Union[pd.DataFrame, str, Path]] = None,
        design: str = "~ condition",
        reference_levels: Optional[Dict[str, str]] = None,
        preset: str = "median_map_wald",
        normalization: Optional[str] = None,
        abundance: str = "base_mean",
        dispersion: Optional[str] = None,
        test: Optional[str] = None,
        lfc_shrink: Optional[str] = "_UNSET_",
        independent_filtering: Optional[bool] = None,
        cooks_cutoff: Optional[bool] = None,
        filter_expr: Optional[bool] = None,
        keep_filtered_genes_as_na: bool = True,
        alpha: float = 0.05,
        padj_method: str = "bh",
        normalization_kwargs: Optional[Dict[str, Any]] = None,
        dispersion_kwargs: Optional[Dict[str, Any]] = None,
        test_kwargs: Optional[Dict[str, Any]] = None,
    ) -> None:
        """Initialize estimator configuration."""
        if isinstance(dataset, DiffExpDataset):
            self.raw_dataset = dataset
        else:
            if sample_metadata is None:
                raise DataValidationError("sample_metadata must be provided when dataset is not already a DiffExpDataset")
            self.raw_dataset = DiffExpDataset(counts=dataset, sample_metadata=sample_metadata)

        p_key = str(preset).strip().lower()
        if p_key not in WORKFLOW_PRESETS:
            raise DataValidationError(f"Unknown preset '{preset}'. Available presets: {available_presets()}")
        base_cfg = WORKFLOW_PRESETS[p_key]

        ab_key = str(abundance or "base_mean").strip().lower()
        if ab_key not in {"base_mean", "ave_log_cpm"}:
            raise DataValidationError(f"Unknown abundance metric '{abundance}'. Expected 'base_mean' or 'ave_log_cpm'.")

        self.preset = p_key
        self.design_formula = design
        self.reference_levels = dict(reference_levels or {})
        self.normalization_method: str = normalization or base_cfg["normalization"]
        self.abundance_method: str = ab_key
        self.dispersion_method: str = dispersion or base_cfg["dispersion"]
        self.test_method: str = test or base_cfg["test"]
        self.lfc_shrink_method: Optional[str] = base_cfg["lfc_shrink"] if lfc_shrink == "_UNSET_" else lfc_shrink
        self.use_independent_filtering: bool = (
            base_cfg["independent_filtering"] if independent_filtering is None else bool(independent_filtering)
        )
        self.use_cooks_cutoff: bool = base_cfg["cooks_cutoff"] if cooks_cutoff is None else bool(cooks_cutoff)
        self.use_filter_expr: bool = base_cfg["filter_expr"] if filter_expr is None else bool(filter_expr)
        self.keep_filtered_genes_as_na = bool(keep_filtered_genes_as_na)
        self.alpha = float(alpha)
        self.padj_method = str(padj_method)
        self.normalization_kwargs = dict(normalization_kwargs or {})
        self.dispersion_kwargs = dict(dispersion_kwargs or {})
        self.test_kwargs = dict(test_kwargs or {})

        self.active_dataset_: Optional[DiffExpDataset] = None
        self.expressed_mask_: Optional[np.ndarray] = None
        self.design_spec_: Optional[DesignSpec] = None
        self.normalization_result_: Optional[NormalizationResult] = None
        self.dispersion_result_: Optional[DispersionResult] = None
        self.full_glm_fit_: Optional[NBGLMFit] = None
        self.fitted: bool = False

    def fit(self) -> "DiffExpModel":
        """Execute optional pre-filtering, design compilation, normalization, dispersion, and full GLM fit.

        Returns:
            Self for method chaining.
        """
        self.design_spec_ = build_design_matrix(
            self.raw_dataset.sample_metadata,
            formula=self.design_formula,
            reference_levels=self.reference_levels,
        )

        if self.use_filter_expr:
            primary_fac = next(iter(self.design_spec_.factor_levels.keys()), None)
            grp = (
                self.raw_dataset.sample_metadata[primary_fac].astype(str).tolist()
                if primary_fac and primary_fac in self.raw_dataset.sample_metadata.columns
                else None
            )
            mask = filter_by_expr(self.raw_dataset.counts, group=grp, lib_sizes=self.raw_dataset.library_sizes)
            if not np.any(mask):
                mask = np.sum(self.raw_dataset.counts, axis=0) > 0
            if not np.any(mask):
                mask = np.ones(self.raw_dataset.n_genes, dtype=bool)
            self.expressed_mask_ = mask
            self.active_dataset_ = self.raw_dataset.subset_genes(mask)
        else:
            self.expressed_mask_ = np.ones(self.raw_dataset.n_genes, dtype=bool)
            self.active_dataset_ = self.raw_dataset

        # Automatically fall back to fixed_bcv when unreplicated unless already set
        disp_method = self.dispersion_method
        if self.design_spec_.df_residual == 0 and disp_method != "fixed_bcv":
            disp_method = "fixed_bcv"
            self.dispersion_method = "fixed_bcv"
            if self.test_method == "qlf":
                self.test_method = "lrt"

        self.normalization_result_ = normalize_counts(
            self.active_dataset_,
            method=self.normalization_method,
            **self.normalization_kwargs,
        )
        self.dispersion_result_ = estimate_dispersions(
            self.active_dataset_,
            self.design_spec_,
            self.normalization_result_,
            method=disp_method,
            **self.dispersion_kwargs,
        )

        # Pre-compute shared full NB-GLM fit once across contrasts
        lam_val = 1e-6 if self.test_method in {"wald", "treat"} else 1e-10
        lam = np.full(self.design_spec_.n_params, lam_val, dtype=np.float64)
        min_mu_val = 0.5 if self.test_method in {"wald", "treat"} else 1e-4
        self.full_glm_fit_ = fit_nb_glm(
            counts=self.active_dataset_.counts,
            design=self.design_spec_.matrix,
            log_offsets=self.normalization_result_.log_offsets,
            dispersions=self.dispersion_result_.dispersions,
            ridge_lambda=lam,
            min_mu=min_mu_val,
            compute_diagnostics=True,
        )

        self.fitted = True
        return self

    def _check_fitted(self) -> None:
        """Verify that `fit()` has been called."""
        if not self.fitted or self.active_dataset_ is None or self.design_spec_ is None:
            raise PyDiffExpError("DiffExpModel must be fitted via .fit() before extracting results")

    def _expand_to_raw_genes(self, sub_res: ContrastTestResult) -> ContrastTestResult:
        """Expand a pre-filtered ContrastTestResult back to `raw_dataset.gene_names` with NaNs."""
        if (
            not self.use_filter_expr
            or not self.keep_filtered_genes_as_na
            or self.expressed_mask_ is None
            or int(np.sum(self.expressed_mask_)) == self.raw_dataset.n_genes
        ):
            return sub_res

        n_total = self.raw_dataset.n_genes
        idx = np.flatnonzero(self.expressed_mask_)
        assert self.normalization_result_ is not None

        def _pad_req(vec: np.ndarray, fill: float = np.nan) -> np.ndarray:
            """Pad a required subset float vector to full `n_total` length."""
            out = np.full(n_total, fill, dtype=np.float64)
            out[idx] = vec
            return out

        def _pad_opt(vec: Optional[np.ndarray], fill: float = np.nan) -> Optional[np.ndarray]:
            """Pad an optional subset float vector to full `n_total` length."""
            if vec is None:
                return None
            return _pad_req(vec, fill=fill)

        # Compute raw normalized baseMean/AveLogCPM for excluded low-count genes using fitted sample size factors
        raw_sf = self.normalization_result_.size_factors
        raw_norm = self.raw_dataset.counts / raw_sf[:, None]
        bmean_all = np.mean(raw_norm, axis=0)
        bmean_all[idx] = sub_res.base_mean

        ave_all = np.full(n_total, np.nan, dtype=np.float64)
        ave_all[idx] = sub_res.ave_log_cpm
        cooks_all = np.zeros(n_total, dtype=bool)
        cooks_all[idx] = sub_res.cooks_outlier

        return ContrastTestResult(
            contrast_name=sub_res.contrast_name,
            test_method=sub_res.test_method,
            gene_names=self.raw_dataset.gene_names,
            base_mean=bmean_all,
            ave_log_cpm=ave_all,
            log2_fc=_pad_req(sub_res.log2_fc, fill=0.0),
            lfc_se=_pad_req(sub_res.lfc_se),
            stat=_pad_req(sub_res.stat),
            stat_name=sub_res.stat_name,
            p_value=_pad_req(sub_res.p_value),
            padj=_pad_req(sub_res.padj),
            cooks_outlier=cooks_all,
            df_test=sub_res.df_test,
            df_denom=_pad_opt(sub_res.df_denom),
            shrunk_log2_fc=_pad_opt(sub_res.shrunk_log2_fc, fill=0.0),
            shrunk_lfc_se=_pad_opt(sub_res.shrunk_lfc_se),
            s_value=_pad_opt(sub_res.s_value),
        )

    def default_contrasts(self) -> List[str]:
        """Generate default pairwise comparisons from the primary categorical design factor.

        Returns:
            List of `'Level-Reference'` contrast strings (or non-intercept column names).
        """
        self._check_fitted()
        assert self.design_spec_ is not None
        if self.design_spec_.factor_levels:
            primary_fac = list(self.design_spec_.factor_levels.keys())[-1]
            levels = self.design_spec_.factor_levels[primary_fac]
            ref = levels[0]
            return [f"{lv}-{ref}" for lv in levels[1:]]
        return [c for c in self.design_spec_.column_names if c != "Intercept"] or self.design_spec_.column_names

    def results(
        self,
        contrast: Optional[Union[ContrastSpec, str, Sequence[Union[str, float]], np.ndarray]] = None,
        test: Optional[str] = None,
        lfc_shrink: Optional[str] = "_MODEL_DEFAULT_",
        independent_filtering_override: Optional[bool] = None,
        alpha: Optional[float] = None,
        padj_method: Optional[str] = None,
        **extra_test_kwargs: Any,
    ) -> ContrastTestResult:
        """Extract hypothesis-test and optional shrunk fold-change results for one contrast.

        Args:
            contrast: Contrast specification (defaults to first contrast from `default_contrasts()`).
            test: Optional per-call override of `self.test_method`.
            lfc_shrink: Optional per-call override of `self.lfc_shrink_method` (`'cauchy'`, `'normal'`, or `None`).
            independent_filtering_override: Optional per-call override of `self.use_independent_filtering`.
            alpha: Target significance threshold for independent filtering.
            padj_method: Multiple-testing correction method.
            **extra_test_kwargs: Forwarded to the selected tester (e.g., `lfc_threshold=1.0`, `reduced_formula='~ 1'`).

        Returns:
            Populated ContrastTestResult.
        """
        self._check_fitted()
        assert self.active_dataset_ is not None
        assert self.design_spec_ is not None
        assert self.normalization_result_ is not None
        assert self.dispersion_result_ is not None

        target_contrast = contrast if contrast is not None else self.default_contrasts()[0]
        cspec = (
            target_contrast
            if isinstance(target_contrast, ContrastSpec)
            else resolve_contrast(self.design_spec_, target_contrast)
        )

        chosen_test = (test or self.test_method).lower()
        merged_kwargs = dict(self.test_kwargs)
        if chosen_test in {"wald", "lrt", "treat"} and "cooks_cutoff" not in merged_kwargs:
            merged_kwargs["cooks_cutoff"] = self.use_cooks_cutoff
        merged_kwargs.update(extra_test_kwargs)

        reuse_fit = (
            self.full_glm_fit_ is not None
            and self.full_glm_fit_.beta is not None
            and chosen_test == self.test_method
            and not extra_test_kwargs
        )
        # Pass a shallow copy of full_glm_fit_ arrays when Cooks replacement might mutate in place
        cached_fit: Optional[NBGLMFit] = None
        if reuse_fit and self.full_glm_fit_ is not None:
            cached_fit = NBGLMFit(
                beta=self.full_glm_fit_.beta.copy(),
                se=self.full_glm_fit_.se.copy(),
                covariance=self.full_glm_fit_.covariance.copy(),
                mu=self.full_glm_fit_.mu.copy(),
                deviance=self.full_glm_fit_.deviance.copy(),
                loglik=self.full_glm_fit_.loglik.copy(),
                hat_diagonals=self.full_glm_fit_.hat_diagonals.copy(),
                cooks_distance=self.full_glm_fit_.cooks_distance.copy(),
                n_iter=self.full_glm_fit_.n_iter.copy(),
                converged=self.full_glm_fit_.converged.copy(),
            )

        res = run_contrast_test(
            dataset=self.active_dataset_,
            design=self.design_spec_,
            normalization=self.normalization_result_,
            dispersion=self.dispersion_result_,
            contrast=cspec,
            method=chosen_test,
            full_fit=cached_fit,
            **merged_kwargs,
        )

        # Multiple testing & optional abundance independent filtering
        use_if = (
            self.use_independent_filtering if independent_filtering_override is None else bool(independent_filtering_override)
        )
        target_alpha = self.alpha if alpha is None else float(alpha)
        p_method = self.padj_method if padj_method is None else str(padj_method)

        if use_if:
            filter_stat = res.ave_log_cpm if self.abundance_method == "ave_log_cpm" else res.base_mean
            padj_vec, _, _ = independent_filtering(
                res.p_value,
                filter_stat,
                alpha=target_alpha,
                method=p_method,
            )
        else:
            padj_vec = adjust_pvalues(res.p_value, method=p_method)
        res = replace(res, padj=padj_vec)

        shrink_choice = self.lfc_shrink_method if lfc_shrink == "_MODEL_DEFAULT_" else lfc_shrink
        if shrink_choice and str(shrink_choice).lower() != "none" and not cspec.is_multi_df:
            res = shrink_contrast_lfc(
                result=res,
                dataset=self.active_dataset_,
                design=self.design_spec_,
                normalization=self.normalization_result_,
                dispersion=self.dispersion_result_,
                contrast=cspec,
                method=str(shrink_choice),
            )

        return self._expand_to_raw_genes(res)

    def results_dataframe(
        self,
        contrast: Optional[Union[ContrastSpec, str, Sequence[Union[str, float]], np.ndarray]] = None,
        use_shrunk_lfc: bool = True,
        legacy_columns: bool = False,
        **kwargs: Any,
    ) -> pd.DataFrame:
        """Extract contrast results directly as a tidy pandas DataFrame.

        Args:
            contrast: Contrast specification.
            use_shrunk_lfc: Whether to place `shrunk_log2_fc` in the primary fold-change column.
            legacy_columns: If True, use `logFC` and `FDR` column headers for pipeline compatibility.
            **kwargs: Additional keyword arguments forwarded to `results()`.

        Returns:
            Results DataFrame with one row per gene.
        """
        return self.results(contrast=contrast, **kwargs).to_dataframe(
            use_shrunk_lfc=use_shrunk_lfc,
            legacy_columns=legacy_columns,
        )

    def all_contrasts_dataframe(
        self,
        contrasts: Optional[Sequence[Union[str, ContrastSpec]]] = None,
        use_shrunk_lfc: bool = True,
        legacy_columns: bool = False,
        **kwargs: Any,
    ) -> pd.DataFrame:
        """Compute multiple contrasts and join them into a single wide multi-comparison DataFrame.

        Args:
            contrasts: Sequence of contrast labels (defaults to `default_contrasts()`).
            use_shrunk_lfc: Whether to expose shrunk LFCs in the primary fold-change columns.
            legacy_columns: If True, format columns as `baseMean(A-B)`, `logFC(A-B)`, `FDR(A-B)`.
            **kwargs: Forwarded to `results()`.

        Returns:
            Wide DataFrame indexed by `'Gene'` column with comparison-suffixed metric columns.
        """
        self._check_fitted()
        contrast_list = list(contrasts) if contrasts is not None else self.default_contrasts()
        frames: List[pd.DataFrame] = [pd.DataFrame({"Gene": self.raw_dataset.gene_names})]

        for item in contrast_list:
            res = self.results(contrast=item, **kwargs)
            df = res.to_dataframe(use_shrunk_lfc=use_shrunk_lfc, legacy_columns=legacy_columns)
            metric_cols = [str(c) for c in df.columns if str(c) != "Gene"]
            sub_df = pd.DataFrame(df.loc[:, metric_cols]).copy()
            sub_df.columns = [f"{c}({res.contrast_name})" for c in metric_cols]
            frames.append(sub_df)

        return pd.concat(frames, axis=1)

    @overload
    def vst(self, blind: bool = ..., as_dataframe: Literal[True] = ...) -> pd.DataFrame: ...

    @overload
    def vst(self, blind: bool = ..., *, as_dataframe: Literal[False]) -> np.ndarray: ...

    @overload
    def vst(self, blind: bool, as_dataframe: Literal[False]) -> np.ndarray: ...

    @overload
    def vst(self, blind: bool = ..., as_dataframe: bool = ...) -> pd.DataFrame | np.ndarray: ...

    def vst(self, blind: bool = True, as_dataframe: bool = True) -> pd.DataFrame | np.ndarray:
        """Compute variance-stabilized log2 expression values on the raw dataset.

        Args:
            blind: Whether to estimate an unsupervised (`~ 1`) dispersion trend.
            as_dataframe: If True, return `(genes x samples)` DataFrame.

        Returns:
            Variance-stabilized expression matrix.
        """
        norm = self.normalization_result_ if (self.fitted and not self.use_filter_expr) else None
        disp = self.dispersion_result_ if (self.fitted and not self.use_filter_expr) else None
        return vst(self.raw_dataset, normalization=norm, dispersion=disp, blind=blind, as_dataframe=as_dataframe)

    @overload
    def rlog(self, blind: bool = ..., as_dataframe: Literal[True] = ...) -> pd.DataFrame: ...

    @overload
    def rlog(self, blind: bool = ..., *, as_dataframe: Literal[False]) -> np.ndarray: ...

    @overload
    def rlog(self, blind: bool, as_dataframe: Literal[False]) -> np.ndarray: ...

    @overload
    def rlog(self, blind: bool = ..., as_dataframe: bool = ...) -> pd.DataFrame | np.ndarray: ...

    def rlog(self, blind: bool = True, as_dataframe: bool = True) -> pd.DataFrame | np.ndarray:
        """Compute Empirical Bayes regularized log2 expression values on the raw dataset.

        Args:
            blind: Whether to estimate dispersions blind to experimental design.
            as_dataframe: If True, return `(genes x samples)` DataFrame.

        Returns:
            Regularized log2 expression matrix.
        """
        norm = self.normalization_result_ if (self.fitted and not self.use_filter_expr) else None
        disp = self.dispersion_result_ if (self.fitted and not self.use_filter_expr) else None
        return rlog(self.raw_dataset, normalization=norm, dispersion=disp, blind=blind, as_dataframe=as_dataframe)

    @overload
    def log_cpm(self, prior_count: float = ..., as_dataframe: Literal[True] = ...) -> pd.DataFrame: ...

    @overload
    def log_cpm(self, prior_count: float = ..., *, as_dataframe: Literal[False]) -> np.ndarray: ...

    @overload
    def log_cpm(self, prior_count: float, as_dataframe: Literal[False]) -> np.ndarray: ...

    @overload
    def log_cpm(self, prior_count: float = ..., as_dataframe: bool = ...) -> pd.DataFrame | np.ndarray: ...

    def log_cpm(self, prior_count: float = 2.0, as_dataframe: bool = True) -> pd.DataFrame | np.ndarray:
        """Compute library-scaled moderated log2-CPM values on the raw dataset.

        Args:
            prior_count: Average prior count added proportionally to library sizes.
            as_dataframe: If True, return `(genes x samples)` DataFrame.

        Returns:
            Moderated log2-CPM matrix.
        """
        norm = self.normalization_result_ if (self.fitted and not self.use_filter_expr) else None
        return moderated_log_cpm(
            self.raw_dataset,
            normalization=norm,
            norm_method=self.normalization_method,
            prior_count=prior_count,
            as_dataframe=as_dataframe,
        )

    def methods_text(self) -> str:
        """Return a publication-ready statistical Methods paragraph describing this model's settings.

        Returns:
            Formatted prose string with inline foundational citations.
        """
        return generate_methods_text(
            normalization=self.normalization_method,
            dispersion=self.dispersion_method,
            test=self.test_method,
            lfc_shrink=self.lfc_shrink_method,
            independent_filtering=self.use_independent_filtering,
            filter_expr=self.use_filter_expr,
        )

    def bibtex(self) -> str:
        """Return BibTeX records for all statistical estimators active in this model.

        Returns:
            Multi-record BibTeX string.
        """
        entries = get_citations(
            normalization=self.normalization_method,
            dispersion=self.dispersion_method,
            test=self.test_method,
            lfc_shrink=self.lfc_shrink_method,
        )
        return format_bibtex(entries)


def fit_diffexp(
    counts: Union[DiffExpDataset, pd.DataFrame, np.ndarray, str, Path],
    sample_metadata: Optional[Union[pd.DataFrame, str, Path]] = None,
    design: str = "~ condition",
    preset: str = "median_map_wald",
    **kwargs: Any,
) -> DiffExpModel:
    """Construct and fit a `DiffExpModel` in a single functional call.

    Args:
        counts: DiffExpDataset or count matrix / file path.
        sample_metadata: Sample covariate DataFrame or path (when `counts` is not a DiffExpDataset).
        design: Wilkinson design formula.
        preset: Base statistical preset name.
        **kwargs: Optional component overrides (`normalization`, `dispersion`, `test`, `lfc_shrink`, etc.).

    Returns:
        Fitted DiffExpModel instance.
    """
    return DiffExpModel(
        dataset=counts,
        sample_metadata=sample_metadata,
        design=design,
        preset=preset,
        **kwargs,
    ).fit()
