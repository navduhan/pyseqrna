#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
pydiffexp: Unified Negative Binomial and Quasi-Likelihood differential expression in Python.

Features:
    - Exposes high-level `DiffExpModel`, `fit_diffexp`, and `WORKFLOW_PRESETS` alongside
      interchangeable normalizers, dispersion estimators, GLM hypothesis testers, fold-change
      shrinkage priors, independent filtering, variance-stabilizing transforms, and citations.

Configuration:
    - Complete v1.0.0 top-level public API surface for RNA-seq differential expression workflows.

Dependencies:
    - numpy, scipy, pandas.

Classes / Functions / Exceptions:
    - DiffExpModel, fit_diffexp, available_presets, WORKFLOW_PRESETS
    - DiffExpDataset, filter_by_expr
    - DesignSpec, ContrastSpec, build_design_matrix, resolve_contrast, build_null_design
    - NormalizationResult, available_normalizations, create_normalizer, normalize_counts
    - DispersionResult, available_dispersions, create_dispersion_estimator, estimate_dispersions
    - ContrastTestResult, available_tests, create_tester, run_contrast_test
    - shrink_contrast_lfc, shrink_lfc_summary, adjust_pvalues, independent_filtering, vst, rlog, moderated_log_cpm
    - get_citations, format_bibtex, generate_methods_text

:Created: August 12, 2024
:Updated: November 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .__version__ import VERSION_INFO, __version__
from .citations import CitationEntry, format_bibtex, generate_methods_text, get_citations
from .dataset import DiffExpDataset, filter_by_expr
from .design import ContrastSpec, DesignSpec, build_design_matrix, build_null_design, resolve_contrast
from .dispersion import (
    BaseDispersionEstimator,
    DispersionResult,
    FixedBCVDispersionEstimator,
    MAPDispersionEstimator,
    ProfileAPLDispersionEstimator,
    QuasiLikelihoodDispersionEstimator,
    available_dispersions,
    create_dispersion_estimator,
    estimate_dispersions,
    squeeze_var,
)
from .exceptions import ConvergenceError, DataValidationError, DesignMatrixError, PyDiffExpError
from .glm import (
    NBGLMFit,
    cox_reid_apl,
    cox_reid_apl_derivative,
    fit_nb_glm,
    maximize_interpolated_grid,
    nb_loglik,
    nb_unit_deviance,
    optimize_apl_linesearch,
)
from .normalization import (
    BaseNormalizer,
    IterativeNormalizer,
    MedianRatioNormalizer,
    NormalizationResult,
    OffsetMatrixNormalizer,
    PosCountsNormalizer,
    TMMNormalizer,
    TMMWSPNormalizer,
    TotalCountNormalizer,
    UpperQuartileNormalizer,
    available_normalizations,
    compute_ave_log_cpm,
    compute_cpm,
    create_normalizer,
    normalize_counts,
)
from .pipeline import WORKFLOW_PRESETS, DiffExpModel, available_presets, fit_diffexp
from .postprocess import (
    adjust_pvalues,
    independent_filtering,
    moderated_log_cpm,
    rlog,
    shrink_contrast_lfc,
    shrink_lfc_summary,
    vst,
)
from .testing import (
    BaseHypothesisTester,
    ContrastTestResult,
    LRTTester,
    QLFTester,
    TreatTester,
    WaldTester,
    available_tests,
    bh_fdr_adjust,
    create_tester,
    run_contrast_test,
)

__author__ = "Naveen Duhan"

__all__ = [
    "__version__",
    "VERSION_INFO",
    "WORKFLOW_PRESETS",
    "available_presets",
    "DiffExpModel",
    "fit_diffexp",
    "PyDiffExpError",
    "DataValidationError",
    "DesignMatrixError",
    "ConvergenceError",
    "CitationEntry",
    "get_citations",
    "format_bibtex",
    "generate_methods_text",
    "DiffExpDataset",
    "filter_by_expr",
    "DesignSpec",
    "ContrastSpec",
    "build_design_matrix",
    "resolve_contrast",
    "build_null_design",
    "NormalizationResult",
    "BaseNormalizer",
    "MedianRatioNormalizer",
    "PosCountsNormalizer",
    "IterativeNormalizer",
    "TMMNormalizer",
    "TMMWSPNormalizer",
    "UpperQuartileNormalizer",
    "TotalCountNormalizer",
    "OffsetMatrixNormalizer",
    "available_normalizations",
    "create_normalizer",
    "normalize_counts",
    "compute_cpm",
    "compute_ave_log_cpm",
    "NBGLMFit",
    "fit_nb_glm",
    "nb_unit_deviance",
    "nb_loglik",
    "cox_reid_apl",
    "cox_reid_apl_derivative",
    "optimize_apl_linesearch",
    "maximize_interpolated_grid",
    "DispersionResult",
    "BaseDispersionEstimator",
    "MAPDispersionEstimator",
    "ProfileAPLDispersionEstimator",
    "QuasiLikelihoodDispersionEstimator",
    "FixedBCVDispersionEstimator",
    "squeeze_var",
    "available_dispersions",
    "create_dispersion_estimator",
    "estimate_dispersions",
    "ContrastTestResult",
    "BaseHypothesisTester",
    "WaldTester",
    "LRTTester",
    "QLFTester",
    "TreatTester",
    "available_tests",
    "bh_fdr_adjust",
    "create_tester",
    "run_contrast_test",
    "shrink_contrast_lfc",
    "shrink_lfc_summary",
    "adjust_pvalues",
    "independent_filtering",
    "vst",
    "rlog",
    "moderated_log_cpm",
]
