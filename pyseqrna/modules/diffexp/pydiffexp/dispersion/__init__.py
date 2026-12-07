#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Dispersion estimation registry and factory API for pydiffexp.

Features:
    - Exposes all 6 canonical dispersion estimators (`'map'`, `'tagwise'`, `'trended'`,
      `'common'`, `'ql'`, and `'fixed_bcv'`) through a unified `create_dispersion_estimator`
      factory and `estimate_dispersions` convenience helper.

Configuration:
    - Consumes `DiffExpDataset`, `DesignSpec`, and `NormalizationResult` from any normalizer.

Dependencies:
    - numpy, scipy, pandas.

Classes / Functions / Exceptions:
    - DispersionResult, BaseDispersionEstimator, fit_parametric_trend, fit_local_lowess_trend
    - MAPDispersionEstimator, ProfileAPLDispersionEstimator
    - QuasiLikelihoodDispersionEstimator, FixedBCVDispersionEstimator, squeeze_var
    - available_dispersions, create_dispersion_estimator, estimate_dispersions

:Created: March 4, 2025
:Updated: October 6, 2026
:Author: Naveen Duhan
:Version: 0.4.0
"""

from __future__ import annotations

from typing import Any, List

from ..dataset import DiffExpDataset
from ..design import DesignSpec
from ..exceptions import DataValidationError
from ..normalization.base import NormalizationResult
from .base import (
    BaseDispersionEstimator,
    DispersionResult,
    fit_local_lowess_trend,
    fit_parametric_trend,
)
from .map_eb import MAPDispersionEstimator
from .profile_apl import ProfileAPLDispersionEstimator
from .quasi_likelihood import (
    FixedBCVDispersionEstimator,
    QuasiLikelihoodDispersionEstimator,
    squeeze_var,
)

__author__ = "Naveen Duhan"

_CANONICAL_DISPERSIONS: tuple[str, ...] = (
    "map",
    "tagwise",
    "trended",
    "common",
    "ql",
    "fixed_bcv",
)


def available_dispersions() -> List[str]:
    """Return canonical list of supported dispersion estimation method identifiers.

    Returns:
        Ordered list of canonical dispersion method names.
    """
    return list(_CANONICAL_DISPERSIONS)


def create_dispersion_estimator(method: str = "map", **kwargs: Any) -> BaseDispersionEstimator:
    """Instantiate a concrete dispersion estimator by canonical name or alias.

    Args:
        method: Dispersion method identifier (`'map'`, `'tagwise'`, `'trended'`, `'common'`,
            `'ql'`, or `'fixed_bcv'`).
        **kwargs: Estimator-specific keyword arguments.

    Returns:
        Configured BaseDispersionEstimator instance.

    Raises:
        DataValidationError: If `method` is unknown.
    """
    key = str(method).strip().lower()
    if key in {"map", "empirical_bayes_map", "parametric", "local", "mean"}:
        if key in {"parametric", "local", "mean"} and "trend_type" not in kwargs:
            kwargs["trend_type"] = key
        return MAPDispersionEstimator(**kwargs)
    if key in {"common", "trended", "tagwise"}:
        return ProfileAPLDispersionEstimator(mode=key, **kwargs)
    if key in {"ql", "quasi_likelihood"}:
        return QuasiLikelihoodDispersionEstimator(**kwargs)
    if key in {"fixed_bcv", "bcv"}:
        return FixedBCVDispersionEstimator(**kwargs)
    raise DataValidationError(
        f"Unknown dispersion method '{method}'. Available methods: {list(_CANONICAL_DISPERSIONS)}"
    )


def estimate_dispersions(
    dataset: DiffExpDataset,
    design: DesignSpec,
    normalization: NormalizationResult,
    method: str = "map",
    **kwargs: Any,
) -> DispersionResult:
    """Estimate gene dispersions on `dataset` in a single functional call.

    Args:
        dataset: Validated DiffExpDataset.
        design: Compiled DesignSpec.
        normalization: Unified NormalizationResult.
        method: Dispersion method identifier.
        **kwargs: Estimator-specific keyword arguments.

    Returns:
        Populated DispersionResult.
    """
    return create_dispersion_estimator(method=method, **kwargs).fit(dataset, design, normalization)


__all__ = [
    "DispersionResult",
    "BaseDispersionEstimator",
    "fit_parametric_trend",
    "fit_local_lowess_trend",
    "MAPDispersionEstimator",
    "ProfileAPLDispersionEstimator",
    "QuasiLikelihoodDispersionEstimator",
    "FixedBCVDispersionEstimator",
    "squeeze_var",
    "available_dispersions",
    "create_dispersion_estimator",
    "estimate_dispersions",
]
