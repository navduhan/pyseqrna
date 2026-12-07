#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Hypothesis testing registry and factory API for pydiffexp.

Features:
    - Exposes all 4 interchangeable GLM hypothesis testers (`'wald'`, `'lrt'`, `'qlf'`,
      and `'treat'`) through `create_tester` and `test_contrast`.

Configuration:
    - Compatible with any `NormalizationResult` and any `DispersionResult`.

Dependencies:
    - numpy, scipy, pandas.

Classes / Functions / Exceptions:
    - ContrastTestResult, BaseHypothesisTester, bh_fdr_adjust
    - WaldTester, LRTTester, QLFTester, TreatTester
    - available_tests, create_tester, run_contrast_test

:Created: August 19, 2025
:Updated: October 16, 2026
:Author: Naveen Duhan
:Version: 0.5.0
"""

from __future__ import annotations

from typing import Any, List, Optional, Sequence, Union

import numpy as np

from ..dataset import DiffExpDataset
from ..design import ContrastSpec, DesignSpec, resolve_contrast
from ..dispersion.base import DispersionResult
from ..exceptions import DataValidationError
from ..glm import NBGLMFit
from ..normalization.base import NormalizationResult
from .base import BaseHypothesisTester, ContrastTestResult, bh_fdr_adjust
from .lrt import LRTTester
from .qlf import QLFTester
from .treat import TreatTester
from .wald import WaldTester

__author__ = "Naveen Duhan"

_CANONICAL_TESTS: tuple[str, ...] = ("wald", "lrt", "qlf", "treat")


def available_tests() -> List[str]:
    """Return canonical list of supported hypothesis testing method names.

    Returns:
        Ordered list of canonical test identifiers.
    """
    return list(_CANONICAL_TESTS)


def create_tester(method: str = "wald", **kwargs: Any) -> BaseHypothesisTester:
    """Instantiate a concrete GLM hypothesis tester by name.

    Args:
        method: Test identifier (`'wald'`, `'lrt'`, `'qlf'`, or `'treat'`).
        **kwargs: Tester-specific keyword parameters.

    Returns:
        Configured BaseHypothesisTester instance.

    Raises:
        DataValidationError: If `method` is unknown.
    """
    key = str(method).strip().lower()
    if key == "wald":
        return WaldTester(**kwargs)
    if key == "lrt":
        return LRTTester(**kwargs)
    if key in {"qlf", "ql_ftest", "ftest"}:
        return QLFTester(**kwargs)
    if key == "treat":
        return TreatTester(**kwargs)
    raise DataValidationError(f"Unknown test method '{method}'. Available tests: {list(_CANONICAL_TESTS)}")


def run_contrast_test(
    dataset: DiffExpDataset,
    design: DesignSpec,
    normalization: NormalizationResult,
    dispersion: DispersionResult,
    contrast: Union[ContrastSpec, str, Sequence[Union[str, float]], np.ndarray],
    method: str = "wald",
    full_fit: Optional[NBGLMFit] = None,
    **kwargs: Any,
) -> ContrastTestResult:
    """Resolve `contrast` if needed and execute the requested GLM hypothesis test.

    Args:
        dataset: Validated DiffExpDataset.
        design: Compiled DesignSpec.
        normalization: Unified NormalizationResult.
        dispersion: Fitted DispersionResult.
        contrast: ContrastSpec or contrast shorthand (e.g., `'KO-WT'`).
        method: Hypothesis test identifier (`'wald'`, `'lrt'`, `'qlf'`, or `'treat'`).
        full_fit: Optional pre-fitted full NBGLMFit.
        **kwargs: Tester-specific keyword arguments.

    Returns:
        Populated ContrastTestResult.
    """
    cspec = contrast if isinstance(contrast, ContrastSpec) else resolve_contrast(design, contrast)
    tester = create_tester(method=method, **kwargs)
    return tester.test_contrast(dataset, design, normalization, dispersion, cspec, full_fit=full_fit)


__all__ = [
    "ContrastTestResult",
    "BaseHypothesisTester",
    "bh_fdr_adjust",
    "WaldTester",
    "LRTTester",
    "QLFTester",
    "TreatTester",
    "available_tests",
    "create_tester",
    "run_contrast_test",
]
