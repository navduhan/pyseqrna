#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Custom exception hierarchy for pydiffexp.

Features:
    - Structured exception types for input validation, design/contrast specification,
      and numerical optimization convergence diagnostics.

Configuration:
    - Raised across dataset, design, normalization, dispersion, GLM, and testing modules.

Dependencies:
    - Python standard library only.

Classes / Functions / Exceptions:
    - PyDiffExpError: Root exception class for all library errors.
    - DataValidationError: Raised when count matrices, metadata, or offsets are invalid.
    - DesignMatrixError: Raised when formulas, rank conditions, or contrasts are invalid.
    - ConvergenceError: Raised when numerical optimization fails irrecoverably.

:Created: August 12, 2024
:Updated: March 11, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

__author__ = "Naveen Duhan"


class PyDiffExpError(Exception):
    """Base exception for all errors raised by pydiffexp."""


class DataValidationError(PyDiffExpError, ValueError):
    """Raised when input counts, metadata, or normalization offsets fail validation."""


class DesignMatrixError(PyDiffExpError, ValueError):
    """Raised when experimental design formulas, rank checks, or contrasts are invalid."""


class ConvergenceError(PyDiffExpError, RuntimeError):
    """Raised when GLM or dispersion numerical optimization fails irrecoverably."""
