#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Normalization registry and factory API for pydiffexp.

Features:
    - Exposes all 7 sample normalizers plus gene-specific offset normalization through
      a single `create_normalizer` factory and `normalize_counts` convenience helper.

Configuration:
    - Canonical method keys: `'median_ratio'`, `'poscounts'`, `'iterative'`, `'tmm'`,
      `'tmmwsp'`, `'upper_quartile'`, `'total_count'`, and `'offset'`.

Dependencies:
    - numpy, scipy, pandas.

Classes / Functions / Exceptions:
    - NormalizationResult, BaseNormalizer, compute_cpm, compute_ave_log_cpm
    - MedianRatioNormalizer, PosCountsNormalizer, IterativeNormalizer
    - TMMNormalizer, TMMWSPNormalizer, UpperQuartileNormalizer, TotalCountNormalizer, OffsetMatrixNormalizer
    - available_normalizations, create_normalizer, normalize_counts

:Created: September 23, 2024
:Updated: July 15, 2026
:Author: Naveen Duhan
:Version: 0.2.0
"""

from __future__ import annotations

from typing import Any, List, Type

from ..dataset import DiffExpDataset
from ..exceptions import DataValidationError
from .base import BaseNormalizer, NormalizationResult, compute_ave_log_cpm, compute_cpm
from .compositional import (
    OffsetMatrixNormalizer,
    TMMNormalizer,
    TMMWSPNormalizer,
    TotalCountNormalizer,
    UpperQuartileNormalizer,
)
from .ratio import IterativeNormalizer, MedianRatioNormalizer, PosCountsNormalizer

__author__ = "Naveen Duhan"

_NORMALIZER_MAP: dict[str, Type[BaseNormalizer]] = {
    "median_ratio": MedianRatioNormalizer,
    "ratio": MedianRatioNormalizer,
    "rle": MedianRatioNormalizer,
    "poscounts": PosCountsNormalizer,
    "iterative": IterativeNormalizer,
    "iterate": IterativeNormalizer,
    "tmm": TMMNormalizer,
    "tmmwsp": TMMWSPNormalizer,
    "upper_quartile": UpperQuartileNormalizer,
    "uq": UpperQuartileNormalizer,
    "total_count": TotalCountNormalizer,
    "cpm": TotalCountNormalizer,
    "library_size": TotalCountNormalizer,
    "offset": OffsetMatrixNormalizer,
}

_CANONICAL_NORMALIZATIONS: tuple[str, ...] = (
    "median_ratio",
    "poscounts",
    "iterative",
    "tmm",
    "tmmwsp",
    "upper_quartile",
    "total_count",
    "offset",
)


def available_normalizations() -> List[str]:
    """Return canonical list of supported normalization method identifiers.

    Returns:
        Ordered list of canonical normalization method strings.
    """
    return list(_CANONICAL_NORMALIZATIONS)


def create_normalizer(method: str = "median_ratio", **kwargs: Any) -> BaseNormalizer:
    """Instantiate a concrete normalizer by canonical name or alias.

    Args:
        method: Normalization method identifier (e.g., 'median_ratio', 'tmm', 'tmmwsp', 'poscounts').
        **kwargs: Method-specific keyword parameters forwarded to the normalizer constructor.

    Returns:
        Configured BaseNormalizer subclass instance.

    Raises:
        DataValidationError: If `method` is unknown.
    """
    key = str(method).strip().lower()
    cls = _NORMALIZER_MAP.get(key)
    if cls is None:
        raise DataValidationError(
            f"Unknown normalization method '{method}'. Available methods: {list(_CANONICAL_NORMALIZATIONS)}"
        )
    return cls(**kwargs)


def normalize_counts(dataset: DiffExpDataset, method: str = "median_ratio", **kwargs: Any) -> NormalizationResult:
    """Estimate normalization factors and log offsets on `dataset` in one call.

    Args:
        dataset: Validated DiffExpDataset instance.
        method: Normalization method identifier.
        **kwargs: Optional keyword parameters for the selected normalizer.

    Returns:
        Populated NormalizationResult.
    """
    return create_normalizer(method=method, **kwargs).fit(dataset)


__all__ = [
    "NormalizationResult",
    "BaseNormalizer",
    "compute_cpm",
    "compute_ave_log_cpm",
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
]
