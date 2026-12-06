#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Co-expression Analysis Package for PySeqRNA.

This package provides native gene co-expression clustering (PyCoexpression) and
shared configuration/error abstractions for grouping genes with coordinated
expression profiles across experimental samples or conditions.

Classes / Exceptions:
    - BaseCoexpression: Shared base class with ``coexpression.ini`` configuration loading.
    - PyCoexpression: Built-in K-Means + Silhouette gene co-expression clustering engine.
    - CoexpressionError: Custom exception raised on co-expression input or execution errors.

:Created: May 20, 2021
:Updated: December 6, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .base import BaseCoexpression, CoexpressionError
from .pycoexpression import PyCoexpression

__author__ = "Naveen Duhan"
__all__ = ["BaseCoexpression", "PyCoexpression", "CoexpressionError"]
