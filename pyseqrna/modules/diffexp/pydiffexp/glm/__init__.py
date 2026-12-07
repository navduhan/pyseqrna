#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Vectorized Negative Binomial GLM and Cox-Reid Adjusted Profile Likelihood subpackage.

Features:
    - Exposes `fit_nb_glm`, `NBGLMFit`, `nb_unit_deviance`, `nb_loglik`, `cox_reid_apl`,
      `cox_reid_apl_derivative`, `optimize_apl_linesearch`, and `maximize_interpolated_grid`.

Configuration:
    - Internal and advanced user API for vectorized NB-GLM and dispersion profile optimization.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - NBGLMFit, nb_unit_deviance, nb_loglik, fit_nb_glm
    - cox_reid_apl, cox_reid_apl_derivative, optimize_apl_linesearch, maximize_interpolated_grid

:Created: January 16, 2025
:Updated: September 12, 2026
:Author: Naveen Duhan
:Version: 0.3.0
"""

from .apl import (
    cox_reid_apl,
    cox_reid_apl_derivative,
    maximize_interpolated_grid,
    optimize_apl_linesearch,
)
from .nb_glm import NBGLMFit, fit_nb_glm, nb_loglik, nb_unit_deviance

__author__ = "Naveen Duhan"

__all__ = [
    "NBGLMFit",
    "nb_unit_deviance",
    "nb_loglik",
    "fit_nb_glm",
    "cox_reid_apl",
    "cox_reid_apl_derivative",
    "optimize_apl_linesearch",
    "maximize_interpolated_grid",
]
