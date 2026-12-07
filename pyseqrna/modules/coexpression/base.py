#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Base Co-expression Module

This module provides the shared base class and custom exception for gene co-expression
analysis in the pySeqRNA pipeline. It defines a common constructor, output directory
creation, ``coexpression.ini`` tool configuration loading via ConfigManager, dry-run
integration, and helper logging methods for concrete co-expression implementations.

Features:
    - Base class (BaseCoexpression) defining the template for co-expression analysis modules
    - Tool-specific INI configuration loading with optional user ``param_dir`` override
    - Automated output directory creation and management
    - Robust support for dry-run simulation mode integration
    - Helper logging function that checks for logger existence

Configuration:
    Configured via parameters passed to the constructor (matrix_file, out_dir, param_dir,
    logger, dryrun, dry_run_manager) and ``coexpression.ini``.

Dependencies:
    - Python standard library (pathlib, typing)
    - pyseqrna.utils.config_manager (ConfigManager)

Classes / Functions / Exceptions:
    - CoexpressionError: Custom exception for co-expression-related errors.
    - BaseCoexpression: Shared base class for co-expression analysis implementations.

:Created: October 14, 2024
:Updated: October 19, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from typing import Any, Dict, Optional

from pyseqrna.utils.config_manager import ConfigManager


class CoexpressionError(Exception):
    """Custom exception for co-expression errors."""


class BaseCoexpression:
    """Shared base class for co-expression analysis implementations."""

    def __init__(
        self,
        matrix_file: str,
        out_dir: str = ".",
        param_dir: Optional[str] = None,
        logger: Optional[Any] = None,
        dryrun: bool = False,
        dry_run_manager: Optional[Any] = None,
    ) -> None:
        """Initialize common co-expression paths, configuration manager, and dry-run state."""
        self.matrix_file = matrix_file
        self.out_dir = Path(out_dir)
        self.param_dir = param_dir
        self.logger = logger
        self.dryrun = bool(dryrun)
        self.dry_run_manager = dry_run_manager
        self.config_manager = ConfigManager(logger=self.logger)

        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)

    def load_config(self, default_config_name: str = "coexpression.ini") -> Dict[str, Dict[str, str]]:
        """Load tool-specific INI parameters from ``param_dir`` or bundled package defaults."""
        resolved_param_dir: Optional[str] = None
        if self.param_dir:
            candidate_dir = Path(self.param_dir).expanduser().resolve()
            resolved_param_dir = str(candidate_dir)
            self._log("info", "Attempting to load co-expression config from user path: %s", resolved_param_dir)
        return self.config_manager.read_tool_config(default_config_name, resolved_param_dir)

    def _log(self, level: str, message: str, *args: Any) -> None:
        """Log when a logger exists, otherwise stay quiet."""
        if self.logger:
            getattr(self.logger, level)(message, *args)


__author__ = "Naveen Duhan"
