#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA CLI Argument Manager

This module provides the centralized command-line argument manager facade for the
PySeqRNA package. It composes modular parser mixins from ``pyseqrna.cli.parsers``
to expose the full-pipeline CLI, standalone stage subcommand parsers, direct native
engine parsers, and INI-based ``--config`` default loading.

Features:
    - Unified ``ArgumentManager`` entry point preserving all public and internal methods
    - Modular composition across ``MainParserMixin``, ``StageParsersMixin``,
      ``NativeParsersMixin``, and ``ConfigLoaderMixin``
    - Two-stage INI run-configuration loading and CLI override resolution

Configuration:
    - Configured via ``sys.argv`` inputs and custom INI runconfig files passed via ``-c`` / ``--config``.

Dependencies:
    - Python packages: argparse
    - Internal modules: pyseqrna.__version__, pyseqrna.cli.parsers

Classes / Functions / Exceptions:
    - ArgumentManager: Manages and validates command-line arguments for the main pipeline and all subcommands.

:Created: May 20, 2021
:Updated: November 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse

from pyseqrna.__version__ import __version__

from .parsers import (
    ConfigLoaderMixin,
    MainParserMixin,
    NativeParsersMixin,
    StageParsersMixin,
)


class ArgumentManager(
    MainParserMixin,
    StageParsersMixin,
    NativeParsersMixin,
    ConfigLoaderMixin,
):
    """
    Facade class managing command-line argument parsing and validation for PySeqRNA.
    """

    def __init__(self) -> None:
        """Initialize ``ArgumentManager`` and build the main pipeline argument parser."""
        self.parser: argparse.ArgumentParser = self._create_parser()

    def parse_args(self) -> argparse.Namespace:
        """
        Parse full-pipeline command-line arguments after applying optional INI run-config defaults.

        Returns:
            argparse.Namespace: Validated full-pipeline CLI namespace.
        """
        run_config = self._preparse_run_config()
        if run_config:
            config_defaults = self._read_run_config(run_config)
            if config_defaults:
                self.parser.set_defaults(**config_defaults)

        args = self.parser.parse_args()
        self._validate_required_args(args)
        return args

    def get_parser(self) -> argparse.ArgumentParser:
        """
        Return the configured main pipeline ``ArgumentParser``.

        Returns:
            argparse.ArgumentParser: Full-pipeline parser instance.
        """
        return self.parser


__all__ = ["ArgumentManager", "__version__"]

__author__ = "Naveen Duhan"
