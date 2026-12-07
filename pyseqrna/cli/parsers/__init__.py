#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA CLI Parsers Subpackage

This subpackage organizes PySeqRNA command-line parser construction and INI run
configuration loading into single-responsibility mixin modules composed by
``ArgumentManager``.

Features:
    - Main full-pipeline argument parser builder and required-argument validator
    - Standalone pipeline-stage subcommand parsers and input validators
    - Native pure-Python engine and downstream utility subcommand parsers
    - Strict INI run-configuration loader, type coercion, and choice validation

Classes / Functions / Exceptions:
    - MainParserMixin: Full-pipeline argument groups and required positional checks.
    - StageParsersMixin: Standalone stage subcommand parsers and comparison helpers.
    - NativeParsersMixin: Direct native engine, clustering, and report subcommand parsers.
    - ConfigLoaderMixin: INI run-configuration pre-parsing, coercion, and validation.

:Created: October 18, 2024
:Updated: October 29, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .config_loader import ConfigLoaderMixin
from .main_parser import MainParserMixin
from .native_parsers import NativeParsersMixin
from .stage_parsers import StageParsersMixin

__all__ = [
    "ConfigLoaderMixin",
    "MainParserMixin",
    "NativeParsersMixin",
    "StageParsersMixin",
]

__author__ = "Naveen Duhan"
