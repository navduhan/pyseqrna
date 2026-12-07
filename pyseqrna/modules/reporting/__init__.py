#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Reporting Package for PySeqRNA
==============================

Provides modular, filesystem-driven multi-format report generation (HTML,
Markdown, JSON, DOCX, and PDF) for PySeqRNA analysis runs.

Classes:
    ReportContext - Dataclass holding target run paths, checkpoints, and previews.
    ReportGenerator - Multi-format run report generator.
    ReportInventoryMixin - Filesystem inventory and table preview mixin.
    ReportHtmlRendererMixin - Interactive HTML report renderer mixin.
    ReportTextRenderersMixin - JSON, Markdown, DOCX, and PDF renderer mixin.

Exceptions:
    ReportGenerationError - Exception raised when report generation fails.

Functions:
    generate_report - Convenience wrapper creating and running ``ReportGenerator``.

:Created: May 20, 2021
:Updated: October 31, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .constants import (
    COLUMN_GLOSSARY,
    FILE_PATTERNS,
    IMAGE_EXTENSIONS,
    METHOD_EXPLANATIONS,
    ReportContext,
    ReportGenerationError,
    STAGE_COMPLETION_EVIDENCE,
    STAGE_NARRATIVES,
    TABLE_EXTENSIONS,
)
from .generator import ReportGenerator, generate_report
from .html_renderer import ReportHtmlRendererMixin
from .inventory import ReportInventoryMixin
from .text_renderers import ReportTextRenderersMixin

__all__ = [
    "COLUMN_GLOSSARY",
    "FILE_PATTERNS",
    "IMAGE_EXTENSIONS",
    "METHOD_EXPLANATIONS",
    "ReportContext",
    "ReportGenerationError",
    "ReportGenerator",
    "ReportHtmlRendererMixin",
    "ReportInventoryMixin",
    "ReportTextRenderersMixin",
    "STAGE_COMPLETION_EVIDENCE",
    "STAGE_NARRATIVES",
    "TABLE_EXTENSIONS",
    "generate_report",
]

__author__ = "Naveen Duhan"
