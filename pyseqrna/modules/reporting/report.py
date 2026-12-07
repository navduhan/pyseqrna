#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Run Reporting Compatibility Module
===========================================

Re-exports ``ReportGenerator``, ``ReportGenerationError``, ``ReportContext``,
``generate_report``, all reporting mixins, and all public stage/method/column
constants to preserve 100% backward compatibility for callers importing
``pyseqrna.modules.reporting.report``.

Classes:
    ReportContext - Dataclass containing run paths, checkpoint data, and previews.
    ReportGenerator - Multi-format HTML, Markdown, JSON, DOCX, and PDF report generator.
    ReportInventoryMixin - Filesystem scanning and table preview mixin.
    ReportHtmlRendererMixin - Interactive HTML report renderer mixin.
    ReportTextRenderersMixin - JSON, Markdown, DOCX, and PDF renderer mixin.

Exceptions:
    ReportGenerationError - Raised when a report cannot be generated.

Functions:
    generate_report - Convenience wrapper for report generation.

:Created: May 20, 2021
:Updated: October 31, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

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
