#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Package

A Python-based RNA-seq data analysis package with comprehensive
quality control, trimming, alignment, quantification, differential expression,
and functional annotation tools.

Features:
    - Pipeline orchestration and stage-resumable execution
    - Command-line interface utilities and standalone subcommands
    - Quality control, trimming, alignment, and quantification modules
    - Expression count normalization, differential expression, and Ensembl FTP / KEGG enrichment
    - Lazy PEP 562 attribute loading for fast CLI startup

:Created: May 20, 2021
:Updated: November 28, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from importlib import import_module
from typing import TYPE_CHECKING, Any

from .__version__ import __author__, __email__, __version__

if TYPE_CHECKING:
    from .cli.argument_manager import ArgumentManager
    from .modules import annotation, diffexp, normalization, quality
    from .pipeline.pipeline import Pipeline
    from .utils.command_executor import CommandExecutor
    from .utils.file_manager import FileManager
    from .utils.input_processor import InputProcessor
    from .utils.log_manager import LogManager

__all__ = [
    "__author__",
    "__email__",
    "__version__",
    "LogManager",
    "CommandExecutor",
    "FileManager",
    "InputProcessor",
    "ArgumentManager",
    "Pipeline",
    "quality",
    "normalization",
    "diffexp",
    "annotation",
]

_LAZY_ATTRS = {
    "LogManager": (".utils.log_manager", "LogManager"),
    "CommandExecutor": (".utils.command_executor", "CommandExecutor"),
    "FileManager": (".utils.file_manager", "FileManager"),
    "InputProcessor": (".utils.input_processor", "InputProcessor"),
    "ArgumentManager": (".cli.argument_manager", "ArgumentManager"),
    "Pipeline": (".pipeline.pipeline", "Pipeline"),
    "quality": (".modules.quality", None),
    "normalization": (".modules.normalization", None),
    "diffexp": (".modules.diffexp", None),
    "annotation": (".modules.annotation", None),
}


def __getattr__(name: str) -> Any:
    """Lazily resolve top-level PySeqRNA classes and subpackages on attribute access."""
    if name in _LAZY_ATTRS:
        mod_path, attr = _LAZY_ATTRS[name]
        module = import_module(mod_path, __name__)
        value = module if attr is None else getattr(module, attr)
        globals()[name] = value
        return value
    if name in {"cli", "modules", "pipeline", "utils", "pydiffexp", "pyfeatcount", "pymmg"}:
        module = import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    """Return sorted module attributes including lazily loaded symbols."""
    return sorted(set(globals().keys()) | set(__all__))
