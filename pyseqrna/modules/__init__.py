#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Modules Package
========================

Lazy-loaded namespace for PySeqRNA analysis modules so CLI startup and
lightweight subcommands do not pay the import cost of unused engines.
"""

from importlib import import_module
from typing import Any

from pyseqrna.__version__ import __version__

__author__ = "Naveen Duhan"

__all__ = [
    "alignment",
    "annotation",
    "clustering",
    "coexpression",
    "diffexp",
    "multimapped_groups",
    "normalization",
    "quality",
    "quantification",
    "reporting",
    "transcript_assembly",
    "trimming",
    "visualization",
]


def __getattr__(name: str) -> Any:
    if name in __all__:
        module = import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals().keys()) | set(__all__))
