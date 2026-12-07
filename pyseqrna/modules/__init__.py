#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Modules Package
========================

This package contains all core analysis modules for PySeqRNA, lazily loaded via
PEP 562 ``__getattr__`` so CLI startup and lightweight subcommands avoid importing
unused engines:

- alignment: Read alignment modules (STAR, HISAT2, Bowtie2, BWA, Minimap2)
- annotation: Ensembl FTP xref, GFF/GTF, Gene Ontology, KEGG, Reactome, InterPro, and Anatomy modules
- clustering: Sample similarity clustering modules
- coexpression: Gene co-expression analysis modules
- diffexp: Differential expression analysis modules (PyDiffExp, DESeq2, edgeR)
- pymmg: Multimapped gene group quantification and sequence rescue modules
- normalization: Count normalization modules (RPKM, FPKM, TPM, CPM)
- quality: Quality control and assessment modules
- quantification: Feature counting and quantification modules
- reporting: Comprehensive run report generation modules
- transcript_assembly: Transcript assembly modules (StringTie)
- trimming: Read trimming and preprocessing modules
- visualization: Data visualization and plotting modules

:Created: May 20, 2021
:Updated: November 19, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from importlib import import_module
from typing import TYPE_CHECKING, Any

from pyseqrna.__version__ import __version__

if TYPE_CHECKING:
    from . import (
        alignment,
        annotation,
        clustering,
        coexpression,
        diffexp,
        normalization,
        pymmg,
        quality,
        quantification,
        reporting,
        transcript_assembly,
        trimming,
        visualization,
    )

__author__ = "Naveen Duhan"

__all__ = [
    "alignment",
    "annotation",
    "clustering",
    "coexpression",
    "diffexp",
    "pymmg",
    "normalization",
    "quality",
    "quantification",
    "reporting",
    "transcript_assembly",
    "trimming",
    "visualization",
]


def __getattr__(name: str) -> Any:
    """Lazily import and cache submodules listed in ``__all__`` on first attribute access."""
    if name in __all__:
        module = import_module(f".{name}", __name__)
        globals()[name] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    """Return sorted module attributes including lazily exposed subpackages."""
    return sorted(set(globals().keys()) | set(__all__))
