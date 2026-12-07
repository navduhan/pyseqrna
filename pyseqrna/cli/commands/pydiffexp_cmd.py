#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Direct ``pydiffexp`` CLI Subcommand Handler

Exposes the full built-in ``PyDiffExp`` statistical engine directly under
``pyseqrna pydiffexp`` (including ``run``, ``normalize``, ``transform``, ``presets``,
``cite``, and shorthand ``pyseqrna pydiffexp -c counts.tsv -m samples.tsv -o outdir``).

:Created: July 9, 2026
:Updated: November 21, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from typing import Optional, Sequence


def create_pydiffexp_subcommand_parser():
    """Return the ArgumentParser for ``pyseqrna pydiffexp``."""
    from ...modules.diffexp.pydiffexp.cli import build_parser as build_pydiffexp_parser

    return build_pydiffexp_parser(prog="pyseqrna pydiffexp")


def run_pydiffexp_subcommand(argv: Optional[Sequence[str]] = None, pyseqrna_logger=None) -> int:
    """Execute ``pyseqrna pydiffexp`` and return an integer exit code."""
    from ...modules.diffexp.pydiffexp.cli import main as pydiffexp_cli_main

    if pyseqrna_logger is not None:
        pyseqrna_logger.info("Executing built-in PyDiffExp CLI subcommand")
    return pydiffexp_cli_main(argv=argv, prog="pyseqrna pydiffexp")


__author__ = "Naveen Duhan"
