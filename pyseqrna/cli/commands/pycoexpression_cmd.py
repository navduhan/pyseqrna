#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Direct ``pycoexpression`` CLI Subcommand Handler

Provides a standalone CLI (``pyseqrna pycoexpression``) for running native K-Means +
Silhouette gene co-expression module discovery directly on any normalized expression
matrix (.tsv, .csv, or .xlsx).

:Created: June 18, 2026
:Updated: November 12, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
from pathlib import Path
from textwrap import dedent

from ..formatter import ModernHelpFormatter


def create_pycoexpression_parser() -> argparse.ArgumentParser:
    """Create the ``ArgumentParser`` for ``pyseqrna pycoexpression``."""
    parser = argparse.ArgumentParser(
        prog="pyseqrna pycoexpression",
        description=dedent("""\
            PyCoexpression: Native pure-Python gene co-expression module clustering.

            Performs flat-gene filtering, optional log2(x+1) preprocessing and replicate collapsing,
            row Z-score standardization, Silhouette-guided K selection, vectorized Pearson/Euclidean
            outlier pruning, and headless 300-DPI cluster trajectory plotting.
        """),
        epilog=dedent("""\
            Examples:
              pyseqrna pycoexpression -m RPKM_normalized_counts.xlsx -o coexp_out
              pyseqrna pycoexpression -m vst_counts.tsv -k "3-8" --replicates --tightness 1.0 -o coexp_out
        """),
        formatter_class=ModernHelpFormatter,
    )
    req = parser.add_argument_group("Required Inputs")
    req.add_argument("-m", "--matrix", required=True, help="Input expression matrix (.tsv, .csv, or .xlsx)")

    opt = parser.add_argument_group("Co-expression Clustering Options")
    opt.add_argument("-o", "--outdir", default="pycoexpression_results", help="Output directory [default: %(default)s]")
    opt.add_argument(
        "-k",
        "--k-values",
        default=None,
        help="Cluster count K or candidate range (e.g. '4' or '2-8') [default: coexpression.ini (4)]",
    )
    opt.add_argument("--tightness", type=float, default=None, help="Correlation tightness scaling factor [default: 1.0]")
    opt.add_argument("--outlier", type=float, default=None, help="Euclidean SD outlier threshold [default: 3.0]")
    opt.add_argument("--cluster-size", type=int, default=None, help="Minimum genes per retained module [default: 11]")
    opt.add_argument(
        "--replicates",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Collapse replicate columns by prefix averaging before clustering [default: coexpression.ini]",
    )
    opt.add_argument(
        "--preprocessing",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Apply log2(expression + 1) transform before row Z-scoring [default: coexpression.ini]",
    )
    opt.add_argument("--param-dir", default=None, help="Directory containing custom coexpression.ini")
    opt.add_argument("--dryrun", action="store_true", default=False, help="Simulate run without clustering")
    return parser


def run_pycoexpression_subcommand(args: argparse.Namespace, pyseqrna_logger) -> int:
    """Execute ``pyseqrna pycoexpression`` and export cluster tables and profile plots."""
    from ...modules.coexpression import PyCoexpression

    outdir = Path(args.outdir)
    if not args.dryrun:
        outdir.mkdir(parents=True, exist_ok=True)

    engine = PyCoexpression(
        matrix_file=args.matrix,
        out_dir=str(outdir),
        param_dir=args.param_dir,
        logger=pyseqrna_logger.logger if pyseqrna_logger is not None else None,
        dryrun=args.dryrun,
    )
    res = engine.run(
        tightness=args.tightness,
        k_values=args.k_values,
        outlier=args.outlier,
        cluster_size=args.cluster_size,
        replicates=args.replicates,
        preprocessing=args.preprocessing,
    )
    if pyseqrna_logger is not None and not args.dryrun:
        pyseqrna_logger.info(
            "PyCoexpression completed: %s valid clusters (%s clustered genes)",
            res.get("valid_clusters"),
            res.get("clustered_genes"),
        )
    return 0


__author__ = "Naveen Duhan"
