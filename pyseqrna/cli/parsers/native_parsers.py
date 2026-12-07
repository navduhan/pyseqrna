#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Native Engine and Downstream Utility Subcommand Parsers

This module defines CLI argument parsers for PySeqRNA's native pure-Python statistical
and quantification engines (``pydiffexp``, ``pyfeatcount``, ``pymmg``, ``pycoexpression``)
as well as standalone downstream sample clustering (``clustering``) and comprehensive
run-report generation (``report``).

Features:
    - Direct subcommand parser delegation for ``pydiffexp``, ``pyfeatcount``, ``pymmg``, and ``pycoexpression``
    - Standalone sample similarity clustering CLI schema (``pyseqrna clustering``)
    - Standalone multi-format analysis report CLI schema (``pyseqrna report``)

Dependencies:
    - Python packages: argparse, sys, textwrap, typing
    - Internal modules: pyseqrna.__version__, pyseqrna.cli.commands

Classes / Functions / Exceptions:
    - NativeParsersMixin: Mixin supplying native engine, clustering, and report parser methods.

:Created: June 24, 2026
:Updated: November 29, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import sys
from textwrap import dedent
from typing import Optional, Sequence

from pyseqrna.__version__ import __version__
from ..formatter import ModernHelpFormatter


class NativeParsersMixin:
    """
    Mixin providing direct native engine, sample clustering, and report subcommand parsers.
    """

    def create_clustering_parser(self) -> argparse.ArgumentParser:
        """
        Create the ``ArgumentParser`` for the standalone ``pyseqrna clustering`` subcommand.

        Returns:
            argparse.ArgumentParser: Configured clustering parser.
        """
        parser = argparse.ArgumentParser(
            prog="pyseqrna clustering",
            usage="pyseqrna clustering --matrix MATRIX [options]",
            description=dedent("""\
                Run sample similarity clustering without running the full pipeline.
            """),
            epilog=dedent("""\
                Examples:
                  pyseqrna clustering --matrix RPKM_normalized_counts.xlsx --cluster-target samples
            """),
            formatter_class=ModernHelpFormatter,
        )

        required = parser.add_argument_group("Required")
        required.add_argument(
            "--matrix",
            required=True,
            help="Expression matrix file (.xlsx, .csv, .tsv, .txt)",
        )

        common = parser.add_argument_group("Common")
        common.add_argument("--outdir", default="pyseqrna_clustering_results", help="Output directory [default: %(default)s]")
        common.add_argument("--gene-column", default="Gene", help="Gene ID column [default: %(default)s]")
        common.add_argument("--prefix", default="clustering", help="Output file prefix [default: %(default)s]")
        common.add_argument("--dryrun", action="store_true", default=False, help="Run in dry-run mode [default: %(default)s]")

        native = parser.add_argument_group("Sample Clustering")
        native.add_argument(
            "--cluster-target",
            choices=["samples"],
            default="samples",
            help="What to cluster [default: %(default)s]",
        )
        native.add_argument(
            "--cluster-method",
            choices=["hierarchical", "kmeans"],
            default="hierarchical",
            help="Clustering method [default: %(default)s]",
        )
        native.add_argument("--cluster-count", type=int, default=6, help="Number of clusters [default: %(default)s]")
        native.add_argument(
            "--metric",
            default="euclidean",
            help="Distance metric for hierarchical clustering [default: %(default)s]",
        )
        native.add_argument(
            "--linkage",
            default="average",
            help="Linkage method for hierarchical clustering [default: %(default)s]",
        )
        native.add_argument(
            "--top-variable",
            type=int,
            default=1000,
            help="Top variable genes; 0 keeps all genes [default: %(default)s]",
        )
        native.add_argument(
            "--min-mean",
            type=float,
            default=0.0,
            help="Minimum mean expression filter [default: %(default)s]",
        )
        native.add_argument(
            "--scale",
            choices=["row", "column", "none"],
            default="row",
            help="Scaling mode [default: %(default)s]",
        )
        native.add_argument(
            "--no-log",
            action="store_true",
            default=False,
            help="Disable log2(x+1) transform [default: %(default)s]",
        )
        native.add_argument(
            "--no-heatmap",
            action="store_true",
            default=False,
            help="Skip clustered heatmap [default: %(default)s]",
        )
        native.add_argument("--cmap", default="vlag", help="Heatmap color map [default: %(default)s]")
        native.add_argument(
            "--version",
            action="version",
            version=f"pyseqrna clustering (version {__version__})",
            help="Show version information and exit",
        )
        return parser

    def parse_clustering_args(self) -> argparse.Namespace:
        """
        Parse CLI arguments for the standalone ``pyseqrna clustering`` subcommand.

        Returns:
            argparse.Namespace: Parsed clustering arguments from ``sys.argv[2:]``.
        """
        parser = self.create_clustering_parser()
        return parser.parse_args(sys.argv[2:])

    def create_report_parser(self) -> argparse.ArgumentParser:
        """
        Create the ``ArgumentParser`` for the standalone ``pyseqrna report`` subcommand.

        Returns:
            argparse.ArgumentParser: Configured report parser.
        """
        parser = argparse.ArgumentParser(
            prog="pyseqrna report",
            usage="pyseqrna report --pipeline-dir OUTDIR [options]",
            description=dedent("""\
                Generate a comprehensive report from an existing PySeqRNA run directory.

                The report command inspects checkpoint metadata, output files, tables,
                and plots. It can be used after the full pipeline or after standalone
                modules if their outputs are collected in one results directory.
            """),
            epilog=dedent("""\
                Examples:
                  pyseqrna report --pipeline-dir pySeqRNA_results
                  pyseqrna report --pipeline-dir run_test4 --formats html,docx,pdf --input-file data/input_samples.txt
            """),
            formatter_class=ModernHelpFormatter,
        )

        required = parser.add_argument_group("Required")
        required.add_argument(
            "--pipeline-dir",
            required=True,
            help="Existing PySeqRNA output directory to summarize",
        )

        options = parser.add_argument_group("Report Options")
        options.add_argument(
            "--outdir",
            default=None,
            help="Report output directory [default: PIPELINE_DIR/7.Report]",
        )
        options.add_argument(
            "--formats",
            default="html,md,json",
            help="Comma-separated formats: html,md,json,docx,pdf [default: %(default)s]",
        )
        options.add_argument(
            "--title",
            default="PySeqRNA Analysis Report",
            help="Report title [default: %(default)s]",
        )
        options.add_argument(
            "--input-file",
            default=None,
            help="Optional PySeqRNA sample sheet to include in the report",
        )
        options.add_argument(
            "--samples-path",
            default=None,
            help="Optional samples directory recorded in the report",
        )
        options.add_argument(
            "--reference-genome",
            default=None,
            help="Optional reference genome path recorded in the report",
        )
        options.add_argument(
            "--feature-file",
            default=None,
            help="Optional GFF/GTF annotation path recorded in the report",
        )
        options.add_argument(
            "--dryrun",
            action="store_true",
            default=False,
            help="Show planned report files without writing them [default: %(default)s]",
        )
        options.add_argument(
            "--version",
            action="version",
            version=f"pyseqrna report (version {__version__})",
            help="Show version information and exit",
        )
        return parser

    def parse_report_args(self) -> argparse.Namespace:
        """
        Parse CLI arguments for the standalone ``pyseqrna report`` subcommand.

        Returns:
            argparse.Namespace: Parsed report arguments from ``sys.argv[2:]``.
        """
        parser = self.create_report_parser()
        return parser.parse_args(sys.argv[2:])

    def create_pydiffexp_parser(self) -> argparse.ArgumentParser:
        """Create parser for the direct ``pyseqrna pydiffexp`` subcommand."""
        from ..commands.pydiffexp_cmd import create_pydiffexp_subcommand_parser

        return create_pydiffexp_subcommand_parser()

    def parse_pydiffexp_args(self, argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
        """Parse arguments for the direct ``pyseqrna pydiffexp`` subcommand."""
        parser = self.create_pydiffexp_parser()
        return parser.parse_args(sys.argv[2:] if argv is None else argv)

    def create_pyfeatcount_parser(self) -> argparse.ArgumentParser:
        """Create parser for the direct ``pyseqrna pyfeatcount`` subcommand."""
        from ..commands.pyfeatcount_cmd import create_pyfeatcount_parser

        return create_pyfeatcount_parser()

    def parse_pyfeatcount_args(self, argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
        """Parse arguments for the direct ``pyseqrna pyfeatcount`` subcommand."""
        parser = self.create_pyfeatcount_parser()
        return parser.parse_args(sys.argv[2:] if argv is None else argv)

    def create_pymmg_parser(self) -> argparse.ArgumentParser:
        """Create parser for the direct ``pyseqrna pymmg`` subcommand."""
        from ..commands.pymmg_cmd import create_pymmg_parser

        return create_pymmg_parser()

    def parse_pymmg_args(self, argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
        """Parse arguments for the direct ``pyseqrna pymmg`` subcommand."""
        parser = self.create_pymmg_parser()
        return parser.parse_args(sys.argv[2:] if argv is None else argv)

    def create_pycoexpression_parser(self) -> argparse.ArgumentParser:
        """Create parser for the direct ``pyseqrna pycoexpression`` subcommand."""
        from ..commands.pycoexpression_cmd import create_pycoexpression_parser

        return create_pycoexpression_parser()

    def parse_pycoexpression_args(self, argv: Optional[Sequence[str]] = None) -> argparse.Namespace:
        """Parse arguments for the direct ``pyseqrna pycoexpression`` subcommand."""
        parser = self.create_pycoexpression_parser()
        return parser.parse_args(sys.argv[2:] if argv is None else argv)


__author__ = "Naveen Duhan"
