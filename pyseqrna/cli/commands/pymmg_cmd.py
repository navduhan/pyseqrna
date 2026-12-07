#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Direct ``pymmg`` CLI Subcommand Handler

Provides a standalone, sample-sheet-free CLI (``pyseqrna pymmg``) for identifying,
quantifying, classifying, and exporting sequences (FASTA/BED) for Multimapped Gene
Groups (MMGs) directly from aligned BAM files.

:Created: September 3, 2026
:Updated: November 27, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
from pathlib import Path
from textwrap import dedent

from ..formatter import ModernHelpFormatter
from .pyfeatcount_cmd import resolve_direct_bam_inputs


def create_pymmg_parser() -> argparse.ArgumentParser:
    """Create the ``ArgumentParser`` for ``pyseqrna pymmg``."""
    parser = argparse.ArgumentParser(
        prog="pyseqrna pymmg",
        description=dedent("""\
            PyMMG: Pure-Python Multimapped Gene Group (MMG) paralog/homeolog quantification and sequence rescue.

            Captures primary and 0x100 secondary NH>1 alignments across paralogs and cis-overlapping loci,
            collapses nested subgroups via a support-gated inverted index, classifies trans/tandem/cis groups,
            and exports spliced member, representative, and shared footprint FASTA/BED files.
        """),
        epilog=dedent("""\
            Examples:
              pyseqrna pymmg -a genes.gff3 -b S1.bam S2.bam -g genome.fa -o pymmg_out
              pyseqrna pymmg -a wheat.gtf --bam-dir star_bams/ -g wheat.fa --min-count 50 -T 8 -o pymmg_out
        """),
        formatter_class=ModernHelpFormatter,
    )
    req = parser.add_argument_group("Required Inputs")
    req.add_argument("-a", "--annotation", required=True, help="Annotation file (.gtf, .gff, .gff3, or .gz)")

    src = parser.add_argument_group("BAM & Reference Inputs")
    src.add_argument(
        "-b",
        "--bams",
        nargs="+",
        default=None,
        help="One or more BAM paths or SAMPLE=PATH pairs (e.g. S1.bam S2.bam or S1=/path/S1.bam)",
    )
    src.add_argument("--bam-dir", default=None, help="Directory to scan recursively for *.bam files")
    src.add_argument(
        "-g",
        "--reference-genome",
        default=None,
        help="Optional reference genome FASTA for spliced transcript/footprint FASTA & identity calculation",
    )

    opt = parser.add_argument_group("MMG Filtering & Export Options")
    opt.add_argument("-o", "--outdir", default="pymmg_results", help="Output directory [default: %(default)s]")
    opt.add_argument("--feature", choices=["exon", "gene"], default="exon", help="Feature granularity [default: exon]")
    opt.add_argument(
        "-s",
        "--stranded",
        choices=["no", "yes", "reverse"],
        default="no",
        help="Library strand specificity [default: %(default)s]",
    )
    opt.add_argument("--min-count", type=int, default=100, help="Minimum MMG read count per sample [default: %(default)s]")
    opt.add_argument(
        "--percent-sample",
        type=float,
        default=0.5,
        help="Fraction of samples required to meet --min-count [default: %(default)s]",
    )
    opt.add_argument("--min-overlap", type=int, default=1, help="Minimum overlapping bases [default: %(default)s]")
    opt.add_argument("--fraction-overlap", type=float, default=0.0, help="Minimum overlap fraction [default: %(default)s]")
    opt.add_argument("--no-ambiguous-unique", action="store_true", default=False, help="Exclude multi-gene unique reads")
    opt.add_argument("--no-collapse-contained", action="store_true", default=False, help="Disable nested subgroup collapsing")
    opt.add_argument("--no-export-fasta", action="store_true", default=False, help="Skip FASTA/BED sequence export")
    opt.add_argument("-T", "--threads", type=int, default=None, help="Worker processes [default: auto]")
    opt.add_argument("--dryrun", action="store_true", default=False, help="Simulate run without reading BAMs")
    return parser


def run_pymmg_subcommand(args: argparse.Namespace, pyseqrna_logger) -> int:
    """Execute ``pyseqrna pymmg`` and write ``Raw_MMGcounts.tsv`` / ``.xlsx`` + FASTA/BED outputs."""
    import pandas as pd

    from ...modules.pymmg import create_pymmg_analyzer

    bam_map = resolve_direct_bam_inputs(args.bams, args.bam_dir, dryrun=args.dryrun)
    outdir = Path(args.outdir)
    if not args.dryrun:
        outdir.mkdir(parents=True, exist_ok=True)

    analyzer = create_pymmg_analyzer(
        bam_files=bam_map,
        gff_file=args.annotation,
        reference_genome=args.reference_genome,
        out_dir=str(outdir),
        feature=args.feature,
        min_count=args.min_count,
        percent_sample=args.percent_sample,
        stranded=args.stranded,
        export_fasta=not args.no_export_fasta,
        logger=pyseqrna_logger.logger if pyseqrna_logger is not None else None,
        dryrun=args.dryrun,
        cpu_threads=args.threads,
        min_overlap=args.min_overlap,
        fraction_overlap=args.fraction_overlap,
        include_ambiguous_unique=not args.no_ambiguous_unique,
        collapse_contained_groups=not args.no_collapse_contained,
    )
    res = analyzer.run()
    results_df = res.get("results") if isinstance(res, dict) else None
    if not args.dryrun and isinstance(results_df, pd.DataFrame) and not results_df.empty:
        tsv_path = outdir / "Raw_MMGcounts.tsv"
        results_df.to_csv(tsv_path, sep="\t", index=False)
        if len(results_df) <= 1_048_575:
            results_df.to_excel(outdir / "Raw_MMGcounts.xlsx", index=False)
        if pyseqrna_logger is not None:
            pyseqrna_logger.info(f"Saved PyMMG count matrix ({len(results_df)} groups) to: {tsv_path}")
    return 0


__author__ = "Naveen Duhan"
