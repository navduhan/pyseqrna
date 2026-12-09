#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Direct ``pyfeatcount`` CLI Subcommand Handler

Provides a standalone, sample-sheet-free CLI (``pyseqrna pyfeatcount``) for quantifying
aligned BAM files against GTF/GFF3/``.gz`` annotations using the single-pass CIGAR-aware
``PyFeatCountQuantifier`` engine.

:Created: August 14, 2026
:Updated: November 25, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
from pathlib import Path
import re
from textwrap import dedent
from typing import Dict, Optional, Sequence

from ..formatter import ModernHelpFormatter


def resolve_direct_bam_inputs(
    bams: Optional[Sequence[str]],
    bam_dir: Optional[str],
    dryrun: bool = False,
) -> Dict[str, str]:
    """
    Parse ``--bams`` (``sample=path.bam`` or ``path.bam``) or scan ``--bam-dir`` into ``{sample: bam_path}``.
    """
    bam_map: Dict[str, str] = {}

    if bams:
        for item in bams:
            token = str(item).strip()
            if not token:
                continue
            if "=" in token and not Path(token).exists():
                sample_id, raw_path = token.split("=", 1)
                sample_id = sample_id.strip()
                bam_path = raw_path.strip()
            else:
                bam_path = token
                stem = Path(token).name
                stem = re.sub(r"\.(?:sorted\.)?(?:bam|cram|sam)$", "", stem, flags=re.IGNORECASE)
                stem = re.sub(r"_(?:aligned|sorted|Aligned\.sortedByCoord\.out)$", "", stem)
                sample_id = stem or f"Sample_{len(bam_map) + 1}"
            if sample_id in bam_map:
                sample_id = f"{sample_id}_{len(bam_map) + 1}"
            bam_map[sample_id] = bam_path

    if not bam_map and bam_dir:
        root = Path(bam_dir)
        if not root.exists() and dryrun:
            return {"Sample1": str(root / "Sample1.bam")}
        if not root.exists():
            raise ValueError(f"BAM directory not found: {root}")
        candidates = sorted(p for p in root.rglob("*.bam") if p.is_file())
        for p in candidates:
            stem = re.sub(r"\.(?:sorted\.)?bam$", "", p.name, flags=re.IGNORECASE)
            stem = re.sub(r"_(?:aligned|sorted|Aligned\.sortedByCoord\.out)$", "", stem)
            sid = stem if stem not in bam_map else f"{p.parent.name}_{stem}"
            bam_map[sid] = str(p)

    if not bam_map:
        raise ValueError("No BAM inputs found. Provide --bams (e.g. S1=a.bam S2=b.bam or *.bam) or --bam-dir.")
    return bam_map


def create_pyfeatcount_parser() -> argparse.ArgumentParser:
    """Create the ``ArgumentParser`` for ``pyseqrna pyfeatcount``."""
    parser = argparse.ArgumentParser(
        prog="pyseqrna pyfeatcount",
        description=dedent("""\
            PyFeatCount: Single-pass CIGAR-aware pure-Python RNA-seq feature & exon quantifier.

            Streams BAM alignments once using a 4,096 bp genomic bin index, supporting exact Union,
            IntersectionStrict, and IntersectionNotEmpty modes, paired-end fragments, 3-state or
            automatic strandedness inference, and optional fractional or EM multi-mapper rescue.
        """),
        epilog=dedent("""\
            Examples:
              pyseqrna pyfeatcount -a genes.gtf -b S1.bam S2.bam -o counts_out
              pyseqrna pyfeatcount -a TAIR10.gff3.gz --bam-dir star_bams/ --stranded auto -T 8 -o counts_out
              pyseqrna pyfeatcount -a genes.gtf -b M1=M1.bam V1=V1.bam --mode IntersectionNotEmpty --multimap-mode em
        """),
        formatter_class=ModernHelpFormatter,
    )
    req = parser.add_argument_group("Required Inputs")
    req.add_argument("-a", "--annotation", required=True, help="Annotation file (.gtf, .gff, .gff3, or .gz)")

    src = parser.add_argument_group("BAM Inputs (provide --bams or --bam-dir)")
    src.add_argument(
        "-b",
        "--bams",
        nargs="+",
        default=None,
        help="One or more BAM paths or SAMPLE=PATH pairs (e.g. S1.bam S2.bam or S1=/path/S1.bam)",
    )
    src.add_argument("--bam-dir", default=None, help="Directory to scan recursively for *.bam files")

    opt = parser.add_argument_group("Counting & Filtering Options")
    opt.add_argument("-o", "--outdir", default="pyfeatcount_results", help="Output directory [default: %(default)s]")
    opt.add_argument(
        "-m",
        "--mode",
        choices=["Union", "IntersectionStrict", "IntersectionNotEmpty"],
        default=None,
        help="Overlap set-algebra mode [default: pyfeatcount.ini (Union)]",
    )
    opt.add_argument(
        "-s",
        "--stranded",
        choices=["no", "yes", "reverse", "auto"],
        default=None,
        help="Library strandedness ('no', 'yes', 'reverse', or 'auto') [default: pyfeatcount.ini (auto)]",
    )
    opt.add_argument("-q", "--min-mapq", type=int, default=None, help="Minimum MAPQ threshold [default: 10]")
    opt.add_argument("--min-overlap", type=int, default=None, help="Minimum overlapping bases [default: 1]")
    opt.add_argument("--fraction-overlap", type=float, default=None, help="Minimum overlap fraction [default: 0.0]")
    opt.add_argument(
        "--multimap-mode",
        choices=["none", "all", "fractional", "em"],
        default=None,
        help="Multi-mapping read strategy ('none', 'all', 'fractional', or 'em') [default: none]",
    )
    opt.add_argument("-t", "--feature-type", default=None, help="Annotation feature type [default: exon]")
    opt.add_argument(
        "--filter-strategy",
        choices=["strict", "none"],
        default=None,
        help="Alignment filtering policy [default: strict]",
    )
    opt.add_argument("-T", "--threads", type=int, default=None, help="Worker processes [default: auto]")
    opt.add_argument("--param-dir", default=None, help="Directory containing custom pyfeatcount.ini")
    opt.add_argument("--dryrun", action="store_true", default=False, help="Simulate run without reading BAMs")
    return parser


def run_pyfeatcount_subcommand(args: argparse.Namespace, pyseqrna_logger) -> int:
    """Execute ``pyseqrna pyfeatcount`` and export ``Raw_Counts.tsv``, ``Raw_Counts.xlsx``, and QC tables."""
    from ...modules.quantification.pyfeatcount import OverlapMode, PyFeatCountQuantifier

    bam_map = resolve_direct_bam_inputs(args.bams, args.bam_dir, dryrun=args.dryrun)
    outdir = Path(args.outdir)
    if not args.dryrun:
        outdir.mkdir(parents=True, exist_ok=True)

    quantifier = PyFeatCountQuantifier(
        bam_dict=bam_map,
        annotation_file=args.annotation,
        out_dir=str(outdir),
        param_dir=args.param_dir,
        overlap_mode=OverlapMode(args.mode) if args.mode else None,
        stranded=args.stranded,
        min_mapping_quality=args.min_mapq,
        min_overlap=args.min_overlap,
        fraction_overlap=args.fraction_overlap,
        multi_mapping_mode=args.multimap_mode,
        feature_type=args.feature_type,
        filter_strategy=args.filter_strategy,
        cpu_threads=args.threads,
        dryrun=args.dryrun,
        logger=pyseqrna_logger.logger if pyseqrna_logger is not None else None,
    )
    count_df = quantifier.run()
    if not args.dryrun and not count_df.empty:
        tsv_out = outdir / "Raw_Counts.tsv"
        count_df.to_csv(tsv_out, sep="\t", index=False)
        if pyseqrna_logger is not None:
            pyseqrna_logger.info(f"Saved PyFeatCount TSV matrix to: {tsv_out}")
    return 0


__author__ = "Naveen Duhan"
