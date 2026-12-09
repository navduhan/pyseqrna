#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Standalone Pipeline-Stage Subcommand Parsers

This module provides argument parsers, input validators, and condition-comparison
inference utilities for standalone PySeqRNA stage subcommands (``diffexp``,
``alignment``, ``quantification``, ``normalization``, ``visualization``, and
``annotation``).

Features:
    - Standalone ``ArgumentParser`` builders for each major RNA-seq workflow stage
    - Mutual-exclusion and dependency validation for stage-specific CLI inputs
    - Deterministic pairwise contrast inference from sample condition labels

Dependencies:
    - Python packages: argparse, itertools, sys, textwrap, typing
    - Internal modules: pyseqrna.__version__

Classes / Functions / Exceptions:
    - StageParsersMixin: Mixin supplying standalone stage parser builders and validators.

:Created: November 12, 2024
:Updated: November 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import sys
from itertools import combinations
from textwrap import dedent
from typing import Iterable, List

from pyseqrna.__version__ import __version__
from .main_parser import CleanHelpFormatter

_BOOL_OPT = argparse.BooleanOptionalAction


class StageParsersMixin:
    """Mixin providing standalone pipeline-stage subcommand parsers and validation methods."""

    def create_diffexp_parser(self) -> argparse.ArgumentParser:
        """Create a parser for the standalone differential expression subcommand."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna diffexp",
            usage=(
                "pyseqrna diffexp --counts COUNTS "
                "(--sample-info SAMPLE_INFO | --input-file INPUT_FILE --samples-path SAMPLES_PATH) [options]"
            ),
            description=dedent("""\
                Run differential expression analysis without running the full pipeline.

                You can provide sample metadata in one of two ways:
                  1. Direct metadata mode: use --sample-info with a table containing a 'condition' column
                  2. PySeqRNA sample-sheet mode: use --input-file and --samples-path to infer conditions/comparisons
            """),
            epilog=dedent("""\
                Examples:
                  pyseqrna diffexp --counts Raw_Counts.xlsx --sample-info samples.tsv --outdir diffexp_out
                  pyseqrna diffexp --counts Raw_Counts.xlsx --sample-info samples.tsv --comparisons M1-A1,V1-A1
            """),
            formatter_class=CleanHelpFormatter,
        )

        required = parser.add_argument_group("Required")
        required.add_argument("--counts", required=True, help="Count matrix file (.xlsx, .csv, .tsv, .txt)")

        input_mode = parser.add_argument_group("Input Mode")
        input_mode.add_argument(
            "--sample-info", dest="sample_info_file", default=None, help="Metadata file with 'condition' column"
        )
        input_mode.add_argument("--input-file", dest="input_file", default=None, help="PySeqRNA sample sheet")
        input_mode.add_argument(
            "--samples-path", dest="samples_path", default=None, help="Samples directory used with --input-file"
        )

        an = parser.add_argument_group("Analysis")
        an.add_argument("--comparisons", default=None, help="Comma-separated comparisons like M1-A1,V1-A1")
        an.add_argument("--outdir", default="pyseqrna_diffexp_results", help="Output directory [default: %(default)s]")
        an.add_argument(
            "--diffexp-tool",
            choices=["pydiffexp", "deseq2", "edger"],
            default="pydiffexp",
            help="DE tool [default: %(default)s]",
        )
        an.add_argument(
            "--diffexp-normalization",
            choices=["median_ratio", "poscounts", "iterative", "tmm", "tmmwsp", "upper_quartile", "total_count"],
            default="median_ratio",
            help="PyDiffExp normalization strategy [default: %(default)s]",
        )
        an.add_argument(
            "--diffexp-abundance",
            choices=["base_mean", "ave_log_cpm"],
            default="base_mean",
            help="Abundance summary [default: %(default)s]",
        )
        an.add_argument(
            "--diffexp-dispersion",
            choices=["map", "tagwise", "trended", "common", "ql", "fixed_bcv"],
            default="map",
            help="PyDiffExp dispersion estimator [default: %(default)s]",
        )
        an.add_argument(
            "--diffexp-test",
            choices=["wald", "lrt", "qlf", "treat"],
            default="wald",
            help="PyDiffExp GLM test [default: %(default)s]",
        )
        an.add_argument(
            "--diffexp-shrinkage",
            choices=["none", "cauchy", "normal"],
            default="none",
            help="EB log2FC shrinkage [default: %(default)s]",
        )
        an.add_argument(
            "--diffexp-filter-by-expr",
            action=_BOOL_OPT,
            default=False,
            help="Apply group-aware CPM filtering [default: %(default)s]",
        )
        an.add_argument("--gene-column", default="Gene", help="Gene ID column name in the count matrix [default: %(default)s]")
        an.add_argument(
            "--fdr-threshold", type=float, default=0.05, help="False Discovery Rate (FDR) threshold [default: %(default)s]"
        )
        an.add_argument(
            "--fold-threshold",
            type=float,
            default=2.0,
            help="Fold-change threshold (converted to log2) [default: %(default)s]",
        )
        an.add_argument(
            "--subset", action="store_true", default=False, help="Subset count data for each comparison [default: %(default)s]"
        )

        ann = parser.add_argument_group("Annotation")
        ann.add_argument("--species", type=str, default=None, help="Species name for gene annotation, e.g. athaliana")
        ann.add_argument(
            "--organism-type",
            choices=["auto", "plants", "animals", "fungi", "protists", "metazoa"],
            default="plants",
            help="Type of organism [default: %(default)s]",
        )
        ann.add_argument(
            "--add-gene-names",
            action=_BOOL_OPT,
            default=True,
            help="Disable adding gene names and descriptions [enabled by default]",
        )
        ann.add_argument("--feature-file", dest="feature_file", default=None, help="Optional GFF/GTF file to enrich DE tables")
        ann.add_argument(
            "--source", choices=["ENSEMBL", "NCBI"], default="ENSEMBL", help="Annotation source mode [default: %(default)s]"
        )
        ann.add_argument("--ensembl-assembly", default=None, help="Optional Ensembl assembly name or GCA accession")
        ann.add_argument(
            "--ensembl-version", default="default", help="Ensembl FTP version ('default', 'latest', 'ask', YYYY_MM)"
        )
        ann.add_argument("--xref-file", default=None, help="Optional local path or HTTPS URL to an Ensembl xref.tsv.gz file")

        rt = parser.add_argument_group("Runtime")
        rt.add_argument(
            "--paired",
            action="store_true",
            default=False,
            help="Treat --input-file as paired-end input [default: %(default)s]",
        )
        rt.add_argument("--dryrun", action="store_true", default=False, help="Run in dry-run mode [default: %(default)s]")
        rt.add_argument("--param-dir", default=None, help="Custom parameter directory path [default: use package defaults]")

        misc = parser.add_argument_group("Misc")
        misc.add_argument(
            "--organism", action="store_true", help="Display supported organisms for functional annotation and exit"
        )
        misc.add_argument(
            "--version", action="version", version=f"pyseqrna diffexp (version {__version__})", help="Show version and exit"
        )
        return parser

    def parse_diffexp_args(self) -> argparse.Namespace:
        """Parse arguments for the standalone differential expression subcommand."""
        parser = self.create_diffexp_parser()
        args = parser.parse_args(sys.argv[2:])
        self._validate_diffexp_args(parser, args)
        return args

    def create_alignment_parser(self) -> argparse.ArgumentParser:
        """Create parser for the standalone alignment subcommand."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna alignment",
            usage="pyseqrna alignment --input-file INPUT_FILE --samples-path SAMPLES_PATH --reference-genome FASTA [options]",
            description="Run read alignment without running the full PySeqRNA pipeline.",
            epilog=(
                "Examples:\n"
                "  pyseqrna alignment --input-file input_samples.txt --samples-path data --reference-genome tair10.fasta\n"
            ),
            formatter_class=CleanHelpFormatter,
        )

        req = parser.add_argument_group("Required")
        req.add_argument("--input-file", required=True, help="PySeqRNA sample sheet containing sample and FASTQ information")
        req.add_argument("--samples-path", required=True, help="Directory containing FASTQ files referenced by --input-file")
        req.add_argument("--reference-genome", required=True, help="Reference genome FASTA file")

        al = parser.add_argument_group("Alignment")
        al.add_argument("--feature-file", default=None, help="Optional GFF/GTF annotation file used during index building")
        al.add_argument(
            "--alignment-tool",
            choices=["star", "hisat2", "bowtie2", "bwa", "minimap2"],
            default="star",
            help="Aligner [default: %(default)s]",
        )
        al.add_argument("--outdir", default="pyseqrna_alignment_results", help="Output directory [default: %(default)s]")
        al.add_argument(
            "--skip-stats", action="store_true", default=False, help="Skip alignment statistics [default: %(default)s]"
        )
        al.add_argument(
            "--alignment-stats-source",
            choices=["auto", "logs", "bam"],
            default="auto",
            help="Alignment stats source [default: %(default)s]",
        )
        al.add_argument(
            "--run-quality",
            action="store_true",
            default=False,
            help="Run quality control before alignment [default: %(default)s]",
        )
        al.add_argument(
            "--run-trimming", action="store_true", default=False, help="Run trimming before alignment [default: %(default)s]"
        )
        al.add_argument(
            "--run-quality-trimming",
            action="store_true",
            default=False,
            help="Run pre-QC, trimming, and post-QC [default: %(default)s]",
        )
        al.add_argument(
            "--quality-trim", action=_BOOL_OPT, default=True, help="Disable FastQC on trimmed reads [enabled by default]"
        )
        al.add_argument(
            "--quality-tool", choices=["fastqc"], default="fastqc", help="Quality-control tool [default: %(default)s]"
        )
        al.add_argument(
            "--trimming-tool",
            choices=["trim_galore", "trimmomatic", "flexbar"],
            default="trim_galore",
            help="Trimmer [default: %(default)s]",
        )
        al.add_argument("--trimmed-dir", default=None, help="Directory containing existing trimmed FASTQ files to align")
        al.add_argument(
            "--trimmed-pattern-r1", default=None, help="Custom paired R1 pattern relative to --trimmed-dir using {sample}"
        )
        al.add_argument(
            "--trimmed-pattern-r2", default=None, help="Custom paired R2 pattern relative to --trimmed-dir using {sample}"
        )
        al.add_argument(
            "--trimmed-pattern-single", default=None, help="Custom single-end pattern relative to --trimmed-dir using {sample}"
        )

        rt = parser.add_argument_group("Runtime")
        rt.add_argument("--paired", action="store_true", default=False, help="Force paired-end parsing [default: %(default)s]")
        rt.add_argument("--threads", type=int, default=1, help="CPU threads to use [default: %(default)s]")
        rt.add_argument(
            "--dryrun", action="store_true", default=False, help="Print commands without executing [default: %(default)s]"
        )
        rt.add_argument("--param-dir", default=None, help="Custom parameter directory path [default: use package defaults]")
        rt.add_argument(
            "--slurm", action="store_true", default=False, help="Submit alignment jobs through SLURM [default: %(default)s]"
        )
        rt.add_argument(
            "--slurm-partition", dest="slurm_partition", default="compute", help="SLURM partition [default: %(default)s]"
        )
        rt.add_argument("--slurm-account", dest="slurm_account", default="", help="SLURM account to charge [default: none]")
        rt.add_argument("--slurm-time", dest="slurm_time", default="24:00:00", help="SLURM time limit [default: %(default)s]")
        rt.add_argument("--slurm-memory", dest="slurm_memory", default=None, help="SLURM memory in GB [default: 16]")
        rt.add_argument("--slurm-email", dest="slurm_email", default="", help="SLURM notification email [default: none]")
        rt.add_argument("--slurm-qos", dest="slurm_qos", default="", help="SLURM Quality of Service [default: none]")
        rt.add_argument(
            "--version", action="version", version=f"pyseqrna alignment (version {__version__})", help="Show version and exit"
        )
        return parser

    def parse_alignment_args(self) -> argparse.Namespace:
        """Parse arguments for the standalone alignment subcommand."""
        parser = self.create_alignment_parser()
        return parser.parse_args(sys.argv[2:])

    def create_quantification_parser(self) -> argparse.ArgumentParser:
        """Create parser for the standalone quantification subcommand."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna quantification",
            usage="pyseqrna quantification --input-file INPUT_FILE --samples-path SAMPLES_PATH --feature-file GFF --alignment-dir DIR [options]",
            description="Run gene and optional multimapped-group quantification from aligned BAM files.",
            epilog=(
                "Examples:\n"
                "  pyseqrna quantification --input-file input_samples.txt --samples-path data --feature-file tair10.gff --alignment-dir run/2.Alignment\n"
            ),
            formatter_class=CleanHelpFormatter,
        )

        req = parser.add_argument_group("Required")
        req.add_argument("--input-file", required=True, help="PySeqRNA sample sheet used to identify sample IDs")
        req.add_argument("--samples-path", required=True, help="Directory containing files referenced by --input-file")
        req.add_argument("--feature-file", required=True, help="GFF/GTF annotation file")
        req.add_argument("--alignment-dir", required=True, help="Directory containing BAM files or PySeqRNA alignment folders")

        q = parser.add_argument_group("Quantification")
        q.add_argument(
            "--quant-method",
            "-Q",
            choices=["pyfeatcount", "featureCounts", "featurecounts", "htseq"],
            default="pyfeatcount",
            help="Quantification method [default: %(default)s]",
        )
        q.add_argument("--outdir", default="pyseqrna_quantification_results", help="Output directory [default: %(default)s]")
        q.add_argument(
            "--alignment-tool",
            choices=["star", "hisat2", "bowtie2", "bwa", "minimap2"],
            default=None,
            help="Aligner [default: auto-scan]",
        )
        q.add_argument("--bam-pattern", default=None, help="Custom BAM pattern relative to --alignment-dir using {sample}")
        q.add_argument(
            "--skip-unique-counts",
            action="store_true",
            default=False,
            help="Skip normal gene count quantification [default: %(default)s]",
        )
        q.add_argument(
            "--quant-overlap-mode",
            choices=["Union", "IntersectionStrict", "IntersectionNotEmpty"],
            default=None,
            help="PyFeatCount overlap mode",
        )
        q.add_argument(
            "--quant-stranded", choices=["no", "yes", "reverse", "auto"], default=None, help="PyFeatCount strandedness"
        )
        q.add_argument("--quant-min-mapq", type=int, default=None, help="Minimum MAPQ score for PyFeatCount")
        q.add_argument(
            "--quant-multimap-mode",
            choices=["none", "all", "fractional", "em"],
            default=None,
            help="PyFeatCount multi-mapping mode",
        )
        q.add_argument(
            "--run-multimapped-groups",
            action="store_true",
            default=False,
            help="Run multimapped groups analysis [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-min-count",
            type=int,
            default=100,
            help="Minimum read count per sample for MMG filtering [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-percent-sample",
            type=float,
            default=0.5,
            help="Minimum fraction of samples meeting min_count [default: %(default)s]",
        )
        q.add_argument(
            "--reference-genome", default=None, help="Optional reference genome FASTA for MMG sequence/FASTA extraction"
        )
        q.add_argument(
            "--mmg-feature", default="exon", help="Feature granularity for MMGs ('exon' or 'gene') [default: %(default)s]"
        )
        q.add_argument(
            "--mmg-stranded",
            choices=["no", "yes", "reverse"],
            default="no",
            help="MMG strand specificity [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-export-fasta",
            action=_BOOL_OPT,
            default=True,
            help="Disable MMG FASTA/BED sequence export [enabled by default]",
        )
        q.add_argument(
            "--mmg-min-overlap",
            type=int,
            default=1,
            help="Minimum overlapping bases for MMG read assignment [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-fraction-overlap",
            type=float,
            default=0.0,
            help="Minimum fraction of aligned bases overlapping [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-no-ambiguous-unique",
            action="store_true",
            default=False,
            help="Exclude multi-gene unique reads [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-no-collapse-contained",
            action="store_true",
            default=False,
            help="Do not collapse nested MMGs [default: %(default)s]",
        )

        rt = parser.add_argument_group("Runtime")
        rt.add_argument("--paired", action="store_true", default=False, help="Force paired-end parsing [default: %(default)s]")
        rt.add_argument("--threads", type=int, default=1, help="CPU threads to use [default: %(default)s]")
        rt.add_argument("--memory", type=int, default=16, help="Memory in GB [default: %(default)s]")
        rt.add_argument(
            "--dryrun", action="store_true", default=False, help="Print planned work without executing [default: %(default)s]"
        )
        rt.add_argument("--param-dir", default=None, help="Custom parameter directory path [default: use package defaults]")
        rt.add_argument(
            "--slurm",
            action="store_true",
            default=False,
            help="Submit quantification jobs through SLURM [default: %(default)s]",
        )
        rt.add_argument(
            "--slurm-partition", dest="slurm_partition", default="compute", help="SLURM partition [default: %(default)s]"
        )
        rt.add_argument("--slurm-account", dest="slurm_account", default="", help="SLURM account to charge [default: none]")
        rt.add_argument("--slurm-time", dest="slurm_time", default="24:00:00", help="SLURM time limit [default: %(default)s]")
        rt.add_argument("--slurm-memory", dest="slurm_memory", default=None, help="SLURM memory in GB [default: --memory]")
        rt.add_argument("--slurm-email", dest="slurm_email", default="", help="SLURM notification email [default: none]")
        rt.add_argument("--slurm-qos", dest="slurm_qos", default="", help="SLURM Quality of Service [default: none]")
        rt.add_argument(
            "--version",
            action="version",
            version=f"pyseqrna quantification (version {__version__})",
            help="Show version and exit",
        )
        return parser

    def parse_quantification_args(self) -> argparse.Namespace:
        """Parse arguments for the standalone quantification subcommand."""
        parser = self.create_quantification_parser()
        args = parser.parse_args(sys.argv[2:])
        self._validate_quantification_args(parser, args)
        return args

    def create_normalization_parser(self) -> argparse.ArgumentParser:
        """Create parser for the standalone normalization subcommand."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna normalization",
            usage="pyseqrna normalization --counts COUNTS [options]",
            description="Run count normalization (CPM, RPKM, TPM, FPKM, median_ratio, or TMM) standalone.",
            epilog="Examples:\n  pyseqrna normalization --counts Raw_Counts.xlsx --normalization-method cpm\n",
            formatter_class=CleanHelpFormatter,
        )

        req = parser.add_argument_group("Required")
        req.add_argument("--counts", required=True, help="Count matrix file (.xlsx, .csv, .tsv, .txt)")

        an = parser.add_argument_group("Normalization")
        an.add_argument(
            "--normalization-method",
            choices=["cpm", "rpkm", "tpm", "fpkm", "median_ratio", "tmm"],
            default="rpkm",
            help="Normalization method [default: %(default)s]",
        )
        an.add_argument("--feature-file", default=None, help="GFF/GTF annotation file required for rpkm, tpm, and fpkm")
        an.add_argument("--gene-column", default="Gene", help="Gene ID column name in the count matrix [default: %(default)s]")
        an.add_argument("--outdir", default="pyseqrna_normalization_results", help="Output directory [default: %(default)s]")
        an.add_argument(
            "--skip-plots",
            action="store_true",
            default=False,
            help="Skip raw-vs-normalized comparison plots [default: %(default)s]",
        )
        an.add_argument(
            "--no-save",
            action="store_true",
            default=False,
            help="Run normalization without saving counts [default: %(default)s]",
        )

        rt = parser.add_argument_group("Runtime")
        rt.add_argument("--dryrun", action="store_true", default=False, help="Run in dry-run mode [default: %(default)s]")
        rt.add_argument(
            "--version",
            action="version",
            version=f"pyseqrna normalization (version {__version__})",
            help="Show version and exit",
        )
        return parser

    def parse_normalization_args(self) -> argparse.Namespace:
        """Parse arguments for the standalone normalization subcommand."""
        parser = self.create_normalization_parser()
        args = parser.parse_args(sys.argv[2:])
        self._validate_normalization_args(parser, args)
        return args

    def create_visualization_parser(self) -> argparse.ArgumentParser:
        """Create parser for the standalone visualization subcommand."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna visualization",
            usage="pyseqrna visualization [--normalized-counts FILE] [--de-results FILE] [options]",
            description="Generate PySeqRNA PCA, t-SNE, volcano, MA, DEG heatmap, Venn, and UpSet plots standalone.",
            epilog="Examples:\n  pyseqrna visualization --de-results All_gene_expression.xlsx --normalized-counts RPKM_normalized_counts.xlsx\n",
            formatter_class=CleanHelpFormatter,
        )

        inp = parser.add_argument_group("Inputs")
        inp.add_argument("--normalized-counts", default=None, help="Normalized count matrix for PCA/t-SNE and MA plots")
        inp.add_argument(
            "--de-results", default=None, help="Differential expression results file, usually All_gene_expression.xlsx"
        )
        inp.add_argument("--filtered-degs", default=None, help="Filtered DEG workbook for Venn/UpSet-style plots")
        inp.add_argument("--input-file", default=None, help="Optional PySeqRNA sample sheet for sample condition labels")
        inp.add_argument("--samples-path", default=None, help="Samples directory used with --input-file")

        pl = parser.add_argument_group("Plot Options")
        pl.add_argument("--outdir", default="pyseqrna_visualization_results", help="Output directory [default: %(default)s]")
        pl.add_argument("--fold-threshold", type=float, default=2.0, help="Fold-change threshold [default: %(default)s]")
        pl.add_argument("--fdr-threshold", type=float, default=0.05, help="FDR/p-value threshold [default: %(default)s]")
        pl.add_argument("--no-venn", action="store_true", default=False, help="Skip Venn plots [default: %(default)s]")
        pl.add_argument(
            "--no-upset", action="store_true", default=False, help="Skip UpSet-style intersection plot [default: %(default)s]"
        )
        pl.add_argument("--venn-comparisons", default=None, help="Comma-separated list of 2-4 comparisons for one Venn plot")
        pl.add_argument(
            "--venn-label", choices=["updown", "total"], default="updown", help="Venn labels [default: %(default)s]"
        )

        rt = parser.add_argument_group("Runtime")
        rt.add_argument(
            "--paired",
            action="store_true",
            default=False,
            help="Paired-end parsing when using --input-file [default: %(default)s]",
        )
        rt.add_argument("--dryrun", action="store_true", default=False, help="Run in dry-run mode [default: %(default)s]")
        rt.add_argument(
            "--version",
            action="version",
            version=f"pyseqrna visualization (version {__version__})",
            help="Show version and exit",
        )
        return parser

    def parse_visualization_args(self) -> argparse.Namespace:
        """Parse arguments for the standalone visualization subcommand."""
        parser = self.create_visualization_parser()
        args = parser.parse_args(sys.argv[2:])
        self._validate_visualization_args(parser, args)
        return args

    def create_annotation_parser(self) -> argparse.ArgumentParser:
        """Create parser for the standalone functional annotation subcommand."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna annotation",
            usage="pyseqrna annotation (--species SPECIES | --gmt-file GMT | --gaf-file GAF) (--gene-files FILES | --deg-dir DIR) [options]",
            description="Run functional annotation (GO, KEGG, Reactome, InterPro, Anatomy ORA) standalone.",
            epilog="Examples:\n  pyseqrna annotation --species athaliana --gene-files diff_genes/GA-GB.txt --go --kegg\n",
            formatter_class=CleanHelpFormatter,
        )

        inp = parser.add_argument_group("Inputs")
        inp.add_argument("--gene-files", default=None, help="Comma-separated gene/DEG files")
        inp.add_argument("--deg-dir", default=None, help="Directory containing .txt, .csv, .tsv, or .xlsx gene/DEG files")
        inp.add_argument("--species", default=None, help="Species identifier (e.g., athaliana, ath, 3702, hsapiens)")
        inp.add_argument(
            "--organism-type",
            choices=["auto", "plants", "animals", "fungi", "protists", "metazoa"],
            default="auto",
            help="Division",
        )
        inp.add_argument(
            "--key-type", choices=["ensembl", "ncbi", "kegg_rest", "gmt", "gaf"], default="ensembl", help="Gene ID source"
        )
        inp.add_argument("--taxid", default=None, help="Optional NCBI Taxonomy ID (auto-resolved for supported species)")
        inp.add_argument("--kegg-species", default=None, help="Optional 3/4-letter KEGG organism code (e.g., ath, hsa)")
        inp.add_argument(
            "--gff", default=None, help="Optional GFF/GTF file for assembly auto-detection, exon lengths, or NCBI mapping"
        )
        inp.add_argument("--ensembl-assembly", default=None, help="Optional Ensembl assembly name or GCA accession")
        inp.add_argument(
            "--ensembl-version", default="default", help="Ensembl FTP geneset version ('default', 'latest', 'ask', YYYY_MM)"
        )
        inp.add_argument("--xref-file", default=None, help="Optional local path or HTTPS URL to an Ensembl xref.tsv.gz file")
        inp.add_argument(
            "--background-file",
            default=None,
            help="Optional expressed/tested background gene list or All_gene_expression file",
        )
        inp.add_argument("--gmt-file", default=None, help="Optional custom GMT file for offline enrichment")
        inp.add_argument("--gaf-file", default=None, help="Optional custom GAF file for offline GO enrichment")
        inp.add_argument("--go-obo-file", default=None, help="Optional go-basic.obo file for GO DAG propagation")
        inp.add_argument("--cache-dir", default=None, help="Optional local cache directory for annotations")

        an = parser.add_argument_group("Annotation")
        an.add_argument("--go", action="store_true", default=False, help="Run Gene Ontology enrichment [default: %(default)s]")
        an.add_argument(
            "--kegg", action="store_true", default=False, help="Run KEGG pathway enrichment [default: %(default)s]"
        )
        an.add_argument(
            "--reactome",
            action="store_true",
            default=False,
            help="Run Reactome / Plant Reactome enrichment [default: %(default)s]",
        )
        an.add_argument(
            "--interpro",
            action="store_true",
            default=False,
            help="Run InterPro / Pfam domain enrichment [default: %(default)s]",
        )
        an.add_argument(
            "--anatomy",
            action="store_true",
            default=False,
            help="Run Anatomy / Plant Structure Ontology enrichment [default: %(default)s]",
        )
        an.add_argument(
            "--go-evidence",
            choices=["all", "experimental", "curated"],
            default="all",
            help="GO evidence filter [default: %(default)s]",
        )
        an.add_argument(
            "--go-test-method",
            choices=["hypergeom", "wallenius"],
            default="hypergeom",
            help="GO ORA test method [default: %(default)s]",
        )
        an.add_argument("--outdir", default="pyseqrna_annotation_results", help="Output directory [default: %(default)s]")
        an.add_argument(
            "--go-pvalue-threshold", type=float, default=0.05, help="GO nominal p-value cutoff [default: %(default)s]"
        )
        an.add_argument(
            "--kegg-pvalue-threshold", type=float, default=0.05, help="KEGG nominal p-value cutoff [default: %(default)s]"
        )
        an.add_argument(
            "--go-fdr-threshold", type=float, default=0.05, help="GO Benjamini-Hochberg FDR cutoff [default: %(default)s]"
        )
        an.add_argument(
            "--kegg-fdr-threshold", type=float, default=0.05, help="KEGG Benjamini-Hochberg FDR cutoff [default: %(default)s]"
        )
        an.add_argument(
            "--adjust-method", choices=["fdr_bh", "bonferroni", "fdr_by", "holm"], default="fdr_bh", help="P-value adjustment"
        )
        an.add_argument("--go-simplify", type=float, default=None, help="Optional Jaccard similarity cutoff in (0, 1)")
        an.add_argument(
            "--min-geneset-size", type=int, default=5, help="Minimum annotated gene-set size [default: %(default)s]"
        )
        an.add_argument(
            "--max-geneset-size", type=int, default=500, help="Maximum annotated gene-set size [default: %(default)s]"
        )
        an.add_argument(
            "--plot-type",
            choices=["dotplot", "barplot", "all"],
            default="all",
            help="Annotation plot type [default: %(default)s]",
        )
        an.add_argument("--nrows", type=int, default=20, help="Top terms/pathways to show in plots [default: %(default)s]")
        an.add_argument(
            "--color-by", choices=["logFDR", "logPvalues", "FDR", "Pvalues"], default="logFDR", help="Plot color metric"
        )
        an.add_argument("--no-plots", action="store_true", default=False, help="Skip annotation plots [default: %(default)s]")

        rt = parser.add_argument_group("Runtime")
        rt.add_argument("--dryrun", action="store_true", default=False, help="Run in dry-run mode [default: %(default)s]")
        rt.add_argument(
            "--version", action="version", version=f"pyseqrna annotation (version {__version__})", help="Show version and exit"
        )
        return parser

    def parse_annotation_args(self) -> argparse.Namespace:
        """Parse arguments for the standalone annotation subcommand."""
        parser = self.create_annotation_parser()
        args = parser.parse_args(sys.argv[2:])
        self._validate_annotation_args(parser, args)
        return args

    def _validate_diffexp_args(self, parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
        """Validate differential expression subcommand arguments."""
        has_sample_info = bool(args.sample_info_file)
        has_input_file = bool(args.input_file)
        if has_sample_info == has_input_file:
            parser.error("Provide exactly one of --sample-info or --input-file.")
        if has_input_file and not args.samples_path:
            parser.error("--samples-path is required when using --input-file.")
        if args.comparisons:
            parsed = [item.strip() for item in args.comparisons.split(",") if item.strip()]
            if not parsed:
                parser.error("--comparisons was provided but no valid comparisons were found.")
            args.comparisons = parsed

    def _validate_quantification_args(self, parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
        """Validate quantification subcommand arguments."""
        if args.skip_unique_counts and not args.run_multimapped_groups:
            parser.error("--skip-unique-counts requires --run-multimapped-groups; otherwise there is nothing to run.")
        if args.bam_pattern and "{sample" not in args.bam_pattern:
            parser.error("--bam-pattern must include {sample}, {sample_id}, or {sample_name}.")

    def _validate_normalization_args(self, parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
        """Validate normalization subcommand arguments."""
        if args.normalization_method in {"rpkm", "tpm", "fpkm"} and not args.feature_file:
            parser.error(f"--feature-file is required for {args.normalization_method} normalization.")

    def _validate_visualization_args(self, parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
        """Validate visualization subcommand arguments."""
        if not args.normalized_counts and not args.de_results:
            parser.error("Provide at least one of --normalized-counts or --de-results.")
        if bool(args.input_file) != bool(args.samples_path):
            parser.error("--input-file and --samples-path must be provided together.")

    def _validate_annotation_args(self, parser: argparse.ArgumentParser, args: argparse.Namespace) -> None:
        """Validate annotation subcommand arguments and infer default active databases."""
        if bool(args.gene_files) == bool(args.deg_dir):
            parser.error("Provide exactly one of --gene-files or --deg-dir.")
        if not args.species and not args.gmt_file and not args.gaf_file and not getattr(args, "xref_file", None):
            parser.error("Provide --species, --xref-file, or an offline custom --gmt-file / --gaf-file.")
        if not any(getattr(args, flag, False) for flag in ("go", "kegg", "reactome", "interpro", "anatomy")):
            if args.gaf_file and not args.gmt_file:
                args.go = True
            elif getattr(args, "xref_file", None) and not args.species:
                args.go = args.reactome = args.interpro = args.anatomy = True
            else:
                args.go = args.kegg = True

    @staticmethod
    def infer_comparisons_from_conditions(conditions: Iterable[object]) -> List[str]:
        """Infer ordered pairwise ``A-B`` comparisons from a sequence of condition labels."""
        ordered_conditions: List[str] = []
        seen = set()
        for condition in conditions:
            condition_str = str(condition).strip()
            if condition_str and condition_str not in seen:
                ordered_conditions.append(condition_str)
                seen.add(condition_str)
        return [f"{left}-{right}" for left, right in combinations(ordered_conditions, 2)]


__author__ = "Naveen Duhan"
