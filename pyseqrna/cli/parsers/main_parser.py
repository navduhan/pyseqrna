#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Main Pipeline Argument Parser Builder

This module defines the full-pipeline CLI schema for PySeqRNA, organizing arguments into
logical parameter groups (Required, General, Species, Quality Control, Alignment,
Quantification, Clustering, Co-expression, Differential Expression, Visualization,
Functional Annotation, Report, Computational, Configuration, and SLURM).

Features:
    - Full-pipeline ``argparse.ArgumentParser`` assembly with clear subcommand epilog
    - Organized argument groups matching ``PipelineConfig`` and ``Pipeline`` parameters
    - Required positional argument validation supporting ``--config`` INI defaults and ``--organism``

Dependencies:
    - Python packages: argparse, sys, textwrap
    - Internal modules: pyseqrna.__version__

Classes / Functions / Exceptions:
    - MainParserMixin: Mixin providing main parser creation and argument-group builders.

:Created: May 20, 2021
:Updated: October 14, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import sys
from textwrap import dedent

from pyseqrna.__version__ import __version__
from ..formatter import ModernHelpFormatter

_BOOL_OPT = argparse.BooleanOptionalAction
CleanHelpFormatter = ModernHelpFormatter


class MainParserMixin:
    """Mixin providing main pipeline ``ArgumentParser`` construction and positional validation."""

    parser: argparse.ArgumentParser

    def _create_parser(self) -> argparse.ArgumentParser:
        """Create and configure the main full-pipeline argument parser."""
        parser = argparse.ArgumentParser(
            prog="pyseqrna",
            description=(
                f"PySeqRNA v{__version__} — Python-native gene and gene-group quantification, "
                "differential expression, and assembly-aware annotation for bulk RNA-seq\n"
                "Quality Control • Alignment • PyFeatCount • PyMMG • PyDiffExp • PyCoexpression • Enrichment • Report"
            ),
            usage=(
                "pyseqrna -c input_file.ini [options]\n"
                "       pyseqrna input_file samples_path reference_genome feature_file [options]\n"
                "       pyseqrna <subcommand> [options]"
            ),
            epilog=dedent("""\
                Native Pure-Python Engine Subcommands (run 'pyseqrna <subcommand> --help'):
                  pyfeatcount     Single-pass CIGAR-aware BAM feature & exon quantification
                  pymmg           Multimapped gene-group paralog quantification & FASTA rescue
                  pydiffexp       Negative Binomial & Quasi-Likelihood differential expression
                  pycoexpression  Gene co-expression module clustering & trajectory plotting

                Standalone Pipeline Stage Subcommands:
                  alignment       Run read alignment standalone
                  annotation      Run functional annotation enrichment (GO/KEGG/Reactome/InterPro/PO)
                  clustering      Run sample similarity clustering standalone
                  diffexp         Run differential expression stage standalone
                  normalization   Run count normalization standalone
                  quantification  Run gene expression quantification stage standalone
                  report          Generate comprehensive HTML/MD/JSON/DOCX/PDF report standalone
                  visualization   Generate analysis plots standalone

                Written by Naveen Duhan (naveen.duhan@usu.edu),
                Kaundal Artificial Intelligence & Advanced Bioinformatics Lab (KAABiL), Utah State University,
                Released under the terms of GNU General Public License v3
            """),
            formatter_class=CleanHelpFormatter,
        )

        self._add_mandatory_arguments(parser)
        self._add_general_arguments(parser)
        self._add_species_arguments(parser)
        self._add_quality_control_arguments(parser)
        self._add_alignment_arguments(parser)
        self._add_quantification_arguments(parser)
        self._add_differential_expression_arguments(parser)
        self._add_visualization_arguments(parser)
        self._add_functional_annotation_arguments(parser)
        self._add_report_arguments(parser)
        self._add_computational_arguments(parser)
        self._add_configuration_arguments(parser)
        self._add_slurm_arguments(parser)
        return parser

    def _add_mandatory_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add mandatory positional arguments when ``--organism`` is not requested."""
        if "--organism" not in sys.argv:
            mandatory = parser.add_argument_group("Required Arguments")
            mandatory.add_argument("input_file", type=str, nargs="?", help="Tab-delimited file containing sample information")
            mandatory.add_argument("samples_path", type=str, nargs="?", help="Directory containing raw reads")
            mandatory.add_argument("reference_genome", type=str, nargs="?", help="Path to the reference genome file")
            mandatory.add_argument("feature_file", type=str, nargs="?", help="Path to the GTF/GFF file")

    def _add_general_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add general execution and output arguments to the main parser."""
        g = parser.add_argument_group("General Arguments")
        g.add_argument(
            "--outdir", default="pySeqRNA_results", help="Output directory name to store results [default: %(default)s]"
        )
        g.add_argument(
            "--dryrun", action="store_true", default=False, help="Run in dry-run mode (no execution) [default: %(default)s]"
        )
        g.add_argument(
            "--force",
            action="store_true",
            default=False,
            help="Force overwrite existing output directory [default: %(default)s]",
        )
        g.add_argument(
            "--paired", action=_BOOL_OPT, default=False, help="Enable paired-end mode for analysis [default: %(default)s]"
        )
        g.add_argument(
            "--version",
            action="version",
            version=f"pyseqrna (version {__version__})",
            help="Show version information and exit",
        )
        g.add_argument(
            "--organism", action="store_true", help="Display supported organisms for functional annotation and exit"
        )

    def _add_species_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add species and annotation database arguments to the main parser."""
        sp = parser.add_argument_group("Species and Gene Annotation Arguments")
        sp.add_argument(
            "--species",
            type=str,
            default=None,
            help="Species name for functional annotation (e.g., athaliana). Use --organism to see supported species.",
        )
        sp.add_argument(
            "--organism-type",
            choices=["auto", "plants", "animals", "fungi", "protists", "metazoa"],
            default="plants",
            help="Organism division (auto-detected for known species codes) [default: %(default)s]",
        )
        sp.add_argument(
            "--source",
            choices=["ENSEMBL", "NCBI"],
            default="ENSEMBL",
            help="Source database for reference and feature files [default: %(default)s]",
        )
        sp.add_argument(
            "--taxid", type=str, default=None, help="Optional NCBI Taxonomy ID (auto-resolved for supported species)"
        )
        sp.add_argument(
            "--kegg-species",
            type=str,
            default=None,
            help="Optional 3/4-letter KEGG organism code, e.g. ath, hsa, mmu (auto-resolved for supported species)",
        )
        sp.add_argument(
            "--ensembl-assembly",
            type=str,
            default=None,
            help="Optional Ensembl assembly name or GCA accession (e.g., TAIR10, GRCh38.p14, GCA_000001735.1)",
        )
        sp.add_argument(
            "--ensembl-version",
            type=str,
            default="default",
            help=(
                "Ensembl FTP geneset version: 'default' (canonical reference), 'latest', 'ask' (interactive prompt), "
                "or a specific YYYY_MM / provider/YYYY_MM release (e.g. 2010_09, 2024_12) [default: %(default)s]"
            ),
        )
        sp.add_argument(
            "--xref-file",
            type=str,
            default=None,
            help="Optional local path or HTTPS URL to an Ensembl xref.tsv.gz file for offline/custom runs",
        )

    def _add_quality_control_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add raw/trimmed read quality control and trimming arguments to the main parser."""
        qc = parser.add_argument_group("Quality Control Arguments")
        qc.add_argument("--skip-quality", action="store_true", default=False, help="Skip quality control on raw reads")
        qc.add_argument(
            "--quality-tool",
            type=str,
            default="fastqc",
            choices=["fastqc"],
            help="Quality control tool [default: %(default)s]",
        )
        qc.add_argument(
            "--quality-trim", action=_BOOL_OPT, default=True, help="Disable FastQC on trimmed reads [enabled by default]"
        )
        qc.add_argument("--skip-trim", action="store_true", default=False, help="Skip read trimming")
        qc.add_argument(
            "--trimming-tool",
            choices=["trim_galore", "trimmomatic", "flexbar"],
            default="trim_galore",
            help="Select trimming tool to use [default: %(default)s]",
        )

    def _add_alignment_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add read alignment and StringTie transcript-assembly arguments to the main parser."""
        al = parser.add_argument_group("Alignment Arguments")
        al.add_argument("--skip-alignment", action="store_true", default=False, help="Skip read alignment")
        al.add_argument(
            "--alignment-tool",
            choices=["star", "hisat2", "bowtie2", "bwa", "minimap2"],
            default="star",
            help="Select alignment tool to use [default: %(default)s]",
        )
        al.add_argument(
            "--alignment-stats",
            action=_BOOL_OPT,
            default=True,
            help="Disable alignment statistics generation [enabled by default]",
        )
        al.add_argument(
            "--alignment-stats-source",
            choices=["auto", "logs", "bam"],
            default="auto",
            help="Alignment statistics source: auto uses aligner logs when complete, then falls back to BAM [default: %(default)s]",
        )
        al.add_argument(
            "--run-transcript-assembly",
            action=_BOOL_OPT,
            default=False,
            help="Run StringTie transcript assembly [default: %(default)s]",
        )
        al.add_argument(
            "--transcript-assembler",
            choices=["stringtie"],
            default="stringtie",
            help="Transcript assembler [default: %(default)s]",
        )
        al.add_argument(
            "--stringtie-merge",
            action=_BOOL_OPT,
            default=True,
            help="Disable merging per-sample StringTie assemblies [enabled by default]",
        )
        al.add_argument(
            "--stringtie-estimate-abundance",
            action=_BOOL_OPT,
            default=False,
            help="Run StringTie in abundance-estimation mode with -e [default: %(default)s]",
        )
        al.add_argument(
            "--stringtie-ballgown", action=_BOOL_OPT, default=False, help="Write Ballgown output (-B) [default: %(default)s]"
        )

    def _add_quantification_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add quantification, multimapped groups, normalization, clustering, and co-expression arguments."""
        q = parser.add_argument_group("Quantification Arguments")
        q.add_argument(
            "--quant-method",
            "-Q",
            choices=["pyfeatcount", "featureCounts", "featurecounts", "htseq"],
            default="pyfeatcount",
            help="Quantification method to use: pyfeatcount (default), featureCounts, or htseq.",
        )
        q.add_argument("--skip-quantification", action="store_true", default=False, help="Skip gene expression quantification")
        q.add_argument(
            "--quantification-annotation",
            choices=["reference", "stringtie", "both"],
            default="reference",
            help="Annotation source for count matrices: reference, stringtie, or both [default: %(default)s]",
        )
        q.add_argument(
            "--downstream-count-source",
            choices=["reference", "stringtie"],
            default="reference",
            help="Count matrix used for normalization and differential expression [default: %(default)s]",
        )
        q.add_argument(
            "--quant-overlap-mode",
            choices=["Union", "IntersectionStrict", "IntersectionNotEmpty"],
            default=None,
            help="Overlap mode for PyFeatCount: Union, IntersectionStrict, or IntersectionNotEmpty [default: pyfeatcount.ini]",
        )
        q.add_argument(
            "--quant-stranded",
            choices=["no", "yes", "reverse", "auto"],
            default=None,
            help="Library strandedness for PyFeatCount ('no', 'yes', 'reverse', or 'auto' inference) [default: pyfeatcount.ini]",
        )
        q.add_argument(
            "--quant-min-mapq", type=int, default=None, help="Minimum MAPQ score for PyFeatCount [default: pyfeatcount.ini]"
        )
        q.add_argument(
            "--quant-multimap-mode",
            choices=["none", "all", "fractional", "em"],
            default=None,
            help="Multi-mapping read handling for PyFeatCount ('none', 'all', 'fractional', or 'em') [default: pyfeatcount.ini]",
        )
        q.add_argument(
            "--run-multimapped-groups",
            action=_BOOL_OPT,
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
            "--mmg-feature",
            type=str,
            default="exon",
            help="Feature interval granularity ('exon' or 'gene') [default: %(default)s]",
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
            help="Minimum overlapping bases for MMG read matching [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-fraction-overlap",
            type=float,
            default=0.0,
            help="Minimum aligned base overlap fraction [default: %(default)s]",
        )
        q.add_argument(
            "--mmg-no-ambiguous-unique",
            action="store_true",
            default=False,
            help="Do not include uniquely mapped reads that overlap multiple genes in MMG analysis",
        )
        q.add_argument(
            "--mmg-no-collapse-contained",
            action="store_true",
            default=False,
            help="Do not collapse MMGs wholly contained within larger MMGs",
        )
        q.add_argument("--skip-normalization", action="store_true", default=False, help="Skip count normalization")
        q.add_argument(
            "--normalization-method",
            choices=["cpm", "rpkm", "tpm", "fpkm", "median_ratio", "tmm"],
            default="rpkm",
            help="Normalization method: rpkm (default), cpm, tpm, fpkm, median_ratio, or tmm [default: %(default)s]",
        )
        q.add_argument(
            "--skip-normalization-plots", action="store_true", default=False, help="Skip normalization diagnostic plots"
        )
        self._add_clustering_arguments(parser)
        self._add_coexpression_arguments(parser)

    def _add_clustering_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add sample similarity clustering arguments to the main parser."""
        cl = parser.add_argument_group("Clustering Arguments")
        cl.add_argument(
            "--clustering",
            "--run-clustering",
            dest="run_clustering",
            action=_BOOL_OPT,
            default=True,
            help="Disable sample similarity clustering [enabled by default]",
        )
        cl.add_argument(
            "--cluster-target", choices=["samples"], default="samples", help="Clustering target [default: %(default)s]"
        )
        cl.add_argument(
            "--cluster-method",
            choices=["hierarchical", "kmeans"],
            default="hierarchical",
            help="Clustering method [default: %(default)s]",
        )
        cl.add_argument("--cluster-count", type=int, default=6, help="Number of sample clusters [default: %(default)s]")
        cl.add_argument(
            "--cluster-metric", default="euclidean", help="Distance metric for hierarchical clustering [default: %(default)s]"
        )
        cl.add_argument(
            "--cluster-linkage", default="average", help="Linkage method for hierarchical clustering [default: %(default)s]"
        )
        cl.add_argument(
            "--cluster-top-variable",
            type=int,
            default=1000,
            help="Top variable genes; 0 keeps all genes [default: %(default)s]",
        )
        cl.add_argument(
            "--cluster-scale", choices=["row", "column", "none"], default="row", help="Scaling mode [default: %(default)s]"
        )
        cl.add_argument(
            "--cluster-no-log", action="store_true", default=False, help="Disable log2(x+1) transform before sample clustering"
        )
        cl.add_argument("--cluster-no-heatmap", action="store_true", default=False, help="Skip clustered sample heatmap")
        cl.add_argument("--cluster-cmap", default="vlag", help="Sample clustering heatmap color map [default: %(default)s]")

    def _add_coexpression_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add gene co-expression clustering arguments to the main parser."""
        cx = parser.add_argument_group("Co-expression Arguments")
        cx.add_argument(
            "--coexpression",
            "--run-coexpression",
            dest="run_coexpression",
            action=_BOOL_OPT,
            default=True,
            help="Disable gene co-expression analysis [enabled by default]",
        )
        cx.add_argument(
            "--coexpression-tool",
            choices=["pycoexpression"],
            default="pycoexpression",
            help="Co-expression tool [default: %(default)s]",
        )
        cx.add_argument(
            "--coexpression-tightness",
            type=float,
            default=None,
            help="Outlier correlation scaling factor [default: coexpression.ini]",
        )
        cx.add_argument(
            "--coexpression-k-values",
            default=None,
            help="Number of clusters K or range (e.g. '3 4 5') [default: coexpression.ini]",
        )
        cx.add_argument(
            "--coexpression-outlier",
            type=float,
            default=None,
            help="Z-score distance outlier threshold [default: coexpression.ini]",
        )
        cx.add_argument(
            "--coexpression-cluster-size", type=int, default=None, help="Minimum cluster size [default: coexpression.ini]"
        )
        cx.add_argument(
            "--coexpression-replicates",
            action=_BOOL_OPT,
            default=None,
            help="Collapse replicates by averaging [default: coexpression.ini]",
        )
        cx.add_argument(
            "--coexpression-preprocessing",
            action=_BOOL_OPT,
            default=None,
            help="Apply log2(expr + 1) transform [default: coexpression.ini]",
        )

    def _add_differential_expression_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add differential expression statistical arguments to the main parser."""
        de = parser.add_argument_group("Differential Expression Arguments")
        de.add_argument("--skip-diffexp", action="store_true", default=False, help="Skip differential expression analysis")
        de.add_argument(
            "--diffexp-tool",
            choices=["pydiffexp", "deseq2", "edger"],
            default="pydiffexp",
            help="Differential expression tool: pydiffexp (default), deseq2, or edger [default: %(default)s]",
        )
        de.add_argument(
            "--diffexp-normalization",
            choices=["median_ratio", "poscounts", "iterative", "tmm", "tmmwsp", "upper_quartile", "total_count"],
            default="median_ratio",
            help="PyDiffExp sample normalization strategy [default: %(default)s]",
        )
        de.add_argument(
            "--diffexp-abundance",
            choices=["base_mean", "ave_log_cpm"],
            default="base_mean",
            help="Abundance summary [default: %(default)s]",
        )
        de.add_argument(
            "--diffexp-dispersion",
            choices=["map", "tagwise", "trended", "common", "ql", "fixed_bcv"],
            default="map",
            help="PyDiffExp dispersion estimator [default: %(default)s]",
        )
        de.add_argument(
            "--diffexp-test",
            choices=["wald", "lrt", "qlf", "treat"],
            default="wald",
            help="PyDiffExp GLM test [default: %(default)s]",
        )
        de.add_argument(
            "--diffexp-shrinkage",
            choices=["none", "cauchy", "normal"],
            default="none",
            help="EB log2FC shrinkage [default: %(default)s]",
        )
        de.add_argument(
            "--diffexp-filter-by-expr",
            action=_BOOL_OPT,
            default=False,
            help="Apply group-aware CPM filtering [default: %(default)s]",
        )
        de.add_argument(
            "--fdr-threshold",
            type=float,
            default=0.05,
            help="FDR threshold for differential expression [default: %(default)s]",
        )
        de.add_argument(
            "--fold-threshold",
            type=float,
            default=2.0,
            help="Fold-change threshold (converted to log2) [default: %(default)s]",
        )
        de.add_argument(
            "--pvalue-threshold",
            type=float,
            default=0.05,
            help="P-value threshold for differential expression [default: %(default)s]",
        )
        de.add_argument(
            "--add-gene-names",
            action=_BOOL_OPT,
            default=True,
            help="Do not add gene names/descriptions to DE tables [enabled by default]",
        )
        de.add_argument(
            "--subset", action=_BOOL_OPT, default=False, help="Subset count data for each comparison [default: %(default)s]"
        )

    def _add_functional_annotation_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add GO, KEGG, Reactome, InterPro, Anatomy, and GSEA enrichment arguments."""
        fa = parser.add_argument_group("Functional Annotation Arguments")
        fa.add_argument("--skip-functional-annotation", action="store_true", default=False, help="Skip functional annotation")
        fa.add_argument(
            "--gene-ontology", action=_BOOL_OPT, default=False, help="Enable Gene Ontology enrichment [default: %(default)s]"
        )
        fa.add_argument(
            "--kegg-pathway", action=_BOOL_OPT, default=False, help="Enable KEGG pathway enrichment [default: %(default)s]"
        )
        fa.add_argument(
            "--reactome-pathway",
            action=_BOOL_OPT,
            default=False,
            help="Enable Reactome pathway enrichment [default: %(default)s]",
        )
        fa.add_argument(
            "--interpro-domains",
            action=_BOOL_OPT,
            default=False,
            help="Enable InterPro/Pfam domain enrichment [default: %(default)s]",
        )
        fa.add_argument(
            "--anatomy-ontology", action=_BOOL_OPT, default=False, help="Enable Anatomy/PO enrichment [default: %(default)s]"
        )
        fa.add_argument(
            "--go-evidence",
            choices=["all", "experimental", "curated"],
            default="all",
            help="GO evidence filter [default: %(default)s]",
        )
        fa.add_argument(
            "--go-test-method",
            choices=["hypergeom", "wallenius"],
            default="hypergeom",
            help="GO ORA test method [default: %(default)s]",
        )
        fa.add_argument("--go-pvalue-threshold", type=float, default=0.05, help="GO p-value threshold [default: %(default)s]")
        fa.add_argument(
            "--kegg-pvalue-threshold", type=float, default=0.05, help="KEGG p-value threshold [default: %(default)s]"
        )
        fa.add_argument("--go-fdr-threshold", type=float, default=0.05, help="GO BH FDR threshold [default: %(default)s]")
        fa.add_argument("--kegg-fdr-threshold", type=float, default=0.05, help="KEGG BH FDR threshold [default: %(default)s]")
        fa.add_argument(
            "--enrichment-direction",
            choices=["all", "up_down", "both"],
            default="both",
            help="ORA DEG direction [default: %(default)s]",
        )
        fa.add_argument(
            "--run-gsea",
            action=_BOOL_OPT,
            default=False,
            help="Run Preranked GSEA on full DE rank statistics [default: %(default)s]",
        )
        fa.add_argument(
            "--go-simplify",
            type=float,
            default=None,
            help="Optional Jaccard cutoff in (0, 1) to collapse GO terms [default: None]",
        )
        fa.add_argument(
            "--min-geneset-size", type=int, default=5, help="Minimum background gene-set size [default: %(default)s]"
        )
        fa.add_argument(
            "--max-geneset-size", type=int, default=500, help="Maximum background gene-set size [default: %(default)s]"
        )
        fa.add_argument("--gmt-file", default=None, help="Optional custom GMT gene-set file for offline/non-model enrichment")
        fa.add_argument(
            "--gaf-file", default=None, help="Optional custom GO Annotation File (.gaf/.gaf.gz) for offline GO enrichment"
        )
        fa.add_argument("--go-obo-file", default=None, help="Optional go-basic.obo file for True-Path GO ancestor propagation")
        fa.add_argument(
            "--annotation-cache-dir",
            default=None,
            help="Persistent annotation cache directory [default: ~/.cache/pyseqrna/annotations]",
        )
        fa.add_argument(
            "--enrich-coexpression",
            action=_BOOL_OPT,
            default=False,
            help="Run GO/KEGG on co-expression clusters [default: %(default)s]",
        )
        fa.add_argument(
            "--enrich-mmg", action=_BOOL_OPT, default=False, help="Run GO/KEGG on significant MMGs [default: %(default)s]"
        )

    def _add_visualization_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add full-pipeline visualization arguments to the main parser."""
        vz = parser.add_argument_group("Visualization Arguments")
        vz.add_argument(
            "--pca-plot", dest="pca_plot", action=_BOOL_OPT, default=True, help="Disable PCA plot [enabled by default]"
        )
        vz.add_argument(
            "--tsne-plot", dest="tsne_plot", action=_BOOL_OPT, default=True, help="Disable t-SNE plot [enabled by default]"
        )
        vz.add_argument(
            "--volcano-plot",
            dest="volcano_plot",
            action=_BOOL_OPT,
            default=True,
            help="Disable volcano plots [enabled by default]",
        )
        vz.add_argument(
            "--ma-plot", dest="ma_plot", action=_BOOL_OPT, default=True, help="Disable MA plots [enabled by default]"
        )
        vz.add_argument(
            "--deg-heatmap",
            dest="deg_heatmap",
            action=_BOOL_OPT,
            default=True,
            help="Disable DEG heatmap [enabled by default]",
        )
        vz.add_argument(
            "--heatmap-top-genes", type=int, default=50, help="Top differential genes in DEG heatmap [default: %(default)s]"
        )
        vz.add_argument(
            "--sample-qc-plot", action=_BOOL_OPT, default=True, help="Disable sample QC diagnostic panel [enabled by default]"
        )
        vz.add_argument(
            "--rle-plot", action=_BOOL_OPT, default=True, help="Disable RLE normalization diagnostic plot [enabled by default]"
        )
        vz.add_argument(
            "--de-diagnostic-plots",
            action=_BOOL_OPT,
            default=True,
            help="Disable p-value calibration histograms [enabled by default]",
        )
        vz.add_argument(
            "--volcano-label-top-n", type=int, default=10, help="Top features labeled per volcano plot [default: %(default)s]"
        )
        vz.add_argument(
            "--venn",
            dest="venn",
            action=_BOOL_OPT,
            default=True,
            help="Disable Venn plots from filtered DEGs [enabled by default]",
        )
        vz.add_argument(
            "--upset",
            dest="upset",
            action=_BOOL_OPT,
            default=True,
            help="Disable UpSet DEG intersection plot [enabled by default]",
        )
        vz.add_argument(
            "--upset-min-intersection",
            type=int,
            default=1,
            help="Minimum exact-intersection size in UpSet [default: %(default)s]",
        )
        vz.add_argument(
            "--upset-max-intersections",
            type=int,
            default=30,
            help="Maximum exact intersections in UpSet [default: %(default)s]",
        )
        vz.add_argument(
            "--stringtie-summary-plot",
            action=_BOOL_OPT,
            default=True,
            help="Disable StringTie assembly summary plot [enabled by default]",
        )
        vz.add_argument("--venn-comparisons", default=None, help="Comma-separated list of 2-4 comparisons for one Venn plot")
        vz.add_argument(
            "--venn-label", choices=["updown", "total"], default="updown", help="Venn label mode [default: %(default)s]"
        )

    def _add_report_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add comprehensive report arguments to the main parser."""
        rp = parser.add_argument_group("Report Arguments")
        rp.add_argument("--skip-report", action="store_true", default=False, help="Skip final comprehensive report generation")
        rp.add_argument(
            "--report-formats", default="html,md,json", help="Report formats: html,md,json,docx,pdf [default: %(default)s]"
        )
        rp.add_argument(
            "--report-title", default="PySeqRNA Analysis Report", help="Title used in generated reports [default: %(default)s]"
        )

    def _add_computational_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add computational resource and checkpoint-resume arguments to the main parser."""
        comp = parser.add_argument_group("Computational Arguments")
        comp.add_argument(
            "--threads", type=int, default=None, help="CPU threads to use (auto-detected if omitted) [default: auto-detect]"
        )
        comp.add_argument(
            "--memory", type=int, default=None, help="Memory in GB to use (auto-detected if omitted) [default: auto-detect]"
        )
        comp.add_argument(
            "--local-jobs", type=int, default=1, help="Max sample-level parallel commands in local mode [default: %(default)s]"
        )
        comp.add_argument(
            "--resume",
            choices=[
                "all",
                "quality",
                "quality_trim",
                "trimming",
                "alignment",
                "bam_preparation",
                "alignment_stats",
                "transcript_assembly",
                "quantification",
                "multimapped_groups",
                "normalization",
                "sample_clustering",
                "coexpression",
                "differential",
                "visualization",
                "annotation",
            ],
            default="all",
            help="Resume from a specific stage [default: %(default)s]",
        )
        comp.add_argument(
            "--resume-policy",
            choices=["skip", "rerun", "fail", "prompt"],
            default="skip",
            help="Completed-stage resume policy: skip, rerun, fail, or prompt [default: %(default)s]",
        )

    def _add_configuration_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add configuration file and parameter directory arguments to the main parser."""
        cfg = parser.add_argument_group("Configuration Arguments")
        cfg.add_argument(
            "-c", "--config", dest="run_config", type=str, default=None, help="Run configuration file (INI) [default: None]"
        )
        cfg.add_argument(
            "--config-file", type=str, default=None, help="Custom configuration file path [default: use package defaults]"
        )
        cfg.add_argument(
            "--param-dir", type=str, default=None, help="Custom parameter directory path [default: use package defaults]"
        )

    def _add_slurm_arguments(self, parser: argparse.ArgumentParser) -> None:
        """Add SLURM HPC scheduler arguments to the main parser."""
        sl = parser.add_argument_group("SLURM Arguments")
        sl.add_argument(
            "--slurm", action=_BOOL_OPT, default=False, help="Enable SLURM job scheduling on HPC [default: %(default)s]"
        )
        sl.add_argument(
            "--slurm-partition",
            "--slurm_partition",
            dest="slurm_partition",
            default="compute",
            help="SLURM partition [default: %(default)s]",
        )
        sl.add_argument(
            "--slurm-account",
            "--slurm_account",
            dest="slurm_account",
            default="",
            help="SLURM account to charge for resource usage",
        )
        sl.add_argument(
            "--slurm-time",
            "--slurm_time",
            dest="slurm_time",
            default="24:00:00",
            help="SLURM time limit (HH:MM:SS) [default: %(default)s]",
        )
        sl.add_argument(
            "--slurm-email", "--slurm_email", dest="slurm_email", default="", help="Email address for SLURM job notifications"
        )
        sl.add_argument(
            "--slurm-qos", "--slurm_qos", dest="slurm_qos", default="", help="Set the SLURM Quality of Service (QoS) level"
        )
        sl.add_argument(
            "--slurm-array-max-parallel",
            dest="slurm_array_max_parallel",
            type=int,
            default=10,
            help="Maximum simultaneous tasks for sample-level SLURM arrays [default: %(default)s]",
        )
        sl.add_argument(
            "--slurm-cpus-per-task",
            dest="slurm_cpus_per_task",
            type=int,
            default=0,
            help="CPU cores per sample-level SLURM array task; 0 uses stage-aware defaults [default: %(default)s]",
        )
        sl.add_argument(
            "--slurm-memory-per-task",
            dest="slurm_memory_per_task",
            type=int,
            default=0,
            help="Memory in GB per sample-level SLURM array task; 0 uses stage-aware defaults [default: %(default)s]",
        )
        sl.add_argument(
            "--slurm-wait-timeout-hours",
            dest="slurm_wait_timeout_hours",
            type=float,
            default=72.0,
            help="Maximum hours to wait for blocking internal SLURM jobs before failing [default: %(default)s]",
        )
        sl.add_argument(
            "--slurm-submit-controller",
            dest="slurm_submit_controller",
            action=_BOOL_OPT,
            default=True,
            help="Submit the PySeqRNA coordinator as a SLURM job when launched outside SLURM [enabled by default]",
        )
        sl.add_argument(
            "--slurm-wait-controller",
            dest="slurm_wait_controller",
            action=_BOOL_OPT,
            default=False,
            help="Wait in foreground for the submitted SLURM coordinator job to complete [default: %(default)s]",
        )

    def _validate_required_args(self, args: argparse.Namespace) -> None:
        """Validate required positional arguments unless ``--organism`` is active."""
        required = ["input_file", "samples_path", "reference_genome", "feature_file"]
        missing = [name for name in required if getattr(args, name, None) in (None, "")]
        if missing and "--organism" not in sys.argv:
            if args.run_config:
                self.parser.error(f"Missing required arguments in config: {', '.join(missing)}")
            else:
                self.parser.error(f"Missing required arguments: {', '.join(missing)}")


__author__ = "Naveen Duhan"
