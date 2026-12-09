#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Reporting Constants, Data Models, and Exceptions for PySeqRNA
=============================================================

Defines static stage narratives, filesystem completion evidence tokens, canonical
tool/method explanations, output column glossary descriptions, file pattern labels,
the ``ReportContext`` data container, and ``ReportGenerationError``.

Classes:
    ReportContext - Dataclass encapsulating run paths, checkpoints, and output previews.

Exceptions:
    ReportGenerationError - Exception raised when report generation fails.

:Created: August 1, 2024
:Updated: November 20, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Sequence

import pandas as pd


class ReportGenerationError(Exception):
    """Exception raised when a PySeqRNA run report cannot be generated."""


@dataclass
class ReportContext:
    """Data container holding run metadata, scanned output inventory, and table previews."""

    output_dir: Path
    report_dir: Path
    title: str = "PySeqRNA Analysis Report"
    input_file: Optional[str] = None
    samples_path: Optional[str] = None
    reference_genome: Optional[str] = None
    feature_file: Optional[str] = None
    config: Dict[str, Any] = field(default_factory=dict)
    checkpoint: Dict[str, Any] = field(default_factory=dict)
    sample_table: Optional[pd.DataFrame] = None
    inventory: List[Dict[str, Any]] = field(default_factory=list)
    previews: Dict[str, Dict[str, Any]] = field(default_factory=dict)
    quantitative_tables: Dict[str, Dict[str, Any]] = field(default_factory=dict)


if TYPE_CHECKING:

    class _ReportMixinBase:
        """Static typing protocol base for ReportGenerator mixins."""

        output_dir: Path
        report_dir: Path
        title: str
        input_file: Optional[str]
        samples_path: Optional[str]
        reference_genome: Optional[str]
        feature_file: Optional[str]
        config: Dict[str, Any]
        max_preview_rows: int
        logger: Optional[Any]

        def _log(self, level: str, message: str) -> None:
            """Emit a log message when a logger is configured."""
            ...

        def _stage_summary(self, context: ReportContext) -> List[Dict[str, Any]]:
            """Evaluate completion status and health across pipeline stages."""
            ...

        def _dashboard_metrics(self, context: ReportContext, stage_summary: List[Dict[str, Any]]) -> List[List[str]]:
            """Build top-level run KPI rows."""
            ...

        def _input_summary(self, context: ReportContext) -> Dict[str, Any]:
            """Convert input summary rows into a key-value dictionary."""
            ...

        def _input_rows(self, context: ReportContext) -> List[List[str]]:
            """Assemble ordered [label, value] pairs summarizing run inputs."""
            ...

        def _system_info(self) -> Dict[str, str]:
            """Collect host OS and Python runtime metadata."""
            ...

        def _stage_plots(self, files: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
            """Filter and sort embeddable plot files for a pipeline stage."""
            ...

        def _short_value(self, value: Any, limit: int = 180) -> str:
            """Convert arbitrary values to truncated single-line strings."""
            ...

        def _build_quantitative_tables(self, inventory: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
            """Extract quantitative summary tables per stage from run outputs."""
            ...

        def _stage_deliverable_rollup(
            self,
            context: ReportContext,
            stage_summary: Sequence[Dict[str, Any]],
        ) -> List[List[str]]:
            """Summarize output counts and sizes per stage without raw path spam."""
            ...

        @staticmethod
        def _dataframe_to_html(df: pd.DataFrame) -> str:
            """Render a DataFrame as an escaped HTML table with validated database links."""
            ...

        @staticmethod
        def _dataframe_to_markdown(df: pd.DataFrame) -> str:
            """Render a DataFrame as a GitHub-flavored Markdown table."""
            ...

else:
    _ReportMixinBase = object


STAGE_NARRATIVES: Dict[str, str] = {
    "quality": (
        "Raw read quality control checks FASTQ files for per-base sequence "
        "quality, GC content, sequence duplication, adapter content, and other "
        "common high-throughput sequencing issues."
    ),
    "trimming": (
        "Read trimming removes low-quality bases and adapter sequence before "
        "alignment. The cleaned reads produced here are normally used by the "
        "alignment stage."
    ),
    "quality_trim": (
        "Post-trimming quality control repeats quality assessment after read "
        "cleaning so the user can confirm that trimming improved or preserved "
        "read quality."
    ),
    "alignment": (
        "Alignment maps cleaned sequencing reads to the reference genome and "
        "produces coordinate-sorted or unsorted BAM alignments."
    ),
    "bam_preparation": (
        "BAM preparation verifies coordinate sorting and builds BAI index files "
        "required for rapid random-access quantification and visualization."
    ),
    "alignment_stats": (
        "Alignment statistics summarize total, uniquely mapped, multi-mapped, "
        "and unmapped read proportions across all samples."
    ),
    "transcript_assembly": (
        "Transcript assembly reconstructs sample-level transcript models from "
        "prepared BAM files and can merge StringTie assemblies into a combined "
        "GTF annotation."
    ),
    "multimapped_groups": (
        "Multimapped-group analysis summarizes reads that map to multiple "
        "features and can be used as an alternate count unit for repetitive or "
        "duplicated genomic regions."
    ),
    "quantification": (
        "Quantification converts alignments into a gene-by-sample count matrix. "
        "This matrix is the main input for normalization and differential "
        "expression analysis."
    ),
    "normalization": (
        "Normalization adjusts count data for library-size, gene-length, or "
        "composition effects depending on the selected method. Normalized "
        "counts are useful for visualization and exploratory analysis."
    ),
    "sample_clustering": (
        "Sample clustering groups samples by expression similarity and can "
        "reveal outliers, batch structure, and condition-specific patterns."
    ),
    "coexpression": (
        "Co-expression analysis groups genes with similar expression profiles "
        "across samples for downstream biological interpretation."
    ),
    "differential": (
        "Differential expression analysis tests pairwise comparisons and "
        "produces all-gene statistics, filtered DEG tables, and DEG gene lists "
        "for downstream interpretation."
    ),
    "visualization": (
        "Visualization summarizes normalized counts and differential expression "
        "results with PCA, t-SNE, heatmaps, MA plots, volcano plots, and related "
        "figures when the required input files are available."
    ),
    "gene_ontology": (
        "Gene Ontology enrichment identifies over-represented (ORA) and/or coordinated rank-shifted (GSEA) "
        "biological processes, molecular functions, and cellular components among expressed genes."
    ),
    "pathway_enrichment": (
        "Pathway enrichment identifies over-represented (ORA) and/or coordinated rank-shifted (GSEA) "
        "KEGG pathways across Ensembl, NCBI, KEGG REST, and custom GMT annotations, with interactive pathway map links."
    ),
}

STAGE_COMPLETION_EVIDENCE: Dict[str, tuple[str, ...]] = {
    "quality": ("fastqc_results", "_fastqc.html", "_fastqc.zip"),
    "trimming": (
        "trim_galore_results",
        "trimming_statistics",
        "_trimming_report.txt",
        "_val_1",
        "_val_2",
    ),
    "quality_trim": ("trim_fastqc_results", "_val_1_fastqc", "_val_2_fastqc"),
    "alignment": (
        "hisat2_results",
        "star_results",
        "bowtie2_results",
        "bwa_results",
        "minimap2_results",
        "_aligned.bam",
        "Aligned.sortedByCoord",
    ),
    "bam_preparation": (
        ".bai",
        "_sorted.bam",
        "_aligned.bam",
        "Aligned.sortedByCoord.out.bam",
    ),
    "alignment_stats": (
        "alignment_statistics",
        "alignment_stats",
        "alignment_rate_by_sample",
    ),
    "transcript_assembly": ("transcript_assembly", "stringtie_results", "stringtie_merged", ".gtf"),
    "multimapped_groups": ("multimapped", "pymmg", "MMG", "mmg", "Raw_MMG"),
    "quantification": ("Raw_Counts", "raw_counts", "featurecounts", "htseq"),
    "normalization": (
        "normalized_counts",
        "RPKM",
        "FPKM",
        "TPM",
        "CPM",
        "Median_ratio",
        "TMM",
    ),
    "sample_clustering": ("Cluster", "clustering", "dendrogram", "Sample_cluster"),
    "coexpression": ("Coexpression", "Clust", "coexpression", "clusters"),
    "differential": ("All_gene_expression", "Filtered_DEGs", "diff_genes"),
    "visualization": (
        "Volcano_Plots",
        "MA_Plots",
        "Heatmaps",
        "Sample_Plots",
        "Venn_Plots",
        "_volcano",
        "_ma",
        "PCA",
        "t-SNE",
    ),
    "gene_ontology": ("Gene_Ontology", "_GO_", "GO_all", "GO_BP", "GO_MF", "GO_CC", "Anatomy_Ontology", "InterPro_Domains"),
    "pathway_enrichment": ("KEGG_Pathway", "_KEGG", "kegg", "Reactome_Pathways", "reactome"),
}

IMAGE_EXTENSIONS = {".png", ".svg", ".jpg", ".jpeg"}
TABLE_EXTENSIONS = {".xlsx", ".xls", ".csv", ".tsv", ".txt"}

METHOD_EXPLANATIONS: Dict[str, str] = {
    "fastqc": "FastQC reports per-base quality, adapter content, duplication, and other FASTQ quality checks.",
    "trim_galore": "Trim Galore trims adapters and low-quality bases before alignment.",
    "trimmomatic": "Trimmomatic trims adapters and low-quality sequence using configurable read filters.",
    "flexbar": "Flexbar performs adapter trimming and read preprocessing.",
    "star": "STAR aligns RNA-seq reads to a genome while supporting splice-aware mapping.",
    "hisat2": "HISAT2 performs fast splice-aware alignment against a graph-based genome index.",
    "bowtie2": "Bowtie2 aligns reads to a reference genome and is useful for general short-read mapping.",
    "bwa": "BWA aligns reads to a reference genome using Burrows-Wheeler indexing.",
    "minimap2": "Minimap2 supports fast alignment for long reads and some short-read modes.",
    "stringtie": "StringTie assembles and quantifies transcripts from RNA-seq alignments.",
    "featurecounts": "featureCounts summarizes aligned reads over genomic features.",
    "htseq": "HTSeq counts reads overlapping annotated genomic features.",
    "pyfeatcount": "PyFeatCount quantifies RNA-seq reads and paired-end fragments in Python using single-pass CIGAR block set algebra.",
    "pymmg": "PyMMG identifies, quantifies, and rescues multimapped gene groups (MMGs) across paralogous or homeologous loci in Python.",
    "rpkm": "RPKM normalizes counts by gene length and mapped read depth.",
    "fpkm": "FPKM normalizes paired-end fragment counts by gene length and mapped fragment depth.",
    "tpm": "TPM normalizes transcript abundance so each sample sums to one million transcripts.",
    "cpm": "CPM normalizes by library size as counts per million mapped reads.",
    "median_ratio": "Median-ratio normalization estimates sample-specific size factors from gene count ratios.",
    "tmm": "TMM normalization estimates composition-aware library scaling factors.",
    "pycoexpression": "PyCoexpression performs native Python gene co-expression clustering using K-Means, Silhouette selection, and outlier filtering.",
    "deseq2": "DESeq2 performs negative-binomial differential expression analysis through R/Bioconductor.",
    "edger": "edgeR performs negative-binomial differential expression analysis through R/Bioconductor.",
    "pydiffexp": "PyDiffExp performs unified pure-Python negative-binomial and quasi-likelihood differential expression analysis.",
    "samtools": "Samtools coordinate-sorts aligned BAM files and builds BAI random-access indices.",
    "alignment_stats": "PySeqRNA AlignmentStats summarizes total, uniquely mapped, multi-mapped, and unmapped read rates across samples.",
    "hierarchical": "Agglomerative hierarchical clustering groups samples by expression distance and renders dendrogram and similarity heatmaps.",
    "matplotlib / seaborn": "PySeqRNA Visualization Suite renders publication-grade PCA, t-SNE, RLE, clustered heatmap, Volcano, MA, Venn, and UpSet figures.",
    "ora + preranked gsea": "Over-representation analysis (Fisher/hypergeometric ORA with BH-FDR) and Preranked GSEA test functional ontologies and protein domains.",
    "kegg / reactome ora + gsea": "Pathway ORA and Preranked GSEA evaluate KEGG and Reactome / Plant Reactome pathways with interactive pathway viewer links.",
    "built-in": "Built-in PySeqRNA stage module processes and validates intermediate pipeline artifacts.",
}

COLUMN_GLOSSARY: Dict[str, str] = {
    "Gene": "Gene or feature identifier.",
    "Name": "Optional gene symbol or short gene name.",
    "Description": "Optional gene, term, or pathway description.",
    "baseMean": "Mean normalized count across all samples.",
    "baseVariance": "Variance of normalized counts across samples.",
    "logFC": "Log2 fold-change for the comparison.",
    "log2FoldChange": "Log2 fold-change for the comparison.",
    "lfcSE": "Standard error of the log2 fold-change estimate.",
    "stat": "Test statistic used to calculate the p-value.",
    "LR": "Likelihood-ratio statistic.",
    "pvalue": "Nominal p-value for the test.",
    "Pvalues": "Nominal p-value for enrichment or differential testing.",
    "padj": "Multiple-testing adjusted p-value.",
    "FDR": "False discovery rate adjusted p-value.",
    "logCPM": "Average log counts per million.",
    "Sample": "Sample identifier.",
    "Total_Reads": "Total reads considered for the sample.",
    "Aligned_Reads": "Reads aligned to the reference genome.",
    "Alignment_Rate": "Percentage of reads aligned to the reference genome.",
    "Mapped_Reads": "Reads mapped to the reference genome or feature set.",
    "Mapped_Rate": "Percentage of reads mapped to the reference genome or feature set.",
    "Uniquely_Mapped_Reads": "Reads mapping uniquely to one genomic location.",
    "Multi_Mapped_Reads": "Reads mapping to multiple genomic locations.",
    "Read_Length": "Read length recorded for the sample or FASTQ file.",
    "Raw_Reads": "Input reads before trimming.",
    "Clean_Reads": "Reads retained after trimming or filtering.",
    "Q20": "Percentage or count of bases with Phred quality score at least 20.",
    "Q30": "Percentage or count of bases with Phred quality score at least 30.",
    "GC": "GC content percentage.",
    "GC_Content": "GC content percentage.",
    "GO_ID": "Gene Ontology identifier.",
    "GO ID": "Gene Ontology identifier.",
    "GO_Term": "Gene Ontology term description.",
    "GO Term": "Gene Ontology term description.",
    "Pathway_ID": "Pathway identifier (KEGG or Reactome).",
    "Pathway ID": "Pathway identifier (KEGG or Reactome).",
    "Domain_ID": "InterPro / Pfam protein domain identifier.",
    "Ontology_ID": "Anatomical or structure ontology term identifier (e.g., PO, UBERON).",
    "Ontology": "Ontology category.",
    "Biotype": "Gene biotype classification from GFF/GTF (e.g., protein_coding, lncRNA, miRNA).",
    "Locus": "Genomic coordinates and strand (chr:start-end(strand)).",
    "Exon_Length_bp": "Merged union exon length of the gene in base pairs.",
    "Isoform_Count": "Number of annotated transcript isoforms for the gene.",
    "Entrez_ID": "NCBI Entrez Gene identifier.",
    "UniProt_SwissProt": "Reviewed UniProtKB/Swiss-Prot protein accession.",
    "GeneRatio": "Ratio of input genes annotated to the term.",
    "BgRatio": "Ratio of background genes annotated to the term.",
    "RichFactor": "Fraction of annotated background term genes present in the query DEG set (k/K).",
    "FoldEnrichment": "Observed-to-expected enrichment ratio (GeneRatio / BgRatio).",
    "Counts": "Number of genes associated with the result row.",
    "Genes": "Gene identifiers contributing to the result row.",
    "Gene_Name": "Human-readable gene symbols corresponding to the contributing genes.",
    "KEGG_URL": "Interactive KEGG Pathway Viewer URL highlighting query DEGs.",
    "Reactome_URL": "Interactive Reactome / Plant Reactome Pathway Browser URL.",
    "InterPro_URL": "EBI InterPro domain entry URL.",
    "Ontology_URL": "Planteome / EMBL-EBI OLS ontology browser URL.",
    "SetSize": "Number of ranked genes belonging to the gene set in GSEA.",
    "ES": "Kolmogorov-Smirnov running-sum Enrichment Score in Preranked GSEA.",
    "NES": "Normalized Enrichment Score accounting for gene-set size in Preranked GSEA.",
    "LeadingEdge": "Core leading-edge genes driving the GSEA enrichment signal.",
    "logPvalues": "Enrichment score calculated from p-values.",
    "logFDR": "Minus log10 of the multiple-testing adjusted FDR.",
    "condition": "Experimental condition or treatment group.",
    "replicate": "Biological or technical replicate identifier.",
    "Identifier": "Short condition identifier used for comparisons.",
    "File": "Input or output file path.",
    "File1": "First mate FASTQ file for paired-end samples.",
    "File2": "Second mate FASTQ file for paired-end samples.",
    "SizeFactor": "Sample-specific library size normalization factor.",
    "size_factor": "Sample-specific library size normalization factor.",
    "dispersion": "Negative-binomial dispersion estimate.",
    "AveLogCPM": "Average log counts per million for the gene.",
}

FILE_PATTERNS: List[tuple[str, str]] = [
    ("Raw_Counts", "Raw count matrix from quantification."),
    ("normalized_counts", "Normalized count matrix."),
    ("All_gene_expression", "All-gene differential expression results."),
    ("Filtered_DEGs_summary", "Summary of filtered differentially expressed genes."),
    ("Filtered_DEGs", "Filtered differentially expressed genes."),
    ("Filtered_upDEGs", "Filtered up-regulated genes."),
    ("Filtered_downDEGs", "Filtered down-regulated genes."),
    ("Filtered_DEG", "Differential expression summary plot."),
    ("alignment_stats", "Alignment statistics output."),
    ("alignment_statistics", "Alignment statistics output."),
    ("Aligned.out.bam", "Aligned reads in BAM format."),
    (".bam", "Aligned reads in BAM format."),
    (".bai", "BAM index file."),
    ("trimming_statistics", "Trimming statistics output."),
    ("fastqc", "FastQC quality report or output."),
    ("GO", "Gene Ontology enrichment result or plot."),
    ("KEGG", "KEGG pathway enrichment result or plot."),
    ("Reactome", "Reactome / Plant Reactome pathway enrichment result or plot."),
    ("InterPro", "InterPro protein domain enrichment result or plot."),
    ("Anatomy", "Anatomy / Plant Structure Ontology enrichment result or plot."),
    ("Gene_Master_Annotation", "Master cross-reference and GFF gene annotation table."),
    ("DEG_Biotype", "DEG gene biotype distribution summary or plot."),
    ("Volcano", "Volcano plot."),
    ("MA", "MA plot."),
    ("Heatmap", "Heatmap plot."),
    ("PCA", "Principal component analysis plot."),
    ("tsne", "t-SNE plot."),
    ("cluster", "Clustering output."),
    ("dry_run_report", "Dry-run execution plan generated by PySeqRNA."),
]

__all__ = [
    "COLUMN_GLOSSARY",
    "FILE_PATTERNS",
    "IMAGE_EXTENSIONS",
    "METHOD_EXPLANATIONS",
    "ReportContext",
    "ReportGenerationError",
    "STAGE_COMPLETION_EVIDENCE",
    "STAGE_NARRATIVES",
    "TABLE_EXTENSIONS",
]

__author__ = "Naveen Duhan"
