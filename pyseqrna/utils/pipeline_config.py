#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Typed Pipeline Configuration Module

This module centralizes structured configuration dataclasses for PySeqRNA so command-line
argument parsing, INI run-config files, programmatic Pipeline construction, and stage
runners share consistent defaults without duplicating 80+ individual keyword parameters.

Features:
    - Domain-grouped configuration dataclasses covering Species, Quality/Trimming, Alignment,
      Quantification, Clustering/Co-expression, Differential Expression, Functional Annotation,
      Visualization/Reporting, and Execution/SLURM settings
    - Automatic conversion of parsed CLI namespaces into typed PipelineConfig objects
    - Lossless flattening to Pipeline.__init__ keyword dictionaries for backward compatibility

Configuration:
    Constructed directly via ``PipelineConfig(...)`` or parsed from an ``argparse.Namespace``
    via ``PipelineConfig.from_namespace(args)``.

Dependencies:
    - Python standard library: dataclasses, math, typing

Classes / Functions / Exceptions:
    - SpeciesConfig: Organism, source, Ensembl assembly/version, KEGG, and TaxID settings.
    - QualityTrimConfig: Read quality control and adapter trimming settings.
    - AlignmentAssemblyConfig: Read alignment and StringTie transcript assembly settings.
    - QuantificationConfig: Gene quantification, MMG, and count normalization settings.
    - ClusteringCoexpressionConfig: Sample clustering and gene co-expression settings.
    - DiffExpConfig: Differential expression backend, statistical test, and cutoff settings.
    - AnnotationConfig: GO, KEGG, Reactome, InterPro, Anatomy ORA/GSEA, and offline file settings.
    - VisualizationReportConfig: Diagnostic plot and multi-format report settings.
    - ExecutionConfig: Threads, memory, resume policy, dry-run, and SLURM settings.
    - PipelineConfig: Top-level composite configuration container for PySeqRNA runs.

:Created: November 26, 2025
:Updated: October 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field
from typing import Any, Dict, Optional


@dataclass
class SpeciesConfig:
    """Species, annotation source, and Ensembl assembly/version settings."""

    species: Optional[str] = None
    organism_type: str = "auto"
    source: str = "ENSEMBL"
    taxid: Optional[str] = None
    kegg_species: Optional[str] = None
    ensembl_assembly: Optional[str] = None
    ensembl_version: str = "default"
    xref_file: Optional[str] = None


@dataclass
class QualityTrimConfig:
    """Read quality control and adapter trimming configuration."""

    skip_quality: bool = False
    quality_tool: str = "fastqc"
    quality_trim: bool = True
    skip_trim: bool = False
    trimming_tool: str = "trim_galore"


@dataclass
class AlignmentAssemblyConfig:
    """Read alignment and StringTie reference-guided transcript assembly configuration."""

    skip_alignment: bool = False
    alignment_tool: str = "star"
    alignment_stats: bool = True
    alignment_stats_source: str = "auto"
    run_transcript_assembly: bool = False
    transcript_assembler: str = "stringtie"
    stringtie_merge: bool = True
    stringtie_estimate_abundance: bool = False
    stringtie_ballgown: bool = False


@dataclass
class QuantificationConfig:
    """Gene quantification, multimapped gene groups (MMG), and normalization configuration."""

    skip_quantification: bool = False
    quant_method: str = "pyfeatcount"
    quantification_annotation: str = "reference"
    downstream_count_source: str = "reference"
    quant_overlap_mode: Optional[str] = None
    quant_stranded: Optional[str] = None
    quant_min_mapq: Optional[int] = None
    quant_multimap_mode: Optional[str] = None
    run_multimapped_groups: bool = False
    mmg_min_count: int = 100
    mmg_percent_sample: float = 0.5
    mmg_feature: str = "exon"
    mmg_min_overlap: int = 1
    mmg_fraction_overlap: float = 0.0
    mmg_include_ambiguous_unique: bool = True
    mmg_collapse_contained_groups: bool = True
    mmg_stranded: str = "no"
    mmg_export_fasta: bool = True
    normalize_counts: bool = True
    normalization_method: str = "rpkm"
    skip_normalization_plots: bool = False


@dataclass
class ClusteringCoexpressionConfig:
    """Sample similarity clustering and gene co-expression configuration."""

    run_clustering: bool = True
    cluster_target: str = "samples"
    cluster_method: str = "hierarchical"
    cluster_count: int = 6
    cluster_metric: str = "euclidean"
    cluster_linkage: str = "average"
    cluster_top_variable: int = 1000
    cluster_scale: str = "row"
    cluster_no_log: bool = False
    cluster_no_heatmap: bool = False
    cluster_cmap: str = "vlag"
    run_coexpression: bool = False
    coexpression_tool: str = "pycoexpression"
    coexpression_tightness: Optional[float] = None
    coexpression_k_values: Optional[str] = None
    coexpression_outlier: Optional[float] = None
    coexpression_cluster_size: Optional[int] = None
    coexpression_replicates: Optional[bool] = None
    coexpression_preprocessing: Optional[bool] = None


@dataclass
class DiffExpConfig:
    """Differential expression backend, statistical model, and cutoff configuration."""

    skip_diffexp: bool = False
    diffexp_tool: str = "pydiffexp"
    diffexp_normalization: str = "median_ratio"
    diffexp_abundance: str = "base_mean"
    diffexp_dispersion: str = "map"
    diffexp_test: str = "wald"
    diffexp_shrinkage: str = "none"
    diffexp_filter_by_expr: bool = False
    fdr_threshold: float = 0.05
    log2fc_threshold: float = 1.0
    pvalue_threshold: float = 0.05
    subset: bool = False
    add_gene_names: bool = True


@dataclass
class AnnotationConfig:
    """Functional enrichment (GO, KEGG, Reactome, InterPro, Anatomy) configuration."""

    skip_functional_annotation: bool = False
    gene_ontology: bool = False
    kegg_pathway: bool = False
    reactome_pathway: bool = False
    interpro_domains: bool = False
    anatomy_ontology: bool = False
    go_pvalue_threshold: float = 0.05
    kegg_pvalue_threshold: float = 0.05
    go_fdr_threshold: float = 0.05
    kegg_fdr_threshold: float = 0.05
    go_evidence: str = "all"
    go_test_method: str = "hypergeom"
    enrichment_direction: str = "both"
    run_gsea: bool = False
    go_simplify: Optional[float] = None
    min_geneset_size: int = 5
    max_geneset_size: int = 500
    gmt_file: Optional[str] = None
    gaf_file: Optional[str] = None
    go_obo_file: Optional[str] = None
    annotation_cache_dir: Optional[str] = None
    enrich_coexpression: bool = False
    enrich_mmg: bool = False


@dataclass
class VisualizationReportConfig:
    """Diagnostic visualization and multi-format report configuration."""

    pca_plot: bool = True
    tsne_plot: bool = True
    volcano_plot: bool = True
    ma_plot: bool = True
    deg_heatmap: bool = True
    heatmap_top_genes: int = 50
    sample_qc_plot: bool = True
    rle_plot: bool = True
    de_diagnostic_plots: bool = True
    volcano_label_top_n: int = 10
    venn: bool = True
    upset: bool = True
    upset_min_intersection: int = 1
    upset_max_intersections: int = 30
    venn_comparisons: Optional[str] = None
    venn_label: str = "updown"
    stringtie_summary_plot: bool = True
    skip_report: bool = False
    report_formats: str = "html,md,json"
    report_title: str = "PySeqRNA Analysis Report"


@dataclass
class ExecutionConfig:
    """Computational resource, checkpoint resume, dry-run, and SLURM execution configuration."""

    threads: Optional[int] = 1
    memory: Optional[int] = 8
    local_jobs: int = 1
    dryrun: bool = False
    force: bool = False
    resume: str = "all"
    resume_policy: str = "skip"
    force_paired: bool = False
    force_single_end: bool = False
    slurm: bool = False
    slurm_partition: Optional[str] = None
    slurm_account: Optional[str] = None
    slurm_time: Optional[str] = None
    slurm_email: Optional[str] = None
    slurm_qos: Optional[str] = None
    slurm_array_max_parallel: int = 10
    slurm_cpus_per_task: int = 0
    slurm_memory_per_task: int = 0
    slurm_wait_timeout_hours: float = 72.0
    slurm_submit_controller: bool = True
    slurm_wait_controller: bool = False
    config_file: Optional[str] = None
    param_dir: Optional[str] = None


@dataclass
class PipelineConfig:
    """Composite typed configuration container for full PySeqRNA pipeline runs."""

    input_file: str
    samples_path: str
    reference_genome: str
    feature_file: str
    output_dir: str = "pySeqRNA_results"
    species: SpeciesConfig = field(default_factory=SpeciesConfig)
    quality_trim: QualityTrimConfig = field(default_factory=QualityTrimConfig)
    alignment: AlignmentAssemblyConfig = field(default_factory=AlignmentAssemblyConfig)
    quantification: QuantificationConfig = field(default_factory=QuantificationConfig)
    clustering_coexp: ClusteringCoexpressionConfig = field(default_factory=ClusteringCoexpressionConfig)
    diffexp: DiffExpConfig = field(default_factory=DiffExpConfig)
    annotation: AnnotationConfig = field(default_factory=AnnotationConfig)
    visualization_report: VisualizationReportConfig = field(default_factory=VisualizationReportConfig)
    execution: ExecutionConfig = field(default_factory=ExecutionConfig)

    @classmethod
    def from_namespace(cls, args: Any) -> "PipelineConfig":
        """Construct a typed PipelineConfig from a parsed CLI Namespace."""
        fold_threshold = float(getattr(args, "fold_threshold", 2.0) or 0.0)
        log2fc = math.log2(fold_threshold) if fold_threshold > 0 else 0.0
        return cls(
            input_file=args.input_file,
            samples_path=args.samples_path,
            reference_genome=args.reference_genome,
            feature_file=args.feature_file,
            output_dir=getattr(args, "outdir", "pySeqRNA_results"),
            species=SpeciesConfig(
                species=getattr(args, "species", None),
                organism_type=getattr(args, "organism_type", "auto"),
                source=getattr(args, "source", "ENSEMBL"),
                taxid=getattr(args, "taxid", None),
                kegg_species=getattr(args, "kegg_species", None),
                ensembl_assembly=getattr(args, "ensembl_assembly", None),
                ensembl_version=getattr(args, "ensembl_version", "default"),
                xref_file=getattr(args, "xref_file", None),
            ),
            quality_trim=QualityTrimConfig(
                skip_quality=getattr(args, "skip_quality", False),
                quality_tool=getattr(args, "quality_tool", "fastqc"),
                quality_trim=getattr(args, "quality_trim", True),
                skip_trim=getattr(args, "skip_trim", False),
                trimming_tool=getattr(args, "trimming_tool", "trim_galore"),
            ),
            alignment=AlignmentAssemblyConfig(
                skip_alignment=getattr(args, "skip_alignment", False),
                alignment_tool=getattr(args, "alignment_tool", "star"),
                alignment_stats=getattr(args, "alignment_stats", True),
                alignment_stats_source=getattr(args, "alignment_stats_source", "auto"),
                run_transcript_assembly=getattr(args, "run_transcript_assembly", False),
                transcript_assembler=getattr(args, "transcript_assembler", "stringtie"),
                stringtie_merge=getattr(args, "stringtie_merge", True),
                stringtie_estimate_abundance=getattr(args, "stringtie_estimate_abundance", False),
                stringtie_ballgown=getattr(args, "stringtie_ballgown", False),
            ),
            quantification=QuantificationConfig(
                skip_quantification=getattr(args, "skip_quantification", False),
                quant_method=getattr(args, "quant_method", "pyfeatcount"),
                quantification_annotation=getattr(args, "quantification_annotation", "reference"),
                downstream_count_source=getattr(args, "downstream_count_source", "reference"),
                quant_overlap_mode=getattr(args, "quant_overlap_mode", None),
                quant_stranded=getattr(args, "quant_stranded", None),
                quant_min_mapq=getattr(args, "quant_min_mapq", None),
                quant_multimap_mode=getattr(args, "quant_multimap_mode", None),
                run_multimapped_groups=getattr(args, "run_multimapped_groups", False),
                mmg_min_count=getattr(args, "mmg_min_count", 100),
                mmg_percent_sample=getattr(args, "mmg_percent_sample", 0.5),
                mmg_feature=getattr(args, "mmg_feature", "exon"),
                mmg_min_overlap=getattr(args, "mmg_min_overlap", 1),
                mmg_fraction_overlap=getattr(args, "mmg_fraction_overlap", 0.0),
                mmg_include_ambiguous_unique=not getattr(args, "mmg_no_ambiguous_unique", False),
                mmg_collapse_contained_groups=not getattr(args, "mmg_no_collapse_contained", False),
                mmg_stranded=getattr(args, "mmg_stranded", "no"),
                mmg_export_fasta=getattr(args, "mmg_export_fasta", True),
                normalize_counts=not getattr(args, "skip_normalization", False),
                normalization_method=getattr(args, "normalization_method", "rpkm"),
                skip_normalization_plots=getattr(args, "skip_normalization_plots", False),
            ),
            clustering_coexp=ClusteringCoexpressionConfig(
                run_clustering=getattr(args, "run_clustering", True),
                cluster_target=getattr(args, "cluster_target", "samples"),
                cluster_method=getattr(args, "cluster_method", "hierarchical"),
                cluster_count=getattr(args, "cluster_count", 6),
                cluster_metric=getattr(args, "cluster_metric", "euclidean"),
                cluster_linkage=getattr(args, "cluster_linkage", "average"),
                cluster_top_variable=getattr(args, "cluster_top_variable", 1000),
                cluster_scale=getattr(args, "cluster_scale", "row"),
                cluster_no_log=getattr(args, "cluster_no_log", False),
                cluster_no_heatmap=getattr(args, "cluster_no_heatmap", False),
                cluster_cmap=getattr(args, "cluster_cmap", "vlag"),
                run_coexpression=getattr(args, "run_coexpression", False),
                coexpression_tool=getattr(args, "coexpression_tool", "pycoexpression"),
                coexpression_tightness=getattr(args, "coexpression_tightness", None),
                coexpression_k_values=getattr(args, "coexpression_k_values", None),
                coexpression_outlier=getattr(args, "coexpression_outlier", None),
                coexpression_cluster_size=getattr(args, "coexpression_cluster_size", None),
                coexpression_replicates=getattr(args, "coexpression_replicates", None),
                coexpression_preprocessing=getattr(args, "coexpression_preprocessing", None),
            ),
            diffexp=DiffExpConfig(
                skip_diffexp=getattr(args, "skip_diffexp", False),
                diffexp_tool=getattr(args, "diffexp_tool", "pydiffexp"),
                diffexp_normalization=getattr(args, "diffexp_normalization", "median_ratio"),
                diffexp_abundance=getattr(args, "diffexp_abundance", "base_mean"),
                diffexp_dispersion=getattr(args, "diffexp_dispersion", "map"),
                diffexp_test=getattr(args, "diffexp_test", "wald"),
                diffexp_shrinkage=getattr(args, "diffexp_shrinkage", "none"),
                diffexp_filter_by_expr=getattr(args, "diffexp_filter_by_expr", False),
                fdr_threshold=getattr(args, "fdr_threshold", 0.05),
                log2fc_threshold=log2fc,
                pvalue_threshold=getattr(args, "pvalue_threshold", 0.05),
                subset=getattr(args, "subset", False),
                add_gene_names=getattr(args, "add_gene_names", True),
            ),
            annotation=AnnotationConfig(
                skip_functional_annotation=getattr(args, "skip_functional_annotation", False),
                gene_ontology=getattr(args, "gene_ontology", False),
                kegg_pathway=getattr(args, "kegg_pathway", False),
                reactome_pathway=getattr(args, "reactome_pathway", False),
                interpro_domains=getattr(args, "interpro_domains", False),
                anatomy_ontology=getattr(args, "anatomy_ontology", False),
                go_pvalue_threshold=getattr(args, "go_pvalue_threshold", 0.05),
                kegg_pvalue_threshold=getattr(args, "kegg_pvalue_threshold", 0.05),
                go_fdr_threshold=getattr(args, "go_fdr_threshold", 0.05),
                kegg_fdr_threshold=getattr(args, "kegg_fdr_threshold", 0.05),
                go_evidence=getattr(args, "go_evidence", "all"),
                go_test_method=getattr(args, "go_test_method", "hypergeom"),
                enrichment_direction=getattr(args, "enrichment_direction", "both"),
                run_gsea=getattr(args, "run_gsea", False),
                go_simplify=getattr(args, "go_simplify", None),
                min_geneset_size=getattr(args, "min_geneset_size", 5),
                max_geneset_size=getattr(args, "max_geneset_size", 500),
                gmt_file=getattr(args, "gmt_file", None),
                gaf_file=getattr(args, "gaf_file", None),
                go_obo_file=getattr(args, "go_obo_file", None),
                annotation_cache_dir=getattr(args, "annotation_cache_dir", None),
                enrich_coexpression=getattr(args, "enrich_coexpression", False),
                enrich_mmg=getattr(args, "enrich_mmg", False),
            ),
            visualization_report=VisualizationReportConfig(
                pca_plot=getattr(args, "pca_plot", True),
                tsne_plot=getattr(args, "tsne_plot", True),
                volcano_plot=getattr(args, "volcano_plot", True),
                ma_plot=getattr(args, "ma_plot", True),
                deg_heatmap=getattr(args, "deg_heatmap", True),
                heatmap_top_genes=getattr(args, "heatmap_top_genes", 50),
                sample_qc_plot=getattr(args, "sample_qc_plot", True),
                rle_plot=getattr(args, "rle_plot", True),
                de_diagnostic_plots=getattr(args, "de_diagnostic_plots", True),
                volcano_label_top_n=getattr(args, "volcano_label_top_n", 10),
                venn=getattr(args, "venn", True),
                upset=getattr(args, "upset", True),
                upset_min_intersection=getattr(args, "upset_min_intersection", 1),
                upset_max_intersections=getattr(args, "upset_max_intersections", 30),
                venn_comparisons=getattr(args, "venn_comparisons", None),
                venn_label=getattr(args, "venn_label", "updown"),
                stringtie_summary_plot=getattr(args, "stringtie_summary_plot", True),
                skip_report=getattr(args, "skip_report", False),
                report_formats=getattr(args, "report_formats", "html,md,json"),
                report_title=getattr(args, "report_title", "PySeqRNA Analysis Report"),
            ),
            execution=ExecutionConfig(
                threads=getattr(args, "threads", None),
                memory=getattr(args, "memory", None),
                local_jobs=getattr(args, "local_jobs", 1),
                dryrun=getattr(args, "dryrun", False),
                force=getattr(args, "force", False),
                resume=getattr(args, "resume", "all"),
                resume_policy=getattr(args, "resume_policy", "skip"),
                force_paired=getattr(args, "paired", False),
                force_single_end=False,
                slurm=getattr(args, "slurm", False),
                slurm_partition=getattr(args, "slurm_partition", None),
                slurm_account=getattr(args, "slurm_account", None),
                slurm_time=getattr(args, "slurm_time", None),
                slurm_email=getattr(args, "slurm_email", None),
                slurm_qos=getattr(args, "slurm_qos", None),
                slurm_array_max_parallel=getattr(args, "slurm_array_max_parallel", 10),
                slurm_cpus_per_task=getattr(args, "slurm_cpus_per_task", 0),
                slurm_memory_per_task=getattr(args, "slurm_memory_per_task", 0),
                slurm_wait_timeout_hours=getattr(args, "slurm_wait_timeout_hours", 72.0),
                slurm_submit_controller=getattr(args, "slurm_submit_controller", True),
                slurm_wait_controller=getattr(args, "slurm_wait_controller", False),
                config_file=getattr(args, "config_file", None),
                param_dir=getattr(args, "param_dir", None),
            ),
        )

    def to_pipeline_kwargs(self) -> Dict[str, Any]:
        """
        Flatten structured configuration sections into ``Pipeline.__init__`` keyword arguments.

        Returns:
            Dict[str, Any]: Flat dictionary of pipeline initialization parameters.
        """
        flat: Dict[str, Any] = {
            "input_file": self.input_file,
            "samples_path": self.samples_path,
            "reference_genome": self.reference_genome,
            "feature_file": self.feature_file,
            "output_dir": self.output_dir,
        }
        for section in (
            self.species,
            self.quality_trim,
            self.alignment,
            self.quantification,
            self.clustering_coexp,
            self.diffexp,
            self.annotation,
            self.visualization_report,
            self.execution,
        ):
            flat.update(asdict(section))
        return flat


__author__ = "Naveen Duhan"
