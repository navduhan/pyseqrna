#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Orchestrator

This module provides the main ``Pipeline`` class for orchestrating end-to-end RNA-seq
analysis, integrating preprocessing, read alignment, transcript assembly, gene and MMG
quantification, normalization, clustering, co-expression, differential expression,
functional annotation, visualization, and comprehensive reporting.

Features:
    - Unified composition of stage runners and helper mixins (SLURM, checkpoint/resume,
      parameter/output validation, and joint-transcriptome MMG differential expression)
    - Support for local multi-process and SLURM HPC cluster job execution
    - Deterministic stage resume policy with upstream filesystem recovery
    - Reproducibility ``pyseqrna_run_record.json`` and dry-run plan generation

Configuration:
    - Configured via constructor parameters, ``PipelineConfig.to_pipeline_kwargs()``,
      optional INI runconfig files, and tool parameter directories.

Dependencies:
    - Python packages: logging, pathlib, typing
    - Internal modules: pyseqrna.utils, pyseqrna.pipeline.runners, pyseqrna.pipeline.helpers

Classes / Functions / Exceptions:
    - Pipeline: Main orchestrator class for RNA-seq analysis.
    - _RawLoggerAdapter: Adapter wrapping a standard ``logging.Logger`` to the ``LogManager`` interface.

:Created: May 20, 2021
:Updated: November 22, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import logging
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Union

from ..utils import (
    CheckpointManager,
    CommandExecutor,
    ConfigManager,
    FileManager,
    InputProcessor,
    LogManager,
    ResourceManager,
)
from ..utils.dry_run_manager import DryRunManager
from ..utils.stage_registry import get_pipeline_stages
from .helpers import (
    CheckpointResumeMixin,
    MMGDiffExpMixin,
    SlurmHelpersMixin,
    ValidationHelpersMixin,
)
from .runners.alignment import AlignmentRunner
from .runners.annotation import AnnotationRunner
from .runners.diffexp import DifferentialExpressionRunner
from .runners.downstream import DownstreamRunner
from .runners.preprocessing import PreProcessingRunner
from .runners.quantification import QuantificationRunner
from .runners.transcript_assembly import TranscriptAssemblyRunner
from .runners.visualization import VisualizationRunner


class _RawLoggerAdapter:
    """Adapt a standard ``logging.Logger`` to the ``LogManager`` interface used internally."""

    def __init__(self, raw_logger: logging.Logger) -> None:
        """Initialize the adapter around an externally managed ``logging.Logger``."""
        self._raw = raw_logger

    @property
    def logger(self) -> logging.Logger:
        """Return the underlying ``logging.Logger`` instance."""
        return self._raw

    def debug(self, msg: Any, *args: Any, **kwargs: Any) -> None:
        """Forward a debug log message to the underlying logger."""
        self._raw.debug(msg, *args, **kwargs)

    def info(self, msg: Any, *args: Any, **kwargs: Any) -> None:
        """Forward an informational log message to the underlying logger."""
        self._raw.info(msg, *args, **kwargs)

    def warning(self, msg: Any, *args: Any, **kwargs: Any) -> None:
        """Forward a warning log message to the underlying logger."""
        self._raw.warning(msg, *args, **kwargs)

    def error(self, msg: Any, *args: Any, **kwargs: Any) -> None:
        """Forward an error log message to the underlying logger."""
        self._raw.error(msg, *args, **kwargs)

    def critical(self, msg: Any, *args: Any, **kwargs: Any) -> None:
        """Forward a critical log message to the underlying logger."""
        self._raw.critical(msg, *args, **kwargs)

    def exception(self, msg: Any, *args: Any, **kwargs: Any) -> None:
        """Forward an exception traceback log message to the underlying logger."""
        self._raw.exception(msg, *args, **kwargs)

    def update_log_directory(self, *args: Any, **kwargs: Any) -> None:
        """Perform a no-op log directory update for externally owned loggers."""

    def close_logger(self) -> None:
        """Perform a no-op close for externally owned loggers."""


class Pipeline(
    MMGDiffExpMixin,
    SlurmHelpersMixin,
    CheckpointResumeMixin,
    ValidationHelpersMixin,
):
    """
    Main pipeline orchestrator class for PySeqRNA RNA-seq data analysis.
    """

    def __init__(
        self,
        input_file: str,
        samples_path: str,
        reference_genome: str,
        feature_file: str,
        output_dir: str = "pySeqRNA_results",
        species: Optional[str] = None,
        organism_type: str = "plants",
        source: str = "ENSEMBL",
        taxid: Optional[str] = None,
        kegg_species: Optional[str] = None,
        ensembl_assembly: Optional[str] = None,
        ensembl_version: str = "default",
        xref_file: Optional[str] = None,
        add_gene_names: bool = True,
        gene_ontology: bool = False,
        kegg_pathway: bool = False,
        reactome_pathway: bool = False,
        interpro_domains: bool = False,
        anatomy_ontology: bool = False,
        skip_functional_annotation: bool = False,
        go_pvalue_threshold: float = 0.05,
        kegg_pvalue_threshold: float = 0.05,
        go_fdr_threshold: float = 0.05,
        kegg_fdr_threshold: float = 0.05,
        go_evidence: str = "all",
        go_test_method: str = "hypergeom",
        enrichment_direction: str = "both",
        run_gsea: bool = False,
        go_simplify: Optional[float] = None,
        min_geneset_size: int = 5,
        max_geneset_size: int = 500,
        gmt_file: Optional[str] = None,
        gaf_file: Optional[str] = None,
        go_obo_file: Optional[str] = None,
        annotation_cache_dir: Optional[str] = None,
        enrich_coexpression: bool = False,
        enrich_mmg: bool = False,
        skip_diffexp: bool = False,
        diffexp_tool: str = "pydiffexp",
        diffexp_normalization: str = "median_ratio",
        diffexp_abundance: str = "base_mean",
        diffexp_dispersion: str = "map",
        diffexp_test: str = "wald",
        diffexp_shrinkage: str = "none",
        diffexp_filter_by_expr: bool = False,
        fdr_threshold: float = 0.05,
        log2fc_threshold: float = 1.0,
        pvalue_threshold: float = 0.05,
        subset: bool = False,
        threads: Optional[int] = 1,
        memory: Optional[int] = 8,
        local_jobs: int = 1,
        skip_quality: bool = False,
        quality_tool: str = "fastqc",
        quality_trim: bool = True,
        skip_trim: bool = False,
        trimming_tool: str = "trim_galore",
        skip_alignment: bool = False,
        alignment_tool: str = "star",
        alignment_stats: bool = True,
        alignment_stats_source: str = "auto",
        run_transcript_assembly: bool = False,
        transcript_assembler: str = "stringtie",
        stringtie_merge: bool = True,
        stringtie_estimate_abundance: bool = False,
        stringtie_ballgown: bool = False,
        quantification_annotation: str = "reference",
        downstream_count_source: str = "reference",
        quantification_tool: str = "pyfeatcount",
        dryrun: bool = False,
        force: bool = False,
        resume_policy: str = "skip",
        slurm: bool = False,
        slurm_partition: Optional[str] = None,
        slurm_account: Optional[str] = None,
        slurm_time: Optional[str] = None,
        slurm_email: Optional[str] = None,
        slurm_qos: Optional[str] = None,
        slurm_array_max_parallel: int = 10,
        slurm_cpus_per_task: int = 0,
        slurm_memory_per_task: int = 0,
        slurm_wait_timeout_hours: float = 72.0,
        slurm_submit_controller: bool = True,
        slurm_wait_controller: bool = False,
        config_file: Optional[str] = None,
        param_dir: Optional[str] = None,
        logger: Optional[Any] = None,
        force_paired: bool = False,
        force_single_end: bool = False,
        quant_method: str = "pyfeatcount",
        skip_quantification: bool = False,
        quant_overlap_mode: Optional[str] = None,
        quant_stranded: Optional[str] = None,
        quant_min_mapq: Optional[int] = None,
        quant_multimap_mode: Optional[str] = None,
        run_multimapped_groups: bool = False,
        mmg_min_count: int = 100,
        mmg_percent_sample: float = 0.5,
        mmg_feature: str = "exon",
        mmg_min_overlap: int = 1,
        mmg_fraction_overlap: float = 0.0,
        mmg_include_ambiguous_unique: bool = True,
        mmg_collapse_contained_groups: bool = True,
        mmg_stranded: str = "no",
        mmg_export_fasta: bool = True,
        normalize_counts: bool = False,
        normalization_method: str = "rpkm",
        skip_normalization_plots: bool = False,
        run_clustering: bool = True,
        cluster_target: str = "samples",
        cluster_method: str = "hierarchical",
        cluster_count: int = 6,
        cluster_metric: str = "euclidean",
        cluster_linkage: str = "average",
        cluster_top_variable: int = 1000,
        cluster_scale: str = "row",
        cluster_no_log: bool = False,
        cluster_no_heatmap: bool = False,
        cluster_cmap: str = "vlag",
        run_coexpression: bool = False,
        coexpression_tool: str = "pycoexpression",
        coexpression_tightness: Optional[float] = None,
        coexpression_k_values: Optional[str] = None,
        coexpression_outlier: Optional[float] = None,
        coexpression_cluster_size: Optional[int] = None,
        coexpression_replicates: Optional[bool] = None,
        coexpression_preprocessing: Optional[bool] = None,
        pca_plot: bool = True,
        tsne_plot: bool = True,
        volcano_plot: bool = True,
        ma_plot: bool = True,
        deg_heatmap: bool = True,
        heatmap_top_genes: int = 50,
        sample_qc_plot: bool = True,
        rle_plot: bool = True,
        de_diagnostic_plots: bool = True,
        volcano_label_top_n: int = 10,
        venn: bool = True,
        upset: bool = True,
        upset_min_intersection: int = 1,
        upset_max_intersections: int = 30,
        venn_comparisons: Optional[str] = None,
        venn_label: str = "updown",
        stringtie_summary_plot: bool = True,
        skip_report: bool = False,
        report_formats: str = "html,md,json",
        report_title: str = "PySeqRNA Analysis Report",
        resume: str = "all",
        **kwargs: Any,
    ) -> None:
        """
        Initialize the PySeqRNA pipeline orchestrator, resource managers, and stage runners.

        Args:
            input_file: Tab-delimited sample metadata file.
            samples_path: Directory containing raw FASTQ read files.
            reference_genome: Reference genome FASTA file path.
            feature_file: Reference gene annotation GFF/GTF file path.
            output_dir: Destination directory for all pipeline stage outputs.
            **kwargs: Optional override attributes logged when superseding known fields.
        """
        self.input_file = input_file
        self.samples_path = samples_path
        self.reference_genome = reference_genome
        self.feature_file = feature_file
        self.output_dir = output_dir
        requested_threads: Optional[int] = threads
        requested_memory: Optional[int] = memory
        self.threads: int = int(threads) if threads is not None else 1
        self.memory: int = int(memory) if memory is not None else 8
        self.local_jobs = int(local_jobs if local_jobs is not None else 1)

        self.species = species
        self.organism_type = organism_type
        self.source = source
        self.taxid = taxid
        self.kegg_species = kegg_species
        self.ensembl_assembly = ensembl_assembly
        self.ensembl_version = str(ensembl_version or "default").strip()
        self.xref_file = xref_file
        self.add_gene_names = add_gene_names
        self.gene_ontology = gene_ontology
        self.kegg_pathway = kegg_pathway
        self.reactome_pathway = bool(reactome_pathway)
        self.interpro_domains = bool(interpro_domains)
        self.anatomy_ontology = bool(anatomy_ontology)
        self.skip_functional_annotation = skip_functional_annotation

        self.go_pvalue_threshold = go_pvalue_threshold
        self.kegg_pvalue_threshold = kegg_pvalue_threshold
        self.go_fdr_threshold = go_fdr_threshold
        self.kegg_fdr_threshold = kegg_fdr_threshold
        self.go_evidence = str(go_evidence or "all").lower()
        self.go_test_method = str(go_test_method or "hypergeom").lower()
        self.enrichment_direction = str(enrichment_direction or "both").lower()
        self.run_gsea = bool(run_gsea)
        self.go_simplify = go_simplify
        self.min_geneset_size = int(min_geneset_size)
        self.max_geneset_size = int(max_geneset_size)
        self.gmt_file = gmt_file
        self.gaf_file = gaf_file
        self.go_obo_file = go_obo_file
        self.annotation_cache_dir = annotation_cache_dir
        self.enrich_coexpression = bool(enrich_coexpression)
        self.enrich_mmg = bool(enrich_mmg)
        self.skip_diffexp = skip_diffexp
        self.diffexp_tool = str(diffexp_tool or "pydiffexp").strip().lower()
        self.diffexp_normalization = diffexp_normalization
        self.diffexp_abundance = diffexp_abundance
        self.diffexp_dispersion = diffexp_dispersion
        self.diffexp_test = diffexp_test
        self.diffexp_shrinkage = diffexp_shrinkage
        self.diffexp_filter_by_expr = bool(diffexp_filter_by_expr)
        self.fdr_threshold = fdr_threshold
        self.log2fc_threshold = log2fc_threshold
        self.pvalue_threshold = pvalue_threshold
        self.subset = subset

        self.skip_quality = skip_quality
        self.quality_tool = str(quality_tool or "fastqc").strip().lower()
        self.quality_trim = quality_trim
        self.resume = resume
        self.skip_trim = skip_trim
        self.trimming_tool = str(trimming_tool or "trim_galore").strip().lower()
        self.skip_alignment = skip_alignment
        self.alignment_tool = str(alignment_tool or "star").strip().lower()
        self.alignment_stats = bool(alignment_stats)
        self.alignment_stats_source = str(alignment_stats_source or "auto").lower()
        self.enable_transcript_assembly = bool(run_transcript_assembly)
        self.transcript_assembler = str(transcript_assembler or "stringtie").lower()
        self.stringtie_merge = bool(stringtie_merge)
        self.stringtie_estimate_abundance = bool(stringtie_estimate_abundance)
        self.stringtie_ballgown = bool(stringtie_ballgown)
        self.quantification_annotation = str(quantification_annotation or "reference").lower()
        self.downstream_count_source = str(downstream_count_source or "reference").lower()
        self.quantification_annotation_file = self.feature_file
        resolved_quant = (
            quantification_tool if quant_method == "pyfeatcount" and quantification_tool != "pyfeatcount" else quant_method
        )
        self.quant_method = str(resolved_quant or "pyfeatcount").strip().lower()
        self.quantification_tool = self.quant_method
        self.dryrun = dryrun
        self.force = force
        self.resume_policy = str(resume_policy or "skip").lower()
        if self.resume_policy not in {"skip", "rerun", "fail", "prompt"}:
            raise ValueError("resume_policy must be one of: skip, rerun, fail, prompt")

        self.slurm = slurm
        self.slurm_partition = slurm_partition
        self.slurm_account = slurm_account
        self.slurm_time = slurm_time
        self.slurm_email = slurm_email
        self.slurm_qos = slurm_qos
        self.slurm_array_max_parallel = slurm_array_max_parallel
        self.slurm_cpus_per_task = slurm_cpus_per_task
        self.slurm_memory_per_task = slurm_memory_per_task
        self.slurm_wait_timeout_hours = slurm_wait_timeout_hours
        self.slurm_submit_controller = bool(slurm_submit_controller)
        self.slurm_wait_controller = bool(slurm_wait_controller)
        self.config_file = config_file
        self.param_dir = param_dir

        self.force_paired = force_paired
        self.force_single_end = force_single_end

        self.skip_quantification = skip_quantification
        self.quant_overlap_mode = quant_overlap_mode
        self.quant_stranded = quant_stranded
        self.quant_min_mapq = quant_min_mapq
        self.quant_multimap_mode = quant_multimap_mode
        self.enable_multimapped_groups = run_multimapped_groups
        self.mmg_min_count = mmg_min_count
        self.mmg_percent_sample = mmg_percent_sample
        self.mmg_feature = mmg_feature
        self.mmg_min_overlap = mmg_min_overlap
        self.mmg_fraction_overlap = mmg_fraction_overlap
        self.mmg_include_ambiguous_unique = mmg_include_ambiguous_unique
        self.mmg_collapse_contained_groups = mmg_collapse_contained_groups
        self.mmg_stranded = mmg_stranded
        self.mmg_export_fasta = bool(mmg_export_fasta)

        self.normalize_counts = normalize_counts
        self.normalization_method = str(normalization_method or "rpkm").strip().lower()
        self.skip_normalization_plots = skip_normalization_plots
        self.run_clustering = run_clustering
        self.cluster_target = cluster_target
        self.cluster_method = cluster_method
        self.cluster_count = cluster_count
        self.cluster_metric = cluster_metric
        self.cluster_linkage = cluster_linkage
        self.cluster_top_variable = cluster_top_variable
        self.cluster_scale = cluster_scale
        self.cluster_no_log = cluster_no_log
        self.cluster_no_heatmap = cluster_no_heatmap
        self.cluster_cmap = cluster_cmap
        self.run_coexpression = run_coexpression
        self.enable_coexpression = run_coexpression
        self.coexpression_tool = str(coexpression_tool or "pycoexpression").strip().lower()
        self.coexpression_tightness = coexpression_tightness
        self.coexpression_k_values = coexpression_k_values
        self.coexpression_outlier = coexpression_outlier
        self.coexpression_cluster_size = coexpression_cluster_size
        self.coexpression_replicates = coexpression_replicates
        self.coexpression_preprocessing = coexpression_preprocessing

        self.pca_plot = pca_plot
        self.tsne_plot = tsne_plot
        self.volcano_plot = volcano_plot
        self.ma_plot = ma_plot
        self.deg_heatmap = deg_heatmap
        self.heatmap_top_genes = heatmap_top_genes
        self.sample_qc_plot = sample_qc_plot
        self.rle_plot = rle_plot
        self.de_diagnostic_plots = de_diagnostic_plots
        self.volcano_label_top_n = volcano_label_top_n
        self.venn = venn
        self.upset = upset
        self.upset_min_intersection = upset_min_intersection
        self.upset_max_intersections = upset_max_intersections
        self.venn_comparisons = venn_comparisons
        self.venn_label = venn_label
        self.stringtie_summary_plot = stringtie_summary_plot
        self.skip_report = skip_report
        self.report_formats = report_formats
        self.report_title = report_title

        pending_kwargs = dict(kwargs)

        self.logger: Union[LogManager, _RawLoggerAdapter]
        if logger is None:
            self.logger = LogManager()
        elif hasattr(logger, "logger"):
            self.logger = logger
        elif isinstance(logger, logging.Logger):
            self.logger = _RawLoggerAdapter(logger)
        else:
            raise TypeError(f"logger must be a LogManager-like object, logging.Logger, or None; got {type(logger).__name__}")

        for key, value in pending_kwargs.items():
            if hasattr(self, key):
                self.logger.warning(
                    "Pipeline.__init__ kwarg '%s' overrides existing attribute (old=%r, new=%r)",
                    key,
                    getattr(self, key),
                    value,
                )
            setattr(self, key, value)

        if "threads" in pending_kwargs:
            requested_threads = pending_kwargs["threads"]
        if "memory" in pending_kwargs:
            requested_memory = pending_kwargs["memory"]
        if "run_coexpression" in pending_kwargs and "enable_coexpression" not in pending_kwargs:
            self.enable_coexpression = bool(self.run_coexpression)
        elif "enable_coexpression" in pending_kwargs and "run_coexpression" not in pending_kwargs:
            self.run_coexpression = bool(self.enable_coexpression)
        if "run_transcript_assembly" in pending_kwargs and "enable_transcript_assembly" not in pending_kwargs:
            self.enable_transcript_assembly = bool(pending_kwargs["run_transcript_assembly"])
        if "run_multimapped_groups" in pending_kwargs and "enable_multimapped_groups" not in pending_kwargs:
            self.enable_multimapped_groups = bool(pending_kwargs["run_multimapped_groups"])
        if "quantification_tool" in pending_kwargs and "quant_method" not in pending_kwargs:
            self.quant_method = str(self.quantification_tool).strip().lower()
            self.quantification_tool = self.quant_method
        elif "quant_method" in pending_kwargs:
            self.quant_method = str(self.quant_method).strip().lower()
            self.quantification_tool = self.quant_method

        if float(self.slurm_wait_timeout_hours) <= 0:
            raise ValueError(f"slurm_wait_timeout_hours must be > 0, got {self.slurm_wait_timeout_hours}")

        self.file_manager = FileManager(self.logger.logger)
        self.command_executor = CommandExecutor(
            self.logger.logger,
            slurm_wait_timeout_seconds=int(float(self.slurm_wait_timeout_hours) * 3600),
        )
        self.input_processor = InputProcessor(self.logger.logger)
        self.resource_manager = ResourceManager(self.logger.logger)
        self.config_manager = ConfigManager(self.logger.logger)
        self.dry_run_manager = DryRunManager(enabled=self.dryrun, logger=self.logger.logger)

        resource_allocation = self.resource_manager.allocate_resources(
            user_threads=requested_threads, user_memory=requested_memory, use_slurm=self.slurm
        )
        self.threads = int(resource_allocation["threads"])
        self.memory = (
            max(1, int(resource_allocation["memory"])) if requested_memory is None else int(resource_allocation["memory"])
        )

        self.logger.info(f"Pipeline configured with {self.threads} threads and {self.memory}GB memory")
        self._validate_init_params()

        self.checkpoint_manager: Optional[CheckpointManager] = None
        self.sample_dict: Dict[str, List[str]] = {}
        self.quality_results: Optional[Dict[str, Any]] = None
        self.quality_trim_results: Optional[Dict[str, Any]] = None
        self.trimming_results: Optional[Dict[str, Any]] = None
        self.trimming_stats_results: Optional[Dict[str, Any]] = None
        self.alignment_results: Optional[Dict[str, Any]] = None
        self.prepared_bam_results: Optional[Dict[str, Any]] = None
        self.alignment_stats_results: Optional[Dict[str, Any]] = None
        self.transcript_assembly_results: Optional[Dict[str, Any]] = None
        self.quantification_results: Optional[Any] = None
        self.normalization_results: Optional[Any] = None
        self.differential_expression_results: Optional[Any] = None
        self.comparisons: List[str] = []
        self._paired_end_cache: Optional[bool] = None
        self._last_slurm_job_id: str = ""
        self.preview_output_dir: str = str(self.output_dir)
        self._last_setup_error: Optional[str] = None
        self._outdir_claimed: bool = False
        self._reused_stages: Dict[str, Any] = {}

        self.preprocessing = PreProcessingRunner(self)
        self.alignment = AlignmentRunner(self)
        self.transcript_assembly = TranscriptAssemblyRunner(self)
        self.quantification = QuantificationRunner(self)
        self.diffexp = DifferentialExpressionRunner(self)
        self.visualization = VisualizationRunner(self)
        self.annotation = AnnotationRunner(self)
        self.downstream = DownstreamRunner(self)

    def __setattr__(self, name: str, value: Any) -> None:
        """Disable disk persistence automatically on any CheckpointManager attached during dry-run mode."""
        if name == "checkpoint_manager" and value is not None and getattr(self, "dryrun", False) and hasattr(value, "persist"):
            value.persist = False
        super().__setattr__(name, value)

    @classmethod
    def from_config(cls, config: Any, logger: Optional[Any] = None) -> "Pipeline":
        """Instantiate ``Pipeline`` from a structured ``PipelineConfig`` object."""
        kwargs = config.to_pipeline_kwargs()
        if logger is not None:
            kwargs["logger"] = logger
        return cls(**kwargs)

    def _consume_controller_bootstrap_outdir(self, raw_output_dir: str) -> Optional[str]:
        """Claim an output directory pre-created solely by ``submit_slurm_controller``."""
        if self.dryrun:
            return None
        out_path = Path(raw_output_dir).resolve()
        marker = out_path / "logs" / ".pyseqrna_controller_bootstrap"
        if not marker.is_file():
            return None

        expected_env_token = os.environ.get("PYSEQRNA_CONTROLLER_BOOTSTRAP", "").strip()
        try:
            recorded_token = marker.read_text(encoding="utf-8").strip()
        except OSError:
            recorded_token = ""

        if not expected_env_token or not recorded_token or expected_env_token != recorded_token:
            return None

        marker.unlink(missing_ok=True)
        return str(out_path)

    def setup(self) -> bool:
        """
        Validate inputs, initialize directories and checkpoints, and parse sample metadata.

        Returns:
            bool: ``True`` if setup completed successfully, otherwise ``False``.
        """
        try:
            self._last_setup_error = None
            self._outdir_claimed = False
            self._reused_stages = {}
            target_preexisted = Path(self.output_dir).resolve().exists()
            if self.resume != "all":
                self.output_dir = str(Path(self.output_dir).resolve())
                self._outdir_claimed = Path(self.output_dir).is_dir()
                ckpt = CheckpointManager(self.output_dir, logger=self.logger.logger, persist=not self.dryrun)
                self.checkpoint_manager = ckpt
                if ckpt.checkpoint_file.exists():
                    self.logger.info(f"📋 Loaded checkpoint from {ckpt.checkpoint_file}")
            else:
                self.logger.info("Setting up PySeqRNA pipeline")
                if not self.file_manager.verify_files_exist(self.input_file, self.reference_genome, self.feature_file):
                    self._last_setup_error = "One or more input files not found"
                    self.logger.error(self._last_setup_error)
                    return False

                bootstrapped_outdir = self._consume_controller_bootstrap_outdir(self.output_dir)
                if bootstrapped_outdir is not None:
                    self.output_dir = bootstrapped_outdir
                else:
                    self.output_dir = self.file_manager.create_main_output_directory(
                        self.output_dir,
                        dry_run=self.dryrun,
                        force_overwrite=self.force,
                        dry_run_manager=self.dry_run_manager,
                        allow_prompt=self._can_prompt_user(),
                    )
                    self.output_dir = str(Path(self.output_dir).resolve())
                self._outdir_claimed = True
                if not self.dryrun:
                    self.logger.info(f"Created output directory: {self.output_dir}")
                else:
                    self.logger.info(f"Planned target output directory: {self.output_dir}")
                ckpt = CheckpointManager(self.output_dir, logger=self.logger.logger, persist=not self.dryrun)
                self.checkpoint_manager = ckpt

                quality_trim_dir = Path(self.output_dir) / "1.Quality_and_trimming"
                if not self.dryrun:
                    quality_trim_dir.mkdir(parents=True, exist_ok=True)
                    self.logger.info(f"Created quality and trimming directory: {quality_trim_dir}")
                else:
                    self.logger.info(f"Would create quality and trimming directory: {quality_trim_dir}")

            out_path_obj = Path(self.output_dir)
            if (
                self.dryrun
                and not target_preexisted
                and not out_path_obj.name.lower().endswith(("dryrun", "dry_run", "preview"))
            ):
                self.preview_output_dir = f"{self.output_dir}_dryrun"
            else:
                self.preview_output_dir = str(self.output_dir)

            self.logger.update_log_directory(self.preview_output_dir)

            if self.dryrun:
                ckpt.dry_run_completed = True
                self.logger.info("Set dry_run_completed flag to True in memory for dry-run mode (checkpoint file untouched)")

            self.logger.info("Checkpoint manager initialized")

            sample_data = self.input_processor.process_sample_file(
                self.input_file,
                self.samples_path,
                paired=self.force_paired,
            )
            self.sample_dict = sample_data["samples"]
            self.comparisons = sample_data.get("combinations", [])
            self._paired_end_cache = sample_data.get("paired")
            self.logger.info(f"Successfully processed {len(self.sample_dict)} samples")

            if self.resume != "all":
                if not self.validate_resume_prerequisites(self.resume):
                    return False
                self._log_resume_status(self.resume)
                self._check_required_directories(self.resume)

            sample_labels = sample_data.get("sample_labels", {})
            detail_sample_stages = {
                "all",
                "quality",
                "trimming",
                "quality_trim",
                "alignment",
                "bam_preparation",
                "alignment_stats",
                "transcript_assembly",
                "quantification",
                "multimapped_groups",
            }
            if self.resume in detail_sample_stages:
                for sample_name, sample_info in self.sample_dict.items():
                    sample_label = sample_labels.get(
                        sample_name,
                        sample_info[0] if len(sample_info) > 0 else sample_name,
                    )
                    self.logger.info(
                        f"Sample: {sample_label}, Replication: {sample_name}, "
                        f"Identifier: {sample_info[1]}, File: {sample_info[2]}"
                    )
            else:
                factor_count = len({info[1] for info in self.sample_dict.values() if len(info) > 1})
                self.logger.info(
                    "Loaded %d samples across %d factor(s); per-sample FASTQ details suppressed for resume stage '%s'.",
                    len(self.sample_dict),
                    factor_count,
                    self.resume,
                )

            if self.slurm:
                self._setup_slurm_config()

            self.logger.info("Pipeline setup completed successfully")
            return True

        except Exception as exc:
            self._last_setup_error = str(exc)
            self.logger.error(f"Pipeline setup failed: {exc}", exc_info=True)
            return False

    def run_quality_control(self) -> bool:
        """Run raw-read quality control via ``PreProcessingRunner``."""
        return self.preprocessing.run_quality_control()

    def run_quality_control_trim(self) -> bool:
        """Run post-trimming quality control via ``PreProcessingRunner``."""
        return self.preprocessing.run_quality_control_trim()

    def run_trimming(self) -> bool:
        """Run adapter and quality read trimming via ``PreProcessingRunner``."""
        return self.preprocessing.run_trimming()

    def run_alignment(self) -> bool:
        """Run reference genome read alignment via ``AlignmentRunner``."""
        return self.alignment.run_alignment()

    def _extract_bam_path(self, sample_info: Any) -> Optional[str]:
        """Extract a BAM file path from a string, sequence, or alignment metadata dict."""
        return self.alignment._extract_bam_path(sample_info)

    def _load_alignment_results_from_checkpoint(self) -> bool:
        """Load per-sample alignment outputs from checkpoint into pipeline state."""
        return self.alignment._load_alignment_results_from_checkpoint()

    def _load_prepared_bams_from_checkpoint(self) -> bool:
        """Load coordinate-sorted prepared BAM outputs from checkpoint into pipeline state."""
        return self.alignment._load_prepared_bams_from_checkpoint()

    def _prepared_bam_is_current(
        self,
        bam_file: Path,
        bai_file: Path,
        source_bam: Optional[Path] = None,
    ) -> bool:
        """Return ``True`` when a prepared BAM and its ``.bai`` index exist and are current relative to ``source_bam``."""
        return self.alignment._prepared_bam_is_current(bam_file, bai_file, source_bam=source_bam)

    def _build_bam_preparation_command(
        self,
        sample_id: str,
        input_bam: Path,
        prepared_bam: Path,
        marker_file: Path,
        threads: int,
        memory_gb: int,
    ) -> str:
        """Build a shell command that coordinate-sorts and indexes a single sample BAM."""
        return self.alignment._build_bam_preparation_command(
            sample_id, input_bam, prepared_bam, marker_file, threads, memory_gb
        )

    def run_bam_preparation(self) -> bool:
        """Coordinate-sort and index alignment BAMs once for downstream reuse."""
        return self.alignment.run_bam_preparation()

    def run_alignment_statistics(self) -> bool:
        """Generate per-sample alignment statistics via ``AlignmentRunner``."""
        return self.alignment.run_alignment_statistics()

    def run_transcript_assembly(self) -> bool:
        """Run reference-guided transcript assembly via ``TranscriptAssemblyRunner``."""
        return self.transcript_assembly.run_transcript_assembly()

    def run_multimapped_groups(self) -> bool:
        """Run multimapped gene group (MMG) quantification via ``QuantificationRunner``."""
        return self.quantification.run_multimapped_groups()

    def run_quantification(self) -> bool:
        """Run gene expression count quantification via ``QuantificationRunner``."""
        return self.quantification.run_quantification()

    def run_normalization(self) -> bool:
        """Run gene expression count normalization via ``QuantificationRunner``."""
        return self.quantification.run_normalization()

    def run_sample_clustering(self) -> bool:
        """Run sample similarity clustering from normalized counts via ``DownstreamRunner``."""
        return self.downstream.run_sample_clustering()

    def run_coexpression_analysis(self) -> bool:
        """Run gene co-expression clustering from normalized counts via ``DownstreamRunner``."""
        return self.downstream.run_coexpression_analysis()

    def run_differential_expression(self) -> bool:
        """Run differential expression analysis via ``DifferentialExpressionRunner``."""
        return self.diffexp.run_differential_expression()

    def run_report(self) -> bool:
        """Generate comprehensive multi-format analysis reports via ``DownstreamRunner``."""
        return self.downstream.run_report()

    def run_visualization(self) -> bool:
        """Run publication diagnostic and summary visualization via ``VisualizationRunner``."""
        return self.visualization.run_visualization()

    def run_gene_ontology(self) -> bool:
        """Run Gene Ontology enrichment analysis on DEG lists via ``AnnotationRunner``."""
        return self.annotation.run_gene_ontology()

    def run_pathway_enrichment(self) -> bool:
        """Run KEGG pathway enrichment analysis on DEG lists via ``AnnotationRunner``."""
        return self.annotation.run_pathway_enrichment()

    def run_annotation(self) -> bool:
        """Run all enabled functional annotation enrichment analyses via ``AnnotationRunner``."""
        return self.annotation.run_annotation()

    def run(self) -> bool:
        """
        Execute the configured PySeqRNA pipeline from start or from ``self.resume``.

        Returns:
            bool: ``True`` if all scheduled stages and reporting succeeded, else ``False``.
        """
        try:
            self.logger.info("Starting PySeqRNA pipeline execution")
            if not self.setup():
                if self.dryrun or self._outdir_claimed:
                    try:
                        self._write_run_record(
                            success=False,
                            error=self._last_setup_error or "Pipeline setup or prerequisite validation failed",
                        )
                    except Exception as record_error:
                        self.logger.warning(f"Failed to write run record after setup failure: {record_error}")
                return False

            self._log_pipeline_status_for_current_run()
            pipeline_stages = get_pipeline_stages(self)

            if self.resume == "all":
                stages_to_run = pipeline_stages
            else:
                stages_to_run = []
                resume_found = False
                for stage_name, stage_func in pipeline_stages:
                    if stage_name == self.resume:
                        resume_found = True
                    if resume_found:
                        stages_to_run.append((stage_name, stage_func))
                if not resume_found:
                    err_msg = f"Invalid resume point: {self.resume}"
                    self.logger.error(err_msg)
                    if self.dryrun or self._outdir_claimed:
                        self._write_run_record(success=False, error=err_msg)
                    return False

            skipped_stages = {
                name
                for name, is_skipped in (
                    ("alignment", self.skip_alignment),
                    ("quantification", self.skip_quantification),
                    ("normalization", not self.normalize_counts),
                    ("differential", self.skip_diffexp),
                )
                if is_skipped
            }

            for stage_name, stage_func in stages_to_run:
                self.logger.info(f"Running stage: {stage_name}")
                readiness = self._prepare_stage_for_execution(stage_name, skipped_stages)
                if readiness == "skip":
                    continue
                if readiness == "abort":
                    return False
                if readiness == "failed":
                    self._write_run_record(success=False, error=f"Stage '{stage_name}' readiness preparation failed")
                    return False

                if not stage_func():
                    self._write_run_record(success=False, error=f"Stage '{stage_name}' failed")
                    return False

            if self.dryrun:
                preview_dir = Path(getattr(self, "preview_output_dir", self.output_dir))
                preview_dir.mkdir(parents=True, exist_ok=True)
                report_path = preview_dir / "dry_run_report.txt"
                self.dry_run_manager.generate_dry_run_report(str(report_path))
                self.logger.info(f"Dry-run report generated at {report_path}")
            else:
                self.logger.info(
                    "Skipping legacy execution_report.txt; run status is recorded in checkpoint and final reports"
                )

            if not self.run_report():
                self._write_run_record(success=False, error="Report generation failed")
                return False

            self._write_run_record(success=True)
            self.logger.info("PySeqRNA pipeline completed successfully!")
            return True

        except Exception as exc:
            self.logger.error(f"Pipeline execution failed: {exc}", exc_info=True)
            try:
                self._write_run_record(success=False, error=str(exc))
            except Exception as record_error:
                self.logger.warning(f"Failed to write run record after pipeline error: {record_error}")
            return False
        finally:
            self.logger.close_logger()


__all__ = ["Pipeline", "_RawLoggerAdapter"]

__author__ = "Naveen Duhan"
