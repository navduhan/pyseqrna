#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Downstream Analysis Runner

This module coordinates downstream analysis tasks following differential expression and
normalization. It runs sample similarity clustering, gene co-expression clustering,
and generates multi-format summary reports.

Features:
    - Gene co-expression clustering using PyCoexpression
    - Sample similarity clustering with hierarchical or k-means algorithms
    - Verification of input normalization matrices before analytical executions
    - Detailed checkpointing to save execution configurations and statistics
    - Automated report generation in HTML, Markdown, and JSON formats

Configuration:
    - Configured via Pipeline context properties (enable_coexpression, coexpression_tool, coexpression_tightness, coexpression_k_values, coexpression_outlier, coexpression_cluster_size, coexpression_replicates, coexpression_preprocessing, run_clustering, cluster_target, cluster_method, cluster_count, cluster_metric, cluster_linkage, cluster_top_variable, cluster_no_log, cluster_scale, cluster_no_heatmap, cluster_cmap, skip_report, report_formats, report_title).

Dependencies:
    - Python packages: pathlib, datetime
    - Python modules: pyseqrna.modules.clustering, pyseqrna.modules.coexpression, pyseqrna.modules.reporting

Classes / Functions / Exceptions:
    - DownstreamRunner: Coordinates downstream RNA-seq pipeline steps including co-expression analysis, sample clustering, and multi-format report generation.

:Created: May 20, 2021
:Updated: May 12, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict

from ...modules.clustering import ClusteringAnalyzer
from ...modules.coexpression import PyCoexpression
from ...modules.reporting import ReportGenerationError, ReportGenerator

if TYPE_CHECKING:
    from ..pipeline import Pipeline


class DownstreamRunner:
    """Coordinate sample clustering, gene co-expression clustering, and summary reporting."""

    def __init__(self, pipeline_context: Pipeline) -> None:
        """Initialize the downstream runner with a shared Pipeline context."""
        self.ctx = pipeline_context

    def _resolve_normalized_counts_file(self) -> Path:
        """Resolve the normalized counts Excel file from standard output or checkpoint state."""
        default_file = (
            Path(self.ctx.output_dir) / "4.Normalization" / f"{self.ctx.normalization_method.upper()}_normalized_counts.xlsx"
        )
        if default_file.exists():
            return default_file

        norm_results = getattr(self.ctx, "normalization_results", None)
        if isinstance(norm_results, dict):
            candidate = norm_results.get("normalized_counts_file")
            if candidate and Path(candidate).exists():
                return Path(candidate)

        ckpt = getattr(self.ctx, "checkpoint_manager", None)
        if ckpt is not None and hasattr(ckpt, "get_stage_metadata"):
            norm_meta = ckpt.get_stage_metadata("normalization") or {}
            candidate = norm_meta.get("output_file")
            if candidate and Path(candidate).exists():
                return Path(candidate)

        return default_file

    def run_coexpression_analysis(self) -> bool:
        """Run gene co-expression analysis from normalized counts."""
        if not self.ctx.enable_coexpression:
            self.ctx.logger.info("Skipping co-expression analysis as requested")
            return True

        ckpt = getattr(self.ctx, "checkpoint_manager", None)
        norm_meta = (
            ckpt.get_stage_metadata("normalization") if ckpt is not None and hasattr(ckpt, "get_stage_metadata") else None
        )
        coexp_fp: Dict[str, Any] = {
            "tool": str(getattr(self.ctx, "coexpression_tool", "pycoexpression") or "pycoexpression").lower(),
            "tightness": getattr(self.ctx, "coexpression_tightness", None),
            "k_values": getattr(self.ctx, "coexpression_k_values", None),
            "outlier": getattr(self.ctx, "coexpression_outlier", None),
            "cluster_size": getattr(self.ctx, "coexpression_cluster_size", None),
            "replicates": getattr(self.ctx, "coexpression_replicates", None),
            "preprocessing": getattr(self.ctx, "coexpression_preprocessing", None),
            "upstream_normalization_time": (norm_meta or {}).get("completion_time"),
        }
        if (
            getattr(self.ctx, "resume", "all") != "all"
            and ckpt is not None
            and hasattr(ckpt, "is_stage_complete")
            and ckpt.is_stage_complete("coexpression")
        ):
            stage_meta = ckpt.get_stage_metadata("coexpression") or {}
            stored_fp = stage_meta.get("settings_fingerprint")
            settings_changed = isinstance(stored_fp, dict) and stored_fp != coexp_fp
            choice = self.ctx._ask_user_rerun_stage(
                "coexpression", self.ctx.coexpression_tool, settings_changed=settings_changed
            )
            if choice is None:
                return False
            if choice is False:
                if hasattr(self.ctx, "_record_reused_stage"):
                    self.ctx._record_reused_stage("coexpression", stage_meta)
                self.ctx.logger.info("Co-expression analysis already completed, skipping")
                return True
            ckpt.mark_stage_incomplete("coexpression")

        try:
            if str(self.ctx.coexpression_tool).lower() != "pycoexpression":
                self.ctx.logger.error(f"Unsupported co-expression tool: {self.ctx.coexpression_tool}")
                return False

            coexpression_dir = Path(self.ctx.output_dir) / "5.Coexpression"
            self.ctx._clean_and_create_directory(coexpression_dir, "co-expression analysis")

            normalized_file = self._resolve_normalized_counts_file()
            if not normalized_file.exists() and not self.ctx.dryrun:
                self.ctx.logger.error(f"Normalized counts file not found for co-expression analysis: {normalized_file}")
                return False

            self.ctx.logger.info("Running built-in gene co-expression analysis (PyCoexpression)")
            runner = PyCoexpression(
                matrix_file=str(normalized_file),
                out_dir=str(coexpression_dir),
                param_dir=getattr(self.ctx, "param_dir", None),
                logger=self.ctx.logger.logger,
                dryrun=self.ctx.dryrun,
                dry_run_manager=self.ctx.dry_run_manager,
            )
            result = runner.run(
                tightness=self.ctx.coexpression_tightness,
                k_values=self.ctx.coexpression_k_values,
                outlier=self.ctx.coexpression_outlier,
                cluster_size=self.ctx.coexpression_cluster_size,
                replicates=self.ctx.coexpression_replicates,
                preprocessing=self.ctx.coexpression_preprocessing,
            )

            metadata = {
                "tool": self.ctx.coexpression_tool,
                "settings_fingerprint": coexp_fp,
                "input_file": str(normalized_file),
                "output_directory": str(coexpression_dir),
                "command": result.get("command"),
                "parameters": result.get("parameters"),
                "k_selected": result.get("k_selected"),
                "valid_clusters": result.get("valid_clusters"),
                "clustered_genes": result.get("clustered_genes"),
                "unclustered_genes": result.get("unclustered_genes"),
                "execution_time": datetime.now().isoformat(),
            }
            ckpt = self.ctx.checkpoint_manager
            if ckpt is not None:
                ckpt.mark_stage_complete("coexpression", metadata=metadata, dry_run=self.ctx.dryrun)
            self.ctx.logger.info("Co-expression analysis completed successfully")
            return True

        except Exception as e:
            self.ctx.logger.error(f"Co-expression analysis failed: {e}")
            return False

    def run_sample_clustering(self) -> bool:
        """Run sample similarity clustering from normalized counts."""
        if not self.ctx.run_clustering:
            self.ctx.logger.info("Skipping sample clustering as requested")
            return True

        ckpt = getattr(self.ctx, "checkpoint_manager", None)
        norm_meta = (
            ckpt.get_stage_metadata("normalization") if ckpt is not None and hasattr(ckpt, "get_stage_metadata") else None
        )
        cluster_fp: Dict[str, Any] = {
            "cluster_target": getattr(self.ctx, "cluster_target", None),
            "cluster_method": getattr(self.ctx, "cluster_method", None),
            "cluster_count": getattr(self.ctx, "cluster_count", None),
            "cluster_metric": getattr(self.ctx, "cluster_metric", None),
            "cluster_linkage": getattr(self.ctx, "cluster_linkage", None),
            "cluster_top_variable": getattr(self.ctx, "cluster_top_variable", None),
            "cluster_no_log": getattr(self.ctx, "cluster_no_log", None),
            "cluster_scale": getattr(self.ctx, "cluster_scale", None),
            "cluster_no_heatmap": getattr(self.ctx, "cluster_no_heatmap", None),
            "cluster_cmap": getattr(self.ctx, "cluster_cmap", None),
            "upstream_normalization_time": (norm_meta or {}).get("completion_time"),
        }
        if (
            getattr(self.ctx, "resume", "all") != "all"
            and ckpt is not None
            and hasattr(ckpt, "is_stage_complete")
            and ckpt.is_stage_complete("sample_clustering")
        ):
            stage_meta = ckpt.get_stage_metadata("sample_clustering") or {}
            stored_fp = stage_meta.get("settings_fingerprint")
            settings_changed = isinstance(stored_fp, dict) and stored_fp != cluster_fp
            choice = self.ctx._ask_user_rerun_stage(
                "sample_clustering", str(self.ctx.cluster_method), settings_changed=settings_changed
            )
            if choice is None:
                return False
            if choice is False:
                if hasattr(self.ctx, "_record_reused_stage"):
                    self.ctx._record_reused_stage("sample_clustering", stage_meta)
                self.ctx.logger.info("Sample clustering already completed, skipping")
                return True
            ckpt.mark_stage_incomplete("sample_clustering")

        try:
            clustering_dir = Path(self.ctx.output_dir) / "5.Clustering"
            self.ctx._clean_and_create_directory(clustering_dir, "sample clustering")

            normalized_file = self._resolve_normalized_counts_file()
            if not normalized_file.exists() and not self.ctx.dryrun:
                self.ctx.logger.error(f"Normalized counts file not found for clustering: {normalized_file}")
                return False

            self.ctx.logger.info("Running sample similarity clustering")
            analyzer = ClusteringAnalyzer(
                matrix_file=str(normalized_file),
                out_dir=str(clustering_dir),
                gene_column="Gene",
                logger=self.ctx.logger.logger,
                dryrun=self.ctx.dryrun,
                dry_run_manager=self.ctx.dry_run_manager,
            )
            result = analyzer.run(
                cluster_target=self.ctx.cluster_target,
                method=self.ctx.cluster_method,
                n_clusters=self.ctx.cluster_count,
                metric=self.ctx.cluster_metric,
                linkage_method=self.ctx.cluster_linkage,
                top_variable=None if self.ctx.cluster_top_variable == 0 else self.ctx.cluster_top_variable,
                log_transform=not self.ctx.cluster_no_log,
                scale=self.ctx.cluster_scale,
                heatmap=not self.ctx.cluster_no_heatmap,
                color_map=self.ctx.cluster_cmap,
                prefix="sample_clustering",
            )

            outputs = result.get("outputs", {})
            metadata = {
                "settings_fingerprint": cluster_fp,
                "input_file": str(normalized_file),
                "output_directory": str(clustering_dir),
                "outputs": outputs,
                "execution_time": datetime.now().isoformat(),
            }
            ckpt = self.ctx.checkpoint_manager
            if ckpt is not None:
                ckpt.mark_stage_complete("sample_clustering", metadata=metadata, dry_run=self.ctx.dryrun)
            self.ctx.logger.info("Sample clustering completed successfully")
            return True

        except Exception as e:
            self.ctx.logger.error(f"Sample clustering failed: {e}")
            return False

    def run_report(self) -> bool:
        """Generate comprehensive analysis reports from the run directory."""
        if self.ctx.skip_report:
            self.ctx.logger.info("Skipping comprehensive report generation as requested")
            return True
        if self.ctx.dryrun and (Path(self.ctx.output_dir) / "7.Report").exists():
            self.ctx.logger.info("Dry-run mode: preserving existing reports in 7.Report without overwrite")
            return True

        try:
            report_formats = ReportGenerator.parse_formats(self.ctx.report_formats)
            self.ctx.logger.info(f"Generating comprehensive report formats: {', '.join(report_formats)}")
            preview_base = Path(getattr(self.ctx, "preview_output_dir", self.ctx.output_dir))
            target_report_dir = (preview_base / "7.Report") if self.ctx.dryrun else None
            generator = ReportGenerator(
                output_dir=self.ctx.output_dir,
                report_dir=target_report_dir,
                title=self.ctx.report_title,
                input_file=self.ctx.input_file,
                samples_path=self.ctx.samples_path,
                reference_genome=self.ctx.reference_genome,
                feature_file=self.ctx.feature_file,
                config=self.ctx._report_config(),
                logger=self.ctx.logger.logger,
            )
            written = generator.generate(formats=report_formats)
            for fmt, report_path in written.items():
                self.ctx.logger.info(f"Report saved ({fmt}): {report_path}")
            return True
        except ReportGenerationError as exc:
            self.ctx.logger.error(f"Report generation failed: {exc}")
            return False
        except Exception as exc:
            self.ctx.logger.error(f"Unexpected report generation failure: {exc}")
            return False


__author__ = "Naveen Duhan"
