#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Differential Expression Runner

This module coordinates differential gene expression analysis steps. It interfaces with
statistical packages (PyDiffExp, DESeq2, or edgeR) to discover differentially expressed genes (DEGs),
manages target comparisons, filters results by significance thresholds, and archives output logs.

Features:
    - Statistical testing for DEGs using PyDiffExp, DESeq2, or edgeR
    - Dynamic comparison setup from experimental factor designs
    - Checkpoint evaluation and smart resume verification on tool/normalization changes
    - File tracking including size, modification times, and existence audits
    - Optional multi-mapped groups (MMG) differential expression analysis

Configuration:
    - Configured via Pipeline context properties (skip_diffexp, diffexp_tool, diffexp_normalization, diffexp_abundance, diffexp_dispersion, diffexp_test, fdr_threshold, log2fc_threshold, pvalue_threshold, subset, enable_multimapped_groups).

Dependencies:
    - Python packages: pathlib, datetime
    - External packages/tools: R environment with DESeq2/edgeR installed (optional, depends on tool choice)

Classes / Functions / Exceptions:
    - DifferentialExpressionRunner: Coordinates differential expression analysis steps using PyDiffExp, DESeq2, or edgeR.

:Created: May 20, 2021
:Updated: May 12, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, cast

if TYPE_CHECKING:
    from ..pipeline import Pipeline


class DifferentialExpressionRunner:
    """Coordinate differential expression analysis stages using PyDiffExp, DESeq2, or edgeR."""

    def __init__(self, pipeline_context: Pipeline) -> None:
        """Initialize the differential expression runner with an active ``Pipeline`` context."""
        self.ctx = pipeline_context

    def run_differential_expression(self) -> bool:
        """
        Run differential expression analysis using the selected tool.

        Returns:
            True if successful, False otherwise
        """
        if self.ctx.skip_diffexp:
            self.ctx.logger.info("Differential expression analysis skipped by user request")
            return True

        ckpt = self.ctx.checkpoint_manager
        diffexp_tool_name = str(self.ctx.diffexp_tool).lower()

        # Only check for completed stages if we're in resume mode (not 'all')
        if self.ctx.resume != "all" and ckpt is not None and ckpt.is_stage_complete("differential"):
            stage_metadata = ckpt.get_stage_metadata("differential")
            stored_settings: Dict[str, Any] = stage_metadata or {}
            completed_tool = str(stored_settings.get("tool", "unknown"))

            # Check if tool and native component settings match.
            component_matches = True
            if diffexp_tool_name == "pydiffexp":
                component_matches = (
                    stored_settings.get("diffexp_normalization") == self.ctx.diffexp_normalization
                    and stored_settings.get("diffexp_abundance") == self.ctx.diffexp_abundance
                    and stored_settings.get("diffexp_dispersion") == self.ctx.diffexp_dispersion
                    and stored_settings.get("diffexp_test") == self.ctx.diffexp_test
                    and stored_settings.get("diffexp_shrinkage", "none") == getattr(self.ctx, "diffexp_shrinkage", "none")
                    and bool(stored_settings.get("diffexp_filter_by_expr", False))
                    == bool(getattr(self.ctx, "diffexp_filter_by_expr", False))
                )
            q_meta = ckpt.get_stage_metadata("quantification")
            m_meta = ckpt.get_stage_metadata("multimapped_groups")
            upstream_matches = True
            if stored_settings.get("upstream_quantification_time") and isinstance(q_meta, dict):
                upstream_matches = upstream_matches and (
                    stored_settings.get("upstream_quantification_time") == q_meta.get("completion_time")
                )
            if stored_settings.get("upstream_mmg_time") and isinstance(m_meta, dict):
                upstream_matches = upstream_matches and (
                    stored_settings.get("upstream_mmg_time") == m_meta.get("completion_time")
                )
            # Thresholds and subsetting change the filtered DEG tables, so they are part of the
            # settings fingerprint too. Keys missing from older checkpoints are not compared.
            requested_settings: Dict[str, Any] = {
                "fdr_threshold": self.ctx.fdr_threshold,
                "log2fc_threshold": self.ctx.log2fc_threshold,
                "pvalue_threshold": self.ctx.pvalue_threshold,
                "subset": self.ctx.subset,
            }

            def _setting_matches(stored: Any, requested: Any) -> bool:
                """Compare stored checkpoint scalar against requested pipeline parameter."""
                if isinstance(requested, float) and isinstance(stored, (int, float)):
                    return abs(float(stored) - requested) < 1e-12
                return stored == requested

            threshold_matches = all(
                _setting_matches(stored_settings[key], value)
                for key, value in requested_settings.items()
                if stored_settings.get(key) is not None
            )
            tool_matches = (
                completed_tool.lower() == diffexp_tool_name and component_matches and threshold_matches and upstream_matches
            )

            if tool_matches:
                # Ask user if they want to re-run or skip
                user_choice = self.ctx._ask_user_rerun_stage("differential", completed_tool)

                if user_choice is None:  # User cancelled
                    return False
                elif user_choice is False:  # User chose to skip
                    if hasattr(self.ctx, "_record_reused_stage"):
                        self.ctx._record_reused_stage("differential", stored_settings)
                    # Load differential expression results from checkpoint
                    if "output_file" in stored_settings:
                        self.ctx.differential_expression_results = stored_settings["output_file"]
                        self.ctx.logger.info(
                            f"Differential expression already completed with {self.ctx.diffexp_tool}, loaded results from checkpoint"
                        )
                    else:
                        self.ctx.logger.info(
                            f"Differential expression already completed with {self.ctx.diffexp_tool}, skipping"
                        )
                    return True
                else:  # User chose to re-run
                    self.ctx.logger.info("User chose to re-run differential expression stage")
                    # Mark as incomplete to force re-run
                    ckpt.mark_stage_incomplete("differential")
            else:
                # Tool mismatch - inform user and ask
                mismatch_info = f"Tool/settings mismatch: {completed_tool} vs {self.ctx.diffexp_tool}"

                self.ctx.logger.warning(f"Differential expression stage completed with different settings: {mismatch_info}")
                user_choice = self.ctx._ask_user_rerun_stage(
                    "differential", f"{completed_tool} (different settings)", settings_changed=True
                )

                if user_choice is None:  # User cancelled
                    return False
                elif user_choice is False:  # User chose to skip
                    if hasattr(self.ctx, "_record_reused_stage"):
                        self.ctx._record_reused_stage("differential", stored_settings)
                    if "output_file" in stored_settings:
                        self.ctx.differential_expression_results = stored_settings["output_file"]
                    self.ctx.logger.warning("User chose to skip despite tool mismatch. This may cause issues.")
                    return True
                else:  # User chose to re-run
                    self.ctx.logger.info("User chose to re-run differential expression stage with new settings")
                    # Mark as incomplete to force re-run
                    ckpt.mark_stage_incomplete("differential")

        self.ctx.logger.info(f"Starting differential expression analysis with {self.ctx.diffexp_tool}")

        # Check dependencies - need quantification results
        if self.ctx.quantification_results is None:
            if ckpt is not None and ckpt.is_stage_complete("quantification"):
                quantification_metadata = ckpt.get_stage_metadata("quantification")
                if quantification_metadata and "output_file" in quantification_metadata:
                    self.ctx.quantification_results = quantification_metadata["output_file"]
                    self.ctx.logger.info("Loaded quantification results from checkpoint")
                else:
                    self.ctx.logger.error("Quantification results not found in checkpoint")
                    return False
            else:
                self.ctx.logger.error("Quantification must be completed before differential expression")
                return False

        # Validate annotation file exists
        if not Path(self.ctx.feature_file).exists():
            self.ctx.logger.error(f"Annotation file not found: {self.ctx.feature_file}")
            return False

        try:
            # Create differential expression directory structure
            diffexp_dir = Path(self.ctx.output_dir) / "4.Differential_Expression"
            self.ctx._clean_and_create_directory(diffexp_dir, "differential expression")

            # Available differential expression tools
            from ...modules.diffexp import create_diffexp_analyzer, get_available_tools

            available_tools = get_available_tools()
            if diffexp_tool_name not in available_tools:
                self.ctx.logger.error(
                    f"Unsupported differential expression tool: {self.ctx.diffexp_tool}. Available: {', '.join(available_tools)}"
                )
                return False

            # Create differential expression analyzer using factory function
            # Get actual combinations from input processor instead of hardcoded ones
            sample_data = self.ctx.input_processor.process_sample_file(
                self.ctx.input_file,
                self.ctx.samples_path,
                paired=self.ctx.force_paired,
            )
            self.ctx._paired_end_cache = sample_data.get("paired", self.ctx._paired_end_cache)
            actual_combinations = sample_data["combinations"]
            processed_targets = sample_data["targets"]  # Get the processed targets DataFrame

            self.ctx.logger.info(f"Using sample combinations: {actual_combinations}")

            diffexp_module = create_diffexp_analyzer(
                tool_name=diffexp_tool_name,
                count_matrix_file=cast(Any, self.ctx.quantification_results),  # Pass DataFrame or path directly
                sample_info_file=cast(Any, processed_targets),  # Pass DataFrame directly
                comparisons=actual_combinations,  # Use actual combinations from input processor
                out_dir=str(diffexp_dir),
                param_dir=self.ctx.param_dir,
                species=self.ctx.species,
                organism_type=self.ctx.organism_type,
                add_gene_names=self.ctx.add_gene_names,
                logger=self.ctx.logger.logger,
                fdr_threshold=self.ctx.fdr_threshold,
                log2fc_threshold=self.ctx.log2fc_threshold,
                dryrun=self.ctx.dryrun,
                dry_run_manager=self.ctx.dry_run_manager,
                subset=self.ctx.subset,
                diffexp_normalization=self.ctx.diffexp_normalization,
                diffexp_abundance=self.ctx.diffexp_abundance,
                diffexp_dispersion=self.ctx.diffexp_dispersion,
                diffexp_test=self.ctx.diffexp_test,
                diffexp_shrinkage=getattr(self.ctx, "diffexp_shrinkage", "none"),
                diffexp_filter_by_expr=getattr(self.ctx, "diffexp_filter_by_expr", False),
                feature_file=self.ctx.feature_file,
                source=self.ctx.source,
                ensembl_assembly=getattr(self.ctx, "ensembl_assembly", None),
                ensembl_version=getattr(self.ctx, "ensembl_version", "default"),
                xref_file=getattr(self.ctx, "xref_file", None),
                annotation_cache_dir=getattr(self.ctx, "annotation_cache_dir", None),
            )

            # Run differential expression
            results = diffexp_module.run()

            # Store differential expression results
            self.ctx.differential_expression_results = results

            # Record executed commands from the differential expression module
            cmd_exec = getattr(diffexp_module, "command_executor", None)
            executed = getattr(cmd_exec, "executed_commands", None)
            if isinstance(executed, list):
                self.ctx.dry_run_manager.record_executed_commands(executed)

            mmg_results = None
            if self.ctx.enable_multimapped_groups:
                mmg_results = self.ctx._run_mmg_differential_expression(
                    diffexp_dir=diffexp_dir,
                    processed_targets=processed_targets,
                    actual_combinations=actual_combinations,
                )

            # Generate summary statistics
            if results is not None and isinstance(results, dict):
                stats = diffexp_module.get_summary_stats(results)
                self.ctx.logger.info("Differential expression completed successfully:")
                self.ctx.logger.info(f"  - Tool: {self.ctx.diffexp_tool}")
                if diffexp_tool_name == "pydiffexp":
                    self.ctx.logger.info(
                        "  - Components: normalization=%s, dispersion=%s, test=%s, shrinkage=%s",
                        self.ctx.diffexp_normalization,
                        self.ctx.diffexp_dispersion,
                        self.ctx.diffexp_test,
                        getattr(self.ctx, "diffexp_shrinkage", "none"),
                    )
                self.ctx.logger.info(f"  - Genes: {stats.get('total_genes', 0)}")
                self.ctx.logger.info(f"  - Samples: {stats.get('total_samples', 0)}")
                self.ctx.logger.info(f"  - Total genes tested: {stats.get('total_genes_tested', 0)}")
                self.ctx.logger.info(f"  - Genes with significant results: {stats.get('genes_with_significant_results', 0)}")

            # Enhanced metadata collection with detailed file tracking
            output_files: List[str] = list(results.get("output_files", [])) if isinstance(results, dict) else []
            if mmg_results:
                output_files.extend(mmg_results.get("output_files", []))
            xlsx_main = diffexp_dir / "All_gene_expression.xlsx"
            tsv_main = diffexp_dir / "All_gene_expression.tsv"
            if xlsx_main.exists():
                main_output_file = str(xlsx_main)
            elif tsv_main.exists():
                main_output_file = str(tsv_main)
            else:
                main_output_file = (
                    str(xlsx_main) if output_files else str(diffexp_dir / "Differential_Expression_Results.xlsx")
                )

            # Collect detailed file information
            detailed_output_files: Dict[str, Any] = {}
            total_size = 0
            for file_path in output_files:
                if Path(file_path).exists():
                    file_size = Path(file_path).stat().st_size
                    detailed_output_files[file_path] = {
                        "size_bytes": file_size,
                        "size_mb": round(file_size / (1024 * 1024), 2),
                        "exists": True,
                        "modified": datetime.fromtimestamp(Path(file_path).stat().st_mtime).isoformat(),
                    }
                    total_size += file_size
                else:
                    detailed_output_files[file_path] = {
                        "exists": False,
                        "error": "File not found",
                    }

            q_meta_now = ckpt.get_stage_metadata("quantification") if ckpt is not None else None
            m_meta_now = ckpt.get_stage_metadata("multimapped_groups") if ckpt is not None else None
            # Enhanced metadata with comprehensive information
            metadata = {
                "tool": diffexp_tool_name,
                "diffexp_normalization": self.ctx.diffexp_normalization,
                "diffexp_abundance": self.ctx.diffexp_abundance,
                "diffexp_dispersion": self.ctx.diffexp_dispersion,
                "diffexp_test": self.ctx.diffexp_test,
                "diffexp_shrinkage": getattr(self.ctx, "diffexp_shrinkage", "none"),
                "diffexp_filter_by_expr": getattr(self.ctx, "diffexp_filter_by_expr", False),
                "upstream_quantification_time": (q_meta_now or {}).get("completion_time"),
                "upstream_mmg_time": (m_meta_now or {}).get("completion_time"),
                "output_file": main_output_file,
                "output_files": output_files,
                "detailed_output_files": detailed_output_files,
                "total_output_size_mb": round(total_size / (1024 * 1024), 2),
                "feature_file": self.ctx.feature_file,
                "execution_time": datetime.now().isoformat(),
                "comparisons": len(actual_combinations),
                "fdr_threshold": self.ctx.fdr_threshold,
                "log2fc_threshold": self.ctx.log2fc_threshold,
                "pvalue_threshold": self.ctx.pvalue_threshold,
                "subset": self.ctx.subset,
                "summary_stats": (
                    self.ctx._convert_numpy_for_json(results.get("summary", {})) if isinstance(results, dict) else {}
                ),
                "mmg_summary_stats": self.ctx._convert_numpy_for_json(mmg_results.get("summary", {})) if mmg_results else {},
            }

            if ckpt is not None:
                ckpt.mark_stage_complete("differential", metadata=metadata, dry_run=self.ctx.dryrun)

            return True

        except Exception as e:
            self.ctx.logger.error(f"Differential expression with {self.ctx.diffexp_tool} failed: {e}")
            return False


__author__ = "Naveen Duhan"
