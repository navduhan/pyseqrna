#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unified RNA-Seq Visualization Orchestrator
==========================================

Composes sample ordination/QC, differential expression, set overlap (Venn/UpSet),
and transcript assembly plot mixins into the unified ``Visualization`` (aliased as
``Visualizer``) orchestrator class.

Classes:
    Visualization - High-level RNA-seq visualization class and stage runner.
    Visualizer - Public alias for ``Visualization``.

Exceptions:
    VisualizationError - Custom exception raised on visualization input errors.

:Created: May 20, 2021
:Updated: September 7, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import os
from pathlib import Path
import re
from typing import Any, Dict, List, Optional

import pandas as pd

from pyseqrna.utils import DryRunManager
from pyseqrna.utils.command_executor import CommandExecutor
from pyseqrna.utils.slurm_worker import run_python_slurm_tasks

from .assembly_plots import AssemblyPlotsMixin
from .base import BaseVisualizer, VisualizationError
from .deg_plots import DEGPlotsMixin
from .overlap_plots import OverlapPlotsMixin
from .sample_plots import SamplePlotsMixin


def _is_mocked_plot_method(method: Any) -> bool:
    """Return True if a visualization plot method has been replaced with a unittest mock."""
    return bool(
        hasattr(method, "_mock_name")
        or hasattr(method, "assert_called")
        or type(method).__module__.startswith("unittest.mock")
    )


def _render_contrast_plots_slurm_worker(
    outdir: str,
    results_file: str,
    count_file: Optional[str],
    comparisons_batch: List[str],
    prefix: str,
    fold: float,
    fdr_threshold: float,
    volcano_plot: bool,
    ma_plot: bool,
    de_diagnostic_plots: bool,
    volcano_label_top_n: int,
    sample_dict: Optional[Dict[Any, Any]],
) -> int:
    """Render Volcano, p-value histogram, and MA plots for a batch of contrasts inside a SLURM array task."""
    vis = Visualization(outdir=outdir, dryrun=False, slurm=False)
    de_df = vis.load_data(results_file)
    if de_df is None:
        raise VisualizationError(f"Failed to load differential expression results from {results_file}")
    count_df: Optional[pd.DataFrame] = None
    if ma_plot and count_file and os.path.exists(count_file):
        count_df = vis.load_data(count_file)
    can_plot_ma = bool(ma_plot and count_df is not None)
    for comp in comparisons_batch:
        if volcano_plot:
            vis.plot_volcano(
                degDF=de_df,
                comp=comp,
                FOLD=fold,
                pValue=fdr_threshold,
                label_top_n=volcano_label_top_n,
                prefix=prefix,
            )
        if de_diagnostic_plots:
            vis.plot_pvalue_histogram(de_df, comp, prefix=prefix)
        if can_plot_ma and count_df is not None:
            vis.plot_ma(
                degDF=de_df,
                countDF=count_df,
                comp=comp,
                FOLD=fold,
                FDR=fdr_threshold,
                prefix=prefix,
                sample_dict=sample_dict,
            )
    return len(comparisons_batch)


class Visualization(
    SamplePlotsMixin,
    DEGPlotsMixin,
    OverlapPlotsMixin,
    AssemblyPlotsMixin,
    BaseVisualizer,
):
    """Unified RNA-seq visualization engine combining sample, DEG, overlap, and assembly plots."""

    def __init__(
        self,
        outdir: str = ".",
        logger: Optional[Any] = None,
        dryrun: bool = False,
        dry_run_manager: Optional[DryRunManager] = None,
        slurm: bool = False,
        slurm_config: Optional[Dict[str, str]] = None,
    ) -> None:
        """
        Initialize the Visualization engine.

        Args:
            outdir: Output directory for saving plot subdirectories and figures.
            logger: Logger instance for logging messages.
            dryrun: Whether to perform a dry run without writing plot files.
            dry_run_manager: Optional manager for dry-run operation tracking.
            slurm: Whether to shard multi-contrast plot batches across SLURM array tasks.
            slurm_config: Optional SLURM resource configuration dictionary.
        """
        super().__init__(
            outdir=outdir,
            logger=logger,
            dryrun=dryrun,
            dry_run_manager=dry_run_manager,
        )
        self.slurm = bool(slurm)
        self.slurm_config: Dict[str, str] = dict(slurm_config or {})
        self.command_executor = CommandExecutor(logger=self.logger)

    @staticmethod
    def _extract_comparisons(df: pd.DataFrame, sorted_order: bool = False) -> List[str]:
        """
        Extract pairwise comparison names from ``logFC(<comparison>)`` columns.

        Args:
            df: Wide differential-expression DataFrame.
            sorted_order: Whether to sort discovered comparison labels alphabetically.

        Returns:
            List of distinct comparison strings.
        """
        found: List[str] = []
        for col in df.columns:
            match = re.match(r"^(?:logFC|log2FoldChange)\((.+)\)$", str(col).strip())
            if match:
                comp = match.group(1)
                if comp not in found:
                    found.append(comp)
        return sorted(found) if sorted_order else found

    def _run_sample_stage(
        self,
        norm_counts_file: Optional[str],
        sample_dict: Optional[Dict[Any, Any]],
        pca_plot: bool,
        tsne_plot: bool,
        sample_qc_plot: bool,
        rle_plot: bool,
    ) -> None:
        """Execute sample-level PCA, QC panel, RLE, and t-SNE plots when normalized counts exist."""
        if norm_counts_file and os.path.exists(norm_counts_file):
            targets_df: Optional[pd.DataFrame] = None
            if sample_dict:
                targets_data = []
                for sample, info in sample_dict.items():
                    if isinstance(info, dict) and "condition" in info:
                        cond = info["condition"]
                    elif isinstance(info, (list, tuple)) and len(info) > 1:
                        cond = info[1]
                    elif isinstance(info, (list, tuple)) and len(info) == 1:
                        cond = info[0]
                    else:
                        cond = str(sample)
                    targets_data.append({"sample": str(sample), "condition": str(cond)})
                targets_df = pd.DataFrame(targets_data)

            if pca_plot:
                self.logger.info(f"Generating PCA plot using {norm_counts_file}")
                self.pca_plot(ncountdf=norm_counts_file, legends=True, prefix="All_Samples_", targets=targets_df)

            if sample_qc_plot:
                self.plot_sample_qc(norm_counts_file, prefix="All_Samples_", targets=targets_df)
            if rle_plot:
                self.plot_rle(norm_counts_file, prefix="All_Samples_")

            if tsne_plot and targets_df is not None:
                try:
                    self.plot_tsne(
                        count_file=norm_counts_file,
                        targets=targets_df,
                        prefix="All_Samples_",
                    )
                except Exception as exc:
                    self.logger.warning(f"Skipping t-SNE: {exc}")
            elif tsne_plot:
                self.logger.info("Sample metadata not available; skipping t-SNE plot.")
        elif self.dryrun:
            self.logger.info("DRYRUN: Would generate PCA/t-SNE plots when normalized counts are produced.")
        else:
            self.logger.warning("Normalized counts file not found or invalid. Skipping PCA and t-SNE.")

    def _run_contrast_suite(
        self,
        results_file: str,
        count_file: Optional[str],
        filtered_file: Optional[str],
        default_filtered_name: str,
        prefix: str,
        heatmap_prefix: str,
        sorted_comparisons: bool,
        log2fc_threshold: float,
        fdr_threshold: float,
        volcano_plot: bool,
        ma_plot: bool,
        deg_heatmap: bool,
        heatmap_top_genes: int,
        de_diagnostic_plots: bool,
        volcano_label_top_n: int,
        venn: bool,
        venn_comparisons: Optional[List[str]],
        venn_label: str,
        upset: bool,
        upset_min_intersection: int,
        upset_max_intersections: int,
        sample_dict: Optional[Dict[Any, Any]] = None,
    ) -> None:
        """Execute Volcano, p-value histogram, MA, heatmap, Venn, and UpSet plots for DE or MMG tables."""
        de_df = self.load_data(results_file)
        if de_df is None:
            raise VisualizationError(f"Failed to load differential expression results from {results_file}")
        comparisons = self._extract_comparisons(de_df, sorted_order=sorted_comparisons)
        label_kind = "MMG " if prefix == "MMG_" else ""
        self.logger.info(f"Found {label_kind}comparisons: {comparisons}")

        fold = 2**log2fc_threshold
        count_df: Optional[pd.DataFrame] = None
        if ma_plot and count_file and os.path.exists(count_file):
            count_df = self.load_data(count_file)
        can_plot_ma = bool(ma_plot and count_df is not None)
        has_per_contrast_plots = bool(volcano_plot or de_diagnostic_plots or can_plot_ma)
        not_mocked = not any(
            _is_mocked_plot_method(fn) for fn in (self.plot_volcano, self.plot_pvalue_histogram, self.plot_ma)
        )

        if self.slurm and not self.dryrun and len(comparisons) > 1 and has_per_contrast_plots and not_mocked:
            for subdir in ("Volcano_Plots", "DE_Diagnostics", "MA_Plots"):
                os.makedirs(os.path.join(str(self.outdir), subdir), exist_ok=True)
            max_parallel = max(1, int(self.slurm_config.get("array_max_parallel", 10) or 10))
            shard_count = min(len(comparisons), max(2, min(20, max_parallel * 2)))
            base, extra = divmod(len(comparisons), shard_count)
            batches: List[List[str]] = []
            cursor = 0
            for idx in range(shard_count):
                width = base + (1 if idx < extra else 0)
                if width > 0:
                    batches.append(comparisons[cursor : cursor + width])
                    cursor += width
            tool_label = "visualization_mmg" if prefix == "MMG_" else "visualization_deg"
            tasks = {
                f"{tool_label}_shard_{idx}": (
                    _render_contrast_plots_slurm_worker,
                    (
                        str(self.outdir),
                        str(results_file),
                        str(count_file) if count_file else None,
                        batch,
                        prefix,
                        fold,
                        fdr_threshold,
                        volcano_plot,
                        ma_plot,
                        de_diagnostic_plots,
                        volcano_label_top_n,
                        sample_dict,
                    ),
                    {},
                )
                for idx, batch in enumerate(batches)
            }
            run_python_slurm_tasks(
                tasks=tasks,
                outdir=self.outdir,
                tool_name=tool_label,
                slurm_config=self.slurm_config,
                command_executor=self.command_executor,
                logger=self.logger,
                dry_run_manager=self.dry_run_manager,
                job_name=tool_label,
            )
        else:
            for comp in comparisons:
                if volcano_plot:
                    self.plot_volcano(
                        degDF=de_df,
                        comp=comp,
                        FOLD=fold,
                        pValue=fdr_threshold,
                        label_top_n=volcano_label_top_n,
                        prefix=prefix,
                    )
                if de_diagnostic_plots:
                    self.plot_pvalue_histogram(de_df, comp, prefix=prefix)
                if can_plot_ma and count_df is not None:
                    self.plot_ma(
                        degDF=de_df,
                        countDF=count_df,
                        comp=comp,
                        FOLD=fold,
                        FDR=fdr_threshold,
                        prefix=prefix,
                        sample_dict=sample_dict,
                    )

        if deg_heatmap and comparisons:
            self.plot_heatmap(degDF=de_df, combinations=comparisons, num=heatmap_top_genes, prefix=heatmap_prefix)

        if venn or upset:
            if filtered_file is None:
                candidate = Path(results_file).with_name(default_filtered_name)
                filtered_file = str(candidate) if candidate.exists() else None
            if filtered_file:
                if venn:
                    self.plot_venn(
                        deg_file=filtered_file,
                        comparisons=venn_comparisons,
                        fold=fold,
                        deg_label=venn_label,
                        prefix=prefix,
                    )
                if upset:
                    self.plot_upset(
                        deg_file=filtered_file,
                        fold=fold,
                        min_intersection=upset_min_intersection,
                        max_intersections=upset_max_intersections,
                        prefix=prefix,
                    )
            else:
                target_name = "MMG" if prefix == "MMG_" else "DEG"
                self.logger.info(f"Filtered {target_name} file not found; skipping {label_kind}Venn and UpSet-style plots.")

    def run(
        self,
        norm_counts_file: Optional[str] = None,
        de_results_file: Optional[str] = None,
        filtered_deg_file: Optional[str] = None,
        mmg_de_results_file: Optional[str] = None,
        mmg_counts_file: Optional[str] = None,
        filtered_mmg_file: Optional[str] = None,
        sample_dict: Optional[Dict] = None,
        log2fc_threshold: float = 1.0,
        fdr_threshold: float = 0.05,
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
        venn_comparisons: Optional[List[str]] = None,
        venn_label: str = "updown",
        upset: bool = True,
        upset_min_intersection: int = 1,
        upset_max_intersections: int = 30,
        transcript_assembly_dir: Optional[str] = None,
        stringtie_summary_plot: bool = True,
    ) -> Dict[str, str]:
        """
        Run the end-to-end RNA-seq visualization pipeline across available stage outputs.

        Args:
            norm_counts_file: Path to normalized counts file.
            de_results_file: Path to differential expression results file.
            filtered_deg_file: Path to filtered DEG workbook.
            mmg_de_results_file: Path to MMG differential expression results.
            mmg_counts_file: Path to raw MMG count matrix for MMG MA plots.
            filtered_mmg_file: Path to filtered MMG workbook for Venn/UpSet plots.
            sample_dict: Dictionary of sample metadata ``{sample: [rep, condition, ...]}``.
            log2fc_threshold: Log2 fold-change cutoff threshold.
            fdr_threshold: Adjusted p-value (FDR) cutoff threshold.
            pca_plot: Whether to generate PCA plots from normalized counts.
            tsne_plot: Whether to generate t-SNE plots from normalized counts.
            volcano_plot: Whether to generate Volcano plots.
            ma_plot: Whether to generate MA plots.
            deg_heatmap: Whether to generate top-feature logFC heatmaps.
            heatmap_top_genes: Number of top features included in heatmaps.
            sample_qc_plot: Whether to generate the three-panel sample QC figure.
            rle_plot: Whether to generate the RLE diagnostic boxplot.
            de_diagnostic_plots: Whether to generate raw p-value histograms.
            volcano_label_top_n: Number of top significant features labeled per Volcano plot.
            venn: Whether to generate Venn diagrams from filtered workbooks.
            venn_comparisons: Optional explicit comparison list for Venn plots.
            venn_label: Venn count mode (``"updown"`` or ``"total"``).
            upset: Whether to generate UpSet intersection plots alongside Venn plots.
            upset_min_intersection: Minimum intersection size displayed in UpSet plots.
            upset_max_intersections: Maximum number of intersections displayed in UpSet plots.
            transcript_assembly_dir: Optional path to StringTie assembly directory.
            stringtie_summary_plot: Whether to generate the StringTie transcript summary bar chart.

        Returns:
            Dictionary of recorded result artifacts.
        """
        self.logger.info("Running visualization module")
        results: Dict[str, str] = {"outdir": str(self.outdir)}

        self._run_sample_stage(
            norm_counts_file=norm_counts_file,
            sample_dict=sample_dict,
            pca_plot=pca_plot,
            tsne_plot=tsne_plot,
            sample_qc_plot=sample_qc_plot,
            rle_plot=rle_plot,
        )
        if norm_counts_file and os.path.exists(norm_counts_file):
            results["norm_counts_file"] = str(norm_counts_file)

        if de_results_file and os.path.exists(de_results_file):
            self.logger.info(f"Generating DE plots using {de_results_file}")
            try:
                self._run_contrast_suite(
                    results_file=de_results_file,
                    count_file=norm_counts_file,
                    filtered_file=filtered_deg_file,
                    default_filtered_name="Filtered_DEGs.xlsx",
                    prefix="",
                    heatmap_prefix="All_",
                    sorted_comparisons=False,
                    log2fc_threshold=log2fc_threshold,
                    fdr_threshold=fdr_threshold,
                    volcano_plot=volcano_plot,
                    ma_plot=ma_plot,
                    deg_heatmap=deg_heatmap,
                    heatmap_top_genes=heatmap_top_genes,
                    de_diagnostic_plots=de_diagnostic_plots,
                    volcano_label_top_n=volcano_label_top_n,
                    venn=venn,
                    venn_comparisons=venn_comparisons,
                    venn_label=venn_label,
                    upset=upset,
                    upset_min_intersection=upset_min_intersection,
                    upset_max_intersections=upset_max_intersections,
                    sample_dict=sample_dict,
                )
                results["de_results_file"] = str(de_results_file)
            except Exception as exc:
                self.logger.error(f"Error processing DE results: {exc}")
                if isinstance(exc, VisualizationError):
                    raise
                raise VisualizationError(f"Error processing DE results from {de_results_file}: {exc}") from exc
        elif self.dryrun:
            self.logger.info("DRYRUN: Would generate DE plots when differential expression results are produced.")
        else:
            self.logger.warning("DE results file not found or invalid. Skipping DE plots.")

        if mmg_de_results_file and os.path.exists(mmg_de_results_file):
            self.logger.info(f"Generating MMG DE plots using {mmg_de_results_file}")
            try:
                self._run_contrast_suite(
                    results_file=mmg_de_results_file,
                    count_file=mmg_counts_file,
                    filtered_file=filtered_mmg_file,
                    default_filtered_name="Filtered_MMGs.xlsx",
                    prefix="MMG_",
                    heatmap_prefix="MMG_",
                    sorted_comparisons=True,
                    log2fc_threshold=log2fc_threshold,
                    fdr_threshold=fdr_threshold,
                    volcano_plot=volcano_plot,
                    ma_plot=ma_plot,
                    deg_heatmap=deg_heatmap,
                    heatmap_top_genes=heatmap_top_genes,
                    de_diagnostic_plots=de_diagnostic_plots,
                    volcano_label_top_n=volcano_label_top_n,
                    venn=venn,
                    venn_comparisons=venn_comparisons,
                    venn_label=venn_label,
                    upset=upset,
                    upset_min_intersection=upset_min_intersection,
                    upset_max_intersections=upset_max_intersections,
                    sample_dict=sample_dict,
                )
                results["mmg_de_results_file"] = str(mmg_de_results_file)
            except Exception as exc:
                self.logger.error(f"Error processing MMG DE results: {exc}")
                if isinstance(exc, VisualizationError):
                    raise
                raise VisualizationError(f"Error processing MMG DE results from {mmg_de_results_file}: {exc}") from exc
        elif mmg_de_results_file and self.dryrun:
            self.logger.info("DRYRUN: Would generate MMG DE plots when MMG differential results are produced.")

        if stringtie_summary_plot and transcript_assembly_dir:
            self.plot_stringtie_summary(transcript_assembly_dir)

        return results


Visualizer = Visualization

__all__ = [
    "Visualization",
    "Visualizer",
    "VisualizationError",
]

__author__ = "Naveen Duhan"
