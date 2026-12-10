#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Distributed SLURM Array Shard Workers for Functional Annotation

Provides top-level picklable shard workers and lightweight analyzer snapshotting
so multi-contrast ORA, directional Up/Down enrichment, co-expression/MMG enrichment,
and 1,000-permutation Preranked GSEA run concurrently across SLURM compute nodes
without repeating network lookups or GFF/OBO/xref parsing.

:Created: December 8, 2026
:Updated: December 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import copy
import logging
import os
from pathlib import Path
import pickle
from typing import Any, Dict, List, Optional, Sequence, Tuple, TypeVar, Union

import pandas as pd

from ...modules.annotation import GeneOntologyPlotter, PathwayPlotter, XrefEnrichmentPlotter
from ...modules.annotation.enrichment_base import create_http_session
from ...utils.dry_run_manager import DryRunManager
from ...utils.file_manager import FileManager

T = TypeVar("T")


def is_mock_object(obj: Any) -> bool:
    """Return True when ``obj`` or its methods appear to be ``unittest.mock`` objects."""
    if obj is None:
        return False
    return bool(
        hasattr(obj, "_mock_name") or hasattr(obj, "assert_called") or type(obj).__module__.startswith("unittest.mock")
    )


def chunk_items(items: Sequence[T], num_shards: int) -> List[List[T]]:
    """Partition ``items`` into up to ``num_shards`` contiguous, balanced non-empty batches."""
    seq = list(items)
    if not seq:
        return []
    shard_count = max(1, min(len(seq), int(num_shards or 1)))
    base, extra = divmod(len(seq), shard_count)
    batches: List[List[T]] = []
    cursor = 0
    for idx in range(shard_count):
        width = base + (1 if idx < extra else 0)
        if width > 0:
            batches.append(seq[cursor : cursor + width])
            cursor += width
    return batches


def align_shards(batches: List[List[T]], total_shards: int) -> List[List[T]]:
    """Pad a list of item batches with empty lists up to ``total_shards`` length."""
    padded = list(batches)
    while len(padded) < total_shards:
        padded.append([])
    return padded


def write_analyzer_snapshot(analyzer: Any, out_dir: Path, tag: str) -> Path:
    """Serialize a pre-initialized enrichment analyzer without unpicklable logger/session handles."""
    light = copy.copy(analyzer)
    for attr in ("logger", "file_manager", "dry_run_manager", "_session", "_gene_annotator"):
        if hasattr(light, attr):
            setattr(light, attr, None)
    snapshot_path = out_dir / f".slurm_analyzer_{tag}_{os.getpid()}.pkl"
    tmp_path = out_dir / f".slurm_analyzer_{tag}_{os.getpid()}.pkl.tmp"
    with open(tmp_path, "wb") as handle:
        pickle.dump(light, handle, protocol=pickle.HIGHEST_PROTOCOL)
    os.replace(tmp_path, snapshot_path)
    return snapshot_path


def _rehydrate_analyzer(snapshot_path: str) -> Any:
    """Reload a snapshotted enrichment analyzer and attach compute-node logger/file/HTTP handles."""
    with open(snapshot_path, "rb") as handle:
        analyzer = pickle.load(handle)
    worker_logger = logging.getLogger("pyseqrna.annotation.slurm_worker")
    analyzer.logger = worker_logger
    analyzer.file_manager = FileManager(logger=worker_logger)
    analyzer.dry_run_manager = DryRunManager(enabled=False, logger=worker_logger)
    analyzer._session = create_http_session()
    return analyzer


def _resolve_shard_universes(
    universe: Optional[Union[List[str], Dict[str, Any]]],
    comp_stem: Optional[str] = None,
    for_mmg: bool = False,
) -> Optional[List[str]]:
    """Resolve contrast-specific, MMG-specific, or default ORA background universe inside a shard worker."""
    if not isinstance(universe, dict):
        return universe
    default_u = universe.get("__default__")
    if for_mmg:
        return universe.get("__mmg__", default_u)
    if comp_stem and comp_stem in universe:
        return universe[comp_stem]
    return default_u


def run_go_contrast_shard_worker(
    snapshot_path: str,
    go_dir_str: str,
    deg_file_strs: List[str],
    gsea_items: List[Tuple[str, pd.Series]],
    coexp_file_strs: List[str],
    mmg_file_strs: List[str],
    universe: Optional[Union[List[str], Dict[str, Any]]],
    direction_mode: str,
    pvalue_cutoff: float,
    fdr_cutoff: float,
    min_gs: int,
    max_gs: int,
    simplify_cutoff: Optional[float],
    go_test_method: str,
) -> Tuple[int, Dict[str, pd.DataFrame]]:
    """Execute Gene Ontology ORA, directional plots, GSEA, and coexp/MMG enrichment for one shard."""
    go_analyzer = _rehydrate_analyzer(snapshot_path)
    go_dir = Path(go_dir_str)
    plotter = GeneOntologyPlotter(logger=go_analyzer.logger, dryrun=False)
    success_count = 0
    summary_frames: Dict[str, pd.DataFrame] = {}
    default_universe = _resolve_shard_universes(universe)
    mmg_universe = _resolve_shard_universes(universe, for_mmg=True)

    for deg_str in deg_file_strs:
        deg_file = Path(deg_str)
        comp_stem = deg_file.stem
        comp_universe = _resolve_shard_universes(universe, comp_stem=comp_stem)
        comp_had_hit = False
        if direction_mode in {"all", "both"}:
            res_all = go_analyzer.enrichGO(
                file=str(deg_file),
                pvalueCutoff=pvalue_cutoff,
                fdrCutoff=fdr_cutoff,
                background_genes=comp_universe,
                minGSSize=min_gs,
                maxGSSize=max_gs,
                simplify_cutoff=simplify_cutoff,
                test_method=go_test_method,
                plot=True,
                plotType="all",
                nrows=20,
                outdir=str(go_dir),
                colorBy="logFDR",
            )
            if res_all and not res_all.empty:
                summary_frames[comp_stem] = res_all.df
                comp_had_hit = True

        if direction_mode in {"up_down", "both"}:
            up_file = deg_file.with_name(f"{comp_stem}_up.txt")
            down_file = deg_file.with_name(f"{comp_stem}_down.txt")
            up_df = None
            down_df = None
            if up_file.exists() and up_file.stat().st_size > 0:
                res_up = go_analyzer.enrichGO(
                    file=str(up_file),
                    pvalueCutoff=pvalue_cutoff,
                    fdrCutoff=fdr_cutoff,
                    background_genes=comp_universe,
                    minGSSize=min_gs,
                    maxGSSize=max_gs,
                    simplify_cutoff=simplify_cutoff,
                    test_method=go_test_method,
                    plot=True,
                    plotType="dotplot",
                    nrows=15,
                    outdir=str(go_dir),
                    colorBy="logFDR",
                )
                if res_up and not res_up.empty:
                    up_df = res_up.df
                    summary_frames[f"{comp_stem}_up"] = up_df
                    comp_had_hit = True
            if down_file.exists() and down_file.stat().st_size > 0:
                res_down = go_analyzer.enrichGO(
                    file=str(down_file),
                    pvalueCutoff=pvalue_cutoff,
                    fdrCutoff=fdr_cutoff,
                    background_genes=comp_universe,
                    minGSSize=min_gs,
                    maxGSSize=max_gs,
                    simplify_cutoff=simplify_cutoff,
                    test_method=go_test_method,
                    plot=True,
                    plotType="dotplot",
                    nrows=15,
                    outdir=str(go_dir),
                    colorBy="logFDR",
                )
                if res_down and not res_down.empty:
                    down_df = res_down.df
                    summary_frames[f"{comp_stem}_down"] = down_df
                    comp_had_hit = True
            if up_df is not None or down_df is not None:
                plotter.render_directional_dotplot(
                    up_df=up_df,
                    down_df=down_df,
                    term_col="GO Term",
                    output_png=str(go_dir / f"{comp_stem}_GO_directional_dotplot.png"),
                    title=f"GO Directional Enrichment ({comp_stem})",
                )
        if comp_had_hit:
            success_count += 1

    gsea_dir = go_dir / "GSEA"
    for comp_name, rank_series in gsea_items:
        res_gsea = go_analyzer.run_gsea(
            ranked_input=rank_series,
            outdir=str(gsea_dir),
            prefix=f"{comp_name}_GO",
            minGSSize=min_gs,
            maxGSSize=max_gs,
        )
        if res_gsea and not res_gsea.empty:
            summary_frames[f"{comp_name}_GSEA"] = res_gsea.df

    for cl_str in coexp_file_strs:
        cluster_file = Path(cl_str)
        res_cl = go_analyzer.enrichGO(
            file=str(cluster_file),
            pvalueCutoff=pvalue_cutoff,
            fdrCutoff=fdr_cutoff,
            background_genes=default_universe,
            minGSSize=min_gs,
            maxGSSize=max_gs,
            simplify_cutoff=simplify_cutoff,
            test_method=go_test_method,
            outdir=str(go_dir / "coexpression"),
        )
        if res_cl and not res_cl.empty:
            summary_frames[f"Coexp_{cluster_file.stem}"] = res_cl.df

    for mmg_str in mmg_file_strs:
        mmg_file = Path(mmg_str)
        res_mmg = go_analyzer.enrichGO(
            file=str(mmg_file),
            pvalueCutoff=pvalue_cutoff,
            fdrCutoff=fdr_cutoff,
            background_genes=mmg_universe,
            minGSSize=min_gs,
            maxGSSize=max_gs,
            simplify_cutoff=simplify_cutoff,
            test_method=go_test_method,
            outdir=str(go_dir / "mmg"),
        )
        if res_mmg and not res_mmg.empty:
            summary_frames[mmg_file.stem] = res_mmg.df

    return success_count, summary_frames


def run_kegg_contrast_shard_worker(
    snapshot_path: str,
    pathway_dir_str: str,
    deg_file_strs: List[str],
    gsea_items: List[Tuple[str, pd.Series]],
    coexp_file_strs: List[str],
    mmg_file_strs: List[str],
    dirs_by_comp: Dict[str, Dict[str, str]],
    universe: Optional[Union[List[str], Dict[str, Any]]],
    direction_mode: str,
    pvalue_cutoff: float,
    fdr_cutoff: float,
    min_gs: int,
    max_gs: int,
) -> Tuple[int, Dict[str, pd.DataFrame]]:
    """Execute KEGG Pathway ORA, directional plots, GSEA, and coexp/MMG enrichment for one shard."""
    pathway_analyzer = _rehydrate_analyzer(snapshot_path)
    pathway_dir = Path(pathway_dir_str)
    plotter = PathwayPlotter(logger=pathway_analyzer.logger, dryrun=False)
    success_count = 0
    summary_frames: Dict[str, pd.DataFrame] = {}
    default_universe = _resolve_shard_universes(universe)
    mmg_universe = _resolve_shard_universes(universe, for_mmg=True)

    for deg_str in deg_file_strs:
        deg_file = Path(deg_str)
        comp_stem = deg_file.stem
        comp_universe = _resolve_shard_universes(universe, comp_stem=comp_stem)
        comp_dirs = dirs_by_comp.get(comp_stem)
        comp_had_hit = False
        if direction_mode in {"all", "both"}:
            res_all = pathway_analyzer.enrichKEGG(
                file=str(deg_file),
                pvalueCutoff=pvalue_cutoff,
                fdrCutoff=fdr_cutoff,
                background_genes=comp_universe,
                minGSSize=min_gs,
                maxGSSize=max_gs,
                gene_directions=comp_dirs,
                plot=True,
                plotType="all",
                nrows=20,
                outdir=str(pathway_dir),
                colorBy="logFDR",
            )
            if res_all and not res_all.empty:
                summary_frames[comp_stem] = res_all.df
                comp_had_hit = True

        if direction_mode in {"up_down", "both"}:
            up_file = deg_file.with_name(f"{comp_stem}_up.txt")
            down_file = deg_file.with_name(f"{comp_stem}_down.txt")
            up_df = None
            down_df = None
            if up_file.exists() and up_file.stat().st_size > 0:
                res_up = pathway_analyzer.enrichKEGG(
                    file=str(up_file),
                    pvalueCutoff=pvalue_cutoff,
                    fdrCutoff=fdr_cutoff,
                    background_genes=comp_universe,
                    minGSSize=min_gs,
                    maxGSSize=max_gs,
                    gene_directions=comp_dirs,
                    plot=True,
                    plotType="dotplot",
                    nrows=15,
                    outdir=str(pathway_dir),
                    colorBy="logFDR",
                )
                if res_up and not res_up.empty:
                    up_df = res_up.df
                    summary_frames[f"{comp_stem}_up"] = up_df
                    comp_had_hit = True
            if down_file.exists() and down_file.stat().st_size > 0:
                res_down = pathway_analyzer.enrichKEGG(
                    file=str(down_file),
                    pvalueCutoff=pvalue_cutoff,
                    fdrCutoff=fdr_cutoff,
                    background_genes=comp_universe,
                    minGSSize=min_gs,
                    maxGSSize=max_gs,
                    gene_directions=comp_dirs,
                    plot=True,
                    plotType="dotplot",
                    nrows=15,
                    outdir=str(pathway_dir),
                    colorBy="logFDR",
                )
                if res_down and not res_down.empty:
                    down_df = res_down.df
                    summary_frames[f"{comp_stem}_down"] = down_df
                    comp_had_hit = True
            if up_df is not None or down_df is not None:
                plotter.render_directional_dotplot(
                    up_df=up_df,
                    down_df=down_df,
                    term_col="Description",
                    output_png=str(pathway_dir / f"{comp_stem}_KEGG_directional_dotplot.png"),
                    title=f"KEGG Directional Enrichment ({comp_stem})",
                )
        if comp_had_hit:
            success_count += 1

    gsea_dir = pathway_dir / "GSEA"
    for comp_name, rank_series in gsea_items:
        res_gsea = pathway_analyzer.run_gsea(
            ranked_input=rank_series,
            outdir=str(gsea_dir),
            prefix=f"{comp_name}_KEGG",
            minGSSize=min_gs,
            maxGSSize=max_gs,
        )
        if res_gsea and not res_gsea.empty:
            summary_frames[f"{comp_name}_GSEA"] = res_gsea.df

    for cl_str in coexp_file_strs:
        cluster_file = Path(cl_str)
        res_cl = pathway_analyzer.enrichKEGG(
            file=str(cluster_file),
            pvalueCutoff=pvalue_cutoff,
            fdrCutoff=fdr_cutoff,
            background_genes=default_universe,
            minGSSize=min_gs,
            maxGSSize=max_gs,
            outdir=str(pathway_dir / "coexpression"),
        )
        if res_cl and not res_cl.empty:
            summary_frames[f"Coexp_{cluster_file.stem}"] = res_cl.df

    for mmg_str in mmg_file_strs:
        mmg_file = Path(mmg_str)
        res_mmg = pathway_analyzer.enrichKEGG(
            file=str(mmg_file),
            pvalueCutoff=pvalue_cutoff,
            fdrCutoff=fdr_cutoff,
            background_genes=mmg_universe,
            minGSSize=min_gs,
            maxGSSize=max_gs,
            outdir=str(pathway_dir / "mmg"),
        )
        if res_mmg and not res_mmg.empty:
            summary_frames[mmg_file.stem] = res_mmg.df

    return success_count, summary_frames


def run_xref_contrast_shard_worker(
    snapshot_path: str,
    category: str,
    out_dir_str: str,
    deg_file_strs: List[str],
    gsea_items: List[Tuple[str, pd.Series]],
    universe: Optional[Union[List[str], Dict[str, Any]]],
    direction_mode: str,
    pvalue_cutoff: float,
    fdr_cutoff: float,
    min_gs: int,
    max_gs: int,
) -> Tuple[int, Dict[str, pd.DataFrame]]:
    """Execute Reactome, InterPro, or Anatomy ORA, directional plots, and GSEA for one shard."""
    enricher = _rehydrate_analyzer(snapshot_path)
    out_dir = Path(out_dir_str)
    plotter = XrefEnrichmentPlotter(logger=enricher.logger, dryrun=False)
    success_count = 0
    summary_frames: Dict[str, pd.DataFrame] = {}

    for deg_str in deg_file_strs:
        deg_file = Path(deg_str)
        comp_stem = deg_file.stem
        comp_universe = _resolve_shard_universes(universe, comp_stem=comp_stem)
        hit = False
        if direction_mode in {"all", "both"}:
            res = enricher.enrich(
                file=str(deg_file),
                pvalueCutoff=pvalue_cutoff,
                fdrCutoff=fdr_cutoff,
                background_genes=comp_universe,
                minGSSize=min_gs,
                maxGSSize=max_gs,
                outdir=str(out_dir),
                sample_name=comp_stem,
            )
            if res and not res.empty:
                summary_frames[comp_stem] = res.df
                hit = True

        if direction_mode in {"up_down", "both"}:
            up_file = deg_file.with_name(f"{comp_stem}_up.txt")
            down_file = deg_file.with_name(f"{comp_stem}_down.txt")
            up_df = None
            down_df = None
            if up_file.exists() and up_file.stat().st_size > 0:
                r_up = enricher.enrich(
                    file=str(up_file),
                    pvalueCutoff=pvalue_cutoff,
                    fdrCutoff=fdr_cutoff,
                    background_genes=comp_universe,
                    minGSSize=min_gs,
                    maxGSSize=max_gs,
                    plotType="dotplot",
                    outdir=str(out_dir),
                    sample_name=f"{comp_stem}_up",
                )
                if r_up and not r_up.empty:
                    up_df = r_up.df
                    summary_frames[f"{comp_stem}_up"] = up_df
                    hit = True
            if down_file.exists() and down_file.stat().st_size > 0:
                r_dn = enricher.enrich(
                    file=str(down_file),
                    pvalueCutoff=pvalue_cutoff,
                    fdrCutoff=fdr_cutoff,
                    background_genes=comp_universe,
                    minGSSize=min_gs,
                    maxGSSize=max_gs,
                    plotType="dotplot",
                    outdir=str(out_dir),
                    sample_name=f"{comp_stem}_down",
                )
                if r_dn and not r_dn.empty:
                    down_df = r_dn.df
                    summary_frames[f"{comp_stem}_down"] = down_df
                    hit = True
            if up_df is not None or down_df is not None:
                plotter.render_directional_dotplot(
                    up_df=up_df,
                    down_df=down_df,
                    term_col=enricher.term_col,
                    output_png=str(out_dir / f"{comp_stem}_{category.capitalize()}_directional_dotplot.png"),
                    title=f"{enricher.title_label} Directional Enrichment ({comp_stem})",
                )
        if hit:
            success_count += 1

    gsea_dir = out_dir / "GSEA"
    for comp_name, rank_series in gsea_items:
        r_gsea = enricher.run_gsea(
            ranked_input=rank_series,
            outdir=str(gsea_dir),
            prefix=f"{comp_name}_{category.capitalize()}",
            minGSSize=min_gs,
            maxGSSize=max_gs,
        )
        if r_gsea and not r_gsea.empty:
            summary_frames[f"{comp_name}_GSEA"] = r_gsea.df

    return success_count, summary_frames


__author__ = "Naveen Duhan"
