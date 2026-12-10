#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Annotation Runner

This module coordinates functional annotation stages—Gene Ontology (GO), KEGG Pathway,
Reactome / Plant Reactome Pathway, InterPro Protein Domain, and Anatomy / Plant Structure
Ontology (``PO:``) enrichment—across differential expression, co-expression, and multimapped
gene-group (MMG) outputs.

Features:
    - Over-Representation Analysis (ORA) conditioned on the expressed/tested DE gene universe
    - Directional Up-regulated vs Down-regulated ORA with side-by-side comparison dotplots
    - Optional Preranked Gene Set Enrichment Analysis (GSEA) from full DE test statistics
    - Optional enrichment across co-expression gene clusters and multimapped gene groups (MMGs)
    - Ensembl FTP ``xref.tsv.gz``, assembly/version selection, GFF exon-length Wallenius GO test,
      and offline GMT/GAF/OBO support with consolidated summary workbooks and checkpoint metadata

Configuration:
    Configured via ``Pipeline`` context properties (``species``, ``organism_type``, ``source``,
    ``ensembl_assembly``, ``ensembl_version``, ``xref_file``, ``gene_ontology``, ``kegg_pathway``,
    ``reactome_pathway``, ``interpro_domains``, ``anatomy_ontology``, ``go_evidence``,
    ``go_test_method``, ``enrichment_direction``, ``run_gsea``, ``skip_functional_annotation``).

Dependencies:
    - numpy
    - pandas
    - Internal modules: ``pyseqrna.modules.annotation``

Classes / Functions / Exceptions:
    - AnnotationRunner: Coordinates GO, KEGG, Reactome, InterPro, and Anatomy enrichment stages.

:Created: May 20, 2021
:Updated: October 30, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from datetime import datetime
from pathlib import Path
from typing import TYPE_CHECKING, Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

from ...modules.annotation import (
    GeneOntologyPlotter,
    PathwayPlotter,
    XrefEnrichmentPlotter,
    create_gene_ontology,
    create_pathway,
    create_xref_enricher,
)
from ...utils.slurm_worker import run_python_slurm_tasks
from ..helpers.annotation_slurm_workers import (
    align_shards,
    chunk_items,
    is_mock_object,
    run_go_contrast_shard_worker,
    run_kegg_contrast_shard_worker,
    run_xref_contrast_shard_worker,
    write_analyzer_snapshot,
)

if TYPE_CHECKING:
    from ..pipeline import Pipeline


class AnnotationRunner:
    """
    Coordinates functional annotation stages (GO, KEGG, Reactome, InterPro, Anatomy)
    within a PySeqRNA pipeline run.

    Attributes:
        ctx: Owning ``Pipeline`` context instance.
    """

    def __init__(self, pipeline_context: Pipeline) -> None:
        """
        Initialize the annotation stage runner.

        Args:
            pipeline_context: Active ``Pipeline`` instance holding configuration and managers.
        """
        self.ctx = pipeline_context

    def _annotation_settings_fingerprint(self, stage_name: str) -> Dict[str, Any]:
        """Return a deterministic settings and upstream-DE fingerprint for an annotation substage."""
        ckpt = self.ctx.checkpoint_manager
        diff_meta = ckpt.get_stage_metadata("differential") if ckpt is not None else None
        return {
            "stage": stage_name,
            "species": getattr(self.ctx, "species", None),
            "organism_type": getattr(self.ctx, "organism_type", None),
            "source": str(getattr(self.ctx, "source", "") or "").lower(),
            "ensembl_assembly": getattr(self.ctx, "ensembl_assembly", None),
            "ensembl_version": getattr(self.ctx, "ensembl_version", "default"),
            "xref_file": str(Path(self.ctx.xref_file).resolve()) if getattr(self.ctx, "xref_file", None) else None,
            "gmt_file": str(Path(self.ctx.gmt_file).resolve()) if getattr(self.ctx, "gmt_file", None) else None,
            "gaf_file": str(Path(self.ctx.gaf_file).resolve()) if getattr(self.ctx, "gaf_file", None) else None,
            "go_obo_file": str(Path(self.ctx.go_obo_file).resolve()) if getattr(self.ctx, "go_obo_file", None) else None,
            "go_pvalue_threshold": getattr(self.ctx, "go_pvalue_threshold", 0.05),
            "kegg_pvalue_threshold": getattr(self.ctx, "kegg_pvalue_threshold", 0.05),
            "go_fdr_threshold": getattr(self.ctx, "go_fdr_threshold", 0.05),
            "kegg_fdr_threshold": getattr(self.ctx, "kegg_fdr_threshold", 0.05),
            "go_evidence": str(getattr(self.ctx, "go_evidence", "all") or "all").lower(),
            "go_test_method": str(getattr(self.ctx, "go_test_method", "hypergeom") or "hypergeom").lower(),
            "go_simplify": getattr(self.ctx, "go_simplify", None),
            "enrichment_direction": str(getattr(self.ctx, "enrichment_direction", "both") or "both").lower(),
            "run_gsea": bool(getattr(self.ctx, "run_gsea", False)),
            "min_geneset_size": int(getattr(self.ctx, "min_geneset_size", 5)),
            "max_geneset_size": int(getattr(self.ctx, "max_geneset_size", 500)),
            "enrich_coexpression": bool(getattr(self.ctx, "enrich_coexpression", False)),
            "enrich_mmg": bool(getattr(self.ctx, "enrich_mmg", False)),
            "upstream_differential_time": (diff_meta or {}).get("completion_time"),
        }

    def _is_annotation_substage_complete(self, stage_name: str) -> bool:
        """
        Check whether a functional annotation substage has valid, non-stale checkpoint state.

        Supports both first-class ``CheckpointManager`` stages (``gene_ontology``,
        ``pathway_enrichment``) and extended xref enrichment substages (``reactome_pathway``,
        ``interpro_domains``, ``anatomy_ontology``), verifying settings and upstream DE stamps.
        """
        ckpt = self.ctx.checkpoint_manager
        if ckpt is None:
            return False
        if stage_name in ckpt.stages:
            if not ckpt.is_stage_complete(stage_name):
                return False
            sub_meta = ckpt.get_stage_metadata(stage_name)
        else:
            sub_meta = ckpt.stage_metadata.get(stage_name)

        if not isinstance(sub_meta, dict) or not sub_meta:
            return False
        if "differential" in ckpt.stages and not ckpt.is_stage_complete("differential"):
            return False
        diff_meta = ckpt.stage_metadata.get("differential")
        diff_time = diff_meta.get("completion_time") if isinstance(diff_meta, dict) else None
        sub_time = sub_meta.get("completion_time")
        if diff_time and sub_time and str(sub_time) < str(diff_time):
            return False

        stored_fp = sub_meta.get("settings_fingerprint")
        current_fp = self._annotation_settings_fingerprint(stage_name)
        settings_changed = isinstance(stored_fp, dict) and any(
            stored_fp.get(k) != current_fp.get(k) for k in stored_fp if k != "upstream_differential_time" or diff_time
        )
        if not hasattr(self.ctx, "_ask_user_rerun_stage"):
            return not settings_changed
        choice = self.ctx._ask_user_rerun_stage(stage_name, stage_name, settings_changed=settings_changed)
        if choice is False:
            if hasattr(self.ctx, "_record_reused_stage"):
                self.ctx._record_reused_stage(stage_name, sub_meta)
            return True
        if stage_name in ckpt.stages:
            ckpt.mark_stage_incomplete(stage_name, cascade=False)
        else:
            ckpt.stage_metadata.pop(stage_name, None)
        return False

    def _mark_annotation_substage_complete(
        self,
        stage_name: str,
        metadata: Dict[str, Any],
        dry_run: bool = False,
    ) -> None:
        """
        Persist completion metadata for a functional annotation substage in ``CheckpointManager``.

        Uses ``CheckpointManager.mark_stage_complete`` when ``stage_name`` is registered in
        ``ckpt.stages`` and falls back to storing sanitized metadata in ``ckpt.stage_metadata``
        and saving the checkpoint JSON cleanly.
        """
        ckpt = self.ctx.checkpoint_manager
        if ckpt is None:
            return
        metadata_with_fp = {
            "settings_fingerprint": self._annotation_settings_fingerprint(stage_name),
            **metadata,
        }
        clean_metadata: Dict[str, Any] = self.ctx._convert_numpy_for_json(metadata_with_fp)
        if stage_name in ckpt.stages:
            ckpt.mark_stage_complete(stage_name, metadata=clean_metadata, dry_run=dry_run)
        else:
            existing = ckpt.stage_metadata.get(stage_name)
            has_real_entry = isinstance(existing, dict) and not bool(existing.get("dry_run", False))
            if not dry_run or not has_real_entry:
                ckpt.stage_metadata[stage_name] = {
                    "completion_time": datetime.now().isoformat(),
                    "dry_run": dry_run,
                    **clean_metadata,
                }
            if not dry_run:
                ckpt.save_checkpoint()
            self.ctx.logger.info(f"Saved annotation substage '{stage_name}' metadata to checkpoint (dry_run={dry_run})")

    def _has_annotation_source(self) -> bool:
        """Determine whether online or offline functional annotation inputs are available."""
        return bool(
            getattr(self.ctx, "species", None)
            or getattr(self.ctx, "xref_file", None)
            or getattr(self.ctx, "gmt_file", None)
            or getattr(self.ctx, "gaf_file", None)
        )

    def _load_de_universe_and_ranks(
        self, diffexp_dir: Path
    ) -> Tuple[Optional[List[str]], Dict[str, pd.Series], Dict[str, Dict[str, str]]]:
        """
        Extract the expressed/tested background gene universe, per-comparison GSEA rank
        series, and per-comparison Up/Down gene direction maps from ``All_gene_expression``.
        """
        tsv_path = diffexp_dir / "All_gene_expression.tsv"
        xlsx_path = diffexp_dir / "All_gene_expression.xlsx"
        df: Optional[pd.DataFrame] = None
        try:
            if tsv_path.exists():
                df = pd.read_csv(tsv_path, sep="\t", low_memory=False)
            elif xlsx_path.exists():
                df = pd.read_excel(xlsx_path)
        except Exception as exc:
            self.ctx.logger.debug(f"Could not read All_gene_expression for background universe: {exc}")
            return None, {}, {}

        if df is None or df.empty or "Gene" not in df.columns:
            return None, {}, {}

        gene_col = df["Gene"].astype(str).str.strip()
        all_non_empty_genes = gene_col[gene_col != ""].drop_duplicates().tolist()

        ranks_by_comp: Dict[str, pd.Series] = {}
        dirs_by_comp: Dict[str, Dict[str, str]] = {}
        universes_by_comp: Dict[str, List[str]] = {}

        ckpt = getattr(self.ctx, "checkpoint_manager", None)
        diff_meta = (
            ckpt.get_stage_metadata("differential") if ckpt is not None and hasattr(ckpt, "get_stage_metadata") else None
        ) or {}
        saved_tool = str(diff_meta.get("tool") or "").lower()
        saved_test = str(diff_meta.get("diffexp_test") or "").lower()

        # Identify comparison suffixes from logFC(...) columns
        comparisons: List[str] = []
        for col in df.columns:
            s = str(col)
            if s.startswith("logFC(") and s.endswith(")"):
                comparisons.append(s[6:-1])
            elif s.startswith("log2FoldChange(") and s.endswith(")"):
                comparisons.append(s[len("log2FoldChange(") : -1])

        gene_names_list = gene_col.tolist()
        non_empty_gene_mask = np.asarray(gene_col != "", dtype=bool)

        for comp in dict.fromkeys(comparisons):
            lfc_col = f"logFC({comp})" if f"logFC({comp})" in df.columns else f"log2FoldChange({comp})"
            stat_col = next(
                (f"{prefix}({comp})" for prefix in ("stat", "LR", "F", "t") if f"{prefix}({comp})" in df.columns),
                None,
            )
            pval_col = next(
                (f"{prefix}({comp})" for prefix in ("pvalue", "PValue", "P.Value") if f"{prefix}({comp})" in df.columns),
                None,
            )
            fdr_col = next(
                (f"{prefix}({comp})" for prefix in ("FDR", "padj", "adj.P.Val") if f"{prefix}({comp})" in df.columns),
                None,
            )
            bm_col = f"baseMean({comp})" if f"baseMean({comp})" in df.columns else None

            lfc_arr: Optional[np.ndarray] = (
                np.asarray(pd.to_numeric(df[lfc_col], errors="coerce"), dtype=float) if lfc_col in df.columns else None
            )
            pval_arr: Optional[np.ndarray] = (
                np.asarray(pd.to_numeric(df[pval_col], errors="coerce"), dtype=float) if pval_col else None
            )
            fdr_arr: Optional[np.ndarray] = (
                np.asarray(pd.to_numeric(df[fdr_col], errors="coerce"), dtype=float) if fdr_col else None
            )
            bm_arr: Optional[np.ndarray] = (
                np.asarray(pd.to_numeric(df[bm_col], errors="coerce"), dtype=float) if bm_col else None
            )

            # Define the contrast's ORA background strictly from expressed & tested features eligible for DEG calling
            if fdr_arr is not None and bool(np.any(np.isfinite(fdr_arr))):
                comp_elig = non_empty_gene_mask & np.isfinite(fdr_arr)
                if lfc_arr is not None:
                    comp_elig = comp_elig & np.isfinite(lfc_arr)
            elif pval_arr is not None and bool(np.any(np.isfinite(pval_arr))):
                comp_elig = non_empty_gene_mask & np.isfinite(pval_arr)
                if lfc_arr is not None:
                    comp_elig = comp_elig & np.isfinite(lfc_arr)
            elif fdr_col is not None or pval_col is not None:
                has_any_stat = bool(
                    stat_col and stat_col in df.columns and np.any(np.isfinite(pd.to_numeric(df[stat_col], errors="coerce")))
                )
                if not has_any_stat and lfc_arr is not None and bool(np.any(np.isfinite(lfc_arr))):
                    comp_elig = non_empty_gene_mask & np.isfinite(lfc_arr)
                else:
                    comp_elig = np.zeros(len(df), dtype=bool)
            elif lfc_arr is not None and bool(np.any(np.isfinite(lfc_arr))):
                comp_elig = non_empty_gene_mask & np.isfinite(lfc_arr)
            else:
                comp_elig = non_empty_gene_mask.copy()

            if bm_arr is not None and bool(np.any(np.isfinite(bm_arr))):
                comp_elig = comp_elig & np.isfinite(bm_arr) & (bm_arr > 0.0)

            universes_by_comp[comp] = pd.Series(gene_names_list)[comp_elig].drop_duplicates().tolist()

            if lfc_arr is not None:
                dir_map: Dict[str, str] = {}
                for g_raw, lfc_v in zip(gene_names_list, lfc_arr.tolist()):
                    if g_raw and np.isfinite(lfc_v) and lfc_v != 0.0:
                        dir_map[g_raw.upper()] = "up" if lfc_v > 0.0 else "down"
                dirs_by_comp[comp] = dir_map

            if stat_col and stat_col in df.columns:
                stat_arr = np.asarray(pd.to_numeric(df[stat_col], errors="coerce"), dtype=float)
                unshrunk_col = f"unshrunk_logFC({comp})"
                unshrunk_arr: Optional[np.ndarray] = (
                    np.asarray(pd.to_numeric(df[unshrunk_col], errors="coerce"), dtype=float)
                    if unshrunk_col in df.columns
                    else None
                )
                sign_lfc_arr = lfc_arr
                if sign_lfc_arr is not None and unshrunk_arr is not None:
                    sign_lfc_arr = np.where(
                        np.isfinite(sign_lfc_arr) & (sign_lfc_arr != 0.0),
                        sign_lfc_arr,
                        unshrunk_arr,
                    )

                # Never reinterpret a column containing negative statistics (e.g. saved Wald z/t) as unsigned F/LR,
                # and consult saved differential checkpoint metadata rather than current CLI flags.
                has_negative_stat = bool(np.any(np.isfinite(stat_arr) & (stat_arr < -1e-12)))
                is_unsigned_stat = False
                if not has_negative_stat:
                    if stat_col.startswith(("F(", "LR(")) or (saved_tool == "pydiffexp" and saved_test in {"qlf", "lrt"}):
                        is_unsigned_stat = True
                    elif sign_lfc_arr is not None:
                        neg_lfc_mask = (
                            np.isfinite(sign_lfc_arr)
                            & np.isfinite(stat_arr)
                            & (sign_lfc_arr < -1e-12)
                            & (np.abs(stat_arr) > 1e-12)
                        )
                        if bool(np.any(neg_lfc_mask)) and bool(np.all(stat_arr[neg_lfc_mask] > 0.0)):
                            is_unsigned_stat = True

                if is_unsigned_stat and sign_lfc_arr is not None:
                    rank_arr = np.sign(sign_lfc_arr) * np.sqrt(np.maximum(stat_arr, 0.0))
                else:
                    rank_arr = stat_arr

                keep = non_empty_gene_mask & np.isfinite(rank_arr)
                if bool(np.any(keep)):
                    kept_genes = [g for g, k in zip(gene_names_list, keep.tolist()) if k]
                    ranks_by_comp[comp] = pd.Series(rank_arr[keep], index=kept_genes, dtype=float)
            elif lfc_arr is not None and pval_arr is not None:
                p_clipped = np.clip(pval_arr, 1e-300, 1.0)
                signed_arr = -np.log10(p_clipped) * np.sign(lfc_arr)
                keep = non_empty_gene_mask & np.isfinite(signed_arr)
                if bool(np.any(keep)):
                    kept_genes = [g for g, k in zip(gene_names_list, keep.tolist()) if k]
                    ranks_by_comp[comp] = pd.Series(signed_arr[keep], index=kept_genes, dtype=float)

        if universes_by_comp:
            seen_u: set[str] = set()
            universe: List[str] = []
            for comp_u in universes_by_comp.values():
                for gid in comp_u:
                    if gid not in seen_u:
                        seen_u.add(gid)
                        universe.append(gid)
        else:
            universe = all_non_empty_genes

        mmg_members: List[str] = []
        mmg_tsv = diffexp_dir / "All_MMG_expression.tsv"
        mmg_xlsx = diffexp_dir / "All_MMG_expression.xlsx"
        try:
            df_mmg = (
                pd.read_csv(mmg_tsv, sep="\t", low_memory=False)
                if mmg_tsv.is_file()
                else (pd.read_excel(mmg_xlsx) if mmg_xlsx.is_file() else None)
            )
            if df_mmg is not None and not df_mmg.empty and "Gene" in df_mmg.columns:
                for raw_members in df_mmg["Gene"].dropna().astype(str):
                    for tok in raw_members.replace("|", ";").split(";"):
                        clean_tok = tok.strip()
                        if clean_tok:
                            mmg_members.append(clean_tok)
        except Exception:
            pass

        self._last_universes_by_comp: Dict[str, List[str]] = universes_by_comp
        if mmg_members:
            mmg_set = set(universe)
            mmg_universe = list(universe)
            for tok in mmg_members:
                if tok not in mmg_set:
                    mmg_set.add(tok)
                    mmg_universe.append(tok)
            self._last_mmg_universe: Optional[List[str]] = mmg_universe
        else:
            self._last_mmg_universe = universe

        return universe, ranks_by_comp, dirs_by_comp

    @staticmethod
    def _write_summary_tables(summary_frames: Dict[str, pd.DataFrame], out_dir: Path, stem: str) -> List[str]:
        """Export combined multi-comparison enrichment summary TSV and Excel workbooks."""
        written: List[str] = []
        non_empty = {name: frame for name, frame in summary_frames.items() if frame is not None and not frame.empty}
        if not non_empty:
            return written

        combined_rows = []
        for comp_label, frame in non_empty.items():
            sub = frame.copy()
            sub.insert(0, "Group", comp_label)
            combined_rows.append(sub)
        merged_df = pd.concat(combined_rows, ignore_index=True)

        tsv_path = out_dir / f"{stem}_Summary.tsv"
        merged_df.to_csv(tsv_path, sep="\t", index=False)
        written.append(str(tsv_path))

        xlsx_path = out_dir / f"{stem}_Summary.xlsx"
        try:
            with pd.ExcelWriter(xlsx_path, engine="openpyxl") as writer:
                merged_df.to_excel(writer, sheet_name="All_Comparisons", index=False)
                for sheet_label, frame in list(non_empty.items())[:25]:
                    safe_sheet = str(sheet_label).replace("/", "_")[:31]
                    frame.to_excel(writer, sheet_name=safe_sheet, index=False)
            written.append(str(xlsx_path))
        except Exception:
            pass
        return written

    def _collect_coexpression_files(self) -> List[Path]:
        """Collect non-empty co-expression cluster gene tables for functional enrichment."""
        if not getattr(self.ctx, "enrich_coexpression", False):
            return []
        coexp_dir = Path(self.ctx.output_dir) / "5.Coexpression"
        if not coexp_dir.exists():
            return []
        return sorted(p for p in coexp_dir.rglob("Cluster_*.tsv") if p.is_file() and p.stat().st_size > 0)

    def _collect_mmg_files(self, diffexp_dir: Path) -> List[Path]:
        """Collect differentially expressed MMG member gene lists for functional enrichment."""
        if not getattr(self.ctx, "enrich_mmg", False):
            return []
        diff_genes_dir = diffexp_dir / "diff_genes"
        if not diff_genes_dir.exists():
            return []
        return sorted(p for p in diff_genes_dir.glob("*_mmg.txt") if p.is_file() and p.stat().st_size > 0)

    def _resolve_annotation_shard_count(self, primary_count: int, secondary_count: int = 0) -> int:
        """Choose the number of SLURM array shards for multi-contrast enrichment."""
        max_units = max(int(primary_count), int(secondary_count))
        if max_units <= 1:
            return 1
        max_parallel = max(1, int(getattr(self.ctx, "slurm_array_max_parallel", 10) or 10))
        shard_cap = max(2, min(20, max_parallel * 2))
        return min(max_units, shard_cap)

    def run_annotation(self) -> bool:
        """
        Execute all enabled functional enrichment stages (GO, KEGG, Reactome, InterPro, Anatomy).

        Returns:
            bool: True if all requested stages complete without error, False otherwise.
        """
        if self.ctx.skip_functional_annotation:
            self.ctx.logger.info("Skipping functional annotation as requested")
            return True

        has_custom_offline = bool(getattr(self.ctx, "gmt_file", None) or getattr(self.ctx, "gaf_file", None))
        if self.ctx.downstream_count_source == "stringtie" and not has_custom_offline:
            self.ctx.logger.warning(
                "Skipping GO and KEGG enrichment because StringTie-derived counts may use novel transcript/gene IDs "
                "without stable functional annotation. Supply --gmt-file/--gaf-file or select reference as downstream_count_source."
            )
            return True

        any_enabled = any(
            getattr(self.ctx, attr, False)
            for attr in ("gene_ontology", "kegg_pathway", "reactome_pathway", "interpro_domains", "anatomy_ontology")
        )
        if not any_enabled:
            self.ctx.logger.info("No functional annotation analyses requested")
            return True

        if not self._has_annotation_source():
            self.ctx.logger.warning("Skipping functional annotation: neither species/xref nor custom GMT/GAF specified")
            return True

        ckpt = self.ctx.checkpoint_manager
        if ckpt is None or not ckpt.is_stage_complete("differential"):
            recovered = self.ctx._discover_differential_results()
            if recovered:
                self.ctx.differential_expression_results = recovered["output_file"]
                if ckpt is not None:
                    ckpt.mark_stage_complete("differential", metadata=recovered, dry_run=self.ctx.dryrun)
                self.ctx.logger.info("Recovered differential expression results from existing files")
            else:
                self.ctx.logger.warning("Skipping functional annotation: differential expression outputs not found")
                return True

        success = True
        if self.ctx.gene_ontology:
            success = self.run_gene_ontology() and success
        else:
            self.ctx.logger.info("Skipping Gene Ontology enrichment as requested")

        if self.ctx.kegg_pathway:
            success = self.run_pathway_enrichment() and success
        else:
            self.ctx.logger.info("Skipping KEGG pathway enrichment as requested")

        if getattr(self.ctx, "reactome_pathway", False):
            success = self.run_xref_enrichment("reactome", "Reactome_Pathway", "reactome_pathway") and success

        if getattr(self.ctx, "interpro_domains", False):
            success = self.run_xref_enrichment("interpro", "InterPro_Domains", "interpro_domains") and success

        if getattr(self.ctx, "anatomy_ontology", False):
            success = self.run_xref_enrichment("anatomy", "Anatomy_Ontology", "anatomy_ontology") and success

        return success

    def run_gene_ontology(self) -> bool:
        """
        Run Gene Ontology ORA, directional Up/Down dotplots, and optional Preranked GSEA.

        Returns:
            bool: True if Gene Ontology stage completes successfully, False otherwise.
        """
        try:
            if self.ctx.skip_functional_annotation or not self.ctx.gene_ontology:
                self.ctx.logger.info("Skipping Gene Ontology enrichment analysis")
                return True

            if self.ctx.resume != "all" and self._is_annotation_substage_complete("gene_ontology"):
                self.ctx.logger.info("Gene Ontology enrichment already completed")
                return True

            if not self._has_annotation_source():
                self.ctx.logger.warning("No species or custom GAF/GMT specified. Skipping Gene Ontology analysis.")
                return True

            diffexp_dir = Path(self.ctx.output_dir) / "4.Differential_Expression"
            if not diffexp_dir.exists():
                self.ctx.logger.warning("Differential expression directory not found. Skipping Gene Ontology analysis.")
                return True

            deg_files = self.ctx._find_annotation_deg_files(diffexp_dir)
            run_gsea = bool(getattr(self.ctx, "run_gsea", False))
            if not deg_files and self.ctx.dryrun and self.ctx.comparisons:
                deg_files = [diffexp_dir / "diff_genes" / f"{comparison}.txt" for comparison in self.ctx.comparisons]
            elif not deg_files and not run_gsea:
                self.ctx.logger.warning(
                    "No annotation-ready DEG gene-list files found in %s. Skipping Gene Ontology analysis.",
                    diffexp_dir / "diff_genes",
                )
                return True

            go_dir = Path(self.ctx.output_dir) / "6.Functional_Annotation" / "Gene_Ontology"
            self.ctx._clean_and_create_directory(go_dir, "gene ontology")

            if self.ctx.dryrun:
                for deg_file in deg_files:
                    self.ctx._record_internal_operation(
                        "gene_ontology_dryrun",
                        f"Would enrich Gene Ontology for {deg_file.name}",
                    )
                self._mark_annotation_substage_complete(
                    "gene_ontology",
                    metadata={
                        "deg_files_processed": len(deg_files),
                        "total_deg_files": len(deg_files),
                        "output_directory": str(go_dir),
                        "species": self.ctx.species,
                        "organism_type": self.ctx.organism_type,
                    },
                    dry_run=True,
                )
                return True

            universe, ranks_by_comp, _ = self._load_de_universe_and_ranks(diffexp_dir)
            universes_by_comp = getattr(self, "_last_universes_by_comp", {})
            mmg_universe = getattr(self, "_last_mmg_universe", universe)
            universe_payload: Dict[str, Any] = {
                "__default__": universe,
                "__mmg__": mmg_universe,
                **universes_by_comp,
            }
            direction_mode = str(getattr(self.ctx, "enrichment_direction", "both") or "both").lower()
            fdr_cutoff = float(getattr(self.ctx, "go_fdr_threshold", 0.05))
            min_gs = int(getattr(self.ctx, "min_geneset_size", 5))
            max_gs = int(getattr(self.ctx, "max_geneset_size", 500))
            simplify_cutoff = getattr(self.ctx, "go_simplify", None)

            go_test_method = str(getattr(self.ctx, "go_test_method", "hypergeom") or "hypergeom").lower()

            go_analyzer = create_gene_ontology(
                species=self.ctx.species,
                organism_type=self.ctx.organism_type,
                key_type=self.ctx.source.lower(),
                taxid=getattr(self.ctx, "taxid", None),
                gff=self.ctx.feature_file,
                gaf_file=getattr(self.ctx, "gaf_file", None),
                gmt_file=getattr(self.ctx, "gmt_file", None),
                obo_file=getattr(self.ctx, "go_obo_file", None),
                ensembl_assembly=getattr(self.ctx, "ensembl_assembly", None),
                ensembl_version=getattr(self.ctx, "ensembl_version", "default"),
                xref_file=getattr(self.ctx, "xref_file", None),
                go_evidence=getattr(self.ctx, "go_evidence", "all"),
                cache_dir=getattr(self.ctx, "annotation_cache_dir", None),
                add_gene_names=getattr(self.ctx, "add_gene_names", True),
                dryrun=self.ctx.dryrun,
                logger=self.ctx.logger,
                dry_run_manager=self.ctx.dry_run_manager,
            )

            success_count = 0
            summary_frames: Dict[str, pd.DataFrame] = {}
            coexp_files = self._collect_coexpression_files()
            mmg_files = self._collect_mmg_files(diffexp_dir)
            gsea_list = list(ranks_by_comp.items()) if (run_gsea and ranks_by_comp) else []
            shard_count = self._resolve_annotation_shard_count(
                len(deg_files), max(len(gsea_list), len(coexp_files), len(mmg_files))
            )
            use_slurm_shards = (
                bool(self.ctx.slurm)
                and shard_count > 1
                and not is_mock_object(go_analyzer)
                and not is_mock_object(getattr(go_analyzer, "enrichGO", None))
            )

            if use_slurm_shards:
                for sub in ("GSEA", "coexpression", "mmg"):
                    (go_dir / sub).mkdir(parents=True, exist_ok=True)
                _, slurm_cfg = self.ctx._get_sample_parallel_resources("gene_ontology", shard_count)
                deg_shards = align_shards(chunk_items([str(p) for p in deg_files], shard_count), shard_count)
                gsea_shards = align_shards(chunk_items(gsea_list, shard_count), shard_count)
                coexp_shards = align_shards(chunk_items([str(p) for p in coexp_files], shard_count), shard_count)
                mmg_shards = align_shards(chunk_items([str(p) for p in mmg_files], shard_count), shard_count)
                snapshot = write_analyzer_snapshot(go_analyzer, go_dir, "go")
                try:
                    tasks = {
                        f"go_shard_{idx}": (
                            run_go_contrast_shard_worker,
                            (
                                str(snapshot),
                                str(go_dir),
                                deg_shards[idx],
                                gsea_shards[idx],
                                coexp_shards[idx],
                                mmg_shards[idx],
                                universe_payload,
                                direction_mode,
                                self.ctx.go_pvalue_threshold,
                                fdr_cutoff,
                                min_gs,
                                max_gs,
                                simplify_cutoff,
                                go_test_method,
                            ),
                            {},
                        )
                        for idx in range(shard_count)
                    }
                    shard_outputs = run_python_slurm_tasks(
                        tasks=tasks,
                        outdir=go_dir,
                        tool_name="gene_ontology",
                        slurm_config=slurm_cfg,
                        command_executor=self.ctx.command_executor,
                        logger=self.ctx.logger,
                        dry_run_manager=self.ctx.dry_run_manager,
                        job_name="gene_ontology",
                    )
                    for idx in range(shard_count):
                        s_cnt, s_frames = shard_outputs.get(f"go_shard_{idx}", (0, {}))
                        success_count += int(s_cnt)
                        summary_frames.update(s_frames)
                finally:
                    snapshot.unlink(missing_ok=True)
            else:
                plotter = GeneOntologyPlotter(logger=self.ctx.logger, dryrun=self.ctx.dryrun)

                for deg_file in deg_files:
                    comp_stem = deg_file.stem
                    comp_universe = universes_by_comp.get(comp_stem, universe)
                    comp_had_hit = False
                    try:
                        if direction_mode in {"all", "both"}:
                            res_all = go_analyzer.enrichGO(
                                file=str(deg_file),
                                pvalueCutoff=self.ctx.go_pvalue_threshold,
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
                                    pvalueCutoff=self.ctx.go_pvalue_threshold,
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
                                    pvalueCutoff=self.ctx.go_pvalue_threshold,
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
                    except Exception as exc:
                        self.ctx.logger.error(f"Error processing GO for {deg_file.name}: {exc}")

                if run_gsea and ranks_by_comp:
                    gsea_dir = go_dir / "GSEA"
                    for comp_name, rank_series in ranks_by_comp.items():
                        try:
                            res_gsea = go_analyzer.run_gsea(
                                ranked_input=rank_series,
                                outdir=str(gsea_dir),
                                prefix=f"{comp_name}_GO",
                                minGSSize=min_gs,
                                maxGSSize=max_gs,
                            )
                            if res_gsea and not res_gsea.empty:
                                summary_frames[f"{comp_name}_GSEA"] = res_gsea.df
                        except Exception as exc:
                            self.ctx.logger.warning(f"GO GSEA skipped for {comp_name}: {exc}")

                for cluster_file in coexp_files:
                    try:
                        res_cl = go_analyzer.enrichGO(
                            file=str(cluster_file),
                            pvalueCutoff=self.ctx.go_pvalue_threshold,
                            fdrCutoff=fdr_cutoff,
                            background_genes=universe,
                            minGSSize=min_gs,
                            maxGSSize=max_gs,
                            simplify_cutoff=simplify_cutoff,
                            test_method=go_test_method,
                            outdir=str(go_dir / "coexpression"),
                        )
                        if res_cl and not res_cl.empty:
                            summary_frames[f"Coexp_{cluster_file.stem}"] = res_cl.df
                    except Exception as exc:
                        self.ctx.logger.warning(f"Co-expression GO enrichment failed for {cluster_file.name}: {exc}")

                for mmg_file in mmg_files:
                    try:
                        res_mmg = go_analyzer.enrichGO(
                            file=str(mmg_file),
                            pvalueCutoff=self.ctx.go_pvalue_threshold,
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
                    except Exception as exc:
                        self.ctx.logger.warning(f"MMG GO enrichment failed for {mmg_file.name}: {exc}")

            summary_files = self._write_summary_tables(summary_frames, go_dir, "GO")

            self._mark_annotation_substage_complete(
                "gene_ontology",
                metadata={
                    "deg_files_processed": success_count,
                    "total_deg_files": len(deg_files),
                    "output_directory": str(go_dir),
                    "summary_files": summary_files,
                    "species": self.ctx.species,
                    "organism_type": go_analyzer.organism_type,
                    "ora_universe_rule": "per_contrast_tested_eligible_genes",
                    "ora_universe_sizes": {k: len(v) for k, v in universes_by_comp.items()},
                    "provenance": go_analyzer.provenance,
                },
                dry_run=self.ctx.dryrun,
            )
            return True

        except Exception as e:
            self.ctx.logger.error(f"Gene Ontology enrichment failed: {e}")
            return False

    def run_pathway_enrichment(self) -> bool:
        """
        Run KEGG Pathway ORA, directional Up/Down dotplots, and optional Preranked GSEA.

        Returns:
            bool: True if KEGG pathway stage completes successfully, False otherwise.
        """
        try:
            if self.ctx.skip_functional_annotation or not self.ctx.kegg_pathway:
                self.ctx.logger.info("Skipping KEGG pathway enrichment analysis")
                return True

            if self.ctx.resume != "all" and self._is_annotation_substage_complete("pathway_enrichment"):
                self.ctx.logger.info("KEGG pathway enrichment already completed")
                return True

            if not self._has_annotation_source():
                self.ctx.logger.warning("No species or custom GMT specified. Skipping KEGG pathway analysis.")
                return True

            diffexp_dir = Path(self.ctx.output_dir) / "4.Differential_Expression"
            if not diffexp_dir.exists():
                self.ctx.logger.warning("Differential expression directory not found. Skipping KEGG pathway analysis.")
                return True

            deg_files = self.ctx._find_annotation_deg_files(diffexp_dir)
            run_gsea = bool(getattr(self.ctx, "run_gsea", False))
            if not deg_files and self.ctx.dryrun and self.ctx.comparisons:
                deg_files = [diffexp_dir / "diff_genes" / f"{comparison}.txt" for comparison in self.ctx.comparisons]
            elif not deg_files and not run_gsea:
                self.ctx.logger.warning(
                    "No annotation-ready DEG gene-list files found in %s. Skipping KEGG pathway analysis.",
                    diffexp_dir / "diff_genes",
                )
                return True

            pathway_dir = Path(self.ctx.output_dir) / "6.Functional_Annotation" / "KEGG_Pathway"
            self.ctx._clean_and_create_directory(pathway_dir, "kegg pathway")

            if self.ctx.dryrun:
                for deg_file in deg_files:
                    self.ctx._record_internal_operation(
                        "pathway_enrichment_dryrun",
                        f"Would enrich KEGG pathways for {deg_file.name}",
                    )
                self._mark_annotation_substage_complete(
                    "pathway_enrichment",
                    metadata={
                        "deg_files_processed": len(deg_files),
                        "total_deg_files": len(deg_files),
                        "output_directory": str(pathway_dir),
                        "species": self.ctx.species,
                        "organism_type": self.ctx.organism_type,
                    },
                    dry_run=True,
                )
                return True

            universe, ranks_by_comp, dirs_by_comp = self._load_de_universe_and_ranks(diffexp_dir)
            universes_by_comp = getattr(self, "_last_universes_by_comp", {})
            mmg_universe = getattr(self, "_last_mmg_universe", universe)
            universe_payload = {
                "__default__": universe,
                "__mmg__": mmg_universe,
                **universes_by_comp,
            }
            direction_mode = str(getattr(self.ctx, "enrichment_direction", "both") or "both").lower()
            fdr_cutoff = float(getattr(self.ctx, "kegg_fdr_threshold", 0.05))
            min_gs = int(getattr(self.ctx, "min_geneset_size", 5))
            max_gs = int(getattr(self.ctx, "max_geneset_size", 500))

            pathway_analyzer = create_pathway(
                species=self.ctx.species,
                organism_type=self.ctx.organism_type,
                key_type=self.ctx.source.lower(),
                gff=self.ctx.feature_file,
                kegg_species=getattr(self.ctx, "kegg_species", None),
                gmt_file=getattr(self.ctx, "gmt_file", None),
                ensembl_assembly=getattr(self.ctx, "ensembl_assembly", None),
                ensembl_version=getattr(self.ctx, "ensembl_version", "default"),
                xref_file=getattr(self.ctx, "xref_file", None),
                cache_dir=getattr(self.ctx, "annotation_cache_dir", None),
                add_gene_names=getattr(self.ctx, "add_gene_names", True),
                dryrun=self.ctx.dryrun,
                logger=self.ctx.logger,
                dry_run_manager=self.ctx.dry_run_manager,
            )

            success_count = 0
            summary_frames: Dict[str, pd.DataFrame] = {}
            coexp_files = self._collect_coexpression_files()
            mmg_files = self._collect_mmg_files(diffexp_dir)
            gsea_list = list(ranks_by_comp.items()) if (run_gsea and ranks_by_comp) else []
            shard_count = self._resolve_annotation_shard_count(
                len(deg_files), max(len(gsea_list), len(coexp_files), len(mmg_files))
            )
            use_slurm_shards = (
                bool(self.ctx.slurm)
                and shard_count > 1
                and not is_mock_object(pathway_analyzer)
                and not is_mock_object(getattr(pathway_analyzer, "enrichKEGG", None))
            )

            if use_slurm_shards:
                for sub in ("GSEA", "coexpression", "mmg"):
                    (pathway_dir / sub).mkdir(parents=True, exist_ok=True)
                _, slurm_cfg = self.ctx._get_sample_parallel_resources("pathway_enrichment", shard_count)
                deg_shards = align_shards(chunk_items([str(p) for p in deg_files], shard_count), shard_count)
                gsea_shards = align_shards(chunk_items(gsea_list, shard_count), shard_count)
                coexp_shards = align_shards(chunk_items([str(p) for p in coexp_files], shard_count), shard_count)
                mmg_shards = align_shards(chunk_items([str(p) for p in mmg_files], shard_count), shard_count)
                snapshot = write_analyzer_snapshot(pathway_analyzer, pathway_dir, "kegg")
                try:
                    tasks = {
                        f"kegg_shard_{idx}": (
                            run_kegg_contrast_shard_worker,
                            (
                                str(snapshot),
                                str(pathway_dir),
                                deg_shards[idx],
                                gsea_shards[idx],
                                coexp_shards[idx],
                                mmg_shards[idx],
                                {
                                    Path(p).stem: dirs_by_comp[Path(p).stem]
                                    for p in deg_shards[idx]
                                    if Path(p).stem in dirs_by_comp
                                },
                                universe_payload,
                                direction_mode,
                                self.ctx.kegg_pvalue_threshold,
                                fdr_cutoff,
                                min_gs,
                                max_gs,
                            ),
                            {},
                        )
                        for idx in range(shard_count)
                    }
                    shard_outputs = run_python_slurm_tasks(
                        tasks=tasks,
                        outdir=pathway_dir,
                        tool_name="pathway_enrichment",
                        slurm_config=slurm_cfg,
                        command_executor=self.ctx.command_executor,
                        logger=self.ctx.logger,
                        dry_run_manager=self.ctx.dry_run_manager,
                        job_name="pathway_enrichment",
                    )
                    for idx in range(shard_count):
                        s_cnt, s_frames = shard_outputs.get(f"kegg_shard_{idx}", (0, {}))
                        success_count += int(s_cnt)
                        summary_frames.update(s_frames)
                finally:
                    snapshot.unlink(missing_ok=True)
            else:
                plotter = PathwayPlotter(logger=self.ctx.logger, dryrun=self.ctx.dryrun)

                for deg_file in deg_files:
                    comp_stem = deg_file.stem
                    comp_universe = universes_by_comp.get(comp_stem, universe)
                    comp_dirs = dirs_by_comp.get(comp_stem)
                    comp_had_hit = False
                    try:
                        if direction_mode in {"all", "both"}:
                            res_all = pathway_analyzer.enrichKEGG(
                                file=str(deg_file),
                                pvalueCutoff=self.ctx.kegg_pvalue_threshold,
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
                                    pvalueCutoff=self.ctx.kegg_pvalue_threshold,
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
                                    pvalueCutoff=self.ctx.kegg_pvalue_threshold,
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
                    except Exception as exc:
                        self.ctx.logger.error(f"Error processing KEGG for {deg_file.name}: {exc}")

                if run_gsea and ranks_by_comp:
                    gsea_dir = pathway_dir / "GSEA"
                    for comp_name, rank_series in ranks_by_comp.items():
                        try:
                            res_gsea = pathway_analyzer.run_gsea(
                                ranked_input=rank_series,
                                outdir=str(gsea_dir),
                                prefix=f"{comp_name}_KEGG",
                                minGSSize=min_gs,
                                maxGSSize=max_gs,
                            )
                            if res_gsea and not res_gsea.empty:
                                summary_frames[f"{comp_name}_GSEA"] = res_gsea.df
                        except Exception as exc:
                            self.ctx.logger.warning(f"KEGG GSEA skipped for {comp_name}: {exc}")

                for cluster_file in coexp_files:
                    try:
                        res_cl = pathway_analyzer.enrichKEGG(
                            file=str(cluster_file),
                            pvalueCutoff=self.ctx.kegg_pvalue_threshold,
                            fdrCutoff=fdr_cutoff,
                            background_genes=universe,
                            minGSSize=min_gs,
                            maxGSSize=max_gs,
                            outdir=str(pathway_dir / "coexpression"),
                        )
                        if res_cl and not res_cl.empty:
                            summary_frames[f"Coexp_{cluster_file.stem}"] = res_cl.df
                    except Exception as exc:
                        self.ctx.logger.warning(f"Co-expression KEGG enrichment failed for {cluster_file.name}: {exc}")

                for mmg_file in mmg_files:
                    try:
                        res_mmg = pathway_analyzer.enrichKEGG(
                            file=str(mmg_file),
                            pvalueCutoff=self.ctx.kegg_pvalue_threshold,
                            fdrCutoff=fdr_cutoff,
                            background_genes=mmg_universe,
                            minGSSize=min_gs,
                            maxGSSize=max_gs,
                            outdir=str(pathway_dir / "mmg"),
                        )
                        if res_mmg and not res_mmg.empty:
                            summary_frames[mmg_file.stem] = res_mmg.df
                    except Exception as exc:
                        self.ctx.logger.warning(f"MMG KEGG enrichment failed for {mmg_file.name}: {exc}")

            summary_files = self._write_summary_tables(summary_frames, pathway_dir, "KEGG")

            self._mark_annotation_substage_complete(
                "pathway_enrichment",
                metadata={
                    "deg_files_processed": success_count,
                    "total_deg_files": len(deg_files),
                    "output_directory": str(pathway_dir),
                    "summary_files": summary_files,
                    "species": self.ctx.species,
                    "kegg_species": pathway_analyzer.kegg_species,
                    "organism_type": pathway_analyzer.type,
                    "ora_universe_rule": "per_contrast_tested_eligible_genes",
                    "ora_universe_sizes": {k: len(v) for k, v in universes_by_comp.items()},
                    "provenance": pathway_analyzer.provenance,
                },
                dry_run=self.ctx.dryrun,
            )
            return True

        except Exception as e:
            self.ctx.logger.error(f"KEGG pathway enrichment failed: {e}")
            return False

    def run_xref_enrichment(self, category: str, subdir_name: str, stage_name: str) -> bool:
        """Run ORA, directional Up/Down dotplots, and optional GSEA for Reactome, InterPro, or Anatomy sets."""
        try:
            if self.ctx.resume != "all" and self._is_annotation_substage_complete(stage_name):
                self.ctx.logger.info(f"{subdir_name} enrichment already completed")
                return True

            diffexp_dir = Path(self.ctx.output_dir) / "4.Differential_Expression"
            if not diffexp_dir.exists():
                return True

            deg_files = self.ctx._find_annotation_deg_files(diffexp_dir)
            run_gsea = bool(getattr(self.ctx, "run_gsea", False))
            if not deg_files and self.ctx.dryrun and self.ctx.comparisons:
                deg_files = [diffexp_dir / "diff_genes" / f"{c}.txt" for c in self.ctx.comparisons]
            elif not deg_files and not run_gsea:
                return True

            out_dir = Path(self.ctx.output_dir) / "6.Functional_Annotation" / subdir_name
            self.ctx._clean_and_create_directory(out_dir, subdir_name.lower())

            if self.ctx.dryrun:
                self._mark_annotation_substage_complete(
                    stage_name,
                    metadata={"deg_files_processed": len(deg_files), "output_directory": str(out_dir)},
                    dry_run=True,
                )
                return True

            universe, ranks_by_comp, _ = self._load_de_universe_and_ranks(diffexp_dir)
            universes_by_comp = getattr(self, "_last_universes_by_comp", {})
            universe_payload = {
                "__default__": universe,
                **universes_by_comp,
            }
            direction_mode = str(getattr(self.ctx, "enrichment_direction", "both") or "both").lower()
            fdr_cutoff = float(getattr(self.ctx, "go_fdr_threshold", 0.05))
            pval_cutoff = float(getattr(self.ctx, "go_pvalue_threshold", 0.05))
            min_gs = int(getattr(self.ctx, "min_geneset_size", 5))
            max_gs = int(getattr(self.ctx, "max_geneset_size", 500))

            enricher = create_xref_enricher(
                category=category,
                species=self.ctx.species,
                organism_type=self.ctx.organism_type,
                taxid=getattr(self.ctx, "taxid", None),
                ensembl_assembly=getattr(self.ctx, "ensembl_assembly", None),
                ensembl_version=getattr(self.ctx, "ensembl_version", "default"),
                xref_file=getattr(self.ctx, "xref_file", None),
                gff=self.ctx.feature_file,
                gmt_file=getattr(self.ctx, "gmt_file", None),
                cache_dir=getattr(self.ctx, "annotation_cache_dir", None),
                add_gene_names=getattr(self.ctx, "add_gene_names", True),
                dryrun=self.ctx.dryrun,
                logger=self.ctx.logger,
                dry_run_manager=self.ctx.dry_run_manager,
            )
            if not enricher.available:
                self.ctx.logger.info(f"No {subdir_name} terms available for '{self.ctx.species}'; skipping.")
                return True

            summary_frames: Dict[str, pd.DataFrame] = {}
            success_count = 0
            gsea_list = list(ranks_by_comp.items()) if (run_gsea and ranks_by_comp) else []
            shard_count = self._resolve_annotation_shard_count(len(deg_files), len(gsea_list))
            use_slurm_shards = (
                bool(self.ctx.slurm)
                and shard_count > 1
                and not is_mock_object(enricher)
                and not is_mock_object(getattr(enricher, "enrich", None))
            )

            if use_slurm_shards:
                if gsea_list:
                    (out_dir / "GSEA").mkdir(parents=True, exist_ok=True)
                _, slurm_cfg = self.ctx._get_sample_parallel_resources(stage_name, shard_count)
                deg_shards = align_shards(chunk_items([str(p) for p in deg_files], shard_count), shard_count)
                gsea_shards = align_shards(chunk_items(gsea_list, shard_count), shard_count)
                snapshot = write_analyzer_snapshot(enricher, out_dir, category)
                try:
                    tasks = {
                        f"{category}_shard_{idx}": (
                            run_xref_contrast_shard_worker,
                            (
                                str(snapshot),
                                category,
                                str(out_dir),
                                deg_shards[idx],
                                gsea_shards[idx],
                                universe_payload,
                                direction_mode,
                                pval_cutoff,
                                fdr_cutoff,
                                min_gs,
                                max_gs,
                            ),
                            {},
                        )
                        for idx in range(shard_count)
                    }
                    shard_outputs = run_python_slurm_tasks(
                        tasks=tasks,
                        outdir=out_dir,
                        tool_name=stage_name,
                        slurm_config=slurm_cfg,
                        command_executor=self.ctx.command_executor,
                        logger=self.ctx.logger,
                        dry_run_manager=self.ctx.dry_run_manager,
                        job_name=stage_name,
                    )
                    for idx in range(shard_count):
                        s_cnt, s_frames = shard_outputs.get(f"{category}_shard_{idx}", (0, {}))
                        success_count += int(s_cnt)
                        summary_frames.update(s_frames)
                finally:
                    snapshot.unlink(missing_ok=True)
            else:
                plotter = XrefEnrichmentPlotter(logger=self.ctx.logger, dryrun=self.ctx.dryrun)

                for deg_file in deg_files:
                    comp_stem = deg_file.stem
                    comp_universe = universes_by_comp.get(comp_stem, universe)
                    hit = False
                    if direction_mode in {"all", "both"}:
                        res = enricher.enrich(
                            file=str(deg_file),
                            pvalueCutoff=pval_cutoff,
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
                                pvalueCutoff=pval_cutoff,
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
                                pvalueCutoff=pval_cutoff,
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

                if run_gsea and ranks_by_comp:
                    gsea_dir = out_dir / "GSEA"
                    for comp_name, rank_series in ranks_by_comp.items():
                        r_gsea = enricher.run_gsea(
                            ranked_input=rank_series,
                            outdir=str(gsea_dir),
                            prefix=f"{comp_name}_{category.capitalize()}",
                            minGSSize=min_gs,
                            maxGSSize=max_gs,
                        )
                        if r_gsea and not r_gsea.empty:
                            summary_frames[f"{comp_name}_GSEA"] = r_gsea.df

            summary_files = self._write_summary_tables(summary_frames, out_dir, category.capitalize())
            self._mark_annotation_substage_complete(
                stage_name,
                metadata={
                    "deg_files_processed": success_count,
                    "total_deg_files": len(deg_files),
                    "output_directory": str(out_dir),
                    "summary_files": summary_files,
                    "ora_universe_rule": "per_contrast_tested_eligible_genes",
                    "ora_universe_sizes": {k: len(v) for k, v in universes_by_comp.items()},
                    "provenance": enricher.provenance,
                },
                dry_run=self.ctx.dryrun,
            )
            return True
        except Exception as exc:
            self.ctx.logger.error(f"{subdir_name} enrichment failed: {exc}")
            return False


__author__ = "Naveen Duhan"
