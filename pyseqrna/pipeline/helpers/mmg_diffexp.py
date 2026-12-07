#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Multimapped Gene Group (MMG) Differential Expression Helper

This module implements joint-library differential expression analysis, significance
filtering, gene-list expansion, and DEG-MMG FASTA sequence subsetting for Multimapped
Gene Groups (MMGs) produced during the quantification stage.

Features:
    - Joint library-size factor and dispersion estimation combining unique genes and MMGs
    - Per-comparison Benjamini-Hochberg FDR recalibration across the tested MMG family
    - Automatic attachment of ``pymmg`` locus/identity metadata with legacy path fallback
    - Filtered workbook export, member gene-list generation, and DEG-MMG FASTA subsetting

Dependencies:
    - Python packages: pandas, pathlib, re, typing
    - Internal modules: pyseqrna.modules.diffexp, pyseqrna.modules.annotation, pyseqrna.modules.pymmg

Classes / Functions / Exceptions:
    - MMGDiffExpMixin: Mixin supplying MMG differential expression methods to ``Pipeline``.

:Created: July 22, 2026
:Updated: November 26, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from pathlib import Path
import re
from typing import TYPE_CHECKING, Any, Callable, Dict, List, Optional, Union, cast

import numpy as np
import pandas as pd

if TYPE_CHECKING:
    from ...utils import LogManager
    from ...utils.dry_run_manager import DryRunManager
    from ..pipeline import _RawLoggerAdapter


def _fallback_filter_mmg_fasta_by_ids(
    source_fasta: Union[str, Path],
    output_fasta: Union[str, Path],
    mmg_to_comparisons: Dict[str, List[str]],
) -> Optional[Path]:
    """
    Subset an MMG FASTA file to differentially expressed ``MMG_*`` records.

    Serves as a self-contained fallback when ``pyseqrna.modules.pymmg`` is not yet
    importable in minimal or parallel-build environments.

    Args:
        source_fasta: Path to ``mmg_representatives.fa`` or ``mmg_member_transcripts.fa``.
        output_fasta: Destination FASTA path for significant MMG records.
        mmg_to_comparisons: Mapping from ``MMG_*`` identifier to regulating comparison names.

    Returns:
        Optional[Path]: Destination ``Path`` if at least one record was written, else ``None``.
    """
    src = Path(source_fasta)
    if not src.is_file() or not mmg_to_comparisons:
        return None

    kept_chunks: List[str] = []
    keep_current = False

    with open(src, "r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            if raw_line.startswith(">"):
                header = raw_line[1:].strip()
                mmg_id = header.split("|", 1)[0].strip()
                if mmg_id in mmg_to_comparisons:
                    keep_current = True
                    comps = ",".join(sorted(set(mmg_to_comparisons[mmg_id])))
                    kept_chunks.append(f">{header}|deg_comparisons={comps}\n")
                else:
                    keep_current = False
            elif keep_current:
                kept_chunks.append(raw_line)

    if not kept_chunks:
        return None

    dst = Path(output_fasta)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("".join(kept_chunks), encoding="utf-8")
    return dst


def _get_mmg_fasta_filter() -> Callable[
    [Union[str, Path], Union[str, Path], Dict[str, List[str]]],
    Optional[Path],
]:
    """
    Resolve ``filter_mmg_fasta_by_ids`` from ``pyseqrna.modules.pymmg`` with fallback.

    Returns:
        Callable: ``filter_mmg_fasta_by_ids`` implementation.
    """
    try:
        from ...modules.pymmg import filter_mmg_fasta_by_ids

        return filter_mmg_fasta_by_ids
    except ImportError:
        return _fallback_filter_mmg_fasta_by_ids


def _split_mmg_member_genes(raw_value: str) -> List[str]:
    """
    Split a delimiter-joined MMG member gene string while preserving hyphenated symbols.

    Args:
        raw_value: Raw ``Gene`` column string from an MMG table.

    Returns:
        List[str]: Non-empty member gene identifiers stripped of ``gene:`` prefixes.
    """
    cleaned = str(raw_value).replace("gene:", "").strip()
    if ";" in cleaned or "|" in cleaned:
        return [tok.strip() for tok in re.split(r"[;|]", cleaned) if tok.strip()]
    return [tok.strip() for tok in cleaned.split("-") if tok.strip()]


class MMGDiffExpMixin:
    """
    Mixin providing Multimapped Gene Group (MMG) differential expression methods for ``Pipeline``.
    """

    quantification_results: Optional[Any]
    output_dir: str
    logger: Union[LogManager, _RawLoggerAdapter]
    diffexp_tool: str
    param_dir: Optional[str]
    organism_type: str
    fdr_threshold: float
    log2fc_threshold: float
    dryrun: bool
    dry_run_manager: DryRunManager
    subset: bool
    diffexp_normalization: str
    diffexp_abundance: str
    diffexp_dispersion: str
    diffexp_test: str
    diffexp_shrinkage: str
    diffexp_filter_by_expr: bool

    def _load_unique_gene_counts_for_mmg(self, sample_cols: List[str]) -> Optional[pd.DataFrame]:
        """
        Load the primary unique-gene count matrix so MMG differential expression estimates
        library size factors and dispersions jointly across the full transcriptome.

        Args:
            sample_cols: Ordered sample column names from ``Raw_MMGcounts``.

        Returns:
            Optional[pd.DataFrame]: Unique-gene count DataFrame matching ``['Gene'] + sample_cols``,
            or ``None`` if unavailable.
        """
        candidates: List[Any] = []
        if self.quantification_results is not None:
            candidates.append(self.quantification_results)
        quant_dir = Path(self.output_dir) / "3.Quantification"
        candidates.extend([quant_dir / "Raw_Counts.tsv", quant_dir / "Raw_Counts.xlsx"])

        for cand in candidates:
            try:
                if isinstance(cand, pd.DataFrame):
                    df = cand.copy()
                else:
                    path = Path(str(cand))
                    if not path.is_file():
                        continue
                    suffix = path.suffix.lower()
                    if suffix == ".tsv":
                        df = pd.read_csv(path, sep="\t")
                    elif suffix == ".csv":
                        df = pd.read_csv(path)
                    else:
                        df = pd.read_excel(path)
                if "Gene" in df.columns and all(col in df.columns for col in sample_cols):
                    return pd.DataFrame(df.loc[:, ["Gene", *sample_cols]]).copy()
            except Exception:
                continue
        return None

    def _resolve_mmg_counts_file(self) -> Path:
        """
        Locate the raw MMG count matrix under ``3.Quantification/Raw_MMGcounts.tsv`` or ``.xlsx``.

        Returns:
            Path: Resolved path to ``Raw_MMGcounts.tsv`` if present, otherwise ``Raw_MMGcounts.xlsx``.
        """
        quant_dir = Path(self.output_dir) / "3.Quantification"
        raw_mmg_tsv = quant_dir / "Raw_MMGcounts.tsv"
        if raw_mmg_tsv.exists():
            return raw_mmg_tsv
        return quant_dir / "Raw_MMGcounts.xlsx"

    def _resolve_mmg_metadata_file(self) -> Optional[Path]:
        """
        Locate the MMG structural/sequence metadata table produced during quantification.

        Checks ``3.Quantification/pymmg/pymmg_metadata.tsv`` first and falls back to
        ``3.Quantification/multimapped_groups/multimapped_groups_metadata.tsv`` when present.

        Returns:
            Optional[Path]: Existing metadata TSV path, or ``None`` if no metadata file exists.
        """
        quant_dir = Path(self.output_dir) / "3.Quantification"
        candidates = (
            quant_dir / "pymmg" / "pymmg_metadata.tsv",
            quant_dir / "pymmg" / "multimapped_groups_metadata.tsv",
            quant_dir / "multimapped_groups" / "multimapped_groups_metadata.tsv",
        )
        return next((path for path in candidates if path.is_file()), None)

    def _resolve_mmg_sequence_dir(self) -> Path:
        """
        Locate the MMG exported FASTA sequence directory under ``3.Quantification``.

        Prefers ``3.Quantification/pymmg/sequences`` and falls back to
        ``3.Quantification/multimapped_groups/sequences`` when present.

        Returns:
            Path: Candidate sequence directory path.
        """
        quant_dir = Path(self.output_dir) / "3.Quantification"
        pymmg_seq_dir = quant_dir / "pymmg" / "sequences"
        if pymmg_seq_dir.is_dir():
            return pymmg_seq_dir
        legacy_seq_dir = quant_dir / "multimapped_groups" / "sequences"
        if legacy_seq_dir.is_dir():
            return legacy_seq_dir
        return pymmg_seq_dir

    def _run_mmg_differential_expression(
        self,
        diffexp_dir: Path,
        processed_targets: pd.DataFrame,
        actual_combinations: List[str],
    ) -> Optional[Dict[str, Any]]:
        """
        Run differential expression, significance filtering, and DEG-MMG FASTA subsetting for MMGs.

        Args:
            diffexp_dir: Output directory for differential expression workbooks and plots.
            processed_targets: Sample metadata DataFrame aligned with count matrix columns.
            actual_combinations: Pairwise condition contrast names (e.g., ``['Trt-Ctrl']``).

        Returns:
            Optional[Dict[str, Any]]: Dictionary with ``summary`` and ``output_files``, or ``None``.
        """
        raw_mmg_file = self._resolve_mmg_counts_file()
        if not raw_mmg_file.exists():
            self.logger.warning(
                "Multimapped groups were requested, but %s was not found. Skipping MMG differential expression.",
                raw_mmg_file,
            )
            return None

        try:
            from ...modules.annotation.enrichment_base import adjust_pvalues
            from ...modules.diffexp import create_deg_filter, create_diffexp_analyzer

            self.logger.info("Starting MMG differential expression analysis with %s", self.diffexp_tool)
            raw_mmg_counts = (
                pd.read_csv(raw_mmg_file, sep="\t")
                if raw_mmg_file.suffix.lower() == ".tsv"
                else pd.read_excel(raw_mmg_file)
            )
            if raw_mmg_counts.empty or "MMG" not in raw_mmg_counts.columns or "Gene" not in raw_mmg_counts.columns:
                self.logger.warning(
                    "Raw MMG counts file is empty or missing MMG/Gene columns; skipping MMG differential expression"
                )
                return None

            if self.dryrun:
                expected_outputs = [
                    str(diffexp_dir / "All_MMG_expression.xlsx"),
                    str(diffexp_dir / "Filtered_MMGs.xlsx"),
                    str(diffexp_dir / "Filtered_upMMGs.xlsx"),
                    str(diffexp_dir / "Filtered_downMMGs.xlsx"),
                    str(diffexp_dir / "Filtered_MMGs_summary.xlsx"),
                ]
                self.logger.info("DRYRUN: Would execute MMG differential expression for %d MMG(s)", len(raw_mmg_counts))
                return {
                    "summary": {
                        "tool": self.diffexp_tool,
                        "total_mmgs": len(raw_mmg_counts),
                        "filtered_mmgs": 0,
                        "comparisons": len(actual_combinations),
                    },
                    "output_files": expected_outputs,
                }

            sample_cols = [str(col) for col in raw_mmg_counts.columns if col not in {"MMG", "Gene"}]
            mmg_gene_map = pd.DataFrame(raw_mmg_counts.loc[:, ["MMG", "Gene"]]).drop_duplicates()
            mmg_gene_map["MMG"] = mmg_gene_map["MMG"].astype(str)
            mmg_count_matrix = pd.DataFrame(raw_mmg_counts.loc[:, ["MMG", *sample_cols]]).rename(columns={"MMG": "Gene"})
            mmg_id_list = list(dict.fromkeys(mmg_count_matrix["Gene"].astype(str)))

            base_gene_counts = self._load_unique_gene_counts_for_mmg(sample_cols)
            used_joint_library = False
            if base_gene_counts is not None and not base_gene_counts.empty:
                base_filtered = base_gene_counts[~base_gene_counts["Gene"].astype(str).isin(mmg_id_list)].copy()
                if not base_filtered.empty:
                    de_input_matrix = pd.concat([base_filtered, mmg_count_matrix], ignore_index=True)
                    used_joint_library = True
                    self.logger.info(
                        "Estimating MMG library size factors and dispersions jointly with %d unique genes",
                        len(base_filtered),
                    )
                else:
                    de_input_matrix = mmg_count_matrix
            else:
                de_input_matrix = mmg_count_matrix

            mmg_module = create_diffexp_analyzer(
                tool_name=self.diffexp_tool,
                count_matrix_file=cast(Any, de_input_matrix),
                sample_info_file=cast(Any, processed_targets),
                comparisons=actual_combinations,
                out_dir=str(diffexp_dir),
                param_dir=self.param_dir,
                species=None,
                organism_type=self.organism_type,
                add_gene_names=False,
                gene_column="Gene",
                logger=self.logger.logger,
                fdr_threshold=self.fdr_threshold,
                log2fc_threshold=self.log2fc_threshold,
                dryrun=self.dryrun,
                dry_run_manager=self.dry_run_manager,
                subset=self.subset,
                diffexp_normalization=self.diffexp_normalization,
                diffexp_abundance=self.diffexp_abundance,
                diffexp_dispersion=self.diffexp_dispersion,
                diffexp_test=self.diffexp_test,
                diffexp_shrinkage=self.diffexp_shrinkage,
                diffexp_filter_by_expr=self.diffexp_filter_by_expr,
            )

            mmg_analysis = mmg_module.run(save_results=False, filter_results=False)
            combined_results = mmg_analysis.get("results", {}).get("combined_results")
            if combined_results is None or combined_results.empty:
                self.logger.warning("MMG differential expression produced no combined results")
                return None

            if used_joint_library:
                combined_results = combined_results[combined_results["Gene"].astype(str).isin(mmg_id_list)].copy()
                for comp in actual_combinations:
                    for p_prefix, fdr_prefix in (
                        ("pvalue", "FDR"),
                        ("PValue", "FDR"),
                        ("pvalue", "padj"),
                        ("P.Value", "adj.P.Val"),
                    ):
                        p_col = f"{p_prefix}({comp})"
                        f_col = f"{fdr_prefix}({comp})"
                        if p_col in combined_results.columns and f_col in combined_results.columns:
                            p_vals: List[float] = np.asarray(
                                pd.to_numeric(combined_results[p_col], errors="coerce"),
                                dtype=float,
                            ).tolist()
                            combined_results[f_col] = adjust_pvalues(p_vals, method="fdr_bh")

            if combined_results.empty:
                self.logger.warning("No MMG rows found in differential expression output")
                return None

            combined_results = combined_results.rename(columns={"Gene": "MMG"})
            combined_results["MMG"] = combined_results["MMG"].astype(str)
            combined_results = combined_results.merge(mmg_gene_map, on="MMG", how="left")

            mmg_meta_tsv = self._resolve_mmg_metadata_file()
            extra_meta_cols: List[str] = []
            if mmg_meta_tsv is not None:
                try:
                    meta_df = pd.read_csv(mmg_meta_tsv, sep="\t")
                    keep_meta = [
                        col
                        for col in (
                            "MMG",
                            "Group_Size",
                            "Group_Class",
                            "Chromosomes",
                            "Mean_Seq_Identity_Pct",
                            "Representative_Gene",
                        )
                        if col in meta_df.columns
                    ]
                    if "MMG" in keep_meta and len(keep_meta) > 1:
                        meta_sub = pd.DataFrame(meta_df.loc[:, keep_meta]).copy()
                        meta_sub["MMG"] = meta_sub["MMG"].astype(str)
                        combined_results = combined_results.merge(meta_sub, on="MMG", how="left")
                        extra_meta_cols = [col for col in keep_meta if col != "MMG"]
                except Exception:
                    extra_meta_cols = []

            front_cols = ["MMG", "Gene"] + extra_meta_cols
            ordered_columns = front_cols + [col for col in combined_results.columns if col not in set(front_cols)]
            combined_results = combined_results[ordered_columns]

            output_files: List[str] = []
            all_mmg_file = diffexp_dir / "All_MMG_expression.xlsx"
            combined_results.to_excel(all_mmg_file, index=False)
            output_files.append(str(all_mmg_file))
            self.logger.info(f"Saved MMG differential expression results to: {all_mmg_file}")

            mmg_filter = create_deg_filter(
                fdr_threshold=self.fdr_threshold,
                fold_threshold=2**self.log2fc_threshold,
                has_replicates=True,
                mmg=True,
                extra_columns=False,
                logger=self.logger.logger,
            )
            filtered_mmg = mmg_filter.filter_degs(
                deg_df=combined_results,
                compare_list=actual_combinations,
                create_plot=True,
                save_plot_path=str(diffexp_dir / "Filtered_MMG.png"),
            )

            output_files.extend(self._write_mmg_filtered_outputs(diffexp_dir, filtered_mmg, actual_combinations))
            total_mmgs = int(filtered_mmg["summary"]["Total_DEGs"].sum()) if "summary" in filtered_mmg else 0

            self.logger.info("MMG differential expression completed successfully: %d filtered MMG(s)", total_mmgs)
            return {
                "summary": {
                    "tool": self.diffexp_tool,
                    "total_mmgs": len(combined_results),
                    "filtered_mmgs": total_mmgs,
                    "comparisons": len(actual_combinations),
                },
                "output_files": output_files,
            }

        except Exception as exc:
            self.logger.error(f"MMG differential expression failed: {exc}")
            return None

    def _write_mmg_workbook_sheets(
        self,
        diffexp_dir: Path,
        sheet_data: Dict[str, pd.DataFrame],
        filename: str,
    ) -> str:
        """
        Write per-comparison filtered MMG DataFrames to a multi-sheet Excel workbook.

        Args:
            diffexp_dir: Destination differential expression output directory.
            sheet_data: Mapping from comparison name to filtered MMG DataFrame.
            filename: Output Excel workbook filename.

        Returns:
            str: String path to the written Excel workbook.
        """
        path = diffexp_dir / filename
        with pd.ExcelWriter(path) as writer:
            wrote_sheet = False
            for comparison, df in sheet_data.items():
                if df is not None and not df.empty:
                    df.to_excel(writer, sheet_name=comparison[:31], index=False)
                    wrote_sheet = True
            if not wrote_sheet:
                pd.DataFrame({"Message": ["No filtered MMGs found"]}).to_excel(
                    writer,
                    sheet_name="No_MMGs",
                    index=False,
                )
        self.logger.info(f"Saved {filename} to: {path}")
        return str(path)

    def _write_mmg_filtered_outputs(
        self,
        diffexp_dir: Path,
        filtered_mmg: Dict[str, Any],
        comparisons: List[str],
    ) -> List[str]:
        """
        Write filtered MMG Excel files, annotation-ready gene lists, and DEG-MMG FASTA files.

        Args:
            diffexp_dir: Differential expression output directory.
            filtered_mmg: Dictionary returned by ``DEGFilter.filter_degs``.
            comparisons: List of pairwise contrast identifiers.

        Returns:
            List[str]: Paths to all generated MMG Excel, TXT, and FASTA artifacts.
        """
        output_files: List[str] = [
            self._write_mmg_workbook_sheets(diffexp_dir, filtered_mmg.get("filtered", {}), "Filtered_MMGs.xlsx"),
            self._write_mmg_workbook_sheets(diffexp_dir, filtered_mmg.get("filteredup", {}), "Filtered_upMMGs.xlsx"),
            self._write_mmg_workbook_sheets(diffexp_dir, filtered_mmg.get("filtereddown", {}), "Filtered_downMMGs.xlsx"),
        ]

        summary_file = diffexp_dir / "Filtered_MMGs_summary.xlsx"
        filtered_mmg["summary"].to_excel(summary_file, index=False)
        output_files.append(str(summary_file))
        self.logger.info(f"Saved filtered MMG summary to: {summary_file}")

        diff_genes_dir = diffexp_dir / "diff_genes"
        diff_genes_dir.mkdir(parents=True, exist_ok=True)
        mmg_to_comparisons: Dict[str, List[str]] = {}

        for comparison in comparisons:
            df = filtered_mmg.get("filtered", {}).get(comparison)
            if df is None or df.empty or "Gene" not in df.columns:
                self.logger.warning(f"No filtered MMGs for comparison {comparison}; skipping MMG gene-list creation")
                continue

            if "MMG" in df.columns:
                for mmg_id in df["MMG"].dropna().astype(str):
                    mmg_to_comparisons.setdefault(mmg_id.strip(), []).append(comparison)

            expanded: List[str] = []
            for raw_val in df["Gene"].dropna().astype(str):
                expanded.extend(_split_mmg_member_genes(raw_val))
            unique_genes = list(dict.fromkeys(tok.upper() for tok in expanded if tok))
            if not unique_genes:
                continue
            genes = pd.Series(unique_genes, dtype=str)

            gene_file = diff_genes_dir / f"{comparison}_mmg.txt"
            genes.to_csv(gene_file, sep="\t", index=False, header=False)
            output_files.append(str(gene_file))
            self.logger.info(f"Created MMG gene file: {gene_file} ({len(genes)} genes)")

        if mmg_to_comparisons:
            fasta_filter_fn = _get_mmg_fasta_filter()
            mmg_seq_dir = self._resolve_mmg_sequence_dir()
            rep_src = mmg_seq_dir / "mmg_representatives.fa"
            mem_src = mmg_seq_dir / "mmg_member_transcripts.fa"
            if rep_src.is_file():
                written_rep = fasta_filter_fn(
                    rep_src,
                    diffexp_dir / "Filtered_DEG_MMGs_representatives.fa",
                    mmg_to_comparisons,
                )
                if written_rep:
                    output_files.append(str(written_rep))
                    self.logger.info(f"Saved differentially expressed MMG representative FASTA to: {written_rep}")
            if mem_src.is_file():
                written_mem = fasta_filter_fn(
                    mem_src,
                    diffexp_dir / "Filtered_DEG_MMGs_members.fa",
                    mmg_to_comparisons,
                )
                if written_mem:
                    output_files.append(str(written_mem))
                    self.logger.info(f"Saved differentially expressed MMG member transcript FASTA to: {written_mem}")

        return output_files


__author__ = "Naveen Duhan"
