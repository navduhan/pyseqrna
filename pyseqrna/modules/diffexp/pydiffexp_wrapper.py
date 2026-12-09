#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PyDiffExp Pipeline Adapter Module

This module implements ``PyDiffExpWrapper`` (implementing ``BaseDiffExp``) to run
the built-in pure-Python ``pydiffexp`` statistical engine directly in memory within
the PySeqRNA pipeline.

Features:
    - Direct in-memory execution via ``DiffExpDataset`` and ``DiffExpModel`` (no temp files)
    - Interchangeable sample normalizations (``median_ratio``, ``poscounts``, ``iterative``,
      ``tmm``, ``tmmwsp``, ``upper_quartile``, ``total_count``)
    - Interchangeable dispersion estimators (``map``, ``tagwise``, ``trended``, ``common``,
      ``ql``, ``fixed_bcv``) with automatic no-replicate ``fixed_bcv`` fallback
    - Interchangeable GLM tests (``wald``, ``lrt``, ``qlf``, ``treat``)
    - Empirical Bayes fold-change shrinkage (``cauchy``, ``normal``, or ``none``)
    - Optional ``subset=True`` per-comparison two-group fitting or full-cohort joint GLM fitting
    - Automatic export of reproducible ``methods_citation.txt`` and ``methods_citations.bib``

Configuration:
    Configured via constructor arguments forwarded by ``create_diffexp_analyzer`` and
    ``DifferentialExpressionRunner``.

Dependencies:
    - numpy
    - pandas
    - pyseqrna.modules.diffexp.pydiffexp (DiffExpDataset, DiffExpModel)
    - pyseqrna.modules.diffexp.base (BaseDiffExp, DifferentialExpressionError)

Classes / Functions / Exceptions:
    - PyDiffExpWrapper: In-memory BaseDiffExp adapter around the built-in PyDiffExp engine.

:Created: April 8, 2026
:Updated: November 21, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from pathlib import Path
from typing import Any, Dict, List, Optional

import numpy as np
import pandas as pd

from .base import BaseDiffExp, DifferentialExpressionError
from .pydiffexp import DiffExpDataset, DiffExpModel, build_design_matrix


class PyDiffExpWrapper(BaseDiffExp):
    """In-memory ``BaseDiffExp`` adapter integrating the built-in ``pydiffexp`` engine."""

    def __init__(
        self,
        count_matrix_file: Any,
        sample_info_file: Any,
        comparisons: List[str],
        out_dir: str = ".",
        gene_column: str = "Gene",
        design_formula: str = "~ condition",
        fdr_threshold: float = 0.05,
        log2fc_threshold: float = 1.0,
        species: Optional[str] = None,
        organism_type: str = "plants",
        add_gene_names: bool = True,
        subset: bool = False,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[Any] = None,
        **kwargs: Any,
    ) -> None:
        """Initialize ``PyDiffExpWrapper`` with interchangeable statistical components."""
        if (
            isinstance(count_matrix_file, pd.DataFrame)
            and gene_column not in count_matrix_file.columns
            and (count_matrix_file.index.name is not None or not isinstance(count_matrix_file.index, pd.RangeIndex))
        ):
            count_matrix_file = count_matrix_file.reset_index()
            count_matrix_file.columns = [gene_column] + list(count_matrix_file.columns[1:])

        super().__init__(
            count_matrix_file=count_matrix_file,
            sample_info_file=sample_info_file,
            comparisons=comparisons,
            out_dir=out_dir,
            gene_column=gene_column,
            design_formula=design_formula,
            fdr_threshold=fdr_threshold,
            log2fc_threshold=log2fc_threshold,
            species=species,
            organism_type=organism_type,
            add_gene_names=add_gene_names,
            subset=subset,
            dryrun=dryrun,
            logger=logger,
            dry_run_manager=dry_run_manager,
            **kwargs,
        )

        self.diffexp_preset: Optional[str] = kwargs.get("diffexp_preset", kwargs.get("preset"))
        self.diffexp_normalization: str = str(
            kwargs.get("diffexp_normalization", kwargs.get("normalization", "median_ratio"))
        ).lower()
        self.diffexp_abundance: str = str(kwargs.get("diffexp_abundance", kwargs.get("abundance", "base_mean"))).lower()
        self.diffexp_dispersion: str = str(kwargs.get("diffexp_dispersion", kwargs.get("dispersion", "map"))).lower()
        self.diffexp_test: str = str(kwargs.get("diffexp_test", kwargs.get("test", "wald"))).lower()

        raw_shrink = kwargs.get("diffexp_shrinkage", kwargs.get("lfc_shrink", "none"))
        self.diffexp_shrinkage: Optional[str] = (
            None if raw_shrink is None or str(raw_shrink).strip().lower() in {"", "none", "false"} else str(raw_shrink).lower()
        )
        self.diffexp_filter_by_expr: Optional[bool] = kwargs.get("diffexp_filter_by_expr", kwargs.get("filter_expr"))
        self.diffexp_independent_filtering: Optional[bool] = kwargs.get(
            "diffexp_independent_filtering", kwargs.get("independent_filtering")
        )
        self.diffexp_lfc_threshold: Optional[float] = kwargs.get("diffexp_lfc_threshold", kwargs.get("lfc_threshold"))
        self.diffexp_bcv: float = float(kwargs.get("diffexp_bcv", kwargs.get("bcv", 0.4)))
        self.tool_name = "pydiffexp"

        self.logger.info(
            "PyDiffExp initialized (normalization=%s, abundance=%s, dispersion=%s, test=%s, shrinkage=%s, subset=%s)",
            self.diffexp_normalization,
            self.diffexp_abundance,
            self.diffexp_dispersion,
            self.diffexp_test,
            self.diffexp_shrinkage or "none",
            self.subset,
        )

    @staticmethod
    def _resolve_sample_column(sample_df: pd.DataFrame) -> Optional[str]:
        """Detect sample identifier column in ``sample_df`` if present."""
        for col in ("sample", "Sample", "sample_id", "SampleID"):
            if col in sample_df.columns:
                return col
        return None

    def _build_and_fit_model(self, counts_df: pd.DataFrame, samples_df: pd.DataFrame) -> DiffExpModel:
        """Construct and fit a ``DiffExpModel`` in memory, auto-handling unreplicated cohorts."""
        sample_col = self._resolve_sample_column(samples_df)
        ds = DiffExpDataset(
            counts=counts_df,
            sample_metadata=samples_df,
            gene_column=self.gene_column,
            sample_column=sample_col,
        )

        # Detect unreplicated experimental design via design residual degrees of freedom
        eff_disp = self.diffexp_dispersion
        eff_test = self.diffexp_test
        design_spec = build_design_matrix(ds.sample_metadata, formula=self.design_formula)
        if design_spec.df_residual < 1 and eff_disp != "fixed_bcv":
            self.logger.warning(
                "No biological replicate residual degrees of freedom (%d samples, %d design parameters); "
                "switching dispersion from '%s' to 'fixed_bcv' (bcv=%.2f).",
                ds.n_samples,
                design_spec.n_params,
                eff_disp,
                self.diffexp_bcv,
            )
            eff_disp = "fixed_bcv"
            if eff_test == "qlf":
                eff_test = "lrt"

        # Choose sensible base preset matching test/dispersion defaults unless user passed explicit preset
        if self.diffexp_preset:
            base_preset = self.diffexp_preset
        elif eff_test == "qlf" or eff_disp == "ql":
            base_preset = "tmm_ql_ftest"
        elif eff_disp in {"tagwise", "trended", "common"} and eff_test == "lrt":
            base_preset = "tmm_tagwise_lrt"
        else:
            base_preset = "median_map_wald"

        test_kwargs: Dict[str, Any] = {}
        if eff_test == "treat":
            test_kwargs["lfc_threshold"] = (
                float(self.diffexp_lfc_threshold) if self.diffexp_lfc_threshold is not None else float(self.log2fc_threshold)
            )

        disp_kwargs: Dict[str, Any] = {}
        if eff_disp == "fixed_bcv":
            disp_kwargs["bcv"] = float(self.diffexp_bcv)

        filter_expr_flag = bool(self.diffexp_filter_by_expr) if self.diffexp_filter_by_expr is not None else False
        indep_filt_flag = (
            bool(self.diffexp_independent_filtering)
            if self.diffexp_independent_filtering is not None
            else (eff_disp == "map" and eff_test == "wald")
        )

        model = DiffExpModel(
            dataset=ds,
            design=self.design_formula,
            preset=base_preset,
            normalization=self.diffexp_normalization,
            abundance=self.diffexp_abundance,
            dispersion=eff_disp,
            test=eff_test,
            lfc_shrink=self.diffexp_shrinkage,
            independent_filtering=indep_filt_flag,
            filter_expr=filter_expr_flag,
            keep_filtered_genes_as_na=True,
            alpha=float(self.fdr_threshold),
            dispersion_kwargs=disp_kwargs,
            test_kwargs=test_kwargs,
        )
        return model.fit()

    def _format_contrast_df(self, model: DiffExpModel, comparison: str) -> pd.DataFrame:
        """Extract one contrast DataFrame with full PySeqRNA column and annotation compatibility."""
        res = model.results(contrast=comparison)
        df = res.to_dataframe(use_shrunk_lfc=True, legacy_columns=True)
        if "AveLogCPM" in df.columns and "logCPM" not in df.columns:
            df = df.rename(columns={"AveLogCPM": "logCPM"})
        if self.gene_column != "Gene" and "Gene" in df.columns:
            df = df.rename(columns={"Gene": self.gene_column})
        if self.diffexp_abundance == "ave_log_cpm" and "logCPM" in df.columns and "baseMean" in df.columns:
            cols = list(df.columns)
            bm_idx = cols.index("baseMean")
            lc_idx = cols.index("logCPM")
            if lc_idx > bm_idx:
                cols.pop(lc_idx)
                cols.insert(bm_idx, "logCPM")
                df = df.loc[:, cols]
        if res.shrunk_log2_fc is not None:
            df["unshrunk_logFC"] = res.log2_fc
        if res.s_value is not None:
            df["svalue"] = res.s_value
        return df

    def analyze_differential_expression(
        self,
        count_df: Optional[pd.DataFrame] = None,
        sample_df: Optional[pd.DataFrame] = None,
    ) -> Dict[str, pd.DataFrame]:
        """Run in-memory ``pydiffexp`` differential expression across all requested comparisons."""
        try:
            if count_df is not None:
                self.count_data = count_df
            if sample_df is not None:
                self.sample_data = sample_df

            if self.count_data is None or self.sample_data is None:
                raise DifferentialExpressionError("Count matrix and sample metadata must be loaded")

            self._validate_inputs()
            active_counts = self.count_data
            active_samples = self.sample_data

            processed_results: Dict[str, pd.DataFrame] = {}
            citation_model: Optional[DiffExpModel] = None

            if self.subset:
                sample_col = self._resolve_sample_column(active_samples)
                valid_conditions = active_samples["condition"].astype(str).unique().tolist()
                for comparison in self.comparisons:
                    self.logger.info("Fitting subset PyDiffExp model for comparison: %s", comparison)
                    try:
                        c1, c2 = self.parse_comparison_groups(comparison, valid_conditions)
                        cond_mask = active_samples["condition"].astype(str).isin([c1, c2])
                        sub_samples = pd.DataFrame(active_samples.loc[cond_mask]).copy()
                        present_conds = set(sub_samples["condition"].astype(str))
                        if c1 not in present_conds or c2 not in present_conds:
                            raise DifferentialExpressionError(
                                f"Both conditions ('{c1}', '{c2}') must be present in sample metadata"
                            )
                        if sample_col:
                            keep_sids = sub_samples[sample_col].astype(str).tolist()
                        else:
                            keep_sids = [str(idx) for idx in sub_samples.index]
                        sub_counts = pd.DataFrame(active_counts.loc[:, [self.gene_column] + keep_sids]).copy()

                        sub_model = self._build_and_fit_model(sub_counts, sub_samples)
                        citation_model = citation_model or sub_model
                        processed_results[comparison] = self._format_contrast_df(sub_model, comparison)
                    except Exception as exc:
                        self.logger.warning("Failed subset comparison '%s': %s", comparison, exc)
                        processed_results[comparison] = self._empty_comparison_df()
            else:
                joint_model = self._build_and_fit_model(active_counts, active_samples)
                citation_model = joint_model
                for comparison in self.comparisons:
                    self.logger.info("Extracting PyDiffExp contrast: %s", comparison)
                    try:
                        processed_results[comparison] = self._format_contrast_df(joint_model, comparison)
                    except Exception as exc:
                        self.logger.warning("Failed to extract comparison '%s': %s", comparison, exc)
                        processed_results[comparison] = self._empty_comparison_df()

            if citation_model is not None and not self.dryrun:
                try:
                    Path(self.out_dir).mkdir(parents=True, exist_ok=True)
                    (Path(self.out_dir) / "methods_citation.txt").write_text(
                        citation_model.methods_text() + "\n",
                        encoding="utf-8",
                    )
                    (Path(self.out_dir) / "methods_citations.bib").write_text(
                        citation_model.bibtex() + "\n",
                        encoding="utf-8",
                    )
                except Exception as exc:
                    self.logger.debug("Could not write PyDiffExp citation files: %s", exc)

            if processed_results:
                metric_candidates = [
                    "baseMean",
                    "logCPM",
                    "logFC",
                    "unshrunk_logFC",
                    "lfcSE",
                    "stat",
                    "pvalue",
                    "FDR",
                    "svalue",
                ]
                comp_keys = [k for k in processed_results if k != "combined_results"]
                first_comp = comp_keys[0]
                base_genes_df = pd.DataFrame(
                    {self.gene_column: processed_results[first_comp][self.gene_column].astype(str).to_numpy()}
                )
                if self.add_gene_names and self.gene_annotator is not None:
                    base_genes_df = self.add_gene_annotations(base_genes_df)

                meta_cols = [c for c in base_genes_df.columns if c != self.gene_column]
                if meta_cols:
                    for c_key in comp_keys:
                        c_df = processed_results[c_key].copy()
                        for pos, mcol in enumerate(meta_cols, start=1):
                            if mcol not in c_df.columns:
                                c_df.insert(pos, mcol, base_genes_df[mcol].to_numpy())
                        processed_results[c_key] = c_df

                blocks: List[pd.DataFrame] = [base_genes_df.reset_index(drop=True)]
                for comparison in comp_keys:
                    comp_cols = [c for c in metric_candidates if c in processed_results[comparison].columns]
                    comp_df = pd.DataFrame(processed_results[comparison].loc[:, comp_cols]).copy().reset_index(drop=True)
                    comp_df.columns = [f"{col}({comparison})" for col in comp_cols]
                    blocks.append(comp_df)

                combined_results = pd.concat(blocks, axis=1)
                processed_results["combined_results"] = combined_results
            else:
                empty_combined = pd.DataFrame({self.gene_column: active_counts[self.gene_column].astype(str).to_numpy()})
                if self.add_gene_names and self.gene_annotator is not None:
                    empty_combined = self.add_gene_annotations(empty_combined)
                processed_results["combined_results"] = empty_combined

            self.logger.info("PyDiffExp analysis completed for %d comparison(s)", len(self.comparisons))
            return processed_results

        except Exception as exc:
            self.logger.error("PyDiffExp differential expression analysis failed: %s", exc)
            raise

    def _empty_comparison_df(self) -> pd.DataFrame:
        """Return an all-NaN fallback DataFrame matching the input gene index."""
        gene_vals = (
            self.count_data[self.gene_column].astype(str).to_numpy()
            if self.count_data is not None
            else np.array([], dtype=str)
        )
        return pd.DataFrame(
            {
                self.gene_column: gene_vals,
                "baseMean": np.nan,
                "logCPM": np.nan,
                "logFC": np.nan,
                "lfcSE": np.nan,
                "stat": np.nan,
                "pvalue": np.nan,
                "FDR": np.nan,
            }
        )

    def save_results(self, results: Dict[str, pd.DataFrame], output_file: Optional[str] = None) -> str:
        """Save differential expression result tables to a multi-sheet Excel workbook."""
        filename = output_file or f"pydiffexp_results_{self.species or 'analysis'}.xlsx"
        if not filename.lower().endswith((".xlsx", ".xls")):
            filename = f"{filename}.xlsx"
        return self.save_excel_with_sheets(results, filename)


__author__ = "Naveen Duhan"
