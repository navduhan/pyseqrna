#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Median Ratio Normalizer Module

This module implements DESeq-style Median Ratio normalization for RNA-seq read counts.
It works by computing geometric means for each gene across samples, calculating ratios of
counts to these geometric means, and using the median of these ratios per sample as size
factors to scale the raw counts to account for sequencing depth and library composition.

Features:
    - DESeq-style Median Ratio normalization method implementation
    - Calculation of gene-specific geometric means across all samples
    - Automatic derivation of sample size factors based on median ratios
    - Filters out genes with zero counts across all samples during size factor calculation
    - Generation of log-transformed boxplot comparisons (raw vs normalized counts)

Configuration:
    Configured via parameters passed to the constructor (such as count_matrix_file,
    ref_sample, out_dir, gene_column, dryrun).

Dependencies:
    - pandas
    - pyseqrna.modules.normalization.base (BaseNormalizer, NormalizationError)

Classes / Functions / Exceptions:
    - MedianRatioNormalizer: Concrete class providing Median Ratio normalization functionality.

:Created: May 20, 2021
:Updated: February 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import Any, Optional

import numpy as np
import pandas as pd
from .base import BaseNormalizer, NormalizationError


class MedianRatioNormalizer(BaseNormalizer):
    """Median ratio normalizer implementation."""

    def __init__(self, *args: Any, ref_sample: Optional[str] = None, **kwargs: Any) -> None:
        """
        Initialize MedianRatio normalizer.

        Args:
            *args: Positional arguments passed to BaseNormalizer
            ref_sample: Reference sample for normalization
            **kwargs: Keyword arguments passed to BaseNormalizer
        """
        super().__init__(*args, **kwargs)
        self.ref_sample = ref_sample
        self.size_factors: Optional[pd.Series] = None
        self.logger.info("Median ratio normalizer initialized")

    def normalize(
        self,
        plot: bool = True,
        save_results: bool = True,
        count_df: Optional[pd.DataFrame] = None,
        gene_lengths: Optional[pd.DataFrame] = None,
    ) -> pd.DataFrame:
        """Perform median ratio normalization."""
        try:
            self.logger.info("Starting median ratio normalization")

            # Record this operation for the execution report
            self._record_internal_operation("normalization_started", "Starting median ratio normalization")

            gene_names, count_df_indexed, counts = self._prepare_counts_matrix(count_df, check_zero_library=True)

            # Record calculation start
            self._record_internal_operation(
                "calculation_started",
                f"Calculating median ratio normalization for {len(count_df_indexed)} genes across {len(count_df_indexed.columns)} samples",
            )

            active_mask = np.any(counts > 0, axis=1)
            if not np.any(active_mask):
                raise NormalizationError("All genes have zero counts across all samples")

            # Primary geometric-mean pseudo-reference over strictly positive genes across all samples
            pos_all_mask = np.all(counts > 0, axis=1)
            if np.any(pos_all_mask):
                pos_counts = counts[pos_all_mask]
                log_geom_means = np.mean(np.log(pos_counts), axis=1)
                ratios = np.exp(np.log(pos_counts) - log_geom_means[:, np.newaxis])
                factors = np.median(ratios, axis=0)
            else:
                # Sparse fallback: geometric mean over positive entries per gene ("poscounts")
                active_counts = counts[active_mask]
                with np.errstate(divide="ignore"):
                    log_vals = np.where(active_counts > 0, np.log(np.maximum(active_counts, 1e-300)), np.nan)
                geom_means = np.exp(np.nanmean(log_vals, axis=1))
                factors = np.zeros(counts.shape[1], dtype=float)
                for col_idx in range(counts.shape[1]):
                    valid = (active_counts[:, col_idx] > 0) & np.isfinite(geom_means) & (geom_means > 0)
                    if np.any(valid):
                        factors[col_idx] = float(np.median(active_counts[valid, col_idx] / geom_means[valid]))

            if self.ref_sample is not None:
                sample_cols = [str(col) for col in count_df_indexed.columns]
                if self.ref_sample not in sample_cols:
                    raise NormalizationError(
                        f"Reference sample '{self.ref_sample}' not found in count matrix columns"
                    )
                ref_idx = sample_cols.index(self.ref_sample)
                if factors[ref_idx] <= 0 or not np.isfinite(factors[ref_idx]):
                    raise NormalizationError(
                        f"Reference sample '{self.ref_sample}' yielded non-positive size factor"
                    )
                factors = factors / factors[ref_idx]

            if np.any(~np.isfinite(factors)) or np.any(factors <= 0):
                bad_samples = [
                    str(col)
                    for col, fac in zip(count_df_indexed.columns, factors)
                    if not np.isfinite(fac) or fac <= 0
                ]
                raise NormalizationError(
                    f"Could not estimate positive finite size factors for samples: {bad_samples}"
                )

            self.size_factors = pd.Series(factors, index=count_df_indexed.columns, name="Size_Factor")
            normalized_arr = counts / factors[np.newaxis, :]
            normalized_df = pd.DataFrame(
                normalized_arr,
                index=count_df_indexed.index,
                columns=count_df_indexed.columns,
            )
            normalized_df.insert(0, self.gene_column, gene_names.to_numpy())

            self.normalized_data = normalized_arr

            # Record calculation completion
            mean_counts_per_sample = float(normalized_arr.mean(axis=0).mean())
            self._record_internal_operation(
                "calculation_completed",
                f"Median ratio normalization completed. Mean normalized counts per sample: {mean_counts_per_sample:.2f}",
            )

            if plot:
                sample_names = [str(col) for col in count_df_indexed.columns]
                fig, _ax = self.create_boxplot(
                    counts,
                    normalized_arr,
                    sample_names,
                    save_plot=True,
                )
                if fig is not None:
                    self._record_internal_operation(
                        "plot_created",
                        "Median ratio comparison boxplot created and saved",
                    )

            if save_results:
                output_file = self.save_results(normalized_df)
                self._record_internal_operation(
                    "results_saved",
                    f"Median ratio normalized counts saved to: {output_file}",
                )

            # Record overall completion
            self._record_internal_operation(
                "normalization_completed",
                f"Median ratio normalization completed: {len(count_df_indexed)} genes, {len(count_df_indexed.columns)} samples, mean counts: {mean_counts_per_sample:.2f}",
            )

            self.logger.info(f"Median ratio normalization completed: {len(count_df_indexed)} genes")
            return normalized_df

        except Exception as e:
            raise NormalizationError(f"Median ratio normalization failed: {str(e)}")


__author__ = "Naveen Duhan"
