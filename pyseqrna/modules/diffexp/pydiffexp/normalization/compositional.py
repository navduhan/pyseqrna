#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Compositional library-scaling and gene-offset normalizers for pydiffexp.

Features:
    - TMMNormalizer: Precision-weighted double-trimmed mean of M-values compositional scaling.
    - TMMWSPNormalizer: TMM with singleton pairing for zero-inflated and sparse count matrices.
    - UpperQuartileNormalizer: Upper-quartile (75th-percentile) compositional library scaling.
    - TotalCountNormalizer: Pure sequencing-depth (library-size / CPM) scaling.
    - OffsetMatrixNormalizer: Direct normalization from user-supplied `(n_samples, n_genes)`
      transcript-length or GC-bias scale matrices.
    - Properly converts compositional `norm_factors` $f_i$ into canonical depth-inclusive
      `size_factors` $s_i = L_i f_i / \\text{geom\\_mean}(L f)$ so every normalizer works
      interchangeably across all dispersion and GLM testing paradigms.

Configuration:
    - Instantiated directly or via `create_normalizer('tmm' | 'tmmwsp' | 'upper_quartile' | 'total_count' | 'offset')`.

Dependencies:
    - numpy, scipy.

Classes / Functions / Exceptions:
    - TMMNormalizer: Trimmed mean of M-values normalizer.
    - TMMWSPNormalizer: Trimmed mean of M-values with singleton pairing normalizer.
    - UpperQuartileNormalizer: Upper-quartile library scaling normalizer.
    - TotalCountNormalizer: Total-count library scaling normalizer.
    - OffsetMatrixNormalizer: Gene-specific offset matrix normalizer.

References:
    - Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential
      expression analysis of RNA-seq data. Genome Biology, 11(3), R25.
    - Bullard, J. H., Purdom, E., Hansen, K. D., & Dudoit, S. (2010). Evaluation of statistical
      methods for normalization and differential expression in mRNA-Seq experiments.
      BMC Bioinformatics, 11, 94.
    - Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K. (2025). edgeR v4:
      powerful differential analysis of sequencing data with expanded functionality and
      improved support for small counts and larger datasets. Nucleic Acids Research, 53(2), gkaf018.

:Created: October 28, 2024
:Updated: August 3, 2026
:Author: Naveen Duhan
:Version: 0.2.0
"""

from __future__ import annotations

import numpy as np
from scipy.stats import rankdata

from ..dataset import DiffExpDataset
from ..exceptions import DataValidationError
from .base import BaseNormalizer, NormalizationResult, compute_ave_log_cpm

__author__ = "Naveen Duhan"


class TMMNormalizer(BaseNormalizer):
    """Trimmed Mean of M-values (TMM) compositional library scaling normalizer.

    Computes pairwise precision-weighted trimmed means of log2 fold-changes ($M$-values) and
    average log2 intensities ($A$-values) relative to an upper-quartile reference sample
    (Robinson & Oshlack, 2010), converting the resulting compositional multipliers into
    depth-inclusive canonical size factors and log offsets.

    Args:
        logratio_trim: Symmetric fraction trimmed from each tail of $M$-values (default 0.30).
        sum_trim: Symmetric fraction trimmed from each tail of $A$-values (default 0.05).
        do_weighting: Whether to weight $M$-values by inverse asymptotic binomial variance.
        acutoff: Minimum $A$-value threshold (default -1e10).
        ref_quantile: Quantile used to select the reference library (default 0.75).
    """

    method_name = "tmm"

    def __init__(
        self,
        logratio_trim: float = 0.30,
        sum_trim: float = 0.05,
        do_weighting: bool = True,
        acutoff: float = -1e10,
        ref_quantile: float = 0.75,
    ) -> None:
        """Initialize estimator configuration."""
        self.logratio_trim = float(logratio_trim)
        self.sum_trim = float(sum_trim)
        self.do_weighting = bool(do_weighting)
        self.acutoff = float(acutoff)
        self.ref_quantile = float(ref_quantile)

    def _select_reference_sample(self, counts: np.ndarray, lib_sizes: np.ndarray) -> int:
        """Select the sample whose scaled upper quartile is closest to the cohort mean."""
        q_vals = np.quantile(counts, self.ref_quantile, axis=1) / lib_sizes
        if float(np.median(q_vals)) < 1e-20:
            return int(np.argmax(np.sum(np.sqrt(counts), axis=1)))
        return int(np.argmin(np.abs(q_vals - np.mean(q_vals))))

    def _pair_tmm_factor(
        self,
        obs: np.ndarray,
        ref: np.ndarray,
        lib_obs: float,
        lib_ref: float,
    ) -> float:
        """Compute a single pairwise TMM compositional factor against the reference sample."""
        with np.errstate(divide="ignore", invalid="ignore"):
            log_r = np.log2((obs / lib_obs) / (ref / lib_ref))
            abs_e = 0.5 * (np.log2(obs / lib_obs) + np.log2(ref / lib_ref))
            asymp_var = (lib_obs - obs) / (lib_obs * obs) + (lib_ref - ref) / (lib_ref * ref)

        valid = np.isfinite(log_r) & np.isfinite(abs_e) & np.isfinite(asymp_var) & (abs_e > self.acutoff)
        log_r = log_r[valid]
        abs_e = abs_e[valid]
        asymp_var = asymp_var[valid]

        if log_r.size == 0 or float(np.max(np.abs(log_r))) < 1e-6:
            return 1.0

        n = log_r.size
        lo_l = int(np.floor(n * self.logratio_trim)) + 1
        hi_l = n + 1 - lo_l
        lo_s = int(np.floor(n * self.sum_trim)) + 1
        hi_s = n + 1 - lo_s

        r_m = rankdata(log_r, method="average")
        r_a = rankdata(abs_e, method="average")
        keep = (r_m >= lo_l) & (r_m <= hi_l) & (r_a >= lo_s) & (r_a <= hi_s)
        if not np.any(keep):
            return 1.0

        if self.do_weighting:
            w = 1.0 / asymp_var[keep]
            good_w = np.isfinite(w) & (w > 0)
            if np.any(good_w):
                f_log2 = float(np.sum(log_r[keep][good_w] * w[good_w]) / np.sum(w[good_w]))
            else:
                f_log2 = float(np.mean(log_r[keep]))
        else:
            f_log2 = float(np.mean(log_r[keep]))

        return float(2.0**f_log2) if np.isfinite(f_log2) else 1.0

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate TMM compositional factors and canonical size factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.
        """
        counts = dataset.counts
        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            raise DataValidationError("TMM normalization requires strictly positive sample library sizes")

        nz_genes = np.sum(counts > 0, axis=0) > 0
        if not np.any(nz_genes) or dataset.n_samples == 1:
            return self._build_from_norm_factors(dataset, np.ones(dataset.n_samples, dtype=np.float64))

        sub = counts[:, nz_genes]
        ref_idx = self._select_reference_sample(sub, libs)
        ref_vec = sub[ref_idx, :]
        ref_lib = float(libs[ref_idx])

        factors = np.ones(dataset.n_samples, dtype=np.float64)
        for i in range(dataset.n_samples):
            if i == ref_idx:
                continue
            factors[i] = self._pair_tmm_factor(sub[i, :], ref_vec, float(libs[i]), ref_lib)

        return self._build_from_norm_factors(dataset, factors)


class TMMWSPNormalizer(BaseNormalizer):
    """TMM with Singleton Pairing (TMMwsp) normalizer for high-zero / sparse count tables.

    Retains positive-positive gene pairs and additionally pairs rank-ordered positive singletons
    (`obs > 0, ref == 0` paired with `obs == 0, ref > 0`) so asymmetric zero dropout in sparse
    or pseudobulk RNA-seq does not bias compositional trimming (Robinson & Oshlack, 2010;
    Chen et al., 2025).

    Args:
        logratio_trim: Symmetric fraction trimmed from each tail of $M$-values (default 0.30).
        sum_trim: Symmetric fraction trimmed from each tail of $A$-values (default 0.05).
        do_weighting: Whether to weight $M$-values by inverse asymptotic variance.
    """

    method_name = "tmmwsp"

    def __init__(
        self,
        logratio_trim: float = 0.30,
        sum_trim: float = 0.05,
        do_weighting: bool = True,
    ) -> None:
        """Initialize estimator configuration."""
        self.logratio_trim = float(logratio_trim)
        self.sum_trim = float(sum_trim)
        self.do_weighting = bool(do_weighting)

    def _pair_tmmwsp_factor(
        self,
        obs: np.ndarray,
        ref: np.ndarray,
        lib_obs: float,
        lib_ref: float,
    ) -> float:
        """Compute pairwise TMMwsp factor combining positive pairs and rank-matched singletons."""
        both_pos = (obs > 0) & (ref > 0)
        obs_only = np.sort(obs[(obs > 0) & (ref == 0)])[::-1]
        ref_only = np.sort(ref[(obs == 0) & (ref > 0)])[::-1]
        n_sing = min(obs_only.size, ref_only.size)

        if n_sing > 0:
            obs_comb = np.concatenate([obs[both_pos], obs_only[:n_sing]])
            ref_comb = np.concatenate([ref[both_pos], ref_only[:n_sing]])
        else:
            obs_comb = obs[both_pos]
            ref_comb = ref[both_pos]

        if obs_comb.size == 0:
            return 1.0

        p_obs = obs_comb / lib_obs
        p_ref = ref_comb / lib_ref
        log_r = np.log2(p_obs / p_ref)
        abs_e = 0.5 * np.log2(p_obs * p_ref)
        asymp_var = (1.0 - p_obs) / obs_comb + (1.0 - p_ref) / ref_comb

        if float(np.max(np.abs(log_r))) < 1e-6:
            return 1.0

        n = log_r.size
        lo_l = int(np.floor(n * self.logratio_trim)) + 1
        hi_l = n + 1 - lo_l
        lo_s = int(np.floor(n * self.sum_trim)) + 1
        hi_s = n + 1 - lo_s

        r_m = rankdata(log_r, method="average")
        r_a = rankdata(abs_e, method="average")
        keep = (r_m >= lo_l) & (r_m <= hi_l) & (r_a >= lo_s) & (r_a <= hi_s)
        if not np.any(keep):
            return 1.0

        if self.do_weighting:
            w = 1.0 / asymp_var[keep]
            good_w = np.isfinite(w) & (w > 0)
            if np.any(good_w):
                f_log2 = float(np.sum(log_r[keep][good_w] * w[good_w]) / np.sum(w[good_w]))
            else:
                f_log2 = float(np.mean(log_r[keep]))
        else:
            f_log2 = float(np.mean(log_r[keep]))

        return float(2.0**f_log2) if np.isfinite(f_log2) else 1.0

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate TMMwsp factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.
        """
        counts = dataset.counts
        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            raise DataValidationError("TMMwsp normalization requires positive sample library sizes")
        if dataset.n_samples == 1 or not np.any(counts > 0):
            return self._build_from_norm_factors(dataset, np.ones(dataset.n_samples, dtype=np.float64))

        ref_idx = int(np.argmax(np.sum(np.sqrt(counts), axis=1)))
        ref_vec = counts[ref_idx, :]
        ref_lib = float(libs[ref_idx])

        factors = np.ones(dataset.n_samples, dtype=np.float64)
        for i in range(dataset.n_samples):
            if i == ref_idx:
                continue
            factors[i] = self._pair_tmmwsp_factor(counts[i, :], ref_vec, float(libs[i]), ref_lib)

        return self._build_from_norm_factors(dataset, factors)


class UpperQuartileNormalizer(BaseNormalizer):
    """Upper-Quartile (75th-percentile) compositional scaling normalizer (Bullard et al., 2010).

    Computes the `quantile` (default 0.75) of raw counts across genes expressed in at least one
    sample, divides by sample library size to obtain compositional factors, and converts to
    depth-inclusive canonical size factors.

    Args:
        quantile: Sample count quantile in (0, 1) used for scaling (default 0.75).
    """

    method_name = "upper_quartile"

    def __init__(self, quantile: float = 0.75) -> None:
        """Initialize estimator configuration."""
        if not (0.0 < quantile < 1.0):
            raise DataValidationError("quantile must lie strictly between 0 and 1")
        self.quantile = float(quantile)

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate Upper-Quartile normalization factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.
        """
        counts = dataset.counts
        libs = dataset.library_sizes.astype(np.float64)
        if np.any(libs <= 0):
            raise DataValidationError("Upper-quartile normalization requires positive sample library sizes")

        nz = np.sum(counts > 0, axis=0) > 0
        if not np.any(nz):
            return self._build_from_norm_factors(dataset, np.ones(dataset.n_samples, dtype=np.float64))

        sub = counts[:, nz]
        q_vals = np.quantile(sub, self.quantile, axis=1)
        for i in range(dataset.n_samples):
            if q_vals[i] <= 0:
                pos_c = sub[i, sub[i, :] > 0]
                if pos_c.size > 0:
                    q_vals[i] = float(np.quantile(pos_c, self.quantile))
                else:
                    raise DataValidationError(
                        f"Sample '{dataset.sample_names[i]}' has zero positive counts in upper_quartile"
                    )

        raw_nf = q_vals / libs
        return self._build_from_norm_factors(dataset, raw_nf)


class TotalCountNormalizer(BaseNormalizer):
    """Total library-size (CPM-equivalent) scaling normalizer (Bullard et al., 2010).

    Sets all compositional `norm_factors` to 1.0 and scales purely by sample sequencing depth
    $s_i = L_i / \\text{geom\\_mean}(L)$.
    """

    method_name = "total_count"

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Estimate pure library-depth size factors on `dataset`.

        Args:
            dataset: Validated DiffExpDataset instance.

        Returns:
            Populated NormalizationResult.
        """
        return self._build_from_norm_factors(dataset, np.ones(dataset.n_samples, dtype=np.float64))


class OffsetMatrixNormalizer(BaseNormalizer):
    """Gene- and sample-specific scale/offset matrix normalizer.

    Uses `dataset.offsets` directly (or an explicit `scale_matrix` passed at construction) as
    the positive scale matrix $S_{ij}$ (e.g., from isoform length/GC-bias importers;
    McCarthy et al., 2012; Love et al., 2014).

    Args:
        scale_matrix: Optional explicit positive `(n_samples, n_genes)` matrix overriding `dataset.offsets`.
    """

    method_name = "offset"

    def __init__(self, scale_matrix: np.ndarray | None = None) -> None:
        """Initialize estimator configuration."""
        self.scale_matrix = scale_matrix

    def fit(self, dataset: DiffExpDataset) -> NormalizationResult:
        """Construct a NormalizationResult directly from gene-specific positive offsets.

        Args:
            dataset: Validated DiffExpDataset with `.offsets` or constructor `scale_matrix`.

        Returns:
            Populated NormalizationResult.
        """
        raw_mat = self.scale_matrix if self.scale_matrix is not None else dataset.offsets
        if raw_mat is None:
            raise DataValidationError(
                "OffsetMatrixNormalizer requires dataset.offsets to be set or scale_matrix provided"
            )
        mat = np.asarray(raw_mat, dtype=np.float64)
        if mat.shape != dataset.shape or not np.all(np.isfinite(mat)) or np.any(mat <= 0):
            raise DataValidationError(f"Offset scale_matrix must be strictly positive with shape {dataset.shape}")

        overall_geom = float(np.exp(np.mean(np.log(mat))))
        scale_mat = mat / overall_geom
        sample_sf = np.exp(np.mean(np.log(scale_mat), axis=1))
        sample_sf = sample_sf / float(np.exp(np.mean(np.log(sample_sf))))

        libs = dataset.library_sizes.astype(np.float64)
        safe_libs = np.where(libs > 0, libs, 1.0)
        geom_lib = float(np.exp(np.mean(np.log(safe_libs))))
        eff_libs = sample_sf * geom_lib
        nf = eff_libs / safe_libs
        nf = nf / float(np.exp(np.mean(np.log(nf))))
        eff_libs = safe_libs * nf

        norm_counts = dataset.counts / scale_mat
        return NormalizationResult(
            method=self.method_name,
            size_factors=sample_sf,
            norm_factors=nf,
            library_sizes=libs,
            effective_library_sizes=eff_libs,
            scale_matrix=scale_mat,
            log_offsets=np.log(scale_mat),
            normalized_counts=norm_counts,
            base_mean=np.mean(norm_counts, axis=0),
            ave_log_cpm=compute_ave_log_cpm(dataset.counts, eff_libs, prior_count=2.0, dispersion=0.05),
        )
