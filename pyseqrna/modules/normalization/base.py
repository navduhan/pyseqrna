#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Base Normalizer Module

This module provides the abstract base class and custom exception for all count normalization
methods in the pySeqRNA pipeline. It handles loading count matrices, extracting gene lengths
from GFF/GTF annotation files, creating comparison boxplots, calculating summary statistics,
and writing output logs/results.

Features:
    - Abstract base class (BaseNormalizer) defining the template for count normalization
    - Auto-detection of GFF/GTF/GFF3 formats and robust attribute parsing to extract gene lengths
    - Support for loading count matrices from CSV, TSV, TXT, and Excel formats
    - Built-in comparison plotting (boxplots of log-transformed counts comparing raw and normalized states)
    - Structured logging and execution status tracking (compatible with dry-run modes)

Configuration:
    Configured via parameters passed to the constructor (such as count_matrix_file,
    annotation_file, out_dir, gene_column, dryrun).

Dependencies:
    - pandas
    - numpy
    - matplotlib
    - pyseqrna.utils (FileManager, LogManager, ResourceManager)

Classes / Functions / Exceptions:
    - NormalizationError: Custom exception for normalization-related errors.
    - BaseNormalizer: Abstract base class for all count normalization methods.

:Created: May 20, 2021
:Updated: February 18, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import os
import re
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from matplotlib.patches import Rectangle
import numpy as np
import pandas as pd

from ...utils.file_manager import FileManager
from ...utils.log_manager import LogManager
from ...utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style
from ...utils.resource_manager import ResourceManager
from ..quantification.pyfeatcount.annotation import (
    clean_gene_id_str,
    merge_exons_1based,
    parse_annotation_features,
)


class NormalizationError(Exception):
    """Custom exception for normalization errors."""

    pass


class BaseNormalizer(ABC):
    """
    Abstract base class for all count normalization methods.

    This class provides the common interface and shared functionality
    for count normalization methods like CPM, RPKM, TPM, etc.

    Attributes:
        normalizer_name (str): Name of the normalization method
        logger: Logger instance for tracking progress
        file_manager: FileManager instance for file operations
        resource_manager: ResourceManager instance for resource management
    """

    def __init__(
        self,
        count_matrix_file: Union[str, pd.DataFrame],
        annotation_file: Optional[str] = None,
        out_dir: str = ".",
        gene_column: str = "Gene",
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager=None,
        **kwargs: Any,
    ):
        """
        Initialize the BaseNormalizer.

        Args:
            count_matrix_file: Path to count matrix file (Excel/CSV) or pre-loaded DataFrame
            annotation_file: Path to annotation file (GTF/GFF) - required for length-based methods
            out_dir: Output directory path
            gene_column: Name of gene column in count matrix
            dryrun: Whether to perform a dry run
            logger: Logger instance
            **kwargs: Additional keyword arguments
        """
        # Initialize logger
        if logger is None:
            log_manager = LogManager()
            self.logger = log_manager.logger
        else:
            self.logger = logger

        # Extract class name and set normalizer name
        self.normalizer_name = self.__class__.__name__.replace("Normalizer", "").lower()
        self.logger.debug(f"Initializing {self.normalizer_name} normalizer")

        # Initialize utilities
        self.file_manager = FileManager(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)

        # Store basic attributes
        self.count_matrix_file = count_matrix_file
        self.annotation_file = annotation_file
        self.gene_lengths_file: Optional[str] = str(kwargs["gene_lengths_file"]) if kwargs.get("gene_lengths_file") else None
        self.gene_column = gene_column
        self.dryrun = dryrun

        # Store dry run manager
        self.dry_run_manager = dry_run_manager

        # Set up output directory
        self.out_dir = Path(out_dir)

        # Create output directory if it doesn't exist
        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)

        # Initialize data containers
        self.count_data: Optional[pd.DataFrame] = None
        preloaded_lengths = kwargs.get("gene_lengths")
        self.gene_lengths: Optional[pd.DataFrame] = (
            preloaded_lengths.copy() if isinstance(preloaded_lengths, pd.DataFrame) else None
        )
        self.normalized_data: Optional[np.ndarray] = None
        self.last_output_file: Optional[str] = None

        # Validate inputs
        self._validate_inputs()

        safe_normalizer_name = re.sub(r"[\r\n]", "", self.normalizer_name)
        self.logger.debug(f"{safe_normalizer_name} normalizer initialization complete")

    def _validate_inputs(self) -> None:
        """Validate input parameters."""
        if self.count_matrix_file is None:
            raise NormalizationError("Count matrix file path is required")

        if isinstance(self.count_matrix_file, pd.DataFrame):
            if self.count_matrix_file.empty:
                raise NormalizationError("Count matrix DataFrame is empty")
            if self.gene_column not in self.count_matrix_file.columns:
                raise NormalizationError(f"Gene column '{self.gene_column}' not found in count matrix")
        else:
            if not self.file_manager.verify_files_exist(self.count_matrix_file):
                raise NormalizationError(f"Count matrix file not found: {self.count_matrix_file}")

        # Check if annotation or precomputed gene lengths are required for this normalizer
        has_lengths_source = (
            bool(self.annotation_file)
            or bool(self.gene_lengths_file)
            or (self.gene_lengths is not None and not self.gene_lengths.empty)
        )
        if self._requires_gene_lengths() and not has_lengths_source:
            raise NormalizationError(f"{self.normalizer_name} normalization requires annotation file for gene lengths")

        if self.annotation_file and not self.file_manager.verify_files_exist(self.annotation_file):
            raise NormalizationError(f"Annotation file not found: {self.annotation_file}")

        if self.gene_lengths_file and not self.file_manager.verify_files_exist(self.gene_lengths_file):
            raise NormalizationError(f"Gene lengths file not found: {self.gene_lengths_file}")

    def _requires_gene_lengths(self) -> bool:
        """
        Check if this normalizer requires gene lengths.

        Returns:
            bool: True if gene lengths are required
        """
        # Length-based normalizers
        length_based_normalizers = ["rpkm", "tpm", "fpkm"]
        return self.normalizer_name in length_based_normalizers

    def _record_internal_operation(
        self,
        operation_type: str,
        details: str,
        method: Optional[str] = None,
    ) -> None:
        """
        Record internal operations for execution reporting.

        Since normalization methods don't execute external commands, we record
        their internal operations for the execution report.

        Args:
            operation_type: Type of operation (e.g., 'data_loading', 'normalization')
            details: Details about the operation
            method: Normalization method name if operation is method-specific
        """
        if hasattr(self, "dry_run_manager") and self.dry_run_manager:
            operation_record = {
                "operation": "normalization_internal",
                "operation_type": operation_type,
                "details": details,
                "stage": f"{self.normalizer_name}_normalization",
                "timestamp": self.dry_run_manager._get_timestamp(),
                "normalization_method": method or self.normalizer_name,
            }

            # Add to executed operations list
            self.dry_run_manager.executed_operations.append(operation_record)

    def load_count_matrix(self) -> pd.DataFrame:
        """
        Load count matrix from file.

        Returns:
            DataFrame containing the count matrix

        Raises:
            NormalizationError: If count matrix loading fails
        """
        try:
            if isinstance(self.count_matrix_file, pd.DataFrame):
                df = self.count_matrix_file.copy()
                self.logger.info(f"Using provided count matrix DataFrame with shape {df.shape}")
                self._record_internal_operation(
                    "data_loading",
                    f"Using provided count matrix DataFrame: {df.shape[0]} genes, {df.shape[1] - 1} samples",
                )
            else:
                self.logger.info(f"Loading count matrix from: {self.count_matrix_file}")

                # Record this operation for the execution report
                self._record_internal_operation(
                    "data_loading",
                    f"Loading count matrix from: {self.count_matrix_file}",
                )

                # Determine file format and load accordingly (handling optional .gz suffix)
                path_obj = Path(self.count_matrix_file)
                suffixes = [s.lower() for s in path_obj.suffixes]
                if suffixes and suffixes[-1] == ".gz":
                    suffixes = suffixes[:-1]
                file_ext = suffixes[-1] if suffixes else os.path.splitext(self.count_matrix_file)[1].lower()

                if file_ext in [".xlsx", ".xls"]:
                    df = pd.read_excel(self.count_matrix_file)
                elif file_ext == ".csv":
                    df = pd.read_csv(self.count_matrix_file)
                elif file_ext in [".txt", ".tsv"]:
                    df = pd.read_csv(self.count_matrix_file, sep="\t")
                else:
                    raise NormalizationError(f"Unsupported file format: {file_ext}")

            # Validate gene column exists
            if self.gene_column not in df.columns:
                raise NormalizationError(f"Gene column '{self.gene_column}' not found in count matrix")

            df = self._sanitize_count_dataframe(df)

            # Store original data
            self.count_data = df.copy()

            # Record completion
            self._record_internal_operation(
                "data_loaded",
                f"Loaded count matrix: {df.shape[0]} genes, {df.shape[1] - 1} samples",
            )

            self.logger.info(f"Loaded count matrix: {df.shape[0]} genes, {df.shape[1] - 1} samples")
            return df

        except Exception as e:
            raise NormalizationError(f"Failed to load count matrix: {str(e)}")

    def _sanitize_count_dataframe(self, df: pd.DataFrame) -> pd.DataFrame:
        """
        Validate and normalize a raw count matrix DataFrame.

        Strips common GFF3 ``gene:``/``gene-`` prefixes from the gene column, checks for
        empty or duplicate gene identifiers, and validates sample columns.
        """
        if df.empty:
            raise NormalizationError("Count matrix DataFrame is empty")
        if self.gene_column not in df.columns:
            raise NormalizationError(f"Gene column '{self.gene_column}' not found in count matrix")

        sample_cols = [col for col in df.columns if col != self.gene_column]
        if not sample_cols:
            raise NormalizationError("Count matrix contains no sample count columns")

        cleaned = df.copy()
        gene_series = cleaned[self.gene_column]
        if bool(gene_series.isna().any()):
            raise NormalizationError("Count matrix contains missing (NaN) gene identifiers")

        normalized_genes = pd.Series(
            [self._clean_gene_alias(str(val)) for val in gene_series.tolist()],
            index=cleaned.index,
            dtype=str,
        )
        if bool((normalized_genes == "").any()):
            raise NormalizationError("Count matrix contains empty gene identifiers")

        dup_mask = normalized_genes.duplicated()
        if bool(dup_mask.any()):
            dup_ids = pd.unique(normalized_genes[dup_mask])[:10].tolist()
            raise NormalizationError(
                f"Duplicate gene identifiers found in count matrix after cleaning 'gene:' prefixes: {dup_ids}"
            )

        cleaned[self.gene_column] = normalized_genes
        return cleaned

    def _prepare_counts_matrix(
        self,
        count_df: Optional[pd.DataFrame] = None,
        check_zero_library: bool = True,
    ) -> Tuple[pd.Series, pd.DataFrame, np.ndarray]:
        """
        Load or sanitize the count DataFrame and return ``(gene_names, indexed_df, counts_array)``.
        """
        if count_df is None:
            df = self.load_count_matrix()
        else:
            df = self._sanitize_count_dataframe(count_df)
            self.count_data = df.copy()

        gene_names = pd.Series(df[self.gene_column].astype(str), index=df.index)
        indexed_df = df.set_index(self.gene_column)
        try:
            counts = indexed_df.to_numpy(dtype=float)
        except (TypeError, ValueError) as exc:
            raise NormalizationError(f"Count matrix contains non-numeric values: {exc}") from exc

        if counts.ndim != 2 or counts.shape[0] == 0 or counts.shape[1] == 0:
            raise NormalizationError("Count matrix must have at least one gene and one sample")
        if not np.all(np.isfinite(counts)):
            raise NormalizationError("Count matrix contains NaN or infinite values")
        if np.any(counts < 0):
            raise NormalizationError(f"{self.normalizer_name.upper()} normalization requires non-negative counts")

        if check_zero_library:
            lib_sizes = counts.sum(axis=0)
            if np.any(lib_sizes <= 0):
                zero_samples = [str(col) for col, total in zip(indexed_df.columns, lib_sizes) if total <= 0]
                raise NormalizationError(f"Samples with zero total counts found: {zero_samples}")

        return gene_names, indexed_df, counts

    def _align_counts_and_lengths(
        self,
        count_df_indexed: pd.DataFrame,
        gene_lengths: Optional[pd.DataFrame] = None,
    ) -> Tuple[pd.Index, pd.DataFrame, np.ndarray, np.ndarray]:
        """
        Align indexed count matrix rows with positive finite gene lengths.

        Handles ``gene:``/``gene-`` prefix variations, warns on missing genes, rejects
        zero or negative gene lengths, and verifies post-intersection library sizes.
        """
        lengths_df = gene_lengths if gene_lengths is not None else self._extract_gene_lengths()
        if lengths_df is None or lengths_df.empty:
            raise NormalizationError("Gene lengths DataFrame is empty")

        work_lengths = lengths_df.copy()
        if "Length" not in work_lengths.columns:
            raise NormalizationError("Gene lengths DataFrame must contain a 'Length' column")

        if self.gene_column in work_lengths.columns and isinstance(work_lengths.index, pd.RangeIndex):
            work_lengths = work_lengths.set_index(self.gene_column)
        elif "Gene" in work_lengths.columns and isinstance(work_lengths.index, pd.RangeIndex):
            work_lengths = work_lengths.set_index("Gene")

        length_lookup: Dict[str, float] = {}
        ambiguous: set[str] = set()
        invalid_lengths: List[str] = []

        for raw_gid, raw_len in zip(work_lengths.index.tolist(), work_lengths["Length"].tolist()):
            try:
                len_val = float(raw_len)
            except (TypeError, ValueError):
                invalid_lengths.append(str(raw_gid))
                continue
            if not np.isfinite(len_val) or len_val <= 0:
                invalid_lengths.append(str(raw_gid))
                continue

            raw_key = str(raw_gid).strip()
            clean_key = self._clean_gene_alias(raw_key)
            for key in (raw_key, clean_key):
                if not key:
                    continue
                if key in length_lookup and length_lookup[key] != len_val:
                    ambiguous.add(key)
                else:
                    length_lookup[key] = len_val

        for key in ambiguous:
            length_lookup.pop(key, None)

        invalid_set = {self._clean_gene_alias(g) for g in invalid_lengths} | set(invalid_lengths)
        bad_requested = [str(g) for g in count_df_indexed.index if str(g) in invalid_set and str(g) not in length_lookup]
        if bad_requested:
            raise NormalizationError(f"Zero, negative, or non-finite gene lengths found for genes: {bad_requested[:10]}")

        matched_list = [str(g) for g in count_df_indexed.index if str(g) in length_lookup]
        if not matched_list:
            raise NormalizationError("No matching genes found between count matrix and annotation file")

        unmatched_count = len(count_df_indexed) - len(matched_list)
        if unmatched_count > 0:
            self.logger.warning(
                "%d of %d genes in count matrix were not found in annotation and were excluded",
                unmatched_count,
                len(count_df_indexed),
            )

        matched_index = pd.Index(matched_list, name=count_df_indexed.index.name)
        matched_counts_df = count_df_indexed.loc[matched_index]
        counts = matched_counts_df.to_numpy(dtype=float)
        lengths = np.array([length_lookup[g] for g in matched_list], dtype=float)

        lib_sizes = counts.sum(axis=0)
        if np.any(lib_sizes <= 0):
            zero_samples = [str(col) for col, total in zip(matched_counts_df.columns, lib_sizes) if total <= 0]
            raise NormalizationError(f"Samples with zero total counts across annotated genes found: {zero_samples}")

        return matched_index, matched_counts_df, counts, lengths

    def _extract_gene_lengths(self) -> pd.DataFrame:
        """
        Extract merged exon-union gene lengths from precomputed ``Gene_Lengths.tsv`` or GFF/GTF annotation.

        Covers all annotated gene biotypes (``gene``, ``ncRNA_gene``, ``pseudogene``,
        ``transposable_element_gene``, ``miRNA_gene``, ``rRNA_gene``, ``tRNA_gene``,
        ``snoRNA_gene``, ``snRNA_gene``) via full ``Parent`` hierarchy resolution, falling
        back to genomic span only for exon-less feature entries.

        Returns:
            DataFrame indexed by ``Gene`` with a positive ``Length`` column.

        Raises:
            NormalizationError: If gene length extraction fails.
        """
        try:
            if self.gene_lengths is not None and not self.gene_lengths.empty:
                return self.gene_lengths

            if self.gene_lengths_file:
                lengths_path = Path(self.gene_lengths_file)
                self.logger.info(f"Loading precomputed exon-union gene lengths from: {lengths_path}")
                self._record_internal_operation(
                    "annotation_parsing",
                    f"Loading precomputed exon-union gene lengths from: {lengths_path}",
                )
                sep = "," if lengths_path.suffix.lower() == ".csv" else "\t"
                lengths_raw = pd.read_csv(lengths_path, sep=sep)
                gene_col = (
                    self.gene_column
                    if self.gene_column in lengths_raw.columns
                    else ("Gene" if "Gene" in lengths_raw.columns else None)
                )
                if gene_col is None or "Length" not in lengths_raw.columns:
                    raise NormalizationError(f"Gene lengths file must contain 'Gene' and 'Length' columns: {lengths_path}")
                lengths_df = lengths_raw[[gene_col, "Length"]].copy()
                lengths_df[gene_col] = lengths_df[gene_col].astype(str).map(self._clean_gene_alias)
                lengths_df["Length"] = pd.to_numeric(lengths_df["Length"], errors="coerce")
                lengths_df = lengths_df.dropna(subset=["Length"])
                lengths_df = lengths_df[(lengths_df[gene_col] != "") & (lengths_df["Length"] > 0)].drop_duplicates(
                    subset=[gene_col], keep="first"
                )
                if lengths_df.empty:
                    raise NormalizationError(f"No valid positive gene lengths found in: {lengths_path}")
                gene_lengths = lengths_df.rename(columns={gene_col: "Gene"}).set_index("Gene")
                self.gene_lengths = gene_lengths
                self._record_internal_operation(
                    "annotation_parsed",
                    f"Loaded exon-union lengths for {len(gene_lengths)} genes",
                )
                self.logger.info(f"Loaded exon-union lengths for {len(gene_lengths)} genes")
                return gene_lengths

            if not self.annotation_file:
                raise NormalizationError("Annotation file is required for gene length extraction")

            annotation_path = self.annotation_file
            self.logger.info(f"Extracting exon-union gene lengths from: {annotation_path}")

            # Record this operation for the execution report
            self._record_internal_operation(
                "annotation_parsing",
                f"Extracting exon-union gene lengths from: {annotation_path}",
            )

            annotation_format = self._annotation_format(annotation_path)
            self.logger.info(f"Detected annotation format for gene lengths: {annotation_format.upper()}")

            genes, _transcripts, gene_to_transcripts, transcript_to_exons, _interval_count = parse_annotation_features(
                str(annotation_path),
                feature_type="exon",
                logger=self.logger,
            )

            exons_0based_by_clean: Dict[str, List[Tuple[str, int, int, str]]] = {}
            raw_to_clean: Dict[str, str] = {}
            for raw_gid in genes:
                exons: List[Tuple[str, int, int, str]] = []
                for tid in gene_to_transcripts.get(raw_gid, []):
                    exons.extend(transcript_to_exons.get(tid, []))
                merged_1based = merge_exons_1based(exons)
                merged_0based = [(chrom, s1 - 1, e1, strand) for chrom, s1, e1, strand in merged_1based if e1 >= s1]
                if not merged_0based:
                    continue
                clean_id = clean_gene_id_str(raw_gid)
                if not clean_id:
                    continue
                if clean_id in exons_0based_by_clean:
                    combined_1based = merge_exons_1based(
                        [(c, s0 + 1, e0, st) for c, s0, e0, st in exons_0based_by_clean[clean_id]] + merged_1based
                    )
                    merged_0based = [(c, s1 - 1, e1, st) for c, s1, e1, st in combined_1based]
                exons_0based_by_clean[clean_id] = merged_0based
                raw_to_clean[str(raw_gid)] = clean_id

            gene_length_map: Dict[str, int] = {}
            for clean_id, intervals in exons_0based_by_clean.items():
                eff_len = sum(e0 - s0 for _c, s0, e0, _st in intervals)
                if eff_len > 0:
                    gene_length_map[clean_id] = int(eff_len)
            for raw_gid, clean_id in raw_to_clean.items():
                if raw_gid not in gene_length_map and clean_id in gene_length_map:
                    gene_length_map[raw_gid] = gene_length_map[clean_id]

            if not gene_length_map:
                raise NormalizationError("No valid positive-length gene identifiers found in annotation attributes")

            gene_lengths = pd.DataFrame([{"Gene": gene, "Length": length} for gene, length in gene_length_map.items()])
            gene_lengths = gene_lengths.set_index("Gene")

            self.gene_lengths = gene_lengths

            # Record completion
            self._record_internal_operation("annotation_parsed", f"Extracted lengths for {len(gene_lengths)} genes")

            self.logger.info(f"Extracted exon-union lengths for {len(gene_lengths)} genes")
            return gene_lengths

        except NormalizationError:
            raise
        except Exception as e:
            raise NormalizationError(f"Failed to extract gene lengths: {str(e)}")

    @staticmethod
    def _annotation_format(annotation_file: str) -> str:
        """Infer GTF/GFF annotation format from the file extension."""
        suffixes = [suffix.lower() for suffix in Path(annotation_file).suffixes]
        if suffixes and suffixes[-1] == ".gz":
            suffixes = suffixes[:-1]
        extension = "".join(suffixes[-2:]) if len(suffixes) >= 2 else (suffixes[-1] if suffixes else "")

        if extension in {".gff", ".gff3"} or extension.endswith(".gff3"):
            return "gff"
        if extension == ".gtf" or extension.endswith(".gtf"):
            return "gtf"
        return "auto"

    @staticmethod
    def _parse_annotation_attributes(attributes: str) -> Dict[str, str]:
        """Parse GFF/GFF3/GTF attributes into a dictionary."""
        parsed = {}
        for item in attributes.split(";"):
            item = item.strip()
            if not item:
                continue
            if "=" in item:
                key, value = item.split("=", 1)
            elif " " in item:
                key, value = item.split(" ", 1)
            else:
                continue
            parsed[key.strip()] = value.strip().strip('"')
        return parsed

    @staticmethod
    def _clean_gene_alias(alias: str) -> str:
        """Return a normalized gene alias while preserving stable IDs."""
        alias = str(alias).strip().strip('"')
        for prefix in ("gene:", "gene-"):
            if alias.startswith(prefix):
                return alias[len(prefix) :]
        return alias

    def _gene_aliases_from_attributes(self, attrs: Dict[str, str], annotation_format: str = "auto") -> List[str]:
        """Collect stable gene IDs according to the annotation format."""
        aliases = []
        if annotation_format == "gff":
            keys = ("ID",)
        elif annotation_format == "gtf":
            keys = ("gene_id",)
        else:
            keys = ("ID", "gene_id")

        for key in keys:
            value = attrs.get(key)
            if value:
                aliases.append(value)
                aliases.append(self._clean_gene_alias(value))

        # Preserve order while removing duplicates and empty values.
        unique_aliases = []
        seen = set()
        for alias in aliases:
            if alias and alias not in seen:
                unique_aliases.append(alias)
                seen.add(alias)
        return unique_aliases

    def _build_dryrun_gene_lengths(self, count_df: pd.DataFrame) -> pd.DataFrame:
        """
        Build synthetic gene lengths for dry-run mode.

        This allows length-based normalizers to exercise their code paths even when
        upstream dry-run stages produced placeholder gene identifiers that do not
        exist in the real annotation file.
        """
        gene_lengths = pd.DataFrame(
            {"Length": np.repeat(1000.0, len(count_df))},
            index=count_df[self.gene_column].astype(str).values,
        )
        self.logger.info(
            "DRYRUN: Using synthetic gene lengths for %d genes in %s normalization",
            len(gene_lengths),
            self.normalizer_name.upper(),
        )
        return gene_lengths

    def create_boxplot(
        self,
        raw_data: np.ndarray,
        normalized_data: np.ndarray,
        sample_names: List[str],
        figsize: Tuple[int, int] = (20, 10),
        save_plot: bool = True,
    ) -> Tuple[Optional[Figure], Optional[Axes]]:
        """
        Create boxplot comparing raw and normalized counts.

        Args:
            raw_data: Raw count data
            normalized_data: Normalized count data
            sample_names: List of sample names
            figsize: Figure size
            save_plot: Whether to save the plot

        Returns:
            Tuple of figure and axes objects
        """
        try:
            # Prepare data for plotting (clip at 0 to guard log1p against tiny floating-point negatives)
            log_raw = [np.log1p(np.maximum(raw_data[:, i], 0.0)) for i in range(raw_data.shape[1])]
            log_normalized = [np.log1p(np.maximum(normalized_data[:, i], 0.0)) for i in range(normalized_data.shape[1])]

            # Create plot data
            plot_data = log_raw + log_normalized
            count_types = ["Raw counts"] * len(sample_names) + [f"{self.normalizer_name.upper()} counts"] * len(sample_names)
            labels = sample_names * 2

            # Create figure with scientific-visualization styling
            dynamic_width = min(max(11.0, len(plot_data) * 0.34), 18.0)
            plot_figsize = (dynamic_width, 5.6) if figsize == (20, 10) else figsize
            norm_label = f"{self.normalizer_name.upper()} counts"
            with plt.rc_context(
                {
                    **SCIENTIFIC_PUBLICATION_RC,
                    "font.size": 10,
                    "axes.labelsize": 11.5,
                    "axes.labelweight": "bold",
                    "axes.titlesize": 13,
                    "axes.titleweight": "bold",
                    "xtick.labelsize": 8.5,
                    "ytick.labelsize": 9.5,
                }
            ):
                fig, ax = plt.subplots(figsize=plot_figsize)

                # Okabe-Ito colorblind-safe colors
                type_colors = {
                    "Raw counts": "#0072B2",
                    norm_label: "#009E73",
                }

                # Plot boxplots without dense flier clutter so quartiles remain legible
                positions = list(range(1, len(plot_data) + 1))
                bp = ax.boxplot(
                    plot_data,
                    positions=positions,
                    widths=0.62,
                    patch_artist=True,
                    showfliers=False,
                    medianprops={"color": "#D55E00", "linewidth": 1.3},
                    whiskerprops={"color": "#444444", "linewidth": 0.9},
                    capprops={"color": "#444444", "linewidth": 0.9},
                )

                for patch, count_type in zip(bp["boxes"], count_types):
                    patch.set_facecolor(type_colors[count_type])
                    patch.set_edgecolor("#333333")
                    patch.set_linewidth(0.8)
                    patch.set_alpha(0.80)

                if len(sample_names) >= 1:
                    ax.axvline(len(sample_names) + 0.5, color="#888888", linestyle="--", linewidth=0.9)
                ax.grid(axis="y", color="#D9D9D9", linestyle="--", linewidth=0.6, alpha=0.6)

                ax.set_xlabel("Sample")
                ax.set_ylabel("log1p(counts)")
                ax.set_title(f"Raw vs {self.normalizer_name.upper()} normalized counts", pad=24)
                ax.set_xticks(positions)
                ax.set_xticklabels(labels, rotation=45, ha="right")
                apply_scientific_axis_style(ax)

                handles = [
                    Rectangle((0, 0), 1, 1, facecolor=color, edgecolor="#333333", linewidth=0.8, alpha=0.80)
                    for color in type_colors.values()
                ]
                ax.legend(
                    handles,
                    list(type_colors.keys()),
                    frameon=False,
                    ncol=2,
                    loc="lower right",
                    bbox_to_anchor=(1.0, 1.01),
                )

                fig.tight_layout()

                # Save plot if requested
                if save_plot and not self.dryrun:
                    plot_file = self.out_dir / f"{self.normalizer_name}_comparison_boxplot.png"
                    fig.savefig(plot_file, dpi=300, bbox_inches="tight")
                    fig.savefig(plot_file.with_suffix(".pdf"), bbox_inches="tight")
                    self.logger.info(f"Boxplot saved to: {plot_file}")

            return fig, ax

        except Exception as e:
            self.logger.error(f"Failed to create boxplot: {str(e)}")
            return None, None

    @abstractmethod
    def normalize(
        self,
        plot: bool = True,
        save_results: bool = True,
        count_df: Optional[pd.DataFrame] = None,
        gene_lengths: Optional[pd.DataFrame] = None,
    ) -> pd.DataFrame:
        """
        Perform count normalization.

        Args:
            plot: Whether to create comparison plots
            save_results: Whether to save results to file
            count_df: Pre-loaded count matrix DataFrame (to avoid duplicate loading)
            gene_lengths: Pre-loaded gene lengths DataFrame (to avoid duplicate loading)

        Returns:
            DataFrame containing normalized counts

        Raises:
            NormalizationError: If normalization fails
        """
        pass

    def save_results(self, normalized_df: pd.DataFrame, suffix: str = "") -> str:
        """
        Save normalized results to file.

        Args:
            normalized_df: DataFrame with normalized counts
            suffix: Optional suffix for output filename

        Returns:
            Path to saved file
        """
        output_file = self.out_dir / f"{self.normalizer_name.upper()}_normalized_counts{suffix}.xlsx"

        if self.dryrun:
            self.logger.info(f"DRYRUN: Would save normalized counts to: {output_file}")
            self.last_output_file = str(output_file)
            return str(output_file)

        try:
            normalized_df.to_excel(output_file, index=False)
            self.last_output_file = str(output_file)
            self.logger.info(f"Normalized counts saved to: {output_file}")
            return str(output_file)

        except Exception as e:
            self.logger.error(f"Failed to save results: {str(e)}")
            raise NormalizationError(f"Failed to save results: {str(e)}")

    def get_summary_statistics(self, normalized_df: pd.DataFrame) -> Dict[str, Any]:
        """
        Calculate summary statistics for normalized data.

        Args:
            normalized_df: DataFrame with normalized counts

        Returns:
            Dictionary with summary statistics
        """
        try:
            # Get numeric columns (exclude gene column)
            numeric_cols = [col for col in normalized_df.columns if col != self.gene_column]
            arr = normalized_df.loc[:, numeric_cols].to_numpy(dtype=float)

            if arr.size == 0:
                return {
                    "method": self.normalizer_name.upper(),
                    "total_genes": len(normalized_df),
                    "total_samples": len(numeric_cols),
                    "mean_counts_per_gene": 0.0,
                    "median_counts_per_gene": 0.0,
                    "mean_counts_per_sample": 0.0,
                    "median_counts_per_sample": 0.0,
                    "genes_with_zero_counts": 0,
                    "samples_with_zero_counts": 0,
                }

            stats = {
                "method": self.normalizer_name.upper(),
                "total_genes": len(normalized_df),
                "total_samples": len(numeric_cols),
                "mean_counts_per_gene": float(np.nanmean(np.nanmean(arr, axis=1))),
                "median_counts_per_gene": float(np.nanmedian(np.nanmedian(arr, axis=1))),
                "mean_counts_per_sample": float(np.nanmean(np.nanmean(arr, axis=0))),
                "median_counts_per_sample": float(np.nanmedian(np.nanmedian(arr, axis=0))),
                "genes_with_zero_counts": int(np.all(arr == 0, axis=1).sum()),
                "samples_with_zero_counts": int(np.all(arr == 0, axis=0).sum()),
            }

            return stats

        except Exception as e:
            self.logger.error(f"Failed to calculate summary statistics: {str(e)}")
            return {}

    def _create_normalization_log(self, log_file: Path) -> None:
        """Create a detailed log file for normalization."""
        from datetime import datetime

        with open(log_file, "w") as f:
            f.write("=" * 80 + "\n")
            f.write(f"{self.normalizer_name.upper()} NORMALIZATION LOG\n")
            f.write("=" * 80 + "\n")
            f.write(f"Started: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write(f"Method: {self.normalizer_name.upper()}\n")
            f.write(f"Count Matrix File: {self.count_matrix_file}\n")
            if self.annotation_file:
                f.write(f"Annotation File: {self.annotation_file}\n")
            f.write(f"Output Directory: {self.out_dir}\n")
            f.write(f"Gene Column: {self.gene_column}\n")
            f.write(f"Requires Gene Lengths: {self._requires_gene_lengths()}\n")
            f.write("-" * 80 + "\n")
            f.write("PROCESSING LOG:\n")

    def _update_normalization_log(self, log_file: Path, result_data: dict) -> None:
        """Update the normalization log file with completion status."""
        from datetime import datetime

        with open(log_file, "a") as f:
            f.write("-" * 80 + "\n")
            f.write(f"Completed: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
            f.write("Status: SUCCESS\n")
            f.write(f"Total Genes: {result_data.get('total_genes', 0)}\n")
            f.write(f"Total Samples: {result_data.get('total_samples', 0)}\n")
            f.write(f"Output File: {result_data.get('output_file', 'N/A')}\n")
            f.write(f"Plots Created: {result_data.get('plots_created', False)}\n")
            if "mean_value" in result_data:
                f.write(f"Mean {self.normalizer_name.upper()} per sample: {result_data['mean_value']:.2f}\n")
            f.write("=" * 80 + "\n")

    def run(self, plot: bool = True, save_results: bool = True) -> pd.DataFrame:
        """
        Run the complete normalization process.

        Args:
            plot: Whether to create comparison plots
            save_results: Whether to save results to file

        Returns:
            DataFrame containing normalized counts

        Raises:
            NormalizationError: If normalization fails
        """
        try:
            self.logger.info(f"Starting {self.normalizer_name} normalization")

            # Create log file for normalization
            log_file: Optional[Path] = None
            self.last_output_file = None
            if not self.dryrun:
                log_file = self.out_dir / f"{self.normalizer_name}_normalization.log"
                self._create_normalization_log(log_file)

            # Load count matrix (only once)
            count_df = self.load_count_matrix()

            # Extract gene lengths if required (only once)
            gene_lengths: Optional[pd.DataFrame] = None
            if self._requires_gene_lengths():
                if self.dryrun:
                    gene_lengths = self._build_dryrun_gene_lengths(count_df)
                else:
                    gene_lengths = self._extract_gene_lengths()

            # Perform normalization (pass loaded data to avoid reloading)
            normalized_df = self.normalize(
                plot=plot,
                save_results=save_results,
                count_df=count_df,
                gene_lengths=gene_lengths,
            )

            # Calculate summary statistics
            stats = self.get_summary_statistics(normalized_df)

            # Update log file with completion status
            if not self.dryrun and log_file is not None:
                saved_path = (self.last_output_file or self.save_results(normalized_df)) if save_results else "N/A"
                result_data = {
                    "total_genes": stats.get("total_genes", 0),
                    "total_samples": stats.get("total_samples", 0),
                    "output_file": saved_path,
                    "plots_created": plot,
                    "mean_value": stats.get("mean_counts_per_sample", 0),
                }
                self._update_normalization_log(log_file, result_data)

            self.logger.info(
                f"Normalization completed: {stats.get('total_genes', 0)} genes, {stats.get('total_samples', 0)} samples"
            )

            return normalized_df

        except Exception as e:
            self.logger.error(f"{self.normalizer_name} normalization failed: {str(e)}")
            raise NormalizationError(f"{self.normalizer_name} normalization failed: {str(e)}")


__author__ = "Naveen Duhan"
