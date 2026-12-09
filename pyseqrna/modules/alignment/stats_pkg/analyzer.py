#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Alignment Statistics Orchestrator

Coordinates RNA-seq alignment statistics calculation across cohorts by prioritizing
aligner summary log parsing (STAR, HISAT2, Bowtie2) and falling back per sample to
multi-process ``ProcessPoolExecutor`` BAM scanning when logs are unavailable.

Features:
    - Automatic log-first calculation with per-sample ``ProcessPoolExecutor`` BAM fallback
    - Safe ``ThreadPoolExecutor`` fallback in restricted sandbox environments lacking POSIX semaphores
    - Automatic reuse of cached raw and trimmed read counts from ``trimming_stats`` or CSV
    - Dry-run simulation, Excel/CSV report persistence, text summarization, and QC plotting

Configuration:
    Instantiated via ``AlignmentStats(...)`` with sample, trimmed-read, and BAM dictionaries,
    output path, thread budget, paired-end flag, statistics source mode, and aligner hint.

Dependencies:
    - pandas: Summary DataFrame management
    - pyseqrna.utils: ``FileManager``, ``CommandExecutor``, ``LogManager``, ``ResourceManager``, ``DryRunManager``

Classes / Functions / Exceptions:
    - AlignmentStats: Main orchestrator class for alignment statistics computation and reporting.

:Created: January 20, 2025
:Updated: October 8, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import os
from pathlib import Path
from typing import Any, Dict, List, Mapping, Optional, Tuple, Union

import pandas as pd

from pyseqrna.utils.command_executor import CommandExecutor
from pyseqrna.utils.dry_run_manager import DryRunManager
from pyseqrna.utils.file_manager import FileManager
from pyseqrna.utils.log_manager import LogManager
from pyseqrna.utils.resource_manager import ResourceManager
from pyseqrna.utils.slurm_worker import run_python_slurm_tasks

from .bam_worker import (
    _analyze_bam_file_standalone,
    _calculate_bam_sample_stats_worker,
    _count_fastq_reads_standalone,
    execute_bam_worker_pool,
    extract_sample_fastq_lists,
)
from .log_parsers import (
    collect_statistics_from_logs,
    discover_candidate_log_files,
    extract_bam_path,
    parse_generic_alignment_log,
    parse_star_log,
)
from .models import (
    AlignmentStatsError,
    SampleStats,
    _is_mocked_callable,
    apply_known_read_counts,
    build_summary_dataframe,
    format_results_summary,
    load_known_read_counts,
    save_summary_tables,
)
from .plots import HAS_PLOTTING, render_alignment_visualizations


class AlignmentStats:
    """Calculate alignment statistics from raw reads, trimmed reads, aligner logs, and aligned BAM files."""

    def __init__(
        self,
        sample_dict: Mapping[str, List[str]],
        trimmed_dict: Optional[Mapping[str, Any]],
        bam_dict: Mapping[str, Any],
        out_dir: str,
        cpu_threads: int = 1,
        paired: bool = False,
        dryrun: bool = False,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
        trimming_stats: Optional[Any] = None,
        source: str = "auto",
        alignment_tool: Optional[str] = None,
        slurm: bool = False,
        slurm_config: Optional[Dict[str, str]] = None,
    ) -> None:
        """
        Initialize the AlignmentStats calculator.

        Args:
            sample_dict: Dictionary mapping sample names to raw FASTQ metadata lists.
            trimmed_dict: Dictionary mapping sample names to trimmed FASTQ path(s).
            bam_dict: Dictionary mapping sample names to BAM file paths or BAM metadata dicts.
            out_dir: Output directory for tabular reports and plots.
            cpu_threads: Number of CPU workers allocated for parallel BAM fallback.
            paired: Whether the data is paired-end (each read pair counted as one unit).
            dryrun: Whether to perform a dry-run simulation without writing outputs.
            logger: Optional logger instance.
            dry_run_manager: Optional dry-run manager instance.
            trimming_stats: Optional dictionary of precomputed trimming statistics per sample.
            source: Statistics source mode (``'auto'``, ``'logs'``, or ``'bam'``).
            alignment_tool: Optional name of the aligner used to produce BAMs/logs.
        """
        self.logger = LogManager().logger if logger is None else logger
        self.sample_dict: Dict[str, List[str]] = dict(sample_dict)
        self.trimmed_dict: Dict[str, Any] = dict(trimmed_dict) if trimmed_dict else {}
        self.bam_dict: Dict[str, Any] = dict(bam_dict) if bam_dict else {}
        self.out_dir = Path(out_dir)
        self.cpu_threads = cpu_threads
        self.paired = paired
        self.dryrun = dryrun
        self.dry_run_manager = dry_run_manager
        self.trimming_stats = trimming_stats
        self.slurm = bool(slurm)
        self.slurm_config: Dict[str, str] = dict(slurm_config or {})
        self.source = str(source or "auto").lower()
        if self.source not in {"auto", "logs", "bam"}:
            self.logger.warning("Unknown alignment statistics source '%s'; using auto", self.source)
            self.source = "auto"
        self.alignment_tool = str(alignment_tool or "").lower()
        self.resolved_source = "bam"

        self.file_manager = FileManager(logger=self.logger)
        self.command_executor = CommandExecutor(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)

        self.sample_stats: Dict[str, SampleStats] = {}
        self.sample_sources: Dict[str, str] = {}
        self.summary_stats: Optional[pd.DataFrame] = None
        self._known_read_counts: Dict[str, Tuple[Optional[int], Optional[int]]] = self._load_known_read_counts()

        self.logger.info(f"Initialized AlignmentStats for {len(self.sample_dict)} samples")
        self.max_workers = max(1, min(len(self.sample_dict) or 1, max(1, int(self.cpu_threads or 1)), 32))
        self.logger.info(f"Using up to {self.max_workers} worker(s) for alignment statistics")
        self.logger.info("Paired-end mode: %s", self.paired)
        self.logger.info("Alignment statistics source: %s", self.source)

    def _load_known_read_counts(self) -> Dict[str, Tuple[Optional[int], Optional[int]]]:
        """Load precomputed ``(raw_reads, trimmed_reads)`` per sample from memory or ``trimming_statistics.csv``."""
        return load_known_read_counts(self.trimming_stats, self.out_dir, logger=self.logger)

    def _apply_known_read_counts(self, stats: SampleStats, aligner_input_reads: int) -> SampleStats:
        """Populate ``total_reads`` and ``trimmed_reads`` from cached trimming statistics when available."""
        return apply_known_read_counts(stats, aligner_input_reads, self._known_read_counts)

    def _get_bam_file(self, sample_id: str) -> Optional[str]:
        """Return the BAM path for ``sample_id`` from a plain or metadata-rich BAM dictionary."""
        return extract_bam_path(self.bam_dict, sample_id)

    def _candidate_log_files(self, sample_id: str) -> List[Path]:
        """Return ordered candidate aligner log files for ``sample_id`` across raw and prepared BAM layouts."""
        return discover_candidate_log_files(sample_id, self.bam_dict, self.out_dir, self.alignment_tool)

    def _parse_star_log(self, log_file: Path, sample_id: str) -> Optional[SampleStats]:
        """Parse STAR ``Log.final.out`` into a ``SampleStats`` object."""
        return parse_star_log(log_file, sample_id, known_read_counts=self._known_read_counts, logger=self.logger)

    def _parse_generic_alignment_log(self, log_file: Path, sample_id: str) -> Optional[SampleStats]:
        """Parse HISAT2 or Bowtie2 summary stderr logs into ``SampleStats``."""
        return parse_generic_alignment_log(log_file, sample_id, known_read_counts=self._known_read_counts, logger=self.logger)

    def _parse_alignment_log(self, log_file: Path, sample_id: str) -> Optional[SampleStats]:
        """Parse the best supported alignment log format (STAR, HISAT2, or Bowtie2) for one sample."""
        if not log_file.is_file() or log_file.stat().st_size == 0:
            return None
        if log_file.name.endswith("Log.final.out") or self.alignment_tool == "star":
            stats = self._parse_star_log(log_file, sample_id)
            if stats:
                return stats
            if log_file.name.endswith("Log.final.out"):
                return None
        return self._parse_generic_alignment_log(log_file, sample_id)

    def _calculate_statistics_from_logs(self) -> Tuple[Dict[str, SampleStats], List[str]]:
        """Attempt to populate alignment statistics from aligner logs per sample."""
        return collect_statistics_from_logs(
            self.sample_dict.keys(), self._candidate_log_files, self._parse_alignment_log, logger=self.logger
        )

    def _count_fastq_reads(self, file_paths: Union[str, List[str], Tuple[str, ...]]) -> int:
        """Count read units in FASTQ file(s), logging any file errors."""
        total_reads, errors = _count_fastq_reads_standalone(file_paths, paired=self.paired)
        for err in errors:
            self.logger.error(str(err).replace("\n", " ").replace("\r", " "))
        return total_reads

    def _analyze_bam_file(self, bam_file: str, sample_id: str) -> SampleStats:
        """Analyze a single BAM file in-process to obtain alignment statistics."""
        self.logger.info(f"Analyzing BAM file for sample {sample_id}: {bam_file}")
        if not os.path.exists(bam_file):
            self.logger.error(f"BAM file not found: {bam_file}")
            return SampleStats(sample_id=sample_id)

        try:
            stats = _analyze_bam_file_standalone(bam_file, sample_id=sample_id, paired=self.paired)
            safe_sample_id = str(sample_id).replace("\n", "_").replace("\r", "_")
            self.logger.info(
                "Sample %s: %d/%d reads aligned (%.1f%%)",
                safe_sample_id,
                stats.aligned_reads,
                stats.total_reads,
                stats.alignment_rate,
            )
            self.logger.info("Sample %s: %d unique, %d multi-mapped", safe_sample_id, stats.unique_mapped, stats.multi_mapped)
            return stats
        except Exception as exc:
            self.logger.error(f"Error analyzing BAM file {bam_file}: {exc}")
            return SampleStats(sample_id=sample_id)

    def _extract_sample_fastq_lists(self, sample_id: str, sample_info: List[str]) -> Tuple[List[str], List[str]]:
        """Extract raw and trimmed FASTQ file path lists for one sample."""
        return extract_sample_fastq_lists(sample_id, sample_info, self.trimmed_dict, paired=self.paired)

    def _calculate_sample_statistics(self, sample_id: str, sample_info: List[str]) -> Optional[SampleStats]:
        """Calculate BAM-based alignment statistics for a single sample in-process."""
        if sample_id not in self.bam_dict:
            self.logger.warning(f"No BAM file found for sample {sample_id}")
            return None

        bam_file = self._get_bam_file(sample_id)
        if not bam_file:
            self.logger.error(f"Invalid BAM data format for {sample_id}: {self.bam_dict.get(sample_id)}")
            return None

        raw_files, trimmed_files = self._extract_sample_fastq_lists(sample_id, sample_info)
        known_raw, known_trim = self._known_read_counts.get(sample_id, (None, None))
        _sid, stats, messages = _calculate_bam_sample_stats_worker(
            sample_id=sample_id,
            bam_file=bam_file,
            paired=self.paired,
            raw_files=raw_files,
            trimmed_files=trimmed_files,
            known_raw_reads=known_raw,
            known_trimmed_reads=known_trim,
        )
        for msg in messages:
            self.logger.error(msg)
        if stats is not None:
            safe_sid = str(sample_id).replace("\n", "_").replace("\r", "_")
            self.logger.info(
                "Sample %s: %d/%d aligned (%.1f%%; %d unique, %d multi)",
                safe_sid,
                stats.aligned_reads,
                stats.trimmed_reads or stats.total_reads,
                stats.alignment_rate,
                stats.unique_mapped,
                stats.multi_mapped,
            )
        return stats

    def _calculate_bam_stats_on_slurm(self, samples_needing_bam: List[str]) -> Dict[str, SampleStats]:
        """Dispatch per-sample BAM fallback alignment statistics across SLURM compute nodes."""
        tasks = {}
        for sample_id in samples_needing_bam:
            if sample_id not in self.bam_dict:
                self.logger.warning(f"No BAM file found for sample {sample_id}")
                continue
            bam_file = self._get_bam_file(sample_id)
            if not bam_file:
                self.logger.error(f"Invalid BAM data format for {sample_id}: {self.bam_dict.get(sample_id)}")
                continue
            sample_info = self.sample_dict.get(sample_id, [])
            raw_files, trimmed_files = self._extract_sample_fastq_lists(sample_id, sample_info)
            known_raw, known_trim = self._known_read_counts.get(sample_id, (None, None))
            tasks[sample_id] = (
                _calculate_bam_sample_stats_worker,
                (
                    sample_id,
                    bam_file,
                    self.paired,
                    raw_files,
                    trimmed_files,
                    known_raw,
                    known_trim,
                ),
                {},
            )

        if not tasks:
            return {}

        self.logger.info(
            "Submitting AlignmentStats BAM analysis across SLURM (%d sample task(s))",
            len(tasks),
        )
        worker_outputs = run_python_slurm_tasks(
            tasks=tasks,
            outdir=self.out_dir,
            tool_name="alignment_stats",
            slurm_config=self.slurm_config,
            command_executor=self.command_executor,
            logger=self.logger,
            dry_run_manager=self.dry_run_manager,
            job_name="alignment_stats",
        )
        bam_results: Dict[str, SampleStats] = {}
        for sample_id in samples_needing_bam:
            if sample_id not in worker_outputs:
                continue
            _sid, stats, messages = worker_outputs[sample_id]
            for msg in messages:
                self.logger.error(msg)
            if stats is not None:
                safe_sid = str(sample_id).replace("\n", "_").replace("\r", "_")
                self.logger.info(
                    "Sample %s: %d/%d aligned (%.1f%%; %d unique, %d multi)",
                    safe_sid,
                    stats.aligned_reads,
                    stats.trimmed_reads or stats.total_reads,
                    stats.alignment_rate,
                    stats.unique_mapped,
                    stats.multi_mapped,
                )
                bam_results[sample_id] = stats
        return bam_results

    def _simulate_dryrun_statistics(self) -> Dict[str, SampleStats]:
        """Populate simulated per-sample ``SampleStats`` records in ``dryrun`` mode."""
        self.logger.info(f"DRYRUN: Would create main output directory: {self.out_dir}")
        for sample_id, sample_info in self.sample_dict.items():
            stats = SampleStats(sample_id=sample_id)
            known_raw, known_trim = self._known_read_counts.get(sample_id, (None, None))
            if known_raw:
                stats.total_reads = known_raw
                stats.trimmed_reads = known_trim or known_raw
            elif len(sample_info) >= 3:
                cand_files = [sample_info[2], sample_info[3]] if (self.paired and len(sample_info) >= 4) else [sample_info[2]]
                if all(os.path.exists(p) and os.path.getsize(p) <= 1_048_576 for p in cand_files):
                    fastq_arg: Union[str, List[str]] = cand_files if len(cand_files) > 1 else cand_files[0]
                    stats.total_reads = self._count_fastq_reads(fastq_arg)
            self.sample_stats[sample_id] = stats
            self.sample_sources[sample_id] = "dryrun"
        self.logger.info(f"DRYRUN: Simulated alignment statistics for {len(self.sample_stats)} samples")
        return self.sample_stats

    def calculate_statistics(self) -> Dict[str, SampleStats]:
        """
        Calculate alignment statistics for all samples using logs first and multi-process BAM fallback.

        Returns:
            Dict[str, SampleStats]: Dictionary mapping sample IDs to their statistics.

        Raises:
            AlignmentStatsError: If ``source='logs'`` is requested and any sample lacks logs.
        """
        self.logger.info("Starting alignment statistics calculation")
        self.sample_stats = {}
        self.sample_sources = {}
        self._known_read_counts = self._load_known_read_counts()

        if self.dryrun:
            return self._simulate_dryrun_statistics()

        self.out_dir.mkdir(parents=True, exist_ok=True)
        self.logger.info(f"Created main output directory: {self.out_dir}")

        completed_stats: Dict[str, SampleStats] = {}
        samples_needing_bam: List[str] = list(self.sample_dict.keys())

        if self.source in {"auto", "logs"}:
            log_stats, missing_samples = self._calculate_statistics_from_logs()
            completed_stats.update(log_stats)
            for sid in log_stats:
                self.sample_sources[sid] = "logs"

            if not missing_samples:
                self.sample_stats = {sid: completed_stats[sid] for sid in self.sample_dict if sid in completed_stats}
                self.resolved_source = "logs"
                self.logger.info(f"Completed alignment statistics for {len(self.sample_stats)} samples (source=logs)")
                return self.sample_stats

            if self.source == "logs":
                raise AlignmentStatsError(
                    "alignment_stats_source='logs' was requested, but complete aligner logs were not found"
                )

            samples_needing_bam = missing_samples
            self.logger.info(
                "Falling back to multi-process BAM alignment statistics for %d sample(s)", len(samples_needing_bam)
            )

        bam_workers = max(1, min(len(samples_needing_bam), self.max_workers))
        not_mocked = not _is_mocked_callable(self._calculate_sample_statistics) and not _is_mocked_callable(
            self._analyze_bam_file
        )
        use_multiprocess = bam_workers > 1 and not_mocked

        if self.slurm and samples_needing_bam and not_mocked:
            bam_results = self._calculate_bam_stats_on_slurm(samples_needing_bam)
            for sample_id, stats in bam_results.items():
                completed_stats[sample_id] = stats
                self.sample_sources[sample_id] = "bam"
        elif use_multiprocess:
            bam_results = execute_bam_worker_pool(
                samples_needing_bam=samples_needing_bam,
                sample_dict=self.sample_dict,
                bam_workers=bam_workers,
                paired=self.paired,
                get_bam_fn=self._get_bam_file,
                extract_fastqs_fn=self._extract_sample_fastq_lists,
                known_read_counts=self._known_read_counts,
                inprocess_sample_fn=self._calculate_sample_statistics,
                logger=self.logger,
            )
            for sample_id, stats in bam_results.items():
                completed_stats[sample_id] = stats
                self.sample_sources[sample_id] = "bam"
        else:
            self.logger.info(f"Calculating BAM alignment statistics sequentially for {len(samples_needing_bam)} sample(s)")
            for sample_id in samples_needing_bam:
                stats = self._calculate_sample_statistics(sample_id, self.sample_dict[sample_id])
                if stats is not None:
                    completed_stats[sample_id] = stats
                    self.sample_sources[sample_id] = "bam"

        for sample_id in self.sample_dict:
            if sample_id in completed_stats:
                self.sample_stats[sample_id] = completed_stats[sample_id]

        unique_sources = set(self.sample_sources.values())
        if unique_sources == {"logs"}:
            self.resolved_source = "logs"
        elif unique_sources == {"bam"}:
            self.resolved_source = "bam"
        elif unique_sources:
            self.resolved_source = "mixed"
        else:
            self.resolved_source = "bam"

        self.logger.info(
            f"Completed alignment statistics for {len(self.sample_stats)} samples (source={self.resolved_source})"
        )
        return self.sample_stats

    def create_summary_dataframe(self) -> pd.DataFrame:
        """Create and cache a summary DataFrame from the calculated statistics."""
        if not self.sample_stats:
            self.logger.warning("No statistics available. Run calculate_statistics() first.")
            return pd.DataFrame()

        self.summary_stats = build_summary_dataframe(self.sample_stats, self.sample_sources, self.resolved_source)
        return self.summary_stats

    def save_results(self) -> bool:
        """Save the alignment statistics summary DataFrame to Excel and CSV files."""
        try:
            if not self.sample_stats:
                self.logger.warning("No statistics to save")
                return False
            df = self.create_summary_dataframe()
            return save_summary_tables(df=df, out_dir=self.out_dir, dryrun=self.dryrun, logger=self.logger)
        except Exception as exc:
            self.logger.error(f"Error saving results: {str(exc)}")
            return False

    def create_visualizations(self) -> bool:
        """Create publication-ready visualizations of alignment statistics."""
        if not HAS_PLOTTING:
            self.logger.warning("Matplotlib/seaborn not available, skipping visualizations")
            return False
        if not self.sample_stats:
            self.logger.warning("No statistics available for plotting")
            return False
        if self.dryrun:
            self.logger.info("DRYRUN: Would create visualizations")
            return True

        df = self.create_summary_dataframe()
        return render_alignment_visualizations(df=df, out_dir=self.out_dir, paired=self.paired, logger=self.logger)

    def summarize_results(self, results: Any) -> str:
        """Generate a human-readable text summary of the alignment statistics results."""
        _ = results
        return format_results_summary(self.sample_stats)

    def run(self) -> bool:
        """Run the complete alignment statistics calculation, export, and plotting workflow."""
        try:
            self.logger.info("Starting alignment statistics analysis")
            self.calculate_statistics()
            if not self.save_results():
                return False
            if not self.create_visualizations():
                self.logger.warning("Failed to create visualizations, but continuing")
            self.logger.info("Alignment statistics analysis completed successfully")
            return True
        except Exception as exc:
            self.logger.error(f"Alignment statistics analysis failed: {str(exc)}")
            return False


__author__ = "Naveen Duhan"
