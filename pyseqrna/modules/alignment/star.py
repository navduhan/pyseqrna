#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
STAR Aligner Module

This module provides the STAR (Spliced Transcripts Alignment to a Reference) aligner implementation
for RNA-seq read alignment. STAR is a fast and highly accurate spliced aligner designed specifically
to handle eukaryotic RNA-seq data, supporting splice junction discovery, platform-aware compression/decompression,
and customizable mapping parameters.

Features:
    - Spliced reference genome index generation using `STAR --runMode genomeGenerate`
    - Splice junction database integration (GFF/GTF annotations and custom overhangs)
    - Ultra-fast RNA-seq read mapping supporting single-end and paired-end read inputs
    - Platform-aware resolution of compressed inputs (handles `gzcat`, `zcat`, and `gunzip` dynamically)
    - SLURM job scheduler and local multi-threaded job execution management
    - Detailed output extraction, including BAM alignments, run logs, and splice junction tables

Configuration:
    The aligner loads custom command-line options from a `star.ini` configuration file
    under the `[star]` and `[alignment]` sections. Additionally, configurations like reference genomes,
    output folders, and threads are managed via constructor arguments.

Dependencies:
    - STAR: Must be installed and available in system PATH
    - System decompression utilities (e.g., `zcat`, `gzcat`, `gunzip`) for processing compressed fastq files

Classes / Functions / Exceptions:
    - StarAligner: Class implementing STAR index construction and alignment methods.

:Created: May 20, 2021
:Updated: February 4, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import math
import platform
import os
import shutil
from typing import Any, Dict, List, Mapping, Optional, Union
from .base import BaseAligner, AlignmentError
from ...utils.command_builder import config_option_args, join_command, split_option


class StarAligner(BaseAligner):
    """
    STAR aligner implementation for RNA-seq read alignment.

    This class provides methods for building STAR genome indices and aligning
    RNA-seq reads against the reference genome.
    """

    def __init__(
        self,
        genome: str,
        param_dir: Optional[str] = None,
        out_dir: str = ".",
        slurm: bool = False,
        dryrun: bool = False,
        dep: str = "",
        cpu_threads: Optional[int] = None,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[Any] = None,
        slurm_config: Optional[Dict[str, str]] = None,
    ) -> None:
        """
        Initialize the STAR aligner.

        Args:
            genome: Path to reference genome FASTA file
            param_dir: Directory containing parameter files
            out_dir: Output directory for results
            slurm: Whether to use SLURM for job execution
            dryrun: Whether to perform a dry run
            dep: SLURM job ID on which this job depends
            cpu_threads: Number of CPU threads to use
            logger: Logger instance for logging messages
            dry_run_manager: Dry run manager instance
        """
        super().__init__(
            genome=genome,
            param_dir=param_dir,
            out_dir=out_dir,
            slurm=slurm,
            dryrun=dryrun,
            dep=dep,
            cpu_threads=cpu_threads,
            logger=logger,
            dry_run_manager=dry_run_manager,
            slurm_config=slurm_config,
        )

        # Load STAR-specific configuration with platform adjustments
        self.star_config = self._load_platform_aware_config()
        self.logger.info(f"STAR aligner initialized with {self.cpu_threads} threads")

    def _load_platform_aware_config(self) -> Dict[str, Any]:
        """
        Load STAR configuration with platform-specific adjustments.

        Returns:
            Dict containing STAR configuration parameters
        """
        # Load base configuration. The shared config loader resolves filenames
        # case-insensitively, so users are not penalized for STAR.ini vs star.ini.
        config = self.load_config("star.ini")
        if not config:
            self.logger.warning("Could not load STAR config file")
            return {}

        if "alignment" in config and "zipped_file" in config["alignment"]:
            config["alignment"]["zipped_file"] = self._resolve_read_files_command(
                config["alignment"]["zipped_file"],
                prefer_gzcat=platform.system() == "Darwin",
            )

        return config

    def _resolve_read_files_command(self, zipped_config: str, prefer_gzcat: bool = False) -> str:
        """Resolve STAR --readFilesCommand to an executable path when possible."""
        parts = zipped_config.split()
        if "--readFilesCommand" not in parts:
            return zipped_config

        command_index = parts.index("--readFilesCommand") + 1
        if command_index >= len(parts):
            return zipped_config

        command = parts[command_index]
        command_args = parts[command_index + 1 :]
        candidates = []
        if prefer_gzcat and command in {"zcat", "gzcat"}:
            candidates.extend(["gzcat", "gunzip", "zcat"])
        else:
            candidates.append(command)
            if command == "zcat":
                candidates.extend(["gzcat", "gunzip"])

        for candidate in candidates:
            resolved = shutil.which(candidate)
            if not resolved:
                continue
            if candidate == "gunzip" and not command_args:
                command_args = ["-c"]
            parts[command_index:] = [resolved] + command_args
            self.logger.info(f"Using {resolved} for STAR compressed read input")
            return join_command(parts)

        self.logger.warning(f"Could not resolve STAR readFilesCommand executable '{command}'; keeping configured value")
        return zipped_config

    def _genome_sa_index_nbases(self) -> Optional[int]:
        """Return min(14, log2(genome length)/2 - 1), estimated from the FASTA size."""
        candidates = [self._genome_index_path(), self.genome]
        for candidate in candidates:
            if candidate and os.path.isfile(candidate) and not str(candidate).endswith(".gz"):
                genome_length = os.path.getsize(candidate)
                if genome_length > 0:
                    return max(4, min(14, int(math.log2(genome_length) / 2 - 1)))
        return None

    def _read_files_command_args(self, file_paths: List[str]) -> List[str]:
        """Return --readFilesCommand tokens when the reads are gzipped, otherwise nothing."""
        if not file_paths or not all(str(path).endswith(".gz") for path in file_paths):
            return []
        configured = self.star_config.get("alignment", {}).get("zipped_file", "")
        tokens = split_option(configured)
        if "--readFilesCommand" in tokens:
            return tokens
        resolved = self._resolve_read_files_command("--readFilesCommand zcat", prefer_gzcat=platform.system() == "Darwin")
        return split_option(resolved)

    def check_index(self) -> bool:
        """
        Check if STAR genome index exists and is valid.

        Returns:
            bool: True if index exists and is valid, False otherwise
        """
        try:
            # Check for STAR index files
            index_files = [
                self.index_dir / "Genome",
                self.index_dir / "SA",
                self.index_dir / "SAindex",
            ]

            # Check if all required index files exist (quietly)
            all_exist = all(f.exists() for f in index_files)

            return all_exist

        except Exception as e:
            self.logger.error(f"Error checking STAR index: {str(e)}")
            return False

    def build_index(self, gff: Optional[str] = None) -> Union[str, None]:
        """
        Build STAR genome index.

        Args:
            gff: Optional path to GFF/GTF annotation file

        Returns:
            str: Command string if dryrun is True, None otherwise

        Raises:
            AlignmentError: If index building fails
        """
        try:
            # Copy genome file to index directory first
            genome_in_index = self._copy_genome_to_index()

            # Get STAR index parameters from the [index] section; values hold full flags.
            star_params = self.star_config.get("index", {})
            extra_args = config_option_args(
                star_params,
                skip_keys=self.CONFIG_META_KEYS,
                skip_flags={"--runMode", "--genomeDir", "--genomeFastaFiles", "--runThreadN", "--sjdbGTFfile"},
            )

            # Build STAR index command
            cmd_parts = ["STAR", "--runMode", "genomeGenerate"]
            cmd_parts.extend(["--genomeDir", str(self.index_dir)])
            cmd_parts.extend(["--genomeFastaFiles", genome_in_index])  # Use copied genome
            cmd_parts.extend(["--runThreadN", str(self.cpu_threads)])

            # Add GFF/GTF annotation if provided
            if gff:
                cmd_parts.extend(["--sjdbGTFfile", gff])
                if "--sjdbOverhang" not in extra_args:
                    cmd_parts.extend(["--sjdbOverhang", "100"])
                # GFF3 exons link to transcripts through "Parent", not "transcript_id".
                is_gff3 = str(gff).lower().removesuffix(".gz").endswith((".gff", ".gff3"))
                if is_gff3 and "--sjdbGTFtagExonParentTranscript" not in extra_args:
                    cmd_parts.extend(["--sjdbGTFtagExonParentTranscript", "Parent"])

            # Scale the suffix-array index to the genome size, as the STAR manual recommends.
            if "--genomeSAindexNbases" not in extra_args:
                sa_index_bases = self._genome_sa_index_nbases()
                if sa_index_bases is not None:
                    cmd_parts.extend(["--genomeSAindexNbases", str(sa_index_bases)])

            cmd_parts.extend(extra_args)

            command = join_command(cmd_parts)

            self.logger.info(f"Building STAR index in {self.index_dir}")
            self.logger.debug(f"STAR command: {command}")

            # Execute the command (handles both dry-run and normal execution)
            commands = {"star_index": command}
            job_ids = self.execute_command(commands, str(self.alignment_dir), "star_index")

            self.logger.info("STAR index built successfully")
            if self.slurm and job_ids:
                return ",".join(job_ids.values())
            return None

        except AlignmentError:
            raise
        except Exception as e:
            raise AlignmentError(f"STAR index building failed: {str(e)}")

    def run_alignment(self, target: Optional[Mapping[str, Any]] = None, paired: bool = False) -> Dict[str, Any]:
        """
        Run STAR alignment on RNA-seq reads.

        Args:
            target: Dictionary mapping sample IDs to their file paths
            paired: Boolean indicating if reads are paired-end

        Returns:
            Dict containing output file paths and job IDs if using SLURM

        Raises:
            AlignmentError: If alignment fails
        """
        try:
            if not target:
                raise AlignmentError("No target files provided for alignment")

            # Check if index exists (skip in dry-run mode since files weren't actually created)
            if not self.dryrun and not self.check_index():
                raise AlignmentError("STAR index not found. Please build index first.")

            # Get STAR parameters from config
            star_params = self.star_config.get("alignment", {})
            extra_args = config_option_args(
                star_params,
                skip_keys=self.CONFIG_META_KEYS + ("zipped_file",),
                skip_flags={"--genomeDir", "--runThreadN", "--outFileNamePrefix", "--readFilesIn", "--readFilesCommand"},
            )

            bam_suffix = (
                "Aligned.sortedByCoord.out.bam" if "SortedByCoordinate" in extra_args else "Aligned.out.bam"
            )

            commands = {}
            results = {}

            for sample_id, file_paths in target.items():
                reads = self._extract_sample_reads(sample_id, file_paths, paired)
                # Build STAR alignment command
                cmd_parts = ["STAR"]
                cmd_parts.extend(["--genomeDir", str(self.index_dir)])
                cmd_parts.extend(["--runThreadN", str(self.cpu_threads)])
                cmd_parts.extend(["--outFileNamePrefix", str(self.results_dir / f"{sample_id}_")])

                # Handle input files
                if paired:
                    cmd_parts.extend(["--readFilesIn", reads[0], reads[1]])
                else:
                    cmd_parts.extend(["--readFilesIn", reads[0]])

                # Decompress reads on the fly only when they are gzipped
                cmd_parts.extend(self._read_files_command_args(reads))

                # Add extra options from the [alignment] section; values hold full flags
                cmd_parts.extend(extra_args)

                command = join_command(cmd_parts)
                commands[sample_id] = command

                # Store expected output files
                results[sample_id] = {
                    "bam": str(self.results_dir / f"{sample_id}_{bam_suffix}"),
                    "log": str(self.results_dir / f"{sample_id}_Log.final.out"),
                    "sj": str(self.results_dir / f"{sample_id}_SJ.out.tab"),
                }

            self.logger.info(f"Running STAR alignment for {len(commands)} samples")

            # Execute alignment commands (handles both dry-run and normal execution)
            job_ids = self.execute_command(commands, str(self.alignment_dir), "star_alignment")

            # Add job IDs to results if using SLURM
            if self.slurm and job_ids:
                for sample_id, job_id in job_ids.items():
                    if sample_id in results:
                        results[sample_id]["job_id"] = job_id

            self.logger.info("STAR alignment completed successfully")
            return results

        except AlignmentError:
            raise
        except Exception as e:
            raise AlignmentError(f"STAR alignment failed: {str(e)}")


__author__ = "Naveen Duhan"
