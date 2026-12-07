#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
BWA Aligner Module

This module provides the BWA (Burrows-Wheeler Aligner) implementation for RNA-seq read alignment.
BWA is a software package for mapping low-divergent sequencing reads against a large reference genome,
supporting multi-threading, configurable execution parameters, and pipeline-based SAM-to-sorted-BAM conversion.

Features:
    - Reference genome indexing using `bwa index`
    - Read mapping using `bwa mem` for high-throughput single-end and paired-end sequencing datasets
    - Direct pipelining to `samtools` for on-the-fly SAM-to-BAM conversion and sorting
    - Integration with SLURM scheduler for cluster job execution or local execution
    - Support for custom command options through `bwa.ini` config file

Configuration:
    The aligner loads custom command-line options from a `bwa.ini` configuration file.
    It can also be customized programmatically via constructor parameters, including CPU thread count,
    output directory, and SLURM workload settings.

Dependencies:
    - BWA: Must be installed and available in system PATH
    - Samtools: Required for BAM conversion and sorting pipeline

Classes / Functions / Exceptions:
    - BwaAligner: Class implementing BWA indexing and alignment methods.

:Created: May 20, 2021
:Updated: February 4, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from typing import Any, Dict, Mapping, Optional, Union
from .base import BaseAligner, AlignmentError
from ...utils.command_builder import config_option_args, join_command


class BwaAligner(BaseAligner):
    """
    BWA aligner implementation for RNA-seq read alignment.

    This class provides methods for building BWA genome indices and aligning
    RNA-seq reads against the reference genome.
    """

    def __init__(
        self,
        genome: str,
        out_dir: str,
        param_dir: Optional[str] = None,
        logger: Optional[Any] = None,
        dryrun: bool = False,
        cpu_threads: Optional[int] = None,
        slurm: bool = False,
        dep: str = "",
        dry_run_manager: Optional[Any] = None,
        slurm_config: Optional[Dict[str, str]] = None,
    ) -> None:
        """
        Initialize BWA aligner.

        Args:
            genome: Path to reference genome file
            out_dir: Output directory for results
            param_dir: Directory containing parameter files
            logger: Logger instance
            dryrun: Whether to perform dry run
            cpu_threads: Number of CPU threads
            slurm: Whether to use SLURM
            dep: SLURM job dependency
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

        # Load BWA-specific configuration
        self.bwa_config = self.load_config("bwa.ini")
        self.logger.info(f"BWA aligner initialized with {self.cpu_threads} threads")

    def check_index(self) -> bool:
        """
        Check if BWA genome index exists and is valid.

        Returns:
            bool: True if index exists and is valid, False otherwise
        """
        try:
            # Check for BWA index files
            index_prefix = self._genome_index_path()
            index_files = [Path(f"{index_prefix}{suffix}") for suffix in (".amb", ".ann", ".bwt", ".pac", ".sa")]

            # Check if all required index files exist (quietly)
            all_exist = all(f.exists() for f in index_files)

            return all_exist

        except Exception as e:
            self.logger.error(f"Error checking BWA index: {str(e)}")
            return False

    def build_index(self, gff: Optional[str] = None) -> Union[str, None]:
        """
        Build BWA genome index.

        Args:
            gff: Optional path to GFF/GTF annotation file (not used by BWA)

        Returns:
            str: Command string if dryrun is True, None otherwise

        Raises:
            AlignmentError: If index building fails
        """
        try:
            # Copy genome file to index directory first
            genome_in_index = self._copy_genome_to_index()

            # Get BWA parameters from config
            bwa_params = self.bwa_config.get("index", {})

            cmd_parts = ["bwa", "index"]

            # Add extra options from the [index] section; values hold full flags such as "-a bwtsw".
            cmd_parts.extend(config_option_args(bwa_params, skip_keys=self.CONFIG_META_KEYS, skip_flags={"-p"}))

            # Index the copied genome so the index files sit next to it in index_dir.
            cmd_parts.append(genome_in_index)
            command = join_command(cmd_parts)

            if self.dryrun:
                self.logger.info(f"Would run BWA index build command: {command}")
                return command

            self.logger.info(f"Building BWA index in {self.index_dir}")
            self.logger.debug(f"BWA command: {command}")

            # Execute the command
            commands = {"bwa_index": command}
            job_ids = self.execute_command(commands, str(self.alignment_dir), "bwa_index")

            self.logger.info("BWA index built successfully")
            if self.slurm and job_ids:
                return ",".join(job_ids.values())
            return None

        except AlignmentError:
            raise
        except Exception as e:
            raise AlignmentError(f"BWA index building failed: {str(e)}")

    def run_alignment(self, target: Optional[Mapping[str, Any]] = None, paired: bool = False) -> Dict[str, Any]:
        """
        Run BWA alignment on RNA-seq reads.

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

            # Check if index exists (skip in dry-run mode since files are not created)
            if not self.dryrun and not self.check_index():
                raise AlignmentError("BWA index not found. Please build index first.")

            # Get BWA parameters from config
            bwa_params = self.bwa_config.get("alignment", {})
            extra_args = config_option_args(bwa_params, skip_keys=self.CONFIG_META_KEYS, skip_flags={"-t"})
            # bwa mem needs the index prefix, which is the genome copy inside index_dir.
            index_prefix = self._genome_index_path()

            commands = {}
            results = {}

            for sample_id, file_paths in target.items():
                reads = self._extract_sample_reads(sample_id, file_paths, paired)
                # Build BWA alignment command
                # Put output files directly in tool results directory
                output_bam = str(self.results_dir / f"{sample_id}_aligned.bam")

                # BWA mem command
                cmd_parts = ["bwa", "mem"]
                cmd_parts.extend(["-t", str(self.cpu_threads)])

                # Add extra options from the [alignment] section
                cmd_parts.extend(extra_args)

                # Add the index prefix (built from the genome copy in index_dir)
                cmd_parts.append(index_prefix)

                # Handle input files
                if paired:
                    cmd_parts.extend([reads[0], reads[1]])
                else:
                    cmd_parts.append(reads[0])

                # Add output processing
                cmd_parts.extend(["|", "samtools", "view", "-bS", "-"])
                cmd_parts.extend(["|", "samtools", "sort", "-o", output_bam, "-"])

                command = join_command(cmd_parts)
                commands[sample_id] = command

                # Store expected output files
                results[sample_id] = {
                    "bam": output_bam,
                    "log": str(self.results_dir / f"{sample_id}_alignment.log"),
                }

            if self.dryrun:
                self.logger.info(f"Would run BWA alignment for {len(commands)} samples")
                for sample_id, cmd in commands.items():
                    self.logger.info(f"Sample {sample_id}: {cmd}")
                return results

            self.logger.info(f"Running BWA alignment for {len(commands)} samples")

            # Execute alignment commands
            job_ids = self.execute_command(commands, str(self.alignment_dir), "bwa_alignment")

            # Add job IDs to results if using SLURM
            if self.slurm and job_ids:
                for sample_id, job_id in job_ids.items():
                    if sample_id in results:
                        results[sample_id]["job_id"] = job_id

            self.logger.info("BWA alignment completed successfully")
            return results

        except AlignmentError:
            raise
        except Exception as e:
            raise AlignmentError(f"BWA alignment failed: {str(e)}")


__author__ = "Naveen Duhan"
