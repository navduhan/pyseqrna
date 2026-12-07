#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
StringTie Transcript Assembly Module

This module wraps StringTie for reference-guided transcript assembly from
coordinate-sorted RNA-seq BAM files. It writes one GTF per sample and can merge
sample assemblies into a combined annotation.

Classes:
    StringTieAssembler: StringTie implementation for transcript assembly.

:Created: June 15, 2025
:Updated: June 17, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import shlex
from pathlib import Path
from typing import Any, Dict, List

from .base import BaseTranscriptAssembler, TranscriptAssemblyError


class StringTieAssembler(BaseTranscriptAssembler):
    """Run StringTie transcript assembly for aligned RNA-seq BAM files."""

    def __init__(
        self,
        *args: Any,
        merge: bool = True,
        estimate_abundance: bool = False,
        ballgown: bool = False,
        **kwargs: Any,
    ) -> None:
        """Initialize the StringTie assembler."""
        self.merge = bool(merge)
        self.estimate_abundance = bool(estimate_abundance)
        self.ballgown = bool(ballgown)
        super().__init__(*args, **kwargs)
        self.executable_path = self._find_executable("stringtie")
        self.config = self.load_config("stringtie.ini")

    def _config_section(self) -> Dict[str, str]:
        """Return StringTie configuration values from the tool INI file."""
        if not self.config:
            return {}
        return self.config.get("stringtie", {})

    def _build_sample_command(self, sample_id: str, bam_file: str, sample_dir: Path) -> str:
        """Build a StringTie command for one sample."""
        output_gtf = sample_dir / f"{sample_id}.gtf"
        abundance_file = sample_dir / f"{sample_id}.gene_abund.tab"
        label = str(sample_id).replace("/", "_").replace(" ", "_")

        parts: List[str] = [
            shlex.quote(self.executable_path),
            shlex.quote(bam_file),
            "-p",
            str(int(self.cpu_threads)),
            "-G",
            shlex.quote(self.annotation_file),
            "-o",
            shlex.quote(str(output_gtf)),
            "-A",
            shlex.quote(str(abundance_file)),
            "-l",
            shlex.quote(label),
        ]

        if self.estimate_abundance:
            parts.append("-e")
        if self.ballgown:
            parts.append("-B")

        extra = self._config_section().get("extra_args", "").strip()
        if extra and extra.upper() != "NA":
            parts.extend(shlex.quote(tok) for tok in shlex.split(extra))

        return " ".join(parts)

    def _build_merge_command(self, assembly_list: Path, merged_gtf: Path) -> str:
        """Build a StringTie merge command."""
        parts = [
            shlex.quote(self.executable_path),
            "--merge",
            "-p",
            str(int(self.cpu_threads)),
            "-G",
            shlex.quote(self.annotation_file),
            "-o",
            shlex.quote(str(merged_gtf)),
            shlex.quote(str(assembly_list)),
        ]

        extra = self._config_section().get("merge_extra_args", "").strip()
        if extra and extra.upper() != "NA":
            parts.extend(shlex.quote(tok) for tok in shlex.split(extra))

        return " ".join(parts)

    def _sample_output_files(self, sample_id: str, sample_dir: Path) -> Dict[str, str]:
        """Return expected output paths for a sample."""
        return {
            "gtf": str(sample_dir / f"{sample_id}.gtf"),
            "gene_abundance": str(sample_dir / f"{sample_id}.gene_abund.tab"),
        }

    def run(self) -> Dict[str, Any]:
        """
        Run per-sample StringTie assembly and optional assembly merging.

        Returns:
            Dict containing per-sample output files and merged output metadata.
        """
        self.logger.info("Starting StringTie transcript assembly")
        if not self.dryrun:
            self.out_dir.mkdir(parents=True, exist_ok=True)

        sample_dirs: Dict[str, Path] = {}
        commands: Dict[str, str] = {}
        output_files: Dict[str, Dict[str, str]] = {}

        for sample_id, sample_info in self.bam_dict.items():
            bam_file = self._extract_bam_path(sample_info)
            sample_dir = self.out_dir / "stringtie_results" / sample_id
            sample_dirs[sample_id] = sample_dir
            if not self.dryrun:
                sample_dir.mkdir(parents=True, exist_ok=True)
            output_files[sample_id] = self._sample_output_files(sample_id, sample_dir)
            commands[sample_id] = self._build_sample_command(sample_id, bam_file, sample_dir)

        if not commands:
            raise TranscriptAssemblyError("No StringTie commands were generated")

        sample_job_ids = self._execute_commands(commands, "stringtie", self.out_dir)
        pending_sample_slurm = bool(self.slurm and sample_job_ids)
        if pending_sample_slurm:
            self.job_id = ",".join(str(jid) for jid in sample_job_ids.values() if jid)

        if not self.dryrun and not pending_sample_slurm:
            missing_outputs = [
                output["gtf"]
                for output in output_files.values()
                if not Path(output["gtf"]).is_file() or Path(output["gtf"]).stat().st_size == 0
            ]
            if missing_outputs:
                raise TranscriptAssemblyError(
                    "StringTie completed without valid per-sample GTF output: " + ", ".join(missing_outputs)
                )

        assembly_list = self.out_dir / "stringtie_assemblies.txt"
        merged_gtf = self.out_dir / "stringtie_merged.gtf"
        merged_output = None

        if self.merge:
            if not self.dryrun:
                with open(assembly_list, "w", encoding="utf-8") as handle:
                    for sample_id in self.bam_dict:
                        handle.write(f"{output_files[sample_id]['gtf']}\n")
            merge_command = self._build_merge_command(assembly_list, merged_gtf)
            merge_job_ids = self._execute_commands({"stringtie_merge": merge_command}, "stringtie_merge", self.out_dir)
            pending_merge_slurm = bool(self.slurm and merge_job_ids)
            if pending_merge_slurm:
                self.job_id = ",".join(str(jid) for jid in merge_job_ids.values() if jid)
            if not self.dryrun and not pending_merge_slurm and (
                not merged_gtf.is_file() or merged_gtf.stat().st_size == 0
            ):
                raise TranscriptAssemblyError(f"StringTie merge completed without a valid merged GTF: {merged_gtf}")
            merged_output = str(merged_gtf)

        results: Dict[str, Any] = {
            "tool": "stringtie",
            "output_files": output_files,
            "assembly_list": str(assembly_list),
            "merged_gtf": merged_output,
            "samples_processed": len(output_files),
            "merged": bool(self.merge),
            "estimate_abundance": bool(self.estimate_abundance),
            "ballgown": bool(self.ballgown),
        }
        if self.slurm and self.job_id:
            results["job_id"] = self.job_id

        self.logger.info("StringTie transcript assembly completed successfully")
        return results

__author__ = "Naveen Duhan"
