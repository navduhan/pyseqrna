#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Base Transcript Assembly Module

This module defines the shared interface for transcript assembly tools used by
PySeqRNA. It manages BAM input validation, output directories, resource-aware
command execution, and dry-run integration.

Classes:
    TranscriptAssemblyError: Exception raised for transcript assembly failures.
    BaseTranscriptAssembler: Abstract base class for transcript assemblers.

:Created: June 12, 2025
:Updated: June 17, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import shutil
from abc import ABC, abstractmethod
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple, Union

from pyseqrna.utils.command_executor import CommandExecutor
from pyseqrna.utils.config_manager import ConfigManager
from pyseqrna.utils.dry_run_manager import DryRunManager
from pyseqrna.utils.file_manager import FileManager
from pyseqrna.utils.log_manager import LogManager
from pyseqrna.utils.resource_manager import ResourceManager


class TranscriptAssemblyError(Exception):
    """Custom exception for transcript assembly failures."""


class BaseTranscriptAssembler(ABC):
    """Abstract base class for transcript assembly tools."""

    def __init__(
        self,
        bam_dict: Dict[str, Any],
        annotation_file: str,
        out_dir: str,
        param_dir: Optional[str] = None,
        slurm: bool = False,
        dryrun: bool = False,
        job_id: Optional[str] = None,
        cpu_threads: Optional[int] = None,
        memory: Optional[int] = None,
        logger: Optional[Any] = None,
        dry_run_manager: Optional[DryRunManager] = None,
        slurm_config: Optional[Dict[str, str]] = None,
        local_jobs: int = 1,
        **kwargs: Any,
    ) -> None:
        """Initialize common transcript assembly settings."""
        if logger is None:
            log_manager = LogManager()
            self.logger = log_manager.logger
        else:
            self.logger = logger

        self.tool_name = self.__class__.__name__.replace("Assembler", "").lower()
        self.file_manager = FileManager(logger=self.logger)
        self.command_executor = CommandExecutor(logger=self.logger)
        self.config_manager = ConfigManager(logger=self.logger)
        self.resource_manager = ResourceManager(logger=self.logger)

        self.bam_dict = bam_dict
        self.annotation_file = annotation_file
        self.out_dir = Path(out_dir)
        self.param_dir = param_dir
        self.slurm = bool(slurm)
        self.dryrun = bool(dryrun)
        self.job_id = job_id or ""
        self.memory = int(memory or self.resource_manager.get_memory_gb(0.6))
        self.slurm_config = slurm_config or {}
        self.local_jobs = max(1, int(local_jobs or 1))
        self.dry_run_manager = dry_run_manager or DryRunManager(enabled=dryrun, logger=self.logger)
        self.cpu_threads = self.resource_manager.resolve_threads(cpu_threads or 1)

        for key, value in kwargs.items():
            setattr(self, key, value)

        self._validate_inputs()

    def _validate_inputs(self) -> None:
        """Validate BAM and annotation inputs."""
        if not self.bam_dict:
            raise TranscriptAssemblyError("BAM dictionary cannot be empty")
        if not self.annotation_file:
            raise TranscriptAssemblyError("Annotation file is required for transcript assembly")
        if not self.file_manager.verify_files_exist(self.annotation_file):
            raise TranscriptAssemblyError(f"Annotation file not found: {self.annotation_file}")

        if self.dryrun:
            self.logger.info("DRYRUN: Skipping BAM existence validation for transcript assembly")
            return

        missing = []
        for sample_id, sample_info in self.bam_dict.items():
            bam_path = self._extract_bam_path(sample_info)
            if not self.file_manager.verify_files_exist(bam_path):
                missing.append(f"{sample_id}: {bam_path}")

        if missing:
            raise TranscriptAssemblyError(f"Missing BAM files for transcript assembly: {missing}")

    def _extract_bam_path(self, sample_info: Union[str, List[str], Tuple[str, ...], Dict[str, str]]) -> str:
        """Extract a BAM path from common PySeqRNA alignment metadata shapes."""
        if isinstance(sample_info, dict):
            bam_path = sample_info.get("bam") or sample_info.get("prepared_bam")
            if bam_path:
                return str(bam_path)
        if isinstance(sample_info, (list, tuple)):
            for value in reversed(sample_info):
                if isinstance(value, str) and value.endswith(".bam"):
                    return value
            if sample_info:
                return str(sample_info[-1])
        if isinstance(sample_info, str):
            return sample_info
        raise TranscriptAssemblyError(f"Could not extract BAM path from sample info: {sample_info!r}")

    def load_config(self, default_config_name: str) -> Dict[str, Any]:
        """Load a tool-specific parameter file."""
        if self.param_dir:
            self.logger.info(f"Attempting to load tool config from user path: {self.param_dir}")
            return self.config_manager.read_tool_config(default_config_name, self.param_dir)
        self.logger.info(f"Loading default tool config: {default_config_name}")
        return self.config_manager.read_tool_config(default_config_name, None)

    def _find_executable(self, executable_name: str) -> str:
        """Return an executable path or allow dry-run command construction."""
        executable = shutil.which(executable_name)
        if executable:
            return executable
        if self.dryrun:
            self.logger.warning("%s executable not found in PATH; continuing in dry-run mode", executable_name)
            return executable_name
        raise TranscriptAssemblyError(f"{executable_name} executable not found in PATH")

    def _execute_commands(self, commands: Dict[str, str], tool_name: str, outdir: Path) -> Dict[str, str]:
        """Execute sample-level commands locally, through SLURM, or as dry-run simulations."""
        if self.dry_run_manager and self.dry_run_manager.is_enabled():
            self.dry_run_manager.simulate_command_execution(
                stage_name=tool_name,
                commands=commands,
                execution_type="slurm" if self.slurm else "local",
            )
            return {}

        if self.slurm:
            return self.command_executor.execute_slurm(
                commands=commands,
                tool_name=tool_name,
                job_name=tool_name,
                outdir=str(outdir),
                dependency=self.job_id,
                slurm_config=self.slurm_config,
            )

        results = self.command_executor.execute_local(
            commands=commands,
            tool_name=tool_name,
            outdir=str(outdir),
            max_workers=self.local_jobs,
        )
        failed = [sample for sample, ok in results.items() if not ok]
        if failed:
            raise TranscriptAssemblyError(f"{tool_name} failed for sample(s): {', '.join(failed)}")
        return {}

    @abstractmethod
    def run(self) -> Dict[str, Any]:
        """Run transcript assembly and return output metadata."""

__author__ = "Naveen Duhan"
