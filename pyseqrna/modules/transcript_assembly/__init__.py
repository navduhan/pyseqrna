#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Transcript Assembly Module

This module provides transcript assembly support for aligned RNA-seq BAM files.
The first supported assembler is StringTie, which can perform reference-guided
per-sample transcript assembly and optionally merge assemblies across samples.

Functions:
    get_available_transcript_assemblers: Return supported assembler names.
    create_transcript_assembler: Factory for assembler implementations.

:Created: June 12, 2025
:Updated: June 17, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from typing import Any, Dict, List, Mapping, Optional

from .base import BaseTranscriptAssembler, TranscriptAssemblyError
from .stringtie import StringTieAssembler

AVAILABLE_TRANSCRIPT_ASSEMBLERS = {
    "stringtie": StringTieAssembler,
}


def get_available_transcript_assemblers() -> List[str]:
    """Return the list of supported transcript assemblers."""
    return list(AVAILABLE_TRANSCRIPT_ASSEMBLERS.keys())


def create_transcript_assembler(
    assembler_name: str,
    bam_dict: Mapping[str, Any],
    annotation_file: str,
    out_dir: str,
    param_dir: Optional[str] = None,
    slurm: bool = False,
    dryrun: bool = False,
    job_id: Optional[str] = None,
    cpu_threads: Optional[int] = None,
    memory: Optional[int] = None,
    logger: Optional[Any] = None,
    dry_run_manager: Optional[Any] = None,
    **kwargs: Any,
) -> BaseTranscriptAssembler:
    """
    Create a transcript assembler instance.

    Args:
        assembler_name: Name of assembler to create.
        bam_dict: Sample-to-BAM mapping.
        annotation_file: GFF/GTF annotation file.
        out_dir: Output directory.
        param_dir: Optional directory containing tool parameter files.
        slurm: Whether to submit jobs to SLURM.
        dryrun: Whether to simulate execution.
        job_id: Optional SLURM dependency job ID.
        cpu_threads: CPU threads per task.
        memory: Memory in GB.
        logger: Logger instance.
        dry_run_manager: Dry-run manager instance.
        **kwargs: Tool-specific options.

    Returns:
        BaseTranscriptAssembler: Configured assembler instance.

    Raises:
        ValueError: If assembler_name is unsupported.
    """
    key = str(assembler_name).lower()
    if key not in AVAILABLE_TRANSCRIPT_ASSEMBLERS:
        available = ", ".join(AVAILABLE_TRANSCRIPT_ASSEMBLERS)
        raise ValueError(f"Unsupported transcript assembler: {assembler_name}. Available: {available}")

    return AVAILABLE_TRANSCRIPT_ASSEMBLERS[key](
        bam_dict=bam_dict,
        annotation_file=annotation_file,
        out_dir=out_dir,
        param_dir=param_dir,
        slurm=slurm,
        dryrun=dryrun,
        job_id=job_id,
        cpu_threads=cpu_threads,
        memory=memory,
        logger=logger,
        dry_run_manager=dry_run_manager,
        **kwargs,
    )


__all__ = [
    "BaseTranscriptAssembler",
    "TranscriptAssemblyError",
    "StringTieAssembler",
    "create_transcript_assembler",
    "get_available_transcript_assemblers",
]

__author__ = "Naveen Duhan"
