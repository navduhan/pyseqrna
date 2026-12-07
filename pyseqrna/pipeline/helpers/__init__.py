#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Pipeline Helpers Subpackage

This subpackage provides focused, single-responsibility helper mixins composed by
``Pipeline`` for multimapped gene group (MMG) differential expression, SLURM resource
and run-record management, checkpoint/resume orchestration, and parameter/stage/input
validation.

Features:
    - Joint-transcriptome MMG differential expression, filtering, and DEG-MMG FASTA subsetting
    - SLURM array resource sizing, job waiting, and structured reproducibility run records
    - Checkpoint prerequisite recovery, stage rerun policies, and pre-stage input readiness
    - Initialization parameter validation, stage output verification, and paired-end detection

Classes / Functions / Exceptions:
    - MMGDiffExpMixin: Multimapped gene group differential expression and FASTA export helpers.
    - SlurmHelpersMixin: SLURM configuration, resource sizing, job polling, and run records.
    - CheckpointResumeMixin: Checkpoint recovery, resume validation, and stage readiness helpers.
    - ValidationHelpersMixin: Parameter, output file, and paired-end read validation helpers.

:Created: December 14, 2025
:Updated: November 16, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from .checkpoint_resume import CheckpointResumeMixin
from .mmg_diffexp import MMGDiffExpMixin
from .slurm_helpers import SlurmHelpersMixin
from .validation_helpers import ValidationHelpersMixin

__all__ = [
    "CheckpointResumeMixin",
    "MMGDiffExpMixin",
    "SlurmHelpersMixin",
    "ValidationHelpersMixin",
]

__author__ = "Naveen Duhan"
