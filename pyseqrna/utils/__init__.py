#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Utilities Package

This package provides core utility modules for the PySeqRNA package with lazy
PEP 562 attribute resolution.

Features:
    - LogManager: Logging management with colored output and file logging
    - CommandExecutor: Command execution management locally or on SLURM
    - FileManager: Comprehensive file and directory operations
    - InputProcessor: Input file processing and sample information
    - ResourceManager: System resource allocation and management
    - ConfigManager: Robust configuration management and validation
    - ParameterManager: Tool-specific parameter validation and loading
    - CheckpointManager: Pipeline stage execution checkpoints and state tracking
    - DryRunManager: Simulation and validation of pipeline operations
    - SupportedSpecies: Supported organisms information and cross-database resolution
    - PipelineConfig: Structured typed configuration sections for pipeline runs

:Created: May 20, 2021
:Updated: October 5, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from importlib import import_module
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .checkpoint_manager import CheckpointManager
    from .command_executor import CommandExecutor
    from .config_manager import ConfigManager
    from .dry_run_manager import DryRunManager
    from .file_manager import FileManager
    from .input_processor import InputProcessor
    from .log_manager import LogManager
    from .parameter_manager import ParameterManager
    from .pipeline_config import PipelineConfig
    from .resource_manager import ResourceManager
    from .slurm_worker import run_python_slurm_tasks
    from .supported_species import SupportedSpecies

__author__ = "Naveen Duhan"

__all__ = [
    "LogManager",
    "CommandExecutor",
    "FileManager",
    "InputProcessor",
    "ResourceManager",
    "ConfigManager",
    "ParameterManager",
    "CheckpointManager",
    "DryRunManager",
    "SupportedSpecies",
    "PipelineConfig",
    "run_python_slurm_tasks",
]

_LAZY_UTILS = {
    "LogManager": (".log_manager", "LogManager"),
    "CommandExecutor": (".command_executor", "CommandExecutor"),
    "FileManager": (".file_manager", "FileManager"),
    "InputProcessor": (".input_processor", "InputProcessor"),
    "ResourceManager": (".resource_manager", "ResourceManager"),
    "ConfigManager": (".config_manager", "ConfigManager"),
    "ParameterManager": (".parameter_manager", "ParameterManager"),
    "CheckpointManager": (".checkpoint_manager", "CheckpointManager"),
    "DryRunManager": (".dry_run_manager", "DryRunManager"),
    "SupportedSpecies": (".supported_species", "SupportedSpecies"),
    "PipelineConfig": (".pipeline_config", "PipelineConfig"),
    "run_python_slurm_tasks": (".slurm_worker", "run_python_slurm_tasks"),
}


def __getattr__(name: str) -> Any:
    """Lazily import and cache utility classes exposed in ``__all__``."""
    if name in _LAZY_UTILS:
        mod_path, attr = _LAZY_UTILS[name]
        module = import_module(mod_path, __name__)
        value = getattr(module, attr)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    """Return sorted module attribute names including lazily imported utilities."""
    return sorted(set(globals().keys()) | set(__all__))
