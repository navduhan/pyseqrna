"""
PySeqRNA Utilities Package

Lazy-loaded utility exports for the PySeqRNA package.
"""

from importlib import import_module
from typing import Any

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
}


def __getattr__(name: str) -> Any:
    if name in _LAZY_UTILS:
        mod_path, attr = _LAZY_UTILS[name]
        module = import_module(mod_path, __name__)
        value = getattr(module, attr)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__() -> list[str]:
    return sorted(set(globals().keys()) | set(__all__))
