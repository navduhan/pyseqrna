#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA CLI Run-Configuration Loader

This module implements INI-based ``--config`` / ``-c`` pre-parsing, strict destination
verification, boolean parsing, type coercion, and ``argparse`` choice validation for
the PySeqRNA command-line interface.

Features:
    - Two-pass ``-c`` / ``--config`` pre-parsing before full CLI parsing
    - Strict validation against registered ``argparse.ArgumentParser`` action destinations
    - Case-insensitive choice normalization and explicit boolean string parsing
    - Clear ``SystemExit`` diagnostics for invalid keys, types, booleans, and choices

Configuration:
    - Accepts standard ``configparser`` INI files with ``[DEFAULT]`` and named sections.

Dependencies:
    - Python packages: argparse, configparser, typing

Classes / Functions / Exceptions:
    - preparse_run_config_path: Extract ``-c`` / ``--config`` from CLI tokens without failing on help.
    - parse_bool_string: Convert canonical boolean strings into ``bool`` values.
    - validate_action_choice: Validate and normalize coerced values against ``action.choices``.
    - coerce_action_value: Coerce raw INI string values according to an ``argparse.Action``.
    - ConfigLoaderMixin: Mixin providing run-configuration loading methods for ``ArgumentManager``.

:Created: October 16, 2024
:Updated: September 22, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import configparser
from typing import Any, Dict, Optional, Sequence


def preparse_run_config_path(argv: Optional[Sequence[str]] = None) -> Optional[str]:
    """
    Extract the ``-c`` / ``--config`` file path prior to full argument parsing.

    Args:
        argv: Optional CLI argument token sequence; defaults to ``sys.argv[1:]`` via ``argparse``.

    Returns:
        Optional[str]: Path to the INI run configuration file if supplied, otherwise ``None``.
    """
    pre_parser = argparse.ArgumentParser(add_help=False)
    pre_parser.add_argument("-c", "--config", dest="run_config", type=str, default=None)
    known, _ = pre_parser.parse_known_args(argv)
    return known.run_config


def parse_bool_string(
    value: Any,
    key: Optional[str] = None,
    section: Optional[str] = None,
    config_path: Optional[str] = None,
) -> bool:
    """
    Parse unambiguous boolean strings from INI configuration values.

    Args:
        value: Raw configuration value (boolean or string).
        key: Configuration key name for diagnostic reporting.
        section: INI section name for diagnostic reporting.
        config_path: Path to the configuration file for diagnostic reporting.

    Returns:
        bool: Parsed boolean value.

    Raises:
        SystemExit: If ``value`` is not a recognized boolean token.
    """
    if isinstance(value, bool):
        return value
    val = str(value).strip().lower()
    if val in ("true", "1", "yes", "y", "on"):
        return True
    if val in ("false", "0", "no", "n", "off"):
        return False
    raise SystemExit(
        f"Invalid boolean for config key '{key}' in section [{section}] of {config_path}: "
        f"{value!r}. Use true/false, yes/no, 1/0, or on/off."
    )


def validate_action_choice(
    value: Any,
    action: Optional[argparse.Action],
    key: Optional[str],
    section: Optional[str],
    config_path: Optional[str],
) -> Any:
    """
    Validate and case-normalize a coerced configuration value against ``action.choices``.

    Args:
        value: Coerced configuration value to check.
        action: Target ``argparse.Action`` defining allowed choices, if any.
        key: Configuration key name for error messages.
        section: INI section name for error messages.
        config_path: Configuration file path for error messages.

    Returns:
        Any: Validated value (normalized to the canonical choice casing when matched).

    Raises:
        SystemExit: If ``action.choices`` is defined and ``value`` does not match any choice.
    """
    if action is None or not action.choices:
        return value
    if value in action.choices:
        return value
    if isinstance(value, str):
        value_lower = value.lower()
        for choice in action.choices:
            if isinstance(choice, str) and choice.lower() == value_lower:
                return choice
    choices = ", ".join(map(str, action.choices))
    raise SystemExit(
        f"Invalid value for config key '{key}' in section [{section}] of {config_path}: "
        f"{value!r}. Allowed values: {choices}"
    )


def coerce_action_value(
    value: Any,
    action: Optional[argparse.Action],
    key: Optional[str] = None,
    section: Optional[str] = None,
    config_path: Optional[str] = None,
) -> Any:
    """
    Convert a raw INI string value to the Python type expected by an ``argparse.Action``.

    Args:
        value: Raw value read from ``configparser.ConfigParser``.
        action: Associated ``argparse.Action`` from the target parser.
        key: Configuration key name for error context.
        section: INI section name for error context.
        config_path: Configuration file path for error context.

    Returns:
        Any: Type-coerced and choice-validated Python value.

    Raises:
        SystemExit: If type conversion, boolean parsing, or choice validation fails.
    """
    if action is None:
        return value

    if isinstance(action, argparse._StoreTrueAction):
        coerced = parse_bool_string(value, key=key, section=section, config_path=config_path)
        return validate_action_choice(coerced, action, key, section, config_path)
    if isinstance(action, argparse._StoreFalseAction):
        coerced = not parse_bool_string(value, key=key, section=section, config_path=config_path)
        return validate_action_choice(coerced, action, key, section, config_path)
    if isinstance(action, argparse.BooleanOptionalAction):
        coerced = parse_bool_string(value, key=key, section=section, config_path=config_path)
        return validate_action_choice(coerced, action, key, section, config_path)

    if action.type is not None:
        try:
            coerced = action.type(value)
        except Exception as exc:
            raise SystemExit(
                f"Invalid value for config key '{key}' in section [{section}] of {config_path}: "
                f"{value!r} cannot be converted to {getattr(action.type, '__name__', action.type)}"
            ) from exc
        return validate_action_choice(coerced, action, key, section, config_path)

    return validate_action_choice(value, action, key, section, config_path)


class ConfigLoaderMixin:
    """
    Mixin providing INI run-configuration loading and validation methods for ``ArgumentManager``.
    """

    parser: argparse.ArgumentParser

    def _preparse_run_config(self) -> Optional[str]:
        """Pre-parse CLI arguments to locate an INI run configuration file."""
        return preparse_run_config_path()

    def _read_run_config(self, config_path: str) -> Dict[str, Any]:
        """
        Read an INI-style run configuration file and return a parser defaults dictionary.

        Args:
            config_path: Filesystem path to the INI configuration file.

        Returns:
            Dict[str, Any]: Mapping of validated ``argparse`` destinations to coerced default values.

        Raises:
            SystemExit: If the file cannot be read, contains unknown keys, or fails value validation.
        """
        parser_actions = {action.dest: action for action in self.parser._actions}
        config = configparser.ConfigParser()
        read_ok = config.read(config_path)
        if not read_ok:
            raise SystemExit(f"Failed to read config file: {config_path}")

        defaults: Dict[str, Any] = {}
        sections = ["DEFAULT"] + config.sections()
        for section in sections:
            for key, value in config.items(section):
                normalized_key = key.strip()
                if normalized_key not in parser_actions:
                    raise SystemExit(
                        f"Unknown config key '{normalized_key}' in section [{section}] of {config_path}. "
                        "Fix the key name or remove it; PySeqRNA does not ignore unknown production config keys."
                    )

                defaults[normalized_key] = self._coerce_value(
                    value,
                    parser_actions[normalized_key],
                    key=normalized_key,
                    section=section,
                    config_path=config_path,
                )

        defaults["run_config"] = config_path
        return defaults

    def _coerce_value(
        self,
        value: Any,
        action: Optional[argparse.Action],
        key: Optional[str] = None,
        section: Optional[str] = None,
        config_path: Optional[str] = None,
    ) -> Any:
        """Convert string config values to appropriate types based on an ``argparse`` action."""
        if action is None:
            return value

        if isinstance(action, argparse._StoreTrueAction):
            coerced = self._parse_bool(value, key=key, section=section, config_path=config_path)
            return self._validate_config_choice(coerced, action, key, section, config_path)
        if isinstance(action, argparse._StoreFalseAction):
            coerced = not self._parse_bool(value, key=key, section=section, config_path=config_path)
            return self._validate_config_choice(coerced, action, key, section, config_path)
        if isinstance(action, argparse.BooleanOptionalAction):
            coerced = self._parse_bool(value, key=key, section=section, config_path=config_path)
            return self._validate_config_choice(coerced, action, key, section, config_path)

        if action.type is not None:
            try:
                coerced = action.type(value)
            except Exception as exc:
                raise SystemExit(
                    f"Invalid value for config key '{key}' in section [{section}] of {config_path}: "
                    f"{value!r} cannot be converted to {getattr(action.type, '__name__', action.type)}"
                ) from exc
            return self._validate_config_choice(coerced, action, key, section, config_path)

        return self._validate_config_choice(value, action, key, section, config_path)

    def _validate_config_choice(
        self,
        value: Any,
        action: Optional[argparse.Action],
        key: Optional[str],
        section: Optional[str],
        config_path: Optional[str],
    ) -> Any:
        """Validate ``argparse`` choices for values loaded from an INI configuration file."""
        return validate_action_choice(value, action, key, section, config_path)

    def _parse_bool(
        self,
        value: Any,
        key: Optional[str] = None,
        section: Optional[str] = None,
        config_path: Optional[str] = None,
    ) -> bool:
        """Parse common boolean strings from INI configuration values."""
        return parse_bool_string(value, key=key, section=section, config_path=config_path)


__author__ = "Naveen Duhan"
