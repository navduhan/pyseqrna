#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA Command Builder Utilities

Helpers for turning tool configuration values and file paths into safe,
shell-quoted command strings.

Features:
    - Split INI option values such as ``--min-intronlen 30`` into argv tokens
    - Collect option tokens from a config section while skipping pipeline-managed keys and flags
    - Join argv tokens into a command string, quoting every token except shell operators

:Created: September 11, 2025
:Updated: October 2, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

import shlex
from typing import Any, Iterable, List, Mapping, Optional

# Tokens that must stay unquoted so ``bash -c`` treats them as shell syntax.
SHELL_OPERATORS = frozenset({"|", "||", "&&", ";", ">", ">>", "<", "2>", "2>>", "&>"})


def split_option(value: Any) -> List[str]:
    """
    Split one INI option value into argv tokens.

    Empty values and ``NA`` (any case) return an empty list.
    """
    if value is None:
        return []
    text = str(value).strip()
    if not text or text.upper() == "NA":
        return []
    return shlex.split(text)


def config_option_args(
    params: Optional[Mapping[str, Any]],
    skip_keys: Iterable[str] = (),
    skip_flags: Iterable[str] = (),
) -> List[str]:
    """
    Collect argv tokens from a tool config section.

    Only values that start with a flag (``-x`` or ``--long``) are used. Keys in
    ``skip_keys`` (such as ``index_dir`` or ``threads``) and values whose flag is
    in ``skip_flags`` (flags the pipeline sets itself) are ignored.
    """
    if not params:
        return []
    skip_keys = {str(key).lower() for key in skip_keys}
    skip_flags = set(skip_flags)
    args: List[str] = []
    for key, value in params.items():
        if str(key).lower() in skip_keys:
            continue
        tokens = split_option(value)
        if not tokens or not tokens[0].startswith("-"):
            continue
        if tokens[0] in skip_flags:
            continue
        args.extend(tokens)
    return args


def join_command(parts: Iterable[Any]) -> str:
    """
    Join argv tokens into one command string.

    Every token is shell-quoted except shell operators such as ``|`` and ``>``,
    so paths containing spaces or shell characters stay a single argument.
    """
    tokens = []
    for part in parts:
        text = str(part)
        tokens.append(text if text in SHELL_OPERATORS else shlex.quote(text))
    return " ".join(tokens)


__author__ = "Naveen Duhan"
