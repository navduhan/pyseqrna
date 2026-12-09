#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Modern CLI Help Formatter for PySeqRNA.

Provides a clean, two-column ``argparse`` help formatter with compact semantic metavars
(``INT``, ``FLOAT``, ``FILE``, ``DIR``, ``STR``, ``CHOICE``), automatic right-column
choice listings for long enumerations, single-switch boolean display (eliminating
``--no-skip-*`` double negatives), and responsive terminal width alignment.

:Created: October 18, 2024
:Updated: November 28, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import shutil
from typing import Any


class ModernHelpFormatter(argparse.RawDescriptionHelpFormatter):
    """
    Clean, modern two-column CLI help formatter for ``pyseqrna`` and all subcommands.
    """

    def __init__(
        self,
        prog: str,
        indent_increment: int = 2,
        max_help_position: int = 36,
        width: int | None = None,
    ) -> None:
        """Initialize ``ModernHelpFormatter`` with responsive 100-110 column alignment."""
        if width is None:
            term_cols = shutil.get_terminal_size(fallback=(104, 24)).columns
            width = min(max(term_cols, 98), 110)
        super().__init__(
            prog=prog,
            indent_increment=indent_increment,
            max_help_position=max_help_position,
            width=width,
        )

    def _compact_metavar(self, action: argparse.Action) -> str:
        """Infer a concise, readable metavar token instead of verbose UPPERCASE_DEST_NAMES."""
        if action.metavar is not None:
            return str(action.metavar)
        if action.choices is not None:
            joined = ",".join(str(c) for c in action.choices)
            if len(joined) <= 14:
                return f"{{{joined}}}"
            dest_low = action.dest.lower()
            if "stage" in dest_low or dest_low == "resume":
                return "STAGE"
            if "tool" in dest_low:
                return "TOOL"
            if "method" in dest_low or "norm" in dest_low:
                return "METHOD"
            if "mode" in dest_low or "source" in dest_low:
                return "MODE"
            return "CHOICE"

        if action.type is int:
            return "INT"
        if action.type is float:
            return "FLOAT"

        dest = action.dest.lower()
        if dest == "bams":
            return "BAM"
        if dest.endswith(("_dir", "outdir", "samples_path", "cache_dir", "param_dir")):
            return "DIR"
        if dest.endswith(
            (
                "_file",
                "counts",
                "matrix",
                "annotation",
                "gff",
                "reference_genome",
                "run_config",
                "_results",
                "_degs",
            )
        ):
            return "FILE"
        if dest.endswith("_time"):
            return "HH:MM:SS"
        return "STR"

    def _format_args(self, action: argparse.Action, default_metavar: str) -> str:
        """Format value placeholder(s) using compact semantic metavars."""
        compact = self._compact_metavar(action)
        if action.nargs is None:
            return compact
        if action.nargs == argparse.OPTIONAL:
            return f"[{compact}]"
        if action.nargs == argparse.ZERO_OR_MORE:
            return f"[{compact} ...]"
        if action.nargs == argparse.ONE_OR_MORE:
            return f"{compact} [{compact} ...]"
        return super()._format_args(action, compact)

    def _format_action_invocation(self, action: argparse.Action) -> str:
        """Render clean left-column option flags without redundant aliases or ``--no-*`` noise."""
        if not action.option_strings:
            return self._metavar_formatter(action, action.dest)(1)[0]

        if isinstance(action, argparse.BooleanOptionalAction):
            positives = [opt for opt in action.option_strings if not opt.startswith("--no-")]
            negatives = [opt for opt in action.option_strings if opt.startswith("--no-")]
            if action.default is False and positives:
                return positives[0]
            if action.default is True and negatives:
                return negatives[0]
            if action.default is None and positives and positives[0].startswith("--"):
                return f"--[no-]{positives[0][2:]}"

        opts = list(action.option_strings)
        if (
            len(opts) == 2
            and opts[0].startswith("--")
            and opts[1].startswith("--")
            and opts[0][2:].replace("-", "_") == opts[1][2:].replace("-", "_")
        ):
            opts = [opts[0]]

        if action.nargs == 0:
            return ", ".join(opts)

        args_string = self._format_args(action, action.dest.upper())
        # Prefer '-s, --long ARG' rather than '-s ARG, --long ARG'
        return f"{', '.join(opts)} {args_string}"

    def _expand_help(self, action: argparse.Action) -> str:
        """Append ``(choices: ...)`` cleanly in the description when choices were compacted."""
        rendered = super()._expand_help(action)
        if isinstance(action, argparse.BooleanOptionalAction) and action.default in (True, False):
            dup_suffix = f" (default: {action.default})"
            if rendered.endswith(dup_suffix):
                rendered = rendered[: -len(dup_suffix)]
        if action.nargs == 0 and action.default is False:
            for suffix in (" [default: False]", " (default: False)"):
                if rendered.endswith(suffix):
                    rendered = rendered[: -len(suffix)]
        if action.choices is not None and action.metavar is None:
            raw_joined = ",".join(str(c) for c in action.choices)
            if len(raw_joined) > 14 and "choices:" not in rendered.lower():
                seen_lower: set[str] = set()
                display_choices: list[str] = []
                for item in action.choices:
                    s = str(item)
                    if s.lower() not in seen_lower:
                        seen_lower.add(s.lower())
                        display_choices.append(s)
                joined = ", ".join(display_choices)
                rendered = f"{rendered} (choices: {joined})"
        return rendered


def make_modern_formatter(prog: str) -> Any:
    """Factory callable suitable for ``ArgumentParser(formatter_class=...)``."""
    return ModernHelpFormatter(prog)


__author__ = "Naveen Duhan"
