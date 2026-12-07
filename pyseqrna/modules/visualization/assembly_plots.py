#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Transcript Assembly Visualization Mixin
=======================================

Summarizes per-sample and merged transcript assembly record counts produced by
StringTie GTF outputs in publication-ready bar charts.

Classes:
    AssemblyPlotsMixin - Mixin providing StringTie transcript assembly summary plots.

:Created: June 25, 2025
:Updated: June 30, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path
from typing import Dict, Optional, Union

import matplotlib.pyplot as plt
import numpy as np


class AssemblyPlotsMixin:
    """Mixin providing transcript assembly summary plots from StringTie GTF outputs."""

    @staticmethod
    def _count_gtf_transcripts(gtf_file: Path) -> int:
        """
        Count ``transcript`` feature lines in a StringTie GTF annotation file.

        Args:
            gtf_file: Path to a GTF file on disk.

        Returns:
            Total number of transcript feature records in the GTF.
        """
        with gtf_file.open(encoding="utf-8") as handle:
            return sum(1 for line in handle if "\ttranscript\t" in line)

    def _collect_stringtie_counts(self, transcript_dir: Path) -> Dict[str, int]:
        """
        Collect transcript record counts across per-sample and merged StringTie GTF files.

        Args:
            transcript_dir: Root directory containing ``stringtie_results/`` and optional ``stringtie_merged.gtf``.

        Returns:
            Ordered dictionary mapping sample names (and ``"Merged"``) to transcript counts.
        """
        sample_root = transcript_dir / "stringtie_results"
        if not sample_root.is_dir():
            return {}

        counts: Dict[str, int] = {}
        for gtf_file in sorted(sample_root.glob("*/*.gtf")):
            counts[gtf_file.parent.name] = self._count_gtf_transcripts(gtf_file)

        merged_gtf = transcript_dir / "stringtie_merged.gtf"
        if merged_gtf.is_file():
            counts["Merged"] = self._count_gtf_transcripts(merged_gtf)

        return counts

    def plot_stringtie_summary(self, transcript_dir: Union[str, Path]) -> Optional[str]:
        """
        Summarize transcript records emitted by StringTie for each sample and the merged assembly.

        Args:
            transcript_dir: Path to the transcript assembly output directory.

        Returns:
            Output PNG path when created, otherwise None.
        """
        transcript_dir = Path(transcript_dir)
        output_file = self._plot_output_file("Transcript_Assembly", "stringtie_transcript_summary.png")
        if self.dryrun:
            self.logger.info("DRY RUN: Would generate StringTie transcript summary at %s", output_file)
            return None

        counts = self._collect_stringtie_counts(transcript_dir)
        if not counts:
            return None

        self._apply_publication_style()
        labels, values = zip(*counts.items())
        fig_width = min(16, max(7, len(labels) * 0.48))
        fig, ax = plt.subplots(figsize=(fig_width, 4.2), dpi=300)
        colors = ["#E69F00" if label == "Merged" else "#0072B2" for label in labels]
        ax.bar(np.arange(len(labels)), values, color=colors, edgecolor="white")
        ax.set_xticks(np.arange(len(labels)))
        ax.set_xticklabels(labels, rotation=45, ha="right", fontsize=7)
        ax.set_ylabel("Transcript records")
        ax.set_title("StringTie assembly summary", pad=10)
        ax.grid(axis="y", alpha=0.3)
        self._style_axis(ax)
        self._save_figure(fig, output_file)
        return output_file


__all__ = ["AssemblyPlotsMixin"]

__author__ = "Naveen Duhan"
