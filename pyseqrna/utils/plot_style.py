#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Scientific Visualization Axis and Style Utilities

Centralizes publication-ready Matplotlib axis styling across all PySeqRNA modules,
implementing outward left/bottom spine spacing, outward tick marks, accessible Okabe-Ito
defaults, and TrueType font embedding (Type 42) for editable vector PDF/PS exports.

Features:
    - Outward left and bottom spine offsets creating clean visual separation at the origin
    - Top and right spine removal to avoid cramped boxed-corner layouts
    - Standardized x/y tick padding and outward tick direction
    - Shared Matplotlib ``rcParams`` dictionary embedding editable TrueType PDF/PS fonts

Classes / Functions / Exceptions:
    - SCIENTIFIC_PUBLICATION_RC: Scoped Matplotlib ``rcParams`` dictionary for publication figures.
    - apply_scientific_axis_style: Apply outward spine spacing and tick styling to Cartesian axes.

:Created: March 14, 2026
:Updated: October 19, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from typing import Any, Dict, Iterable, Union

SCIENTIFIC_PUBLICATION_RC: Dict[Any, Any] = {
    "figure.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.edgecolor": "white",
    "savefig.transparent": False,
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.default": "regular",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.axisbelow": True,
    "xtick.direction": "out",
    "ytick.direction": "out",
    "legend.frameon": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "svg.fonttype": "none",
}


def apply_scientific_axis_style(
    axes: Union[Any, Iterable[Any]],
    spine_offset: float = 8.0,
    x_pad: float = 4.0,
    y_pad: float = 5.0,
    spine_color: str = "#333333",
    tick_color: str = "#333333",
    hide_top_right: bool = True,
) -> None:
    """
    Apply scientific-visualization spine spacing and tick formatting to one or more axes.

    Offsets visible ``left`` and ``bottom`` spines outward so the x- and y-axis lines have a
    clean visual gap instead of meeting in a cramped boxed corner, while keeping hidden spines
    untouched.

    Args:
        axes: A single Matplotlib ``Axes`` instance or an iterable of ``Axes`` objects.
        spine_offset: Outward offset in points applied to visible ``left`` and ``bottom`` spines.
        x_pad: Padding in points between x-axis tick marks and tick labels.
        y_pad: Padding in points between y-axis tick marks and tick labels.
        spine_color: Stroke color for visible left and bottom axis spines.
        tick_color: Color applied to tick marks and tick labels.
        hide_top_right: Whether to hide ``top`` and ``right`` spines.
    """
    ax_list: list[Any]
    if hasattr(axes, "spines"):
        ax_list = [axes]
    else:
        ax_list = [ax for ax in axes if hasattr(ax, "spines")]

    for ax in ax_list:
        if hide_top_right:
            if "top" in ax.spines:
                ax.spines["top"].set_visible(False)
            if "right" in ax.spines:
                ax.spines["right"].set_visible(False)

        y_label_props = [
            (
                lbl.get_rotation(),
                lbl.get_horizontalalignment(),
                lbl.get_verticalalignment(),
                lbl.get_rotation_mode(),
            )
            for lbl in ax.xaxis.axes.yaxis.majorTicks
            for lbl in (lbl.label1,)
        ]
        if "left" in ax.spines and ax.spines["left"].get_visible():
            ax.spines["left"].set_position(("outward", float(spine_offset)))
            ax.spines["left"].set_color(spine_color)
            has_y_ticks = len(ax.get_yticks()) > 0
            ax.tick_params(
                axis="y",
                left=has_y_ticks,
                direction="out",
                length=3.5 if has_y_ticks else 0.0,
                width=0.8,
                pad=float(y_pad),
                colors=tick_color,
            )
        else:
            ax.tick_params(axis="y", colors=tick_color)
        for tick, (rot, ha, va, rmode) in zip(ax.yaxis.majorTicks, y_label_props):
            if rot != 0:
                tick.label1.set_rotation(rot)
                tick.label1.set_horizontalalignment(ha)
                tick.label1.set_verticalalignment(va)
                tick.label1.set_rotation_mode(rmode)

        x_label_props = [
            (
                tick.label1.get_rotation(),
                tick.label1.get_horizontalalignment(),
                tick.label1.get_verticalalignment(),
                tick.label1.get_rotation_mode(),
            )
            for tick in ax.xaxis.majorTicks
        ]
        if "bottom" in ax.spines and ax.spines["bottom"].get_visible():
            ax.spines["bottom"].set_position(("outward", float(spine_offset)))
            ax.spines["bottom"].set_color(spine_color)
            has_x_ticks = len(ax.get_xticks()) > 0
            ax.tick_params(
                axis="x",
                bottom=has_x_ticks,
                direction="out",
                length=3.5 if has_x_ticks else 0.0,
                width=0.8,
                pad=float(x_pad),
                colors=tick_color,
            )
        else:
            ax.tick_params(axis="x", colors=tick_color)
        for tick, (rot, ha, va, rmode) in zip(ax.xaxis.majorTicks, x_label_props):
            if rot != 0:
                tick.label1.set_rotation(rot)
                tick.label1.set_horizontalalignment(ha)
                tick.label1.set_verticalalignment(va)
                tick.label1.set_rotation_mode(rmode)


__all__ = [
    "SCIENTIFIC_PUBLICATION_RC",
    "apply_scientific_axis_style",
]

__author__ = "Naveen Duhan"
