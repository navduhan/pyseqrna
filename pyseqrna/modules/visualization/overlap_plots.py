#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Set Overlap and Intersection Visualization Mixin
================================================

Generates 2-way, 3-way, and 4-way Venn diagrams (supporting total or split
up/down DEG counts) and matrix-style UpSet intersection summaries across
multi-sheet filtered DEG/MMG Excel workbooks.

Classes:
    OverlapPlotsMixin - Mixin providing Venn diagram and UpSet plot generation.

:Created: September 17, 2024
:Updated: August 12, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from itertools import chain
from pathlib import Path
from typing import TYPE_CHECKING, Dict, List, Optional, Sequence, Tuple, Union

from matplotlib.axes import Axes
from matplotlib.figure import Figure
import matplotlib.patches as patches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .base import VisualizationError

if TYPE_CHECKING:
    from .base import BaseVisualizer

    _MixinBase = BaseVisualizer
else:
    _MixinBase = object


class OverlapPlotsMixin(_MixinBase):
    """Mixin providing multi-comparison Venn diagrams and UpSet intersection summaries."""

    def _insert_ellipse(
        self,
        ax: Axes,
        x: float,
        y: float,
        width: float,
        height: float,
        angle: float,
        color: Sequence[float],
    ) -> None:
        """Draw a single translucent ellipse patch onto a Venn diagram axis."""
        rgba = (float(color[0]), float(color[1]), float(color[2]), float(color[3]))
        ellipse = patches.Ellipse(
            xy=(x, y),
            width=width,
            height=height,
            angle=angle,
            linewidth=2,
            edgecolor="#333333",
            facecolor=rgba,
        )
        ax.add_patch(ellipse)

    def _insert_text(
        self,
        ax: Axes,
        x: float,
        y: float,
        text: str,
        fontsize: int = 12,
        color: str = "black",
        ha: str = "center",
        va: str = "center",
        fontweight: Union[str, int] = 600,
    ) -> None:
        """Render aligned count or legend text at normalized Venn diagram coordinates."""
        ax.text(
            x,
            y,
            text,
            horizontalalignment=ha,
            verticalalignment=va,
            fontsize=fontsize,
            fontweight=fontweight,
            color=color,
        )

    def _generate_gene_collection(self, data: List[pd.Series]) -> Dict[str, set]:
        """Compute exact bitmask-keyed exclusive intersection sets across comparison gene series."""
        gene_sets = [set(pd.Series(values).dropna().astype(str)) for values in data]
        all_genes = set(chain(*gene_sets)) if gene_sets else set()
        collections: Dict[str, set] = {}

        for index in range(1, 2 ** len(gene_sets)):
            key = bin(index).split("0b")[-1].zfill(len(gene_sets))
            value = set(all_genes)
            for set_index, genes in enumerate(gene_sets):
                if key[set_index] == "1":
                    value &= genes
                else:
                    value -= genes
            collections[key] = value

        return collections

    def _read_venn_sets(
        self,
        deg_file: Union[str, Path, pd.ExcelFile],
        comparisons: List[str],
        fold: float = 2,
    ) -> Tuple[List[pd.Series], List[pd.Series], List[pd.Series]]:
        """Read total, up-regulated, and down-regulated feature sets from filtered Excel sheets."""
        all_sets: List[pd.Series] = []
        up_sets: List[pd.Series] = []
        down_sets: List[pd.Series] = []
        threshold = float(np.log2(max(float(fold), 1e-12)))

        for comparison in comparisons:
            df = pd.read_excel(deg_file, sheet_name=comparison)
            if df.empty and len(df.columns) == 0:
                empty_series = pd.Series([], dtype=str)
                all_sets.append(empty_series)
                up_sets.append(empty_series)
                down_sets.append(empty_series)
                continue

            id_col = self._identifier_column(df)
            if id_col is None:
                raise VisualizationError(f"Gene/MMG identifier column not found in sheet {comparison}")

            logfc_col = f"logFC({comparison})"
            if logfc_col not in df.columns and f"log2FoldChange({comparison})" in df.columns:
                logfc_col = f"log2FoldChange({comparison})"
            if logfc_col not in df.columns:
                logfc_candidates = [
                    col for col in df.columns if str(col).split("(", 1)[0].strip().lower() in {"logfc", "log2foldchange"}
                ]
                if not logfc_candidates:
                    raise VisualizationError(f"logFC column not found in sheet {comparison}")
                logfc_col = str(logfc_candidates[0])

            logfc_vals = np.asarray(pd.to_numeric(df[logfc_col], errors="coerce"), dtype=float)
            id_series = pd.Series(df[id_col])
            genes = id_series.dropna().astype(str)
            up_mask = np.isfinite(logfc_vals) & (logfc_vals >= threshold)
            down_mask = np.isfinite(logfc_vals) & (logfc_vals <= -threshold)
            all_sets.append(genes)
            up_sets.append(id_series.iloc[np.flatnonzero(up_mask)].dropna().astype(str))
            down_sets.append(id_series.iloc[np.flatnonzero(down_mask)].dropna().astype(str))

        return all_sets, up_sets, down_sets

    def _draw_venn(
        self,
        all_sets: List[pd.Series],
        up_sets: List[pd.Series],
        down_sets: List[pd.Series],
        comparisons: List[str],
        deg_label: str,
        fontsize: int,
        figsize: Tuple[int, int],
        dpi: int,
    ) -> Figure:
        """Render a 2-way, 3-way, or 4-way Venn diagram figure from prepared gene sets."""
        n_comparisons = len(comparisons)
        if n_comparisons not in {2, 3, 4}:
            raise VisualizationError("Venn diagrams require 2 to 4 comparisons")

        labels_total = self._generate_gene_collection(all_sets)
        labels_up = self._generate_gene_collection(up_sets)
        labels_down = self._generate_gene_collection(down_sets)

        self._apply_publication_style()
        fig = plt.figure(figsize=figsize, dpi=dpi)
        ax = fig.add_subplot(111, aspect="equal")
        ax.set_axis_off()
        ax.set_ylim(bottom=0.0, top=1.0)
        ax.set_xlim(left=0.0, right=1.0)

        colors = [self.defaultColors[i] for i in range(n_comparisons)]
        if n_comparisons == 4:
            ellipse_points = [
                (0.350, 0.400, 0.72, 0.45, 140.0),
                (0.450, 0.500, 0.72, 0.45, 140.0),
                (0.544, 0.500, 0.72, 0.45, 40.0),
                (0.644, 0.400, 0.72, 0.45, 40.0),
            ]
            data_points = [
                (0.85, 0.42),
                (0.66, 0.72),
                (0.77, 0.59),
                (0.32, 0.72),
                (0.69, 0.30),
                (0.50, 0.66),
                (0.65, 0.50),
                (0.14, 0.42),
                (0.50, 0.17),
                (0.30, 0.30),
                (0.382, 0.258),
                (0.23, 0.59),
                (0.612, 0.258),
                (0.35, 0.50),
                (0.50, 0.38),
            ]
            label_keys = [
                "0001",
                "0010",
                "0011",
                "0100",
                "0101",
                "0110",
                "0111",
                "1000",
                "1001",
                "1010",
                "1011",
                "1100",
                "1101",
                "1110",
                "1111",
            ]
            legend_points = [
                (0.13, 0.18, "right", "center"),
                (0.18, 0.83, "right", "bottom"),
                (0.82, 0.83, "left", "bottom"),
                (0.87, 0.18, "left", "top"),
            ]
        elif n_comparisons == 3:
            ellipse_points = [
                (0.333, 0.633, 0.5, 0.5, 0.0),
                (0.666, 0.633, 0.5, 0.5, 0.0),
                (0.500, 0.310, 0.5, 0.5, 0.0),
            ]
            data_points = [
                (0.50, 0.27),
                (0.73, 0.65),
                (0.61, 0.46),
                (0.27, 0.65),
                (0.39, 0.46),
                (0.50, 0.65),
                (0.50, 0.51),
            ]
            label_keys = ["001", "010", "011", "100", "101", "110", "111"]
            legend_points = [
                (0.15, 0.87, "right", "bottom"),
                (0.85, 0.87, "left", "bottom"),
                (0.50, 0.02, "center", "top"),
            ]
        else:
            ellipse_points = [(0.375, 0.3, 0.5, 0.5, 0.0), (0.625, 0.3, 0.5, 0.5, 0.0)]
            data_points = [(0.74, 0.30), (0.26, 0.30), (0.50, 0.30)]
            label_keys = ["01", "10", "11"]
            legend_points = [(0.20, 0.56, "right", "bottom"), (0.80, 0.56, "left", "bottom")]

        for ellipse, color in zip(ellipse_points, colors):
            self._insert_ellipse(ax, *ellipse, color)

        pair_dy = 0.025 if n_comparisons == 4 else 0.035
        for (x_coord, y_coord), key in zip(data_points, label_keys):
            region_fs = (
                max(fontsize - 2, 9) if (n_comparisons == 4 and key in {"1011", "1101"} and deg_label != "total") else fontsize
            )
            if deg_label == "total":
                self._insert_text(
                    ax, x_coord, y_coord, str(len(labels_total.get(key, set()))), fontsize=fontsize, color="#005AB5"
                )
            else:
                self._insert_text(
                    ax, x_coord, y_coord, str(len(labels_up.get(key, set()))), fontsize=region_fs, color="#005AB5"
                )
                self._insert_text(
                    ax, x_coord, y_coord - pair_dy, str(len(labels_down.get(key, set()))), fontsize=region_fs, color="#DC3220"
                )

        for comparison, (x_coord, y_coord, ha, va) in zip(comparisons, legend_points):
            self._insert_text(ax, x_coord, y_coord, comparison, fontsize=fontsize, ha=ha, va=va)

        if deg_label != "total":
            self._insert_text(ax, 0.02, 0.97, "Up", fontsize=max(fontsize - 2, 8), color="#005AB5", ha="left")
            self._insert_text(ax, 0.02, 0.92, "Down", fontsize=max(fontsize - 2, 8), color="#DC3220", ha="left")

        fig.tight_layout()
        return fig

    def _comparison_batches(
        self,
        available_comparisons: List[str],
        requested_comparisons: Optional[List[str]] = None,
    ) -> List[List[str]]:
        """Partition comparisons into Venn-compatible batches of 2 to 4 sheets."""
        if requested_comparisons:
            selected = [comp for comp in requested_comparisons if comp in available_comparisons]
            return [selected] if 2 <= len(selected) <= 4 else []

        return [
            available_comparisons[index : index + 4]
            for index in range(0, len(available_comparisons), 4)
            if len(available_comparisons[index : index + 4]) >= 2
        ]

    def plot_venn(
        self,
        deg_file: Union[str, Path],
        comparisons: Optional[List[str]] = None,
        fold: float = 2,
        deg_label: str = "updown",
        fontsize: int = 12,
        figsize: Tuple[int, int] = (10, 10),
        dpi: int = 300,
        prefix: str = "",
    ) -> List[str]:
        """
        Create 2-, 3-, or 4-way Venn diagrams across sheets of a filtered DEG/MMG workbook.

        Args:
            deg_file: Path to an Excel workbook with one sheet per comparison.
            comparisons: Optional explicit list of 2 to 4 comparison sheet names.
            fold: Linear fold-change cutoff distinguishing up- and down-regulated sets.
            deg_label: Either ``"updown"`` (separate Up/Down counts) or ``"total"``.
            fontsize: Base font size for region counts and comparison titles.
            figsize: Figure dimensions ``(width, height)`` in inches.
            dpi: Figure rendering resolution in dots per inch.
            prefix: Optional filename prefix for saved figures.

        Returns:
            List of written PNG file paths.
        """
        if self.logger:
            self.logger.info("Starting Venn plot generation.")

        deg_file = Path(deg_file)
        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate Venn plots from {deg_file}")
            return []
        if not deg_file.exists():
            if self.logger:
                self.logger.warning(f"Filtered DEG file not found for Venn plots: {deg_file}")
            return []

        try:
            with pd.ExcelFile(deg_file) as xls:
                available = [str(s) for s in xls.sheet_names]
                batches = self._comparison_batches(available, comparisons)
                if not batches:
                    if self.logger:
                        self.logger.warning("Venn plots require 2 to 4 available comparisons.")
                    return []

                output_files: List[str] = []
                for batch_index, batch in enumerate(batches, start=1):
                    all_sets, up_sets, down_sets = self._read_venn_sets(xls, batch, fold=fold)
                    batch_name = "_".join(self._safe_plot_name(comp) for comp in batch)
                    output_file = self._plot_output_file("Venn_Plots", f"{prefix}Venn_{batch_index}_{batch_name}.png")
                    fig = self._draw_venn(
                        all_sets=all_sets,
                        up_sets=up_sets,
                        down_sets=down_sets,
                        comparisons=batch,
                        deg_label=deg_label,
                        fontsize=fontsize,
                        figsize=figsize,
                        dpi=dpi,
                    )
                    self._save_figure(fig, output_file)
                    output_files.append(output_file)
                    if self.logger:
                        self.logger.info(f"Venn plot saved to {output_file}")

            return output_files

        except Exception as exc:
            if self.logger:
                self.logger.error(f"Error generating Venn plots: {exc}")
            return []

    def plot_upset(
        self,
        deg_file: Union[str, Path],
        fold: float = 2,
        min_intersection: int = 1,
        max_intersections: int = 30,
        prefix: str = "",
    ) -> Optional[str]:
        """
        Create a matrix-style UpSet summary plot of exact DEG/MMG set intersections.

        Args:
            deg_file: Path to an Excel workbook with one sheet per comparison.
            fold: Preserved fold-change parameter for API compatibility.
            min_intersection: Minimum intersection cardinality required for display.
            max_intersections: Maximum number of top intersections plotted.
            prefix: Optional filename prefix for the saved figure.

        Returns:
            Output PNG path when created, otherwise None.
        """
        _ = fold
        if self.logger:
            self.logger.info("Starting UpSet-style intersection summary generation.")

        deg_file = Path(deg_file)
        if self.dryrun:
            self.logger.info(f"DRY RUN: Would generate UpSet-style plot from {deg_file}")
            return None
        if not deg_file.exists():
            return None

        fig = None
        try:
            self._apply_publication_style()
            gene_membership: Dict[str, set] = {}
            id_label = "DEGs"
            with pd.ExcelFile(deg_file) as xls:
                comparisons = [str(s) for s in xls.sheet_names]
                if len(comparisons) < 2:
                    return None
                set_sizes = {comparison: 0 for comparison in comparisons}
                for comparison in comparisons:
                    df = pd.read_excel(xls, sheet_name=comparison, usecols=lambda col: col in {"MMG", "Gene"})
                    id_col = self._identifier_column(df)
                    if id_col is None:
                        continue
                    id_label = "MMGs" if id_col == "MMG" else "DEGs"
                    genes = set(pd.Series(df[id_col]).dropna().astype(str))
                    set_sizes[comparison] = len(genes)
                    for gene in genes:
                        gene_membership.setdefault(gene, set()).add(comparison)

            intersection_counts: Dict[Tuple[str, ...], int] = {}
            for members in gene_membership.values():
                if members:
                    key = tuple(sorted(members))
                    intersection_counts[key] = intersection_counts.get(key, 0) + 1

            if not intersection_counts:
                return None

            top_items = [
                item
                for item in sorted(intersection_counts.items(), key=lambda item: item[1], reverse=True)
                if item[1] >= max(1, int(min_intersection))
            ][: max(1, int(max_intersections))]
            if not top_items:
                self.logger.info("No UpSet intersections met the minimum size of %d", min_intersection)
                return None

            counts = np.array([count for _, count in top_items])
            active_comparisons = sorted(
                set(chain.from_iterable(key for key, _ in top_items)),
                key=lambda item: set_sizes.get(item, 0),
                reverse=True,
            )
            if not active_comparisons:
                return None

            fig_width = min(22, max(11, len(top_items) * 0.48 + 4))
            fig_height = min(18, max(8, len(active_comparisons) * 0.34 + 4))
            fig = plt.figure(figsize=(fig_width, fig_height), dpi=300)
            grid = fig.add_gridspec(
                nrows=2,
                ncols=2,
                width_ratios=(1.8, max(5, len(top_items) * 0.36)),
                height_ratios=(2.4, max(3, len(active_comparisons) * 0.28)),
                hspace=0.05,
                wspace=0.04,
            )
            ax_empty = fig.add_subplot(grid[0, 0])
            ax_bar = fig.add_subplot(grid[0, 1])
            ax_sets = fig.add_subplot(grid[1, 0])
            ax_matrix = fig.add_subplot(grid[1, 1], sharex=ax_bar)
            ax_empty.axis("off")

            x_positions = np.arange(len(top_items))
            ax_bar.bar(x_positions, counts, color="#E69F00", width=0.75)
            ax_bar.set_ylabel("Intersection size")
            ax_bar.set_title(f"Top {id_label} Intersections (top {len(top_items)})", pad=12)
            ax_bar.set_xticks([])
            ax_bar.spines["bottom"].set_visible(False)
            self._style_axis(ax_bar)
            for x_coord, count in zip(x_positions, counts):
                ax_bar.text(x_coord, count, str(int(count)), ha="center", va="bottom", fontsize=7, color="#333333")

            y_positions = np.arange(len(active_comparisons))
            set_values = [set_sizes.get(comparison, 0) for comparison in active_comparisons]
            ax_sets.barh(y_positions, set_values, color="#56B4E9", height=0.62)
            ax_sets.set_yticks(y_positions)
            ax_sets.set_yticklabels(active_comparisons, fontsize=8)
            ax_sets.invert_xaxis()
            ax_sets.invert_yaxis()
            ax_sets.set_xlabel(f"{id_label} per comparison")
            self._style_axis(ax_sets)
            ax_sets.grid(axis="x", alpha=0.25)
            ax_sets.grid(axis="y", visible=False)

            active_color, inactive_color, line_color = "#0072B2", "#D7D7D7", "#4D4D4D"
            for x_coord, (members, _) in zip(x_positions, top_items):
                member_set = set(members)
                active_rows = []
                for y_coord, comparison in zip(y_positions, active_comparisons):
                    is_active = comparison in member_set
                    ax_matrix.scatter(
                        x_coord,
                        y_coord,
                        s=68 if is_active else 42,
                        facecolor=active_color if is_active else inactive_color,
                        edgecolor=active_color if is_active else "white",
                        linewidth=0.8,
                        zorder=3 if is_active else 2,
                    )
                    if is_active:
                        active_rows.append(y_coord)
                if len(active_rows) > 1:
                    ax_matrix.plot(
                        [x_coord, x_coord], [min(active_rows), max(active_rows)], color=line_color, lw=1.1, zorder=1
                    )

            ax_matrix.set_yticks(y_positions)
            ax_matrix.set_yticklabels([])
            ax_matrix.invert_yaxis()
            ax_matrix.set_xlim(-0.7, len(top_items) - 0.3)
            ax_matrix.set_xlabel(f"Exact {id_label} set intersections")
            ax_matrix.tick_params(axis="x", bottom=False, labelbottom=False)
            ax_matrix.grid(axis="y", color="#ECECEC", linestyle="-", linewidth=0.8)
            ax_matrix.grid(axis="x", visible=False)
            ax_matrix.spines["left"].set_visible(False)
            self._style_axis(ax_matrix)

            output_file = self._plot_output_file("Venn_Plots", f"{prefix}UpSet_intersections.png")
            self._save_figure(fig, output_file, tight_layout=False)
            fig = None
            if self.logger:
                self.logger.info(f"UpSet-style plot saved to {output_file}")
            return output_file

        except Exception as exc:
            if fig is not None:
                plt.close(fig)
            if self.logger:
                self.logger.error(f"Error generating UpSet-style plot: {exc}")
            return None


__all__ = ["OverlapPlotsMixin"]

__author__ = "Naveen Duhan"
