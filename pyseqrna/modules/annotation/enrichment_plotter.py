#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Publication-Grade Visualization Utilities for Functional Enrichment

This module provides unified, colorblind-safe, vector-exportable (PNG + PDF) plotting
routines for Over-Representation Analysis (ORA), multi-ontology GO summaries, directional
Up-vs-Down DEG comparisons, and Preranked GSEA Normalized Enrichment Score (NES) charts.

Features:
    - Horizontal barplots and GeneRatio dotplots with calibrated colorbars and bubble-size legends
    - Combined multi-ontology (BP, MF, CC) plots using the colorblind-safe Okabe-Ito palette
    - Side-by-side directional Up-regulated vs Down-regulated enrichment dotplots
    - Diverging Preranked GSEA Normalized Enrichment Score (NES) bar charts
    - Automatic dual export to 300 DPI PNG and TrueType-embedded (fonttype 42) vector PDF

Configuration:
    Configured via ``EnrichmentPlotterBase(logger, dryrun=False)`` and per-plot arguments
    controlling row counts, color metrics (``logFDR``, ``logPvalues``, ``FDR``, ``Pvalues``),
    size metrics, titles, and output file paths.

Dependencies:
    - numpy
    - pandas
    - matplotlib

Classes / Functions / Exceptions:
    - EnrichmentPlotterBase: Base plotting engine inherited by GO, KEGG, and Xref plotters.

:Created: June 16, 2026
:Updated: October 29, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import math
import os
import re
from typing import Any, Dict, List, Optional

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.axes import Axes
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator

from ...utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style

ONTOLOGY_PALETTE: Dict[str, str] = {
    "BP": "#0072B2",  # Okabe-Ito blue
    "MF": "#009E73",  # Okabe-Ito bluish green
    "CC": "#D55E00",  # Okabe-Ito vermilion
}

PUBLICATION_RC: Dict[Any, Any] = {
    **SCIENTIFIC_PUBLICATION_RC,
}


class EnrichmentPlotterBase:
    """
    Shared publication-ready plotting engine for GO, KEGG, Reactome, InterPro, and Anatomy enrichment.

    Attributes:
        logger: Logger instance for recording plot operations and dry-run messages.
        dryrun (bool): If True, logs planned output paths without rendering files.
    """

    ALLOWED_COLOR_METRICS = {"logPvalues", "FDR", "logFDR", "Pvalues"}

    def __init__(self, logger, dryrun: bool = False):
        """
        Initialize the base enrichment plotter.

        Args:
            logger: Logger instance for tracking operations.
            dryrun: Whether to run in dry-run simulation mode.
        """
        self.logger = logger
        self.dryrun = dryrun

    @staticmethod
    def _truncate_labels(labels: pd.Series, width: int = 48) -> List[str]:
        """Truncate long ontology or pathway labels to a readable maximum character width."""
        out = []
        for raw in labels.astype(str):
            clean = raw.strip()
            out.append(clean[: width - 3] + "..." if len(clean) > width else clean)
        return out

    @staticmethod
    def _parse_ratio_series(series: pd.Series) -> pd.Series:
        """Convert string or numeric gene-ratio entries into floating-point proportions."""

        def _to_float(val: Any) -> float:
            """Parse a single ratio token (e.g. '12/150') or scalar into a float."""
            if val is None:
                return float("nan")
            if isinstance(val, (int, float, np.number)):
                fval = float(val)
                return fval if math.isfinite(fval) else float("nan")
            text = str(val).strip()
            if not text or text.lower() in {"nan", "none", "na", "<na>"}:
                return float("nan")
            if "/" in text:
                num_s, den_s = text.split("/", 1)
                try:
                    den = float(den_s)
                    return float(num_s) / den if den > 0 else float("nan")
                except ValueError:
                    return float("nan")
            try:
                return float(text)
            except ValueError:
                return float("nan")

        return pd.Series([_to_float(v) for v in series.tolist()], index=series.index, dtype=float)

    @staticmethod
    def _save_dual(fig: Figure, png_path: str) -> None:
        """Save the matplotlib Figure to both 300-DPI PNG and vector PDF files."""
        os.makedirs(os.path.dirname(png_path) or ".", exist_ok=True)
        fig.savefig(png_path, dpi=300, bbox_inches="tight")
        stem, ext = os.path.splitext(png_path)
        if ext.lower() != ".pdf":
            fig.savefig(f"{stem}.pdf", bbox_inches="tight")
        plt.close(fig)

    def _prepare_plot_data(
        self,
        df: pd.DataFrame,
        term_col: str,
        nrows: int,
        color_by: Optional[str] = "logFDR",
        size_by: Optional[str] = "Counts",
        ontology: Optional[str] = None,
    ) -> pd.DataFrame:
        """Filter, sort, and compute derived plotting columns for top enriched terms."""
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")

        plot_df: pd.DataFrame = df.copy()
        if ontology is not None:
            if "Ontology" not in plot_df.columns:
                return plot_df.iloc[0:0].copy()
            plot_df = pd.DataFrame(plot_df.loc[plot_df["Ontology"] == ontology]).copy()

        required = {term_col, "Counts"}
        if color_by == "logPvalues":
            required.add("Pvalues")
        elif color_by == "logFDR":
            required.add("FDR" if "FDR" in plot_df.columns else "Pvalues")
        elif color_by:
            required.add(color_by)
        if size_by:
            required.add(size_by)

        missing = [c for c in required if c not in plot_df.columns]
        if missing:
            raise ValueError(f"Missing required enrichment plot column(s): {', '.join(sorted(missing))}")

        for col in {"Counts", "Pvalues", "FDR", "FoldEnrichment", "RichFactor", size_by or ""}.intersection(plot_df.columns):
            plot_df[col] = pd.to_numeric(pd.Series(plot_df[col]), errors="coerce")

        if "GeneRatio" in plot_df.columns:
            plot_df["GeneRatioNumeric"] = self._parse_ratio_series(pd.Series(plot_df["GeneRatio"]))
        elif "FoldEnrichment" in plot_df.columns:
            plot_df["GeneRatioNumeric"] = plot_df["FoldEnrichment"]
        else:
            plot_df["GeneRatioNumeric"] = plot_df["Counts"]

        if "Pvalues" in plot_df.columns:
            p_clipped = pd.Series(plot_df["Pvalues"]).clip(lower=1e-300, upper=1.0)
            plot_df["logPvalues"] = -np.log10(p_clipped.to_numpy(dtype=float))
        if "FDR" in plot_df.columns:
            f_clipped = pd.Series(plot_df["FDR"]).clip(lower=1e-300, upper=1.0)
            plot_df["logFDR"] = -np.log10(f_clipped.to_numpy(dtype=float))
        elif "logPvalues" in plot_df.columns:
            plot_df["logFDR"] = plot_df["logPvalues"]

        plot_df = pd.DataFrame(plot_df.loc[pd.Series(plot_df[term_col]).notna()]).copy()
        clean_terms = pd.Series(plot_df[term_col]).astype(str).str.strip()
        plot_df[term_col] = clean_terms
        valid_term_mask = (clean_terms != "") & (clean_terms.str.lower() != "nan")
        plot_df = pd.DataFrame(plot_df.loc[valid_term_mask]).copy()

        drop_cols = ["Counts"]
        if color_by and color_by in plot_df.columns:
            drop_cols.append(color_by)
        if size_by and size_by in plot_df.columns:
            drop_cols.append(size_by)
        plot_df = plot_df.dropna(subset=list(dict.fromkeys(drop_cols)))
        plot_df = pd.DataFrame(plot_df.loc[pd.Series(plot_df["Counts"]) > 0]).copy()

        if plot_df.empty:
            suffix = f" for ontology {ontology}" if ontology else ""
            self.logger.warning(f"No valid enrichment rows available for plotting{suffix}.")
            return plot_df

        # Rank top terms by statistical significance first (FDR -> Pvalues -> FoldEnrichment -> Counts)
        rank_cols = [c for c in ("FDR", "Pvalues", "FoldEnrichment", "Counts") if c in plot_df.columns]
        rank_asc = [c in {"FDR", "Pvalues"} for c in rank_cols]
        top_df = plot_df.sort_values(by=rank_cols, ascending=rank_asc).head(max(1, int(nrows))).copy()
        # Reverse order so most significant sits at top of horizontal y-axis
        return pd.DataFrame(top_df.iloc[::-1]).reset_index(drop=True)

    @staticmethod
    def _clean_plot_title(title: Optional[str]) -> Optional[str]:
        """Strip redundant category underscore suffixes inside parenthesized comparison labels."""
        if not title:
            return title
        cleaned = re.sub(r"\(([^()]+?)_(?:Anatomy|Reactome|InterPro|KEGG|GO(?:_[A-Z]+)?)\)", r"(\1)", str(title))
        return cleaned

    @staticmethod
    def _format_colorbar(cbar: Any, label: str) -> None:
        """Disable scientific offset strings (e.g. ``1e-6+2.58``) and apply bold colorbar labeling."""
        cbar.set_label(label, fontsize=10, fontweight="bold")
        if hasattr(cbar.formatter, "set_useOffset"):
            cbar.formatter.set_useOffset(False)
            cbar.update_ticks()

    @staticmethod
    def _resolve_colormap_and_norm(values: np.ndarray, color_by: str):
        """Construct a continuous colormap and readable non-degenerate normalization range."""
        cmap_name = "viridis_r" if color_by in {"FDR", "Pvalues"} else "viridis"
        vmin = float(np.nanmin(values)) if values.size else 0.0
        vmax = float(np.nanmax(values)) if values.size else 1.0
        if not np.isfinite(vmin):
            vmin = 0.0
        if not np.isfinite(vmax) or abs(vmax - vmin) < 1e-3:
            if color_by in {"FDR", "Pvalues"}:
                pad = max(0.005, abs(vmin) * 0.25)
                vmin = max(0.0, vmin - pad)
                vmax = min(1.0, vmin + 2.0 * pad)
                if vmax <= vmin:
                    vmax = vmin + 0.01
            else:
                pad = max(0.5, abs(vmin) * 0.15)
                vmin = max(0.0, vmin - pad)
                vmax = vmax + pad
        norm = Normalize(vmin=vmin, vmax=vmax)
        cmap = plt.get_cmap(cmap_name)
        label_map = {
            "logFDR": "−log10(FDR)",
            "logPvalues": "−log10(p-value)",
            "FDR": "FDR",
            "Pvalues": "p-value",
        }
        return cmap, norm, label_map.get(color_by, color_by)

    @staticmethod
    def _scale_bubble_sizes(counts: np.ndarray, min_size: float = 70.0, max_size: float = 340.0) -> np.ndarray:
        """Scale overlap gene counts linearly into marker point areas."""
        if counts.size == 0:
            return np.array([], dtype=float)
        cmin, cmax = float(np.nanmin(counts)), float(np.nanmax(counts))
        if abs(cmax - cmin) < 1e-12:
            return np.full(counts.shape, 0.5 * (min_size + max_size), dtype=float)
        return min_size + (counts - cmin) / (cmax - cmin) * (max_size - min_size)

    @classmethod
    def _add_bubble_size_legend(cls, ax: Axes, counts: np.ndarray, title: str = "Gene Count") -> None:
        """Attach a representative gene-count bubble size legend to the axes."""
        if counts.size == 0:
            return
        cmin, cmax = int(round(float(np.nanmin(counts)))), int(round(float(np.nanmax(counts))))
        if cmin == cmax:
            ref_vals = [cmin]
        else:
            cmid = int(round(0.5 * (cmin + cmax)))
            ref_vals = sorted({cmin, cmid, cmax})
        ref_arr = np.array(ref_vals, dtype=float)
        ref_sizes = cls._scale_bubble_sizes(np.concatenate([counts.astype(float), ref_arr]))[-len(ref_vals) :]
        handles = [
            Line2D(
                [],
                [],
                linestyle="None",
                marker="o",
                markersize=math.sqrt(sz),
                markerfacecolor="#666666",
                markeredgecolor="#222222",
                alpha=0.8,
                label=str(val),
            )
            for val, sz in zip(ref_vals, ref_sizes)
        ]
        ax.legend(
            handles=handles,
            title=title,
            loc="upper left",
            bbox_to_anchor=(1.02, 1.0),
            frameon=False,
            fontsize=9,
            title_fontsize=9,
            labelspacing=0.8,
        )

    def render_barplot(
        self,
        df: pd.DataFrame,
        term_col: str,
        output_png: str,
        nrows: int = 20,
        color_by: str = "logPvalues",
        ontology: Optional[str] = None,
        title: Optional[str] = None,
        ylabel: str = "Description",
    ) -> Optional[str]:
        """Render and save a publication-grade horizontal barplot (PNG + vector PDF)."""
        if color_by not in self.ALLOWED_COLOR_METRICS:
            raise ValueError(f"Invalid value for colorBy '{color_by}'. Use one of {sorted(self.ALLOWED_COLOR_METRICS)}.")

        if self.dryrun:
            self.logger.info(f"DRYRUN: Would save enrichment barplot to {output_png}")
            return None

        sub_df = self._prepare_plot_data(df, term_col=term_col, nrows=nrows, color_by=color_by, ontology=ontology)
        if sub_df.empty:
            return None

        counts = pd.Series(sub_df["Counts"]).to_numpy(dtype=float)
        cvals = pd.Series(sub_df[color_by]).to_numpy(dtype=float)
        cmap, norm, cbar_label = self._resolve_colormap_and_norm(cvals, color_by)
        bar_colors = cmap(norm(cvals))
        labels = self._truncate_labels(pd.Series(sub_df[term_col]))
        n_items = len(sub_df)
        fig_h = 3.5 if n_items <= 2 else max(4.5, min(20.0, n_items * 0.42 + 1.8))
        bar_height = 0.44 if n_items <= 2 else 0.68

        with plt.rc_context(PUBLICATION_RC):
            fig, ax = plt.subplots(figsize=(10.5, fig_h), dpi=300)
            y_pos = np.arange(n_items)
            ax.barh(y_pos, counts, height=bar_height, color=bar_colors, edgecolor="#333333", linewidth=0.4)
            ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            ax.grid(axis="x", linestyle="--", alpha=0.45, color="#CCCCCC")
            ax.set_axisbelow(True)
            ax.set_yticks(y_pos)
            ax.set_yticklabels(labels, fontsize=10)
            ax.set_ylim(-0.9, max(n_items - 0.1, 0.9)) if n_items <= 2 else ax.set_ylim(-0.6, n_items - 0.4)
            ax.set_xlabel("Gene count", fontsize=11, fontweight="bold")
            ax.set_ylabel(ylabel, fontsize=11, fontweight="bold")
            clean_title = self._clean_plot_title(title)
            if clean_title:
                ax.set_title(clean_title, fontsize=12, fontweight="bold", pad=12)

            sm = ScalarMappable(cmap=cmap, norm=norm)
            sm.set_array([])
            cbar = fig.colorbar(sm, ax=ax, shrink=0.62 if n_items <= 2 else 0.55, pad=0.03, aspect=16)
            self._format_colorbar(cbar, cbar_label)
            apply_scientific_axis_style(ax)

            fig.tight_layout()
            self._save_dual(fig, output_png)

        self.logger.info(f"Saved enrichment barplot to {output_png}")
        return output_png

    def render_dotplot(
        self,
        df: pd.DataFrame,
        term_col: str,
        output_png: str,
        nrows: int = 20,
        color_by: str = "logPvalues",
        size_by: str = "Counts",
        ontology: Optional[str] = None,
        title: Optional[str] = None,
        ylabel: str = "Description",
    ) -> Optional[str]:
        """Render and save a publication-grade GeneRatio dotplot (PNG + vector PDF)."""
        if color_by not in self.ALLOWED_COLOR_METRICS:
            raise ValueError(f"Invalid value for colorBy '{color_by}'. Use one of {sorted(self.ALLOWED_COLOR_METRICS)}.")

        if self.dryrun:
            self.logger.info(f"DRYRUN: Would save enrichment dotplot to {output_png}")
            return None

        sub_df = self._prepare_plot_data(
            df, term_col=term_col, nrows=nrows, color_by=color_by, size_by=size_by, ontology=ontology
        )
        if sub_df.empty:
            return None

        use_ratio = bool("GeneRatio" in sub_df.columns and bool(pd.Series(sub_df["GeneRatioNumeric"]).notna().all()))
        x_vals = (
            pd.Series(sub_df["GeneRatioNumeric"]).to_numpy(dtype=float)
            if use_ratio
            else pd.Series(sub_df[size_by]).to_numpy(dtype=float)
        )
        x_label = "Gene Ratio" if use_ratio else size_by

        size_vals = pd.Series(sub_df[size_by]).to_numpy(dtype=float)
        dot_sizes = self._scale_bubble_sizes(size_vals)
        cvals = pd.Series(sub_df[color_by]).to_numpy(dtype=float)
        cmap, norm, cbar_label = self._resolve_colormap_and_norm(cvals, color_by)

        labels = self._truncate_labels(pd.Series(sub_df[term_col]))
        n_items = len(sub_df)
        fig_h = max(4.8, min(20.0, n_items * 0.44 + 2.0))

        with plt.rc_context(PUBLICATION_RC):
            fig, ax = plt.subplots(figsize=(11.0, fig_h), dpi=300)
            y_pos = np.arange(n_items)
            ax.grid(True, linestyle="--", alpha=0.45, color="#CCCCCC")
            ax.set_axisbelow(True)
            ax.scatter(
                x_vals,
                y_pos,
                s=dot_sizes,
                c=cvals,
                cmap=cmap,
                norm=norm,
                alpha=0.9,
                edgecolors="#222222",
                linewidths=0.6,
            )
            if not use_ratio:
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
            x_span = float(np.nanmax(x_vals) - np.nanmin(x_vals))
            pad_x = max(x_span * 0.12, float(np.nanmax(x_vals)) * 0.06, 1e-4)
            ax.set_xlim(max(0.0, float(np.nanmin(x_vals)) - pad_x), float(np.nanmax(x_vals)) + pad_x)
            ax.set_yticks(y_pos)
            ax.set_yticklabels(labels, fontsize=10)
            ax.set_ylim(-0.7, n_items - 0.3)
            ax.set_xlabel(x_label, fontsize=11, fontweight="bold")
            ax.set_ylabel(ylabel, fontsize=11, fontweight="bold")
            clean_title = self._clean_plot_title(title)
            if clean_title:
                ax.set_title(clean_title, fontsize=12, fontweight="bold", pad=12)

            self._add_bubble_size_legend(ax, size_vals, title=size_by)
            sm = ScalarMappable(cmap=cmap, norm=norm)
            sm.set_array([])
            cbar = fig.colorbar(sm, ax=ax, shrink=0.52, pad=0.14, aspect=16)
            self._format_colorbar(cbar, cbar_label)
            apply_scientific_axis_style(ax)

            fig.tight_layout()
            self._save_dual(fig, output_png)

        self.logger.info(f"Saved enrichment dotplot to {output_png}")
        return output_png

    def render_combined_ontology_plot(
        self,
        df: pd.DataFrame,
        output_png: str,
        kind: str = "barplot",
        nrows: int = 10,
        color_by: str = "logPvalues",
        size_by: str = "Counts",
    ) -> Optional[str]:
        """Render a combined BP/MF/CC ontology barplot or dotplot using Okabe-Ito colors."""
        if self.dryrun:
            self.logger.info(f"DRYRUN: Would save combined {kind} to {output_png}")
            return None
        if not isinstance(df, pd.DataFrame):
            raise TypeError("Input df must be a pandas DataFrame.")

        frames = []
        for cat in ("CC", "MF", "BP"):  # Bottom-to-top so BP sits at the top of the plot
            cat_df = self._prepare_plot_data(
                df, term_col="GO Term", nrows=nrows, color_by=color_by, size_by=size_by, ontology=cat
            )
            if not cat_df.empty:
                frames.append(cat_df)

        if not frames:
            self.logger.warning(f"No valid GO rows available for combined {kind}.")
            return None

        combined_df = pd.concat(frames, ignore_index=True)
        labels = self._truncate_labels(pd.Series(combined_df["GO Term"]))
        n_items = len(combined_df)
        fig_h = max(5.5, min(22.0, n_items * 0.40 + 2.2))

        with plt.rc_context(PUBLICATION_RC):
            fig, ax = plt.subplots(figsize=(11.2, fig_h), dpi=300)
            y_pos = np.arange(n_items)
            ont_colors = [ONTOLOGY_PALETTE.get(str(ont), "#555555") for ont in combined_df["Ontology"]]

            if kind == "barplot":
                vals = pd.Series(combined_df["Counts"]).to_numpy(dtype=float)
                ax.barh(y_pos, vals, height=0.68, color=ont_colors, edgecolor="white", linewidth=0.5, alpha=0.9)
                ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                ax.set_xlabel("Gene Count", fontsize=11, fontweight="bold")
            else:
                use_ratio = bool(
                    "GeneRatio" in combined_df.columns and bool(pd.Series(combined_df["GeneRatioNumeric"]).notna().all())
                )
                vals = (
                    pd.Series(combined_df["GeneRatioNumeric"]).to_numpy(dtype=float)
                    if use_ratio
                    else pd.Series(combined_df[size_by]).to_numpy(dtype=float)
                )
                sizes = self._scale_bubble_sizes(pd.Series(combined_df[size_by]).to_numpy(dtype=float))
                ax.scatter(vals, y_pos, s=sizes, c=ont_colors, alpha=0.82, edgecolors="#222222", linewidths=0.6)
                if not use_ratio:
                    ax.xaxis.set_major_locator(MaxNLocator(integer=True))
                x_span = float(np.nanmax(vals) - np.nanmin(vals))
                pad_x = max(x_span * 0.12, float(np.nanmax(vals)) * 0.06, 1e-4)
                ax.set_xlim(max(0.0, float(np.nanmin(vals)) - pad_x), float(np.nanmax(vals)) + pad_x)
                ax.set_xlabel("Gene Ratio" if use_ratio else size_by, fontsize=11, fontweight="bold")

            ax.grid(axis="x", linestyle="--", alpha=0.45, color="#CCCCCC")
            ax.set_axisbelow(True)
            ax.set_yticks(y_pos)
            ax.set_yticklabels(labels, fontsize=10)
            ax.set_ylim(-0.7, n_items - 0.3)
            ax.set_ylabel("GO Description", fontsize=11, fontweight="bold")
            ax.set_title(
                f"Top GO Terms Across Ontology Categories (up to {nrows} per category)",
                fontsize=12,
                fontweight="bold",
                pad=12,
            )

            # Place ontology badges cleanly in axes-relative x coordinates (never overlaps bars!)
            yaxis_trans = ax.get_yaxis_transform()
            for idx, ont in enumerate(combined_df["Ontology"].astype(str)):
                ax.text(
                    1.015,
                    idx,
                    ont,
                    transform=yaxis_trans,
                    va="center",
                    ha="left",
                    fontsize=9,
                    fontweight="bold",
                    color=ONTOLOGY_PALETTE.get(ont, "#333333"),
                )

            present_onts = [o for o in ("BP", "MF", "CC") if o in set(combined_df["Ontology"].astype(str))]
            legend_handles = [
                Line2D([], [], marker="s", linestyle="None", markersize=8, color=ONTOLOGY_PALETTE[o], label=o)
                for o in present_onts
            ]
            ax.legend(
                handles=legend_handles,
                title="Ontology",
                loc="upper left",
                bbox_to_anchor=(1.07, 1.0),
                frameon=False,
                fontsize=9,
                title_fontsize=9,
            )
            apply_scientific_axis_style(ax)

            fig.tight_layout()
            self._save_dual(fig, output_png)

        self.logger.info(f"Saved combined GO {kind} to {output_png}")
        return output_png

    def render_directional_dotplot(
        self,
        up_df: Optional[pd.DataFrame],
        down_df: Optional[pd.DataFrame],
        term_col: str,
        output_png: str,
        nrows: int = 10,
        title: str = "Directional Enrichment (Up vs Down DEGs)",
    ) -> Optional[str]:
        """Plot side-by-side Up-regulated vs Down-regulated enriched terms/pathways."""
        if self.dryrun:
            self.logger.info(f"DRYRUN: Would save directional dotplot to {output_png}")
            return None

        parts = []
        if isinstance(up_df, pd.DataFrame) and not up_df.empty:
            u = self._prepare_plot_data(up_df, term_col=term_col, nrows=nrows, color_by="logFDR")
            if not u.empty:
                u["Direction"] = "Up-regulated"
                parts.append(u)
        if isinstance(down_df, pd.DataFrame) and not down_df.empty:
            d = self._prepare_plot_data(down_df, term_col=term_col, nrows=nrows, color_by="logFDR")
            if not d.empty:
                d["Direction"] = "Down-regulated"
                parts.append(d)

        if not parts:
            return None

        merged = pd.concat(parts, ignore_index=True)
        merged_terms = pd.Series(merged[term_col]).astype(str).tolist()
        terms_ordered = list(dict.fromkeys(merged_terms))
        term_to_y = {t: i for i, t in enumerate(terms_ordered)}
        y_vals = np.array([float(term_to_y[t]) for t in merged_terms], dtype=float)
        x_vals = np.where(pd.Series(merged["Direction"]) == "Up-regulated", 1.0, 0.0)
        sizes = self._scale_bubble_sizes(pd.Series(merged["Counts"]).to_numpy(dtype=float))
        cvals = pd.Series(merged["logFDR"]).to_numpy(dtype=float)
        cmap, norm, cbar_label = self._resolve_colormap_and_norm(cvals, "logFDR")

        fig_h = max(4.8, min(20.0, len(terms_ordered) * 0.42 + 2.0))
        with plt.rc_context(PUBLICATION_RC):
            fig, ax = plt.subplots(figsize=(9.5, fig_h), dpi=300)
            ax.grid(True, linestyle="--", alpha=0.45, color="#CCCCCC")
            ax.set_axisbelow(True)
            ax.scatter(
                x_vals,
                y_vals,
                s=sizes,
                c=cvals,
                cmap=cmap,
                norm=norm,
                alpha=0.9,
                edgecolors="#222222",
                linewidths=0.6,
            )
            ax.set_xlim(-0.5, 1.5)
            ax.set_xticks([0.0, 1.0])
            ax.set_xticklabels(["Down-regulated", "Up-regulated"], fontsize=11, fontweight="bold")
            ax.set_yticks(np.arange(len(terms_ordered)))
            ax.set_yticklabels(self._truncate_labels(pd.Series(terms_ordered)), fontsize=10)
            ax.set_ylim(-0.7, len(terms_ordered) - 0.3)
            clean_title = self._clean_plot_title(title) or title
            ax.set_title(clean_title, fontsize=12, fontweight="bold", pad=12)

            self._add_bubble_size_legend(ax, merged["Counts"].to_numpy(dtype=float), title="Counts")
            sm = ScalarMappable(cmap=cmap, norm=norm)
            sm.set_array([])
            cbar = fig.colorbar(sm, ax=ax, shrink=0.5, pad=0.16, aspect=16)
            self._format_colorbar(cbar, cbar_label)
            apply_scientific_axis_style(ax)

            fig.tight_layout()
            self._save_dual(fig, output_png)

        self.logger.info(f"Saved directional enrichment dotplot to {output_png}")
        return output_png

    def render_gsea_nes_plot(
        self,
        gsea_df: pd.DataFrame,
        term_col: str,
        output_png: str,
        nrows: int = 20,
        title: str = "Preranked GSEA Normalized Enrichment Scores",
    ) -> Optional[str]:
        """Plot diverging horizontal bars of GSEA Normalized Enrichment Score (NES)."""
        if self.dryrun:
            self.logger.info(f"DRYRUN: Would save GSEA NES plot to {output_png}")
            return None
        if gsea_df is None or gsea_df.empty or "NES" not in gsea_df.columns or term_col not in gsea_df.columns:
            return None

        sub: pd.DataFrame = gsea_df.copy()
        sub["NES"] = pd.to_numeric(pd.Series(sub["NES"]), errors="coerce")
        if "FDR" in sub.columns:
            sub["FDR"] = pd.Series(pd.to_numeric(pd.Series(sub["FDR"]), errors="coerce"), index=sub.index).fillna(1.0)
        elif "Pvalues" in sub.columns:
            sub["FDR"] = pd.Series(pd.to_numeric(pd.Series(sub["Pvalues"]), errors="coerce"), index=sub.index).fillna(1.0)
        else:
            sub["FDR"] = 1.0
        sub = sub.dropna(subset=["NES", term_col])
        if sub.empty:
            return None

        sub = sub.sort_values(by=["FDR", "NES"], ascending=[True, False]).head(max(1, int(nrows)))
        sub = sub.sort_values(by="NES", ascending=True).reset_index(drop=True)

        nes_vals = pd.Series(sub["NES"]).to_numpy(dtype=float)
        colors = ["#009988" if v >= 0 else "#CC3311" for v in nes_vals]
        labels = self._truncate_labels(pd.Series(sub[term_col]))
        n_items = len(sub)
        fig_h = max(4.8, min(20.0, n_items * 0.42 + 1.8))

        with plt.rc_context(PUBLICATION_RC):
            fig, ax = plt.subplots(figsize=(10.2, fig_h), dpi=300)
            y_pos = np.arange(n_items)
            ax.barh(y_pos, nes_vals, height=0.68, color=colors, edgecolor="white", linewidth=0.5, alpha=0.9)
            ax.axvline(0.0, color="#333333", linewidth=1.0)
            ax.grid(axis="x", linestyle="--", alpha=0.45, color="#CCCCCC")
            ax.set_axisbelow(True)
            ax.set_yticks(y_pos)
            ax.set_yticklabels(labels, fontsize=10)
            ax.set_ylim(-0.6, n_items - 0.4)
            ax.set_xlabel("Normalized enrichment score (NES)", fontsize=11, fontweight="bold")
            clean_title = self._clean_plot_title(title) or title
            ax.set_title(clean_title, fontsize=12, fontweight="bold", pad=26)

            handles = [
                Line2D([], [], marker="s", linestyle="None", markersize=8, color="#009988", label="Activated (NES > 0)"),
                Line2D([], [], marker="s", linestyle="None", markersize=8, color="#CC3311", label="Suppressed (NES < 0)"),
            ]
            ax.legend(
                handles=handles,
                loc="lower center",
                bbox_to_anchor=(0.5, 1.01),
                ncol=2,
                frameon=False,
                fontsize=9.5,
            )
            apply_scientific_axis_style(ax)
            fig.tight_layout()
            self._save_dual(fig, output_png)

        self.logger.info(f"Saved GSEA NES plot to {output_png}")
        return output_png


__author__ = "Naveen Duhan"
