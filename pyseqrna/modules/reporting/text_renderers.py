#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Text and Document Report Renderers Mixin for PySeqRNA
=====================================================

Implements structured JSON, Markdown, Microsoft Word (DOCX), and multi-page
PDF executive report writers featuring quantitative stage summary tables,
embedded diagnostic figures, and directory-level deliverable rollups without
raw file-path spam.

Classes:
    ReportTextRenderersMixin - Mixin providing JSON, Markdown, DOCX, and PDF exporters.

:Created: January 29, 2025
:Updated: December 8, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from datetime import date, datetime
import importlib
import json
import math
from pathlib import Path
from typing import Any, Dict, List

import numpy as np
import pandas as pd

from ...__version__ import __version__
from .constants import IMAGE_EXTENSIONS, ReportContext, ReportGenerationError, _ReportMixinBase


class ReportTextRenderersMixin(_ReportMixinBase):
    """Mixin rendering JSON, Markdown, DOCX, and PDF executive run reports."""

    def _write_json(self, context: ReportContext) -> str:
        """
        Serialize run metadata, stage summaries, quantitative tables, and deliverable rollups to JSON.

        Args:
            context: Populated ``ReportContext`` for the run.

        Returns:
            String path to the written JSON report.
        """
        path = context.report_dir / "pyseqrna_report.json"
        stage_summary = self._stage_summary(context)
        deliverable_rollup = self._stage_deliverable_rollup(context, stage_summary)
        quant_payload = {
            key: {
                "stage": val.get("stage"),
                "title": val.get("title"),
                "total_rows": val.get("total_rows", val.get("rows", 0)),
                "displayed_rows": val.get("displayed_rows", val.get("rows", 0)),
                "rows": val.get("total_rows", val.get("rows", 0)),
                "count_note": val.get("count_note", ""),
                "records": (
                    val["dataframe"].to_dict(orient="records") if isinstance(val.get("dataframe"), pd.DataFrame) else []
                ),
            }
            for key, val in context.quantitative_tables.items()
        }
        payload = {
            "title": context.title,
            "generated_at": datetime.now().isoformat(),
            "pyseqrna_version": __version__,
            "system": self._system_info(),
            "inputs": self._input_summary(context),
            "config": self._json_safe(context.config),
            "stage_summary": self._json_safe([{k: v for k, v in s.items() if k != "metadata"} for s in stage_summary]),
            "dashboard_metrics": self._json_safe(self._dashboard_metrics(context, stage_summary)),
            "quantitative_summaries": self._json_safe(quant_payload),
            "stage_deliverables": self._json_safe(
                [
                    {
                        "stage": row[0],
                        "directory": row[1],
                        "tables": row[2],
                        "figures": row[3],
                        "other_artifacts": row[4],
                        "footprint": row[5],
                    }
                    for row in deliverable_rollup
                ]
            ),
        }
        path.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
        return str(path)

    def _write_markdown(self, context: ReportContext) -> str:
        """
        Render and write the executive Markdown report to ``pyseqrna_report.md``.

        Args:
            context: Populated ``ReportContext`` for the run.

        Returns:
            String path to the written Markdown report.
        """
        path = context.report_dir / "pyseqrna_report.md"
        stage_summary = self._stage_summary(context)
        lines = [
            f"# {context.title}",
            "",
            f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} · PySeqRNA v{__version__}",
            "",
            "## Executive Summary",
            "",
            self._markdown_table(self._dashboard_metrics(context, stage_summary), ["Metric", "Value", "Notes"]),
            "",
            "## Study Design & Configuration",
            "",
            self._markdown_table(self._input_rows(context), ["Parameter", "Setting"]),
            "",
            "## Pipeline Stage Health",
            "",
            self._markdown_table(
                [
                    [s["label"], s["status"].title(), s["health"].upper(), s["tool"], self._short_value(s["output"], 110)]
                    for s in stage_summary
                ],
                ["Stage", "Status", "Health", "Engine / Method", "Deliverables"],
            ),
            "",
            "## Stage Results & Quality Notes",
            "",
        ]
        for stage in stage_summary:
            if stage["status"] != "complete":
                continue
            lines.extend(
                [
                    f"### {stage['label']}",
                    "",
                    stage["narrative"],
                    "",
                    f"- **Method:** {stage['method_explanation']}",
                    f"- **Assessment:** {stage['health'].upper()} — {stage['health_reason']}",
                    f"- **Deliverables:** {stage['output']}",
                    "",
                ]
            )
            if stage["summary_stats"]:
                lines.extend(["**Summary Metrics**", "", self._dict_as_markdown(stage["summary_stats"]), ""])
            for entry in context.quantitative_tables.values():
                if entry.get("stage") == stage["stage"] and entry.get("markdown"):
                    note = str(entry.get("count_note", "")).strip()
                    heading = f"**{entry['title']}** _({note})_" if note else f"**{entry['title']}**"
                    lines.extend([heading, "", str(entry["markdown"]), ""])

        lines.extend(
            [
                "## Deliverable Footprint",
                "",
                self._markdown_table(
                    self._stage_deliverable_rollup(context, stage_summary),
                    ["Pipeline Stage", "Directory", "Tables", "Figures", "Other Artifacts", "Footprint"],
                ),
                "",
            ]
        )

        path.write_text("\n".join(lines), encoding="utf-8")
        return str(path)

    def _select_representative_pngs(self, context: ReportContext, stage_id: str, limit: int = 3) -> List[Dict[str, Any]]:
        """Select up to ``limit`` high-value PNG figures for DOCX/PDF embedding."""
        files = [
            item
            for item in context.inventory
            if item["stage"] == stage_id and item.get("extension") in {".png", ".jpg", ".jpeg"}
        ]
        if not files:
            return []
        priority = (
            "overview",
            "sample_qc",
            "pca_plot",
            "heatmap_clustered",
            "upset",
            "filtered_deg",
            "filtered_mmg",
            "biotype",
            "before_after",
            "retention",
            "comparison_boxplot",
            "dendrogram",
            "combined",
            "directional",
            "gsea_nes",
            "_volcano",
        )
        ranked = sorted(
            files,
            key=lambda f: (
                0 if any(tok in f["name"].lower() for tok in priority) else 1,
                f["relative_path"],
            ),
        )
        if stage_id == "visualization":
            picked: List[Dict[str, Any]] = []
            for tok in ("pca_plot", "sample_qc", "all_top_", "upset_intersections", "_volcano", "_ma"):
                for item in ranked:
                    if tok in item["name"].lower() and item not in picked:
                        picked.append(item)
                        break
            return picked[: max(limit, 5)]
        return ranked[:limit]

    def _write_docx(self, context: ReportContext) -> str:
        """
        Render and write a formatted executive Word document report to ``pyseqrna_report.docx``.

        Args:
            context: Populated ``ReportContext`` for the run.

        Returns:
            String path to the written DOCX report.
        """
        try:
            docx_mod = importlib.import_module("docx")
            docx_shared = importlib.import_module("docx.shared")
            document_cls = docx_mod.Document
            inches_cls = docx_shared.Inches
            pt_cls = docx_shared.Pt
        except Exception as exc:
            raise ReportGenerationError("DOCX report requires python-docx. Install with: pip install python-docx") from exc

        path = context.report_dir / "pyseqrna_report.docx"
        stage_summary = self._stage_summary(context)
        doc = document_cls()

        # Standardize US Letter page setup and clean Arial typography
        for section in doc.sections:
            section.page_width = inches_cls(8.5)
            section.page_height = inches_cls(11.0)
            section.top_margin = inches_cls(0.75)
            section.bottom_margin = inches_cls(0.75)
            section.left_margin = inches_cls(0.75)
            section.right_margin = inches_cls(0.75)

        normal_style = doc.styles["Normal"]
        normal_style.font.name = "Arial"
        normal_style.font.size = pt_cls(10)

        doc.add_heading(context.title, 0)
        doc.add_paragraph(f"Generated {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} with PySeqRNA v{__version__}.")

        doc.add_heading("Executive Summary", level=1)
        self._docx_table(doc, self._dashboard_metrics(context, stage_summary), ["Metric", "Value", "Notes"])

        doc.add_heading("Study Design & Configuration", level=1)
        self._docx_table(doc, self._input_rows(context), ["Parameter", "Setting"])
        if context.sample_table is not None and not context.sample_table.empty:
            doc.add_heading(f"Sample Design ({len(context.sample_table)} samples)", level=2)
            clean_samples = context.sample_table.head(self.max_preview_rows).copy()
            for col in ("File1", "File2", "File"):
                if col in clean_samples.columns:
                    clean_samples[col] = [Path(str(v)).name if pd.notna(v) else "" for v in clean_samples[col].tolist()]
            self._docx_dataframe(doc, clean_samples)

        doc.add_heading("Pipeline Stage Health", level=1)
        self._docx_table(
            doc,
            [
                [s["label"], s["status"].title(), s["health"].upper(), s["tool"], self._short_value(s["output"], 100)]
                for s in stage_summary
            ],
            ["Stage", "Status", "Health", "Engine / Method", "Deliverables"],
        )

        for stage in stage_summary:
            if stage["status"] != "complete":
                continue
            doc.add_heading(stage["label"], level=1)
            doc.add_paragraph(stage["narrative"])
            doc.add_paragraph(
                f"Engine: {stage['tool']}  |  Health: {stage['health'].upper()} ({stage['health_reason']})  |  "
                f"Deliverables: {stage['output']}"
            )
            if stage["summary_stats"]:
                doc.add_heading("Summary Metrics", level=2)
                self._docx_table(
                    doc,
                    [[k, self._short_value(v)] for k, v in stage["summary_stats"].items()],
                    ["Metric", "Value"],
                )
            for entry in context.quantitative_tables.values():
                if entry.get("stage") == stage["stage"] and isinstance(entry.get("dataframe"), pd.DataFrame):
                    doc.add_heading(str(entry["title"]), level=2)
                    total_r = int(entry.get("total_rows", len(entry["dataframe"])))
                    qdf = entry["dataframe"].drop(
                        columns=[c for c in entry["dataframe"].columns if str(c).endswith("_URL")],
                        errors="ignore",
                    )
                    shown_docx = qdf.head(25)
                    doc.add_paragraph(
                        f"Showing top {len(shown_docx):,} of {total_r:,} entries."
                        if len(shown_docx) < total_r
                        else f"Total entries: {total_r:,}."
                    )
                    self._docx_dataframe(doc, shown_docx)

            selected_plots = self._select_representative_pngs(context, stage["stage"], limit=3)
            for plot in selected_plots:
                p_path = Path(plot["path"])
                if p_path.is_file():
                    try:
                        doc.add_picture(str(p_path), width=inches_cls(6.4))
                        cap_para = doc.add_paragraph(p_path.stem.replace("_", " "))
                        cap_para.runs[0].italic = True
                    except Exception:
                        continue

        doc.add_heading("Deliverable Footprint", level=1)
        self._docx_table(
            doc,
            self._stage_deliverable_rollup(context, stage_summary),
            ["Pipeline Stage", "Directory", "Tables", "Figures", "Other Artifacts", "Footprint"],
        )

        doc.save(path)
        return str(path)

    def _write_pdf(self, context: ReportContext) -> str:
        """
        Render a multi-page executive text and figure compilation PDF report to ``pyseqrna_report.pdf``.

        Args:
            context: Populated ``ReportContext`` for the run.

        Returns:
            String path to the written PDF report.
        """
        try:
            from matplotlib.backends.backend_pdf import PdfPages
            import matplotlib.image as mpimg
            import matplotlib.pyplot as plt
        except Exception as exc:
            raise ReportGenerationError("PDF report requires matplotlib.") from exc

        path = context.report_dir / "pyseqrna_report.pdf"
        pages = self._pdf_pages(context)
        with PdfPages(path) as pdf:
            for title, body in pages:
                fig = plt.figure(figsize=(8.5, 11))
                try:
                    fig.patch.set_facecolor("white")
                    fig.text(0.07, 0.95, title, fontsize=15, weight="bold", va="top", family="sans-serif")
                    fig.text(0.07, 0.90, body, fontsize=8.8, va="top", family="monospace", wrap=True)
                    pdf.savefig(fig, bbox_inches="tight")
                finally:
                    plt.close(fig)
            for plot in self._pdf_plot_pages(context, limit=24):
                try:
                    image = mpimg.imread(plot["path"])
                except Exception:
                    continue
                fig, ax = plt.subplots(figsize=(8.5, 11))
                try:
                    fig.patch.set_facecolor("white")
                    ax.imshow(image)
                    ax.set_axis_off()
                    clean_cap = Path(str(plot["name"])).stem.replace("_", " ")
                    fig.text(0.07, 0.96, clean_cap, fontsize=12, weight="bold", va="top", family="sans-serif")
                    pdf.savefig(fig, bbox_inches="tight")
                finally:
                    plt.close(fig)
        return str(path)

    def _pdf_plot_pages(self, context: ReportContext, limit: int = 24) -> List[Dict[str, Any]]:
        """Select up to ``limit`` curated raster plots across pipeline stages for PDF embedding."""
        selected: List[Dict[str, Any]] = []
        for stage in self._stage_summary(context):
            for plot in self._select_representative_pngs(context, stage["stage"], limit=3):
                if Path(plot["path"]).suffix.lower() in IMAGE_EXTENSIONS - {".svg"}:
                    selected.append(plot)
                if len(selected) >= limit:
                    return selected
        return selected

    def _pdf_pages(self, context: ReportContext) -> List[tuple[str, str]]:
        """Assemble concise executive `(title, body)` text pages for the PDF report."""
        stage_summary = self._stage_summary(context)
        pages = [
            (
                context.title,
                "\n".join(
                    [
                        f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
                        f"PySeqRNA version: {__version__}",
                        "",
                        "Executive Summary:",
                        *[
                            f"- {label}: {value} ({note})"
                            for label, value, note in self._dashboard_metrics(context, stage_summary)
                        ],
                        "",
                        "Study Configuration:",
                        *[f"- {k}: {v}" for k, v in self._input_rows(context)],
                    ]
                ),
            ),
        ]
        stage_lines = [
            f"{s['label']}: {s['status']} | {s['health'].upper()} | {s['tool']} | {self._short_value(s['output'], 72)}"
            for s in stage_summary
        ]
        pages.append(("Pipeline Stage Health", "\n".join(stage_lines)))
        for stage in stage_summary:
            if stage["status"] != "complete":
                continue
            body = [
                stage["narrative"],
                "",
                f"Engine / Method: {stage['tool']}",
                f"Health: {stage['health'].upper()} - {stage['health_reason']}",
                f"Deliverables: {stage['output']}",
            ]
            if stage["summary_stats"]:
                body.extend(["", "Summary Metrics:"])
                body.extend([f"- {k}: {self._short_value(v, 95)}" for k, v in stage["summary_stats"].items()])
            pages.append((stage["label"], "\n".join(body)))
        return pages

    def _dict_as_markdown(self, data: Dict[str, Any]) -> str:
        """Render a dictionary as a two-column Markdown Metric/Value table."""
        return self._markdown_table([[k, self._short_value(v)] for k, v in data.items()], ["Metric", "Value"])

    def _markdown_table(self, rows: List[List[Any]], headers: List[str]) -> str:
        """Format rows and headers into a pipe-delimited GitHub-flavored Markdown table."""
        if not headers:
            return ""
        clean_headers = [str(h).replace("\r", " ").replace("\n", " ").replace("|", "\\|") for h in headers]
        clean_rows = [
            [self._short_value(cell).replace("\r", " ").replace("\n", " ").replace("|", "\\|") for cell in row] for row in rows
        ]
        header = "| " + " | ".join(clean_headers) + " |"
        sep = "| " + " | ".join(["---"] * len(clean_headers)) + " |"
        body = ["| " + " | ".join(row) + " |" for row in clean_rows]
        return "\n".join([header, sep, *body])

    def _docx_table(self, doc: Any, rows: List[List[Any]], headers: List[str]) -> None:
        """Append a styled grid table populated with bold ``headers`` and ``rows`` to a DOCX document."""
        if not headers:
            return
        table = doc.add_table(rows=1, cols=len(headers))
        table.style = "Table Grid"
        for idx, header in enumerate(headers):
            cell = table.rows[0].cells[idx]
            cell.text = ""
            run = cell.paragraphs[0].add_run(str(header))
            run.bold = True
        for row in rows:
            cells = table.add_row().cells
            for idx, value in enumerate(row[: len(headers)]):
                cells[idx].text = self._short_value(value, 240)

    def _docx_dataframe(self, doc: Any, df: pd.DataFrame) -> None:
        """Render a pandas DataFrame into a DOCX grid table."""
        if df.shape[1] == 0:
            return
        rows = df.fillna("").astype(str).to_numpy().tolist()
        self._docx_table(doc, rows, [str(col) for col in df.columns])

    def _short_value(self, value: Any, limit: int = 180) -> str:
        """Convert arbitrary values to single-line strings truncated cleanly at ``limit`` characters."""
        if isinstance(value, (dict, list, tuple)):
            value = json.dumps(self._json_safe(value), ensure_ascii=True)
        text = str(value)
        if limit <= 3:
            return text[: max(0, limit)]
        if len(text) > limit:
            return text[: limit - 3] + "..."
        return text

    def _json_safe(self, value: Any) -> Any:
        """Recursively coerce Paths, NumPy/Pandas scalars, NaNs, and containers into strict JSON-serializable values."""
        if value is None or isinstance(value, (str, bool, int)):
            return value
        if isinstance(value, float):
            return None if (math.isnan(value) or math.isinf(value)) else value
        if isinstance(value, dict):
            return {str(k): self._json_safe(v) for k, v in value.items()}
        if isinstance(value, (list, tuple, set, frozenset)):
            return [self._json_safe(v) for v in value]
        if isinstance(value, Path):
            return str(value)
        if isinstance(value, (datetime, date, pd.Timestamp)):
            return value.isoformat()
        if isinstance(value, (np.ndarray, pd.Series, pd.Index)):
            return [self._json_safe(v) for v in value.tolist()]
        if isinstance(value, (bytes, bytearray)):
            return value.decode("utf-8", errors="replace")
        if value is pd.NA or value is pd.NaT:
            return None
        if isinstance(value, np.generic):
            return self._json_safe(value.item())
        if hasattr(value, "item") and callable(value.item):
            try:
                return self._json_safe(value.item())
            except Exception:
                return str(value)
        try:
            na_res = pd.isna(value)
            if isinstance(na_res, (bool, np.bool_)) and bool(na_res):
                return None
        except Exception:
            pass
        return str(value)


__all__ = ["ReportTextRenderersMixin"]

__author__ = "Naveen Duhan"
