#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Text and Document Report Renderers Mixin for PySeqRNA
=====================================================

Implements structured JSON, Markdown, Microsoft Word (DOCX), and multi-page
PDF report writers along with shared serialization, truncation, and tabular
formatting helpers.

Classes:
    ReportTextRenderersMixin - Mixin providing JSON, Markdown, DOCX, and PDF exporters.

:Created: January 29, 2025
:Updated: October 31, 2026
:Author: Naveen Duhan
:Version: 1.0.0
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
from .constants import ReportContext, ReportGenerationError, _ReportMixinBase


class ReportTextRenderersMixin(_ReportMixinBase):
    """Mixin rendering JSON, Markdown, DOCX, and PDF run reports."""

    def _write_json(self, context: ReportContext) -> str:
        """
        Serialize run metadata, stage summaries, inventory, and previews to ``pyseqrna_report.json``.

        Args:
            context: Populated ``ReportContext`` for the run.

        Returns:
            String path to the written JSON report.
        """
        path = context.report_dir / "pyseqrna_report.json"
        stage_summary = self._stage_summary(context)
        payload = {
            "title": context.title,
            "generated_at": datetime.now().isoformat(),
            "pyseqrna_version": __version__,
            "system": self._system_info(),
            "inputs": self._input_summary(context),
            "config": self._json_safe(context.config),
            "checkpoint": self._json_safe(context.checkpoint),
            "stage_summary": self._json_safe(stage_summary),
            "dashboard_metrics": self._json_safe(self._dashboard_metrics(context, stage_summary)),
            "output_inventory": self._json_safe(context.inventory),
            "table_previews": self._json_safe(
                {
                    key: {k: v for k, v in value.items() if k not in {"html", "markdown"}}
                    for key, value in context.previews.items()
                }
            ),
        }
        path.write_text(json.dumps(payload, indent=2, allow_nan=False), encoding="utf-8")
        return str(path)

    def _write_markdown(self, context: ReportContext) -> str:
        """
        Render and write the full Markdown report to ``pyseqrna_report.md``.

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
            f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
            f"PySeqRNA version: {__version__}",
            "",
            "## Run Dashboard",
            "",
            self._markdown_table(self._dashboard_metrics(context, stage_summary), ["Metric", "Value", "Notes"]),
            "",
            "## Analysis Inputs",
            "",
            self._markdown_table(self._input_rows(context), ["Item", "Value"]),
            "",
            "## Stage Summary",
            "",
            self._markdown_table(
                [
                    [s["label"], s["status"], s["health"], s["tool"], self._short_value(s["output"])]
                    for s in stage_summary
                ],
                ["Stage", "Status", "Health", "Tool/Method", "Main Output"],
            ),
            "",
            "## Stage Details",
            "",
        ]
        for stage in stage_summary:
            lines.extend([f"### {stage['label']}", "", stage["narrative"], ""])
            if stage["summary_stats"]:
                lines.extend(["Summary statistics:", "", self._dict_as_markdown(stage["summary_stats"]), ""])
            lines.append(f"Method note: {stage['method_explanation']}")
            lines.append(f"Health: {stage['health']} - {stage['health_reason']}")
            lines.append("")
            lines.extend(["Suggested checks:", ""])
            lines.extend([f"- {item}" for item in stage["action_items"]])
            lines.append("")
            files = [item for item in context.inventory if item["stage"] == stage["stage"]]
            if files:
                lines.extend(
                    [
                        "Key output files:",
                        "",
                        self._markdown_table(
                            [[f["relative_path"], f["description"], f"{f['size_kb']} KB"] for f in files[:20]],
                            ["File", "Description", "Size"],
                        ),
                        "",
                    ]
                )

        lines.extend(["## Output Inventory", ""])
        lines.append(
            self._markdown_table(
                [
                    [item["stage"], item["relative_path"], item["description"], f"{item['size_kb']} KB"]
                    for item in context.inventory
                ],
                ["Stage", "File", "Description", "Size"],
            )
        )
        lines.append("")

        lines.extend(["## Output File Column Guide", ""])
        for rel, preview in context.previews.items():
            lines.extend([f"### {rel}", ""])
            lines.append(
                self._markdown_table(
                    [[col, desc] for col, desc in preview.get("column_descriptions", {}).items()],
                    ["Column", "Description"],
                )
            )
            lines.extend(["", "Preview:", "", preview.get("markdown", ""), ""])

        path.write_text("\n".join(lines), encoding="utf-8")
        return str(path)

    def _write_docx(self, context: ReportContext) -> str:
        """
        Render and write a formatted Word document report to ``pyseqrna_report.docx``.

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
        except Exception as exc:
            raise ReportGenerationError("DOCX report requires python-docx. Install with: pip install python-docx") from exc

        path = context.report_dir / "pyseqrna_report.docx"
        stage_summary = self._stage_summary(context)
        doc = document_cls()
        doc.add_heading(context.title, 0)
        doc.add_paragraph(f"Generated {datetime.now().strftime('%Y-%m-%d %H:%M:%S')} with PySeqRNA {__version__}.")

        doc.add_heading("Run Dashboard", level=1)
        self._docx_table(doc, self._dashboard_metrics(context, stage_summary), ["Metric", "Value", "Notes"])

        doc.add_heading("Analysis Inputs", level=1)
        self._docx_table(doc, self._input_rows(context), ["Item", "Value"])
        if context.sample_table is not None:
            doc.add_heading("Sample Information", level=2)
            self._docx_dataframe(doc, context.sample_table.head(self.max_preview_rows))

        doc.add_heading("Stage Summary", level=1)
        self._docx_table(
            doc,
            [
                [s["label"], s["status"], s["health"], s["tool"], self._short_value(s["output"])]
                for s in stage_summary
            ],
            ["Stage", "Status", "Health", "Tool/Method", "Main Output"],
        )

        for stage in stage_summary:
            doc.add_heading(stage["label"], level=1)
            doc.add_paragraph(stage["narrative"])
            doc.add_paragraph(f"Method note: {stage['method_explanation']}")
            doc.add_paragraph(f"Health: {stage['health']} - {stage['health_reason']}")
            doc.add_paragraph(f"Status: {stage['status']}")
            doc.add_paragraph(f"Tool/method: {stage['tool']}")
            doc.add_heading("Suggested Checks", level=2)
            for item in stage["action_items"]:
                doc.add_paragraph(item, style="List Bullet")
            if stage["summary_stats"]:
                doc.add_heading("Summary Statistics", level=2)
                self._docx_table(
                    doc,
                    [[k, self._short_value(v)] for k, v in stage["summary_stats"].items()],
                    ["Metric", "Value"],
                )
            files = [item for item in context.inventory if item["stage"] == stage["stage"]]
            if files:
                doc.add_heading("Output Files", level=2)
                self._docx_table(
                    doc,
                    [[f["relative_path"], f["description"], f"{f['size_kb']} KB"] for f in files[:15]],
                    ["File", "Description", "Size"],
                )

        doc.add_heading("Output File Column Guide", level=1)
        for rel, preview in list(context.previews.items())[:12]:
            doc.add_heading(rel, level=2)
            self._docx_table(
                doc,
                [[col, desc] for col, desc in preview.get("column_descriptions", {}).items()],
                ["Column", "Description"],
            )

        for section in doc.sections:
            section.top_margin = inches_cls(0.7)
            section.bottom_margin = inches_cls(0.7)
            section.left_margin = inches_cls(0.7)
            section.right_margin = inches_cls(0.7)

        doc.save(path)
        return str(path)

    def _write_pdf(self, context: ReportContext) -> str:
        """
        Render a multi-page text and plot compilation PDF report to ``pyseqrna_report.pdf``.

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
                    fig.text(0.08, 0.95, title, fontsize=16, weight="bold", va="top")
                    fig.text(0.08, 0.90, body, fontsize=9, va="top", family="monospace", wrap=True)
                    pdf.savefig(fig, bbox_inches="tight")
                finally:
                    plt.close(fig)
            for plot in self._pdf_plot_pages(context, limit=30):
                try:
                    image = mpimg.imread(plot["path"])
                except Exception:
                    continue
                fig, ax = plt.subplots(figsize=(8.5, 11))
                try:
                    fig.patch.set_facecolor("white")
                    ax.imshow(image)
                    ax.set_axis_off()
                    fig.text(0.08, 0.96, plot["relative_path"], fontsize=11, weight="bold", va="top")
                    pdf.savefig(fig, bbox_inches="tight")
                finally:
                    plt.close(fig)
        return str(path)

    def _pdf_plot_pages(self, context: ReportContext, limit: int = 30) -> List[Dict[str, Any]]:
        """Select up to ``limit`` representative raster plots across pipeline stages for PDF embedding."""
        selected: List[Dict[str, Any]] = []
        for stage in self._stage_summary(context):
            files = [item for item in context.inventory if item["stage"] == stage["stage"]]
            for plot in self._stage_plots(files)[:3]:
                if Path(plot["path"]).suffix.lower() in {".png", ".jpg", ".jpeg"}:
                    selected.append(plot)
                if len(selected) >= limit:
                    return selected
        return selected

    def _pdf_pages(self, context: ReportContext) -> List[tuple[str, str]]:
        """Assemble `(title, body)` text pages for the PDF report."""
        stage_summary = self._stage_summary(context)
        pages = [
            (
                context.title,
                "\n".join(
                    [
                        f"Generated: {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}",
                        f"PySeqRNA version: {__version__}",
                        "",
                        "Analysis Inputs:",
                        *[f"- {k}: {v}" for k, v in self._input_rows(context)],
                    ]
                ),
            ),
            (
                "Run Dashboard",
                "\n".join(
                    f"{label}: {value} - {note}" for label, value, note in self._dashboard_metrics(context, stage_summary)
                ),
            ),
        ]
        stage_lines = [
            f"{s['label']}: {s['status']} | health={s['health']} | tool={s['tool']} | output={self._short_value(s['output'], 90)}"
            for s in stage_summary
        ]
        pages.append(("Stage Summary", "\n".join(stage_lines)))
        for stage in stage_summary:
            files = [item for item in context.inventory if item["stage"] == stage["stage"]]
            body = [
                stage["narrative"],
                "",
                f"Status: {stage['status']}",
                f"Health: {stage['health']} - {stage['health_reason']}",
                f"Tool/method: {stage['tool']}",
                "",
                "Suggested checks:",
                *[f"- {item}" for item in stage["action_items"]],
            ]
            if stage["summary_stats"]:
                body.extend(["", "Summary statistics:"])
                body.extend([f"- {k}: {self._short_value(v, 100)}" for k, v in stage["summary_stats"].items()])
            if files:
                body.extend(["", "Output files:"])
                body.extend([f"- {f['relative_path']} ({f['size_kb']} KB): {f['description']}" for f in files[:20]])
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
            [self._short_value(cell).replace("\r", " ").replace("\n", " ").replace("|", "\\|") for cell in row]
            for row in rows
        ]
        header = "| " + " | ".join(clean_headers) + " |"
        sep = "| " + " | ".join(["---"] * len(clean_headers)) + " |"
        body = ["| " + " | ".join(row) + " |" for row in clean_rows]
        return "\n".join([header, sep, *body])

    def _docx_table(self, doc: Any, rows: List[List[Any]], headers: List[str]) -> None:
        """Append a bordered grid table populated with ``headers`` and ``rows`` to a DOCX document."""
        if not headers:
            return
        table = doc.add_table(rows=1, cols=len(headers))
        table.style = "Table Grid"
        for idx, header in enumerate(headers):
            table.rows[0].cells[idx].text = str(header)
        for row in rows:
            cells = table.add_row().cells
            for idx, value in enumerate(row[: len(headers)]):
                cells[idx].text = self._short_value(value, 300)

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
