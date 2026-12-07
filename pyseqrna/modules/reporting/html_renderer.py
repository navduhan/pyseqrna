#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Interactive HTML Report Renderer Mixin for PySeqRNA
===================================================

Renders self-contained, responsive HTML run reports featuring sticky section
navigation, KPI dashboard cards, stage health badges, embedded plot galleries,
client-side filterable output inventories, and tabular previews.

Classes:
    ReportHtmlRendererMixin - Mixin providing HTML report assembly and helper markup builders.

:Created: August 5, 2024
:Updated: September 24, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from datetime import datetime
import html
import os
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence

import pandas as pd

from ...__version__ import __version__
from .constants import IMAGE_EXTENSIONS, ReportContext


class ReportHtmlRendererMixin:
    """Mixin rendering interactive HTML run reports and component fragments."""

    def _write_html(self, context: ReportContext) -> str:
        """
        Render and write the full HTML report to ``pyseqrna_report.html``.

        Args:
            context: Populated ``ReportContext`` for the target run directory.

        Returns:
            String path to the generated HTML report file.
        """
        path = context.report_dir / "pyseqrna_report.html"
        stage_summary = self._stage_summary(context)
        dashboard_cards = self._dashboard_cards_html(self._dashboard_metrics(context, stage_summary))
        nav = "\n".join(f'<a href="#{stage["stage"]}">{html.escape(stage["label"])}</a>' for stage in stage_summary)
        stage_cards = []
        for stage in stage_summary:
            files = [item for item in context.inventory if item["stage"] == stage["stage"]]
            plots = self._stage_plots(files)
            file_rows = "\n".join(
                "<tr>"
                f"<td><a href='{html.escape(self._relative_report_link(context, f['path']))}'>{html.escape(f['relative_path'])}</a></td>"
                f"<td>{html.escape(f['description'])}</td>"
                f"<td>{f['size_kb']} KB</td>"
                "</tr>"
                for f in files[:30]
            )
            stats_html = (
                self._dict_as_html(stage["summary_stats"])
                if stage["summary_stats"]
                else "<p>No summary statistics recorded.</p>"
            )
            action_items = "\n".join(f"<li>{html.escape(item)}</li>" for item in stage["action_items"])
            plot_gallery = self._plot_gallery_html(context, plots[:24])
            stage_cards.append(
                f"""
                <section id="{stage["stage"]}" class="card">
                  <h2>{html.escape(stage["label"])}</h2>
                  <p>
                    <span class="status {stage["status"].replace(" ", "-")}">{html.escape(stage["status"].title())}</span>
                    <span class="health health-{stage["health"]}">{html.escape(stage["health"].upper())}</span>
                  </p>
                  <p>{html.escape(stage["narrative"])}</p>
                  <p><strong>Method note:</strong> {html.escape(stage["method_explanation"])}</p>
                  <p><strong>Health note:</strong> {html.escape(stage["health_reason"])}</p>
                  <p><strong>Tool/method:</strong> {html.escape(str(stage["tool"]))}</p>
                  <p><strong>Completion time:</strong> {html.escape(str(stage["completion_time"]))}</p>
                  <h3>Suggested Checks</h3>
                  <ul>{action_items}</ul>
                  <h3>Summary Statistics</h3>
                  {stats_html}
                  <h3>Plots and Figures</h3>
                  {plot_gallery}
                  <h3>Output Files</h3>
                  <table><thead><tr><th>File</th><th>Description</th><th>Size</th></tr></thead><tbody>{file_rows}</tbody></table>
                </section>
                """
            )

        preview_sections = []
        for rel, preview in context.previews.items():
            col_rows = "\n".join(
                f"<tr><td>{html.escape(col)}</td><td>{html.escape(desc)}</td></tr>"
                for col, desc in preview.get("column_descriptions", {}).items()
            )
            preview_sections.append(
                f"""
                <section class="card">
                  <h3>{html.escape(rel)}</h3>
                  <p><a href="{html.escape(self._relative_report_link(context, context.output_dir / rel))}">Open result file</a></p>
                  <h4>Column Guide</h4>
                  <table><thead><tr><th>Column</th><th>Description</th></tr></thead><tbody>{col_rows}</tbody></table>
                  <h4>Preview</h4>
                  <div class="table-wrap">{preview.get("html", "")}</div>
                </section>
                """
            )

        html_text = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{html.escape(context.title)}</title>
  <style>
    :root {{ --ink:#18212f; --muted:#607084; --line:#dbe3ee; --brand:#0f766e; --bg:#f6f8fb; --card:#ffffff; }}
    body {{ margin:0; font-family: Arial, sans-serif; color:var(--ink); background:var(--bg); line-height:1.55; }}
    header {{ padding:38px 42px; background:linear-gradient(135deg,#0f766e,#123047); color:white; }}
    header h1 {{ margin:0; font-size:34px; }}
    header p {{ margin:8px 0 0; color:#d9fffb; }}
    .layout {{ display:grid; grid-template-columns:280px 1fr; gap:24px; padding:24px; }}
    nav {{ position:sticky; top:20px; align-self:start; background:var(--card); border:1px solid var(--line); border-radius:16px; padding:18px; }}
    nav a {{ display:block; padding:7px 0; color:var(--brand); text-decoration:none; }}
    main {{ min-width:0; }}
    .card {{ background:var(--card); border:1px solid var(--line); border-radius:18px; padding:22px; margin-bottom:22px; box-shadow:0 12px 28px rgba(24,33,47,0.06); }}
    .metric-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(170px,1fr)); gap:14px; margin-top:18px; }}
    .metric {{ border:1px solid var(--line); border-radius:14px; padding:15px; background:linear-gradient(180deg,#ffffff,#f8fbfb); }}
    .metric .label {{ color:var(--muted); font-size:12px; text-transform:uppercase; letter-spacing:.04em; }}
    .metric .value {{ display:block; font-size:26px; font-weight:800; color:#123047; margin:5px 0; }}
    .metric .note {{ color:var(--muted); font-size:12px; }}
    h2 {{ margin-top:0; }}
    table {{ border-collapse:collapse; width:100%; margin:12px 0; font-size:13px; }}
    th, td {{ border:1px solid var(--line); padding:8px; text-align:left; vertical-align:top; }}
    th {{ background:#eef6f5; }}
    .table-wrap {{ overflow:auto; max-height:480px; border:1px solid var(--line); border-radius:12px; }}
    .status {{ display:inline-block; padding:4px 10px; border-radius:999px; font-weight:bold; font-size:12px; }}
    .health {{ display:inline-block; padding:4px 10px; border-radius:999px; font-weight:bold; font-size:12px; margin-left:6px; }}
    .complete {{ background:#dcfce7; color:#166534; }}
    .not-completed {{ background:#fef3c7; color:#92400e; }}
    .health-pass {{ background:#dcfce7; color:#166534; }}
    .health-warn {{ background:#fee2e2; color:#991b1b; }}
    .health-skip {{ background:#f1f5f9; color:#475569; }}
    .health-info {{ background:#dbeafe; color:#1e40af; }}
    .filter-input {{ width:100%; box-sizing:border-box; border:1px solid var(--line); border-radius:12px; padding:11px 13px; font-size:14px; }}
    .plot-grid {{ display:grid; grid-template-columns:repeat(auto-fit,minmax(260px,1fr)); gap:16px; margin:12px 0; }}
    .plot-card {{ border:1px solid var(--line); border-radius:14px; background:#fbfdff; overflow:hidden; }}
    .plot-card img {{ display:block; width:100%; height:auto; background:white; }}
    .plot-card figcaption {{ padding:9px 11px; font-size:12px; color:var(--muted); border-top:1px solid var(--line); word-break:break-word; }}
    code {{ background:#edf2f7; padding:2px 5px; border-radius:5px; }}
    @media (max-width:900px) {{ .layout {{ grid-template-columns:1fr; }} nav {{ position:relative; top:auto; }} }}
  </style>
</head>
<body>
  <header>
    <h1>{html.escape(context.title)}</h1>
    <p>Generated {datetime.now().strftime("%Y-%m-%d %H:%M:%S")} with PySeqRNA {__version__}</p>
  </header>
  <div class="layout">
    <nav>
      <strong>Report Sections</strong>
      <a href="#inputs">Analysis Inputs</a>
      <a href="#dashboard">Run Dashboard</a>
      <a href="#summary">Stage Summary</a>
      {nav}
      <a href="#inventory">Output Inventory</a>
      <a href="#columns">Output Columns</a>
    </nav>
    <main>
      <section id="dashboard" class="card">
        <h2>Run Dashboard</h2>
        <p>This dashboard gives a quick summary of samples, stage completion, warnings, and detected outputs before the detailed report.</p>
        <div class="metric-grid">{dashboard_cards}</div>
      </section>
      <section id="inputs" class="card">
        <h2>Analysis Inputs</h2>
        {self._rows_as_html_table(self._input_rows(context), ["Item", "Value"])}
        {self._sample_table_html(context.sample_table)}
      </section>
      <section id="summary" class="card">
        <h2>Stage Summary</h2>
        {self._rows_as_html_table([[s["label"], s["status"], s["health"], s["tool"], self._short_value(s["output"])] for s in stage_summary], ["Stage", "Status", "Health", "Tool/Method", "Main Output"])}
      </section>
      {"".join(stage_cards)}
      <section id="inventory" class="card">
        <h2>Output Inventory</h2>
        <p>Filter outputs by stage, filename, or description.</p>
        <input id="inventoryFilter" class="filter-input" type="search" placeholder="Filter output files...">
        {self._inventory_table_html(context)}
      </section>
      <section id="columns" class="card">
        <h2>Output File Column Guide and Previews</h2>
        <p>The following sections explain detected tabular output files and show a small preview of each file.</p>
      </section>
      {"".join(preview_sections)}
    </main>
  </div>
  <script>
    const filter = document.getElementById('inventoryFilter');
    if (filter) {{
      filter.addEventListener('input', () => {{
        const query = filter.value.toLowerCase();
        document.querySelectorAll('#inventoryTable tbody tr').forEach((row) => {{
          row.style.display = row.innerText.toLowerCase().includes(query) ? '' : 'none';
        }});
      }});
    }}
  </script>
</body>
</html>
"""
        path.write_text(html_text, encoding="utf-8")
        return str(path)

    def _sample_table_html(self, df: Optional[pd.DataFrame]) -> str:
        """Render the input sample metadata sheet preview as an HTML table block."""
        if df is None:
            return "<p>No sample table was provided to the report generator.</p>"
        return "<h3>Sample Information</h3>" + df.head(self.max_preview_rows).to_html(
            index=False, classes="data-table", border=0
        )

    def _stage_plots(self, files: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Filter and sort embeddable raster/vector image files for a pipeline stage."""
        plots = [item for item in files if item.get("extension") in IMAGE_EXTENSIONS]
        return sorted(plots, key=lambda item: item["relative_path"])

    def _plot_gallery_html(self, context: ReportContext, plots: Sequence[Dict[str, Any]]) -> str:
        """Build a responsive HTML figure card gallery for stage visualization files."""
        if not plots:
            return "<p>No embeddable plot images detected for this stage.</p>"
        cards = []
        for plot in plots:
            link = html.escape(self._relative_report_link(context, plot["path"]))
            caption = html.escape(plot["relative_path"])
            cards.append(
                '<figure class="plot-card">'
                f'<a href="{link}"><img src="{link}" alt="{caption}"></a>'
                f"<figcaption>{caption}</figcaption>"
                "</figure>"
            )
        return '<div class="plot-grid">' + "\n".join(cards) + "</div>"

    def _dashboard_cards_html(self, metrics: List[List[str]]) -> str:
        """Render run-level summary metrics as styled dashboard KPI cards."""
        cards = []
        for label, value, note in metrics:
            cards.append(
                '<div class="metric">'
                f'<span class="label">{html.escape(label)}</span>'
                f'<span class="value">{html.escape(value)}</span>'
                f'<span class="note">{html.escape(note)}</span>'
                "</div>"
            )
        return "\n".join(cards)

    def _inventory_table_html(self, context: ReportContext) -> str:
        """Render the complete filterable HTML output file inventory table."""
        rows = []
        for item in context.inventory:
            rows.append(
                "<tr>"
                f"<td>{html.escape(item['stage'])}</td>"
                f"<td><a href='{html.escape(self._relative_report_link(context, item['path']))}'>{html.escape(item['relative_path'])}</a></td>"
                f"<td>{html.escape(item['description'])}</td>"
                f"<td>{html.escape(item['extension'] or 'none')}</td>"
                f"<td>{item['size_kb']} KB</td>"
                "</tr>"
            )
        return (
            '<div class="table-wrap">'
            '<table id="inventoryTable"><thead><tr>'
            "<th>Stage</th><th>File</th><th>Description</th><th>Type</th><th>Size</th>"
            "</tr></thead><tbody>" + "\n".join(rows) + "</tbody></table></div>"
        )

    def _rows_as_html_table(self, rows: List[List[Any]], headers: List[str]) -> str:
        """Format arbitrary two-dimensional rows and headers into an escaped HTML table."""
        head = "".join(f"<th>{html.escape(str(h))}</th>" for h in headers)
        body = "\n".join(
            "<tr>" + "".join(f"<td>{html.escape(self._short_value(cell))}</td>" for cell in row) + "</tr>" for row in rows
        )
        return f"<table><thead><tr>{head}</tr></thead><tbody>{body}</tbody></table>"

    def _relative_report_link(self, context: ReportContext, target: str | Path) -> str:
        """Compute a POSIX relative URL from the report directory to a target output file."""
        try:
            return Path(target).resolve().relative_to(context.report_dir.resolve()).as_posix()
        except ValueError:
            return (
                Path(target).resolve().relative_to(context.output_dir.resolve()).as_posix()
                if context.report_dir.resolve() == context.output_dir.resolve()
                else Path(os.path.relpath(Path(target).resolve(), context.report_dir.resolve())).as_posix()
            )

    def _dict_as_html(self, data: Dict[str, Any]) -> str:
        """Render a key-value mapping as a two-column Metric/Value HTML table."""
        return self._rows_as_html_table([[k, self._short_value(v)] for k, v in data.items()], ["Metric", "Value"])


__all__ = ["ReportHtmlRendererMixin"]

__author__ = "Naveen Duhan"
