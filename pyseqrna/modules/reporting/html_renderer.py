#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Interactive Executive HTML Report Renderer Mixin for PySeqRNA
=============================================================

Renders self-contained, portable editorial HTML run reports featuring sticky
section navigation, run KPI cards, quantitative stage summary tables, interactive
tabbed visualization explorers with contrast switching, native light-dismiss
``<dialog>`` figure zoom, and compact deliverable rollups without raw path spam.

Classes:
    ReportHtmlRendererMixin - Mixin providing self-contained HTML report assembly.

:Created: August 5, 2024
:Updated: December 8, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

import base64
from datetime import datetime
import html
import mimetypes
import os
from pathlib import Path
import re
from typing import Any, Dict, List, Optional, Sequence
from urllib.parse import quote

import pandas as pd

from ...__version__ import __version__
from .constants import IMAGE_EXTENSIONS, ReportContext, _ReportMixinBase

MAX_INLINE_IMAGE_BYTES = 2_600_000


class ReportHtmlRendererMixin(_ReportMixinBase):
    """Mixin rendering self-contained interactive HTML run reports."""

    def _write_html(self, context: ReportContext) -> str:
        """
        Render and write the self-contained executive HTML report to ``pyseqrna_report.html``.

        Args:
            context: Populated ``ReportContext`` for the target run directory.

        Returns:
            String path to the generated HTML report file.
        """
        path = context.report_dir / "pyseqrna_report.html"
        stage_summary = self._stage_summary(context)
        active_stages = [
            s
            for s in stage_summary
            if s["status"] == "complete" or any(item["stage"] == s["stage"] for item in context.inventory)
        ]
        dashboard_cards = self._dashboard_cards_html(self._dashboard_metrics(context, stage_summary))
        nav_links = "\n".join(
            f'<a href="#{stage["stage"]}">'
            f'<span class="nav-dot dot-{stage["health"]}" aria-hidden="true"></span>'
            f"{html.escape(stage['label'])}</a>"
            for stage in active_stages
        )
        stage_cards = [self._render_stage_section(context, stage) for stage in active_stages]
        deliverable_rows = self._stage_deliverable_rollup(context, stage_summary)
        deliverable_table = self._rows_as_html_table(
            deliverable_rows,
            ["Pipeline Stage", "Directory", "Tables", "Figures", "Other Artifacts", "Footprint"],
            caption="Summary of generated deliverables by pipeline stage",
        )
        glossary_html = self._glossary_details_html(context)

        html_text = f"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <meta name="viewport" content="width=device-width, initial-scale=1">
  <title>{html.escape(context.title)}</title>
  <style>
    :root {{
      --paper: #fbf9f5;
      --surface: #ffffff;
      --surface-alt: #f4f1ea;
      --ink: #17202a;
      --ink-soft: #4e5d6c;
      --line: #e3ddd2;
      --line-strong: #cbc2b3;
      --accent: #0d5c54;
      --accent-soft: #e6f2f0;
      --signal-blue: #0072b2;
      --signal-vermilion: #d55e00;
      --signal-emerald: #009e73;
      --signal-amber: #e69f00;
      --font-display: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", Palatino, Georgia, serif;
      --font-sans: "Avenir Next", "Source Sans 3", "Optima", "Segoe UI", sans-serif;
      --font-mono: "SF Mono", "JetBrains Mono", "Menlo", "Consolas", monospace;
      --radius-lg: 16px;
      --radius-md: 11px;
      --shadow-card: 0 10px 30px rgba(23, 32, 42, 0.05);
    }}
    *, *::before, *::after {{ box-sizing: border-box; }}
    html {{ scroll-behavior: smooth; }}
    @media (prefers-reduced-motion: reduce) {{
      html {{ scroll-behavior: auto; }}
      *, *::before, *::after {{ animation-duration: 0.01ms !important; transition-duration: 0.01ms !important; }}
    }}
    body {{
      margin: 0;
      font-family: var(--font-sans);
      color: var(--ink);
      background:
        radial-gradient(circle at 10% 0%, rgba(13, 92, 84, 0.05), transparent 36%),
        radial-gradient(circle at 92% 6%, rgba(0, 114, 178, 0.05), transparent 32%),
        var(--paper);
      line-height: 1.6;
      font-size: 0.96rem;
    }}
    .hero {{
      position: relative;
      padding: 2.6rem 3rem 2.3rem;
      background:
        linear-gradient(125deg, #0b2935 0%, #0d5c54 62%, #134a5e 100%);
      color: #f9fbfb;
      border-block-end: 3px solid var(--signal-amber);
      overflow: hidden;
    }}
    .hero::after {{
      content: "";
      position: absolute;
      inset: 0;
      background-image:
        linear-gradient(to right, rgba(255,255,255,0.04) 1px, transparent 1px),
        linear-gradient(to bottom, rgba(255,255,255,0.04) 1px, transparent 1px);
      background-size: 32px 32px;
      pointer-events: none;
    }}
    .hero-inner {{ position: relative; z-index: 1; max-width: 1440px; margin: 0 auto; }}
    .eyebrow {{
      display: inline-block;
      font-family: var(--font-mono);
      font-size: 0.74rem;
      letter-spacing: 0.12em;
      text-transform: uppercase;
      color: #b7ebe4;
      background: rgba(255, 255, 255, 0.09);
      padding: 0.25rem 0.65rem;
      border-radius: 999px;
      margin-block-end: 0.75rem;
    }}
    .hero h1 {{
      margin: 0;
      font-family: var(--font-display);
      font-size: clamp(1.75rem, 2.8vw, 2.5rem);
      font-weight: 700;
      letter-spacing: -0.01em;
      text-wrap: balance;
    }}
    .hero-meta {{
      margin: 0.55rem 0 0;
      color: #d6efec;
      font-size: 0.9rem;
      font-family: var(--font-mono);
    }}
    .shell {{
      max-width: 1480px;
      margin: 0 auto;
      display: grid;
      grid-template-columns: 262px minmax(0, 1fr);
      gap: 1.6rem;
      padding: 1.6rem 2rem 3rem;
    }}
    .toc {{
      position: sticky;
      top: 1.1rem;
      align-self: start;
      max-height: calc(100vh - 2.2rem);
      overflow-y: auto;
      background: var(--surface);
      border: 1px solid var(--line);
      border-radius: var(--radius-lg);
      padding: 1.1rem 1rem;
      box-shadow: var(--shadow-card);
    }}
    .toc-title {{
      display: block;
      font-family: var(--font-mono);
      font-size: 0.72rem;
      letter-spacing: 0.1em;
      text-transform: uppercase;
      color: var(--ink-soft);
      padding: 0 0.45rem 0.55rem;
      border-block-end: 1px solid var(--line);
      margin-block-end: 0.55rem;
    }}
    .toc a {{
      display: flex;
      align-items: center;
      gap: 0.5rem;
      padding: 0.38rem 0.5rem;
      border-radius: 8px;
      color: var(--ink);
      text-decoration: none;
      font-size: 0.86rem;
      line-height: 1.3;
      transition: background-color 0.15s ease, color 0.15s ease;
    }}
    .toc a:hover, .toc a:focus-visible {{
      background: var(--accent-soft);
      color: var(--accent);
    }}
    .toc-divider {{
      height: 1px;
      background: var(--line);
      margin: 0.55rem 0;
    }}
    .nav-dot {{
      width: 7px;
      height: 7px;
      border-radius: 999px;
      flex: none;
      background: #94a3b8;
    }}
    .dot-pass {{ background: var(--signal-emerald); }}
    .dot-warn {{ background: var(--signal-vermilion); }}
    .dot-info {{ background: var(--signal-blue); }}
    main {{ min-width: 0; }}
    :target {{ scroll-margin-top: 1.2rem; }}
    .card {{
      background: var(--surface);
      border: 1px solid var(--line);
      border-radius: var(--radius-lg);
      padding: 1.55rem 1.7rem;
      margin-block-end: 1.35rem;
      box-shadow: var(--shadow-card);
    }}
    .section-header {{
      display: flex;
      flex-wrap: wrap;
      align-items: baseline;
      justify-content: space-between;
      gap: 0.75rem;
      padding-block-end: 0.75rem;
      margin-block-end: 1rem;
      border-block-end: 1px solid var(--line);
    }}
    h2 {{
      margin: 0;
      font-family: var(--font-display);
      font-size: 1.42rem;
      color: #102530;
      text-wrap: balance;
    }}
    h3 {{
      margin: 1.25rem 0 0.55rem;
      font-family: var(--font-display);
      font-size: 1.08rem;
      color: #16303d;
    }}
    .lead {{ margin: 0 0 0.85rem; color: var(--ink-soft); max-width: 82ch; }}
    .badges {{ display: flex; flex-wrap: wrap; align-items: center; gap: 0.45rem; }}
    .badge {{
      display: inline-flex;
      align-items: center;
      padding: 0.22rem 0.65rem;
      border-radius: 999px;
      font-family: var(--font-mono);
      font-size: 0.73rem;
      font-weight: 600;
      letter-spacing: 0.03em;
    }}
    .badge-pass {{ background: #e1f6ee; color: #0a5c42; border: 1px solid #b5e6d2; }}
    .badge-warn {{ background: #fdece6; color: #9c3108; border: 1px solid #f6c4b2; }}
    .badge-skip {{ background: #f1f3f5; color: #52606d; border: 1px solid #d9dfe5; }}
    .badge-info {{ background: #e3effa; color: #0b4f82; border: 1px solid #bad7f2; }}
    .badge-tool {{ background: var(--surface-alt); color: #2b3a47; border: 1px solid var(--line-strong); }}
    .metric-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(175px, 1fr));
      gap: 0.9rem;
      margin-block-start: 0.85rem;
    }}
    .metric {{
      border: 1px solid var(--line);
      border-block-start: 3px solid var(--accent);
      border-radius: var(--radius-md);
      padding: 0.95rem 1.05rem;
      background: linear-gradient(180deg, #ffffff 0%, #faf8f3 100%);
    }}
    .metric .label {{
      display: block;
      color: var(--ink-soft);
      font-family: var(--font-mono);
      font-size: 0.72rem;
      text-transform: uppercase;
      letter-spacing: 0.06em;
    }}
    .metric .value {{
      display: block;
      font-family: var(--font-mono);
      font-variant-numeric: tabular-nums;
      font-size: 1.65rem;
      font-weight: 700;
      color: #0e2a36;
      margin: 0.25rem 0;
    }}
    .metric .note {{ color: var(--ink-soft); font-size: 0.78rem; line-height: 1.35; }}
    .two-col {{
      display: grid;
      grid-template-columns: minmax(280px, 1fr) minmax(320px, 1.35fr);
      gap: 1.25rem;
      align-items: start;
    }}
    .table-wrapper {{
      overflow: auto;
      max-inline-size: 100%;
      max-block-size: min(460px, 72vh);
      container-type: inline-size;
      border: 1px solid var(--line);
      border-radius: var(--radius-md);
      background: var(--surface);
      margin: 0.65rem 0 0.95rem;
    }}
    .table-wrapper:focus-visible {{
      outline: 2px solid var(--accent);
      outline-offset: 2px;
    }}
    table {{
      border-collapse: separate;
      border-spacing: 0;
      width: 100%;
      font-size: 0.85rem;
      font-variant-numeric: tabular-nums;
    }}
    caption {{
      position: absolute;
      width: 1px;
      height: 1px;
      overflow: hidden;
      clip-path: inset(50%);
      white-space: nowrap;
    }}
    thead {{
      position: sticky;
      inset-block-start: 0;
      z-index: 2;
    }}
    th, td {{
      padding: 0.55rem 0.75rem;
      text-align: left;
      vertical-align: top;
      border-block-end: 1px solid var(--line);
    }}
    thead th {{
      background: #eff5f4;
      color: #12333b;
      font-weight: 700;
      font-size: 0.8rem;
      letter-spacing: 0.02em;
      white-space: nowrap;
      border-block-end: 2px solid #c9dcd8;
    }}
    tbody tr:nth-child(even) td {{ background: #fcfbf8; }}
    tbody tr:hover td {{ background: #f2f8f7; }}
    td a {{
      color: var(--signal-blue);
      font-weight: 600;
      text-decoration: none;
    }}
    td a:hover {{ text-decoration: underline; }}
    .kv-pills {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(185px, 1fr));
      gap: 0.65rem;
      margin: 0.75rem 0 1rem;
    }}
    .kv-pill {{
      background: var(--surface-alt);
      border: 1px solid var(--line);
      border-radius: 10px;
      padding: 0.55rem 0.75rem;
    }}
    .kv-pill .k {{
      display: block;
      font-size: 0.72rem;
      font-family: var(--font-mono);
      text-transform: uppercase;
      color: var(--ink-soft);
    }}
    .kv-pill .v {{
      display: block;
      font-family: var(--font-mono);
      font-variant-numeric: tabular-nums;
      font-weight: 600;
      font-size: 0.92rem;
      color: var(--ink);
      word-break: break-word;
    }}
    .plot-grid {{
      display: grid;
      grid-template-columns: repeat(auto-fit, minmax(310px, 1fr));
      gap: 1.05rem;
      margin: 0.85rem 0;
    }}
    .plot-card {{
      margin: 0;
      border: 1px solid var(--line);
      border-radius: var(--radius-md);
      background: #ffffff;
      overflow: hidden;
      display: flex;
      flex-direction: column;
      transition: transform 0.16s ease, box-shadow 0.16s ease;
    }}
    .plot-card:hover {{
      transform: translateY(-2px);
      box-shadow: 0 10px 22px rgba(23, 32, 42, 0.09);
    }}
    .plot-wide {{ grid-column: 1 / -1; }}
    .plot-btn {{
      appearance: none;
      border: 0;
      padding: 0.65rem;
      margin: 0;
      background: #ffffff;
      cursor: zoom-in;
      width: 100%;
      display: block;
    }}
    .plot-btn:focus-visible {{
      outline: 2px solid var(--accent);
      outline-offset: -2px;
    }}
    .plot-card img {{
      display: block;
      width: 100%;
      height: auto;
      max-height: 560px;
      object-fit: contain;
      background: #ffffff;
    }}
    .plot-card figcaption {{
      padding: 0.55rem 0.85rem;
      font-size: 0.82rem;
      font-weight: 600;
      color: #263645;
      background: #faf8f4;
      border-block-start: 1px solid var(--line);
      display: flex;
      justify-content: space-between;
      align-items: center;
      gap: 0.5rem;
    }}
    .zoom-hint {{
      font-family: var(--font-mono);
      font-size: 0.7rem;
      font-weight: 400;
      color: var(--ink-soft);
    }}
    /* Accessible single-row scrollable tabs (Modern Web Guidance) */
    .tabs {{ margin-block-start: 0.85rem; }}
    .tablist {{
      display: flex;
      overflow-x: auto;
      gap: 0.25rem;
      border-block-end: 1px solid var(--line-strong);
      scrollbar-width: thin;
    }}
    [role="tab"] {{
      position: relative;
      flex: none;
      appearance: none;
      background: transparent;
      border: 0;
      padding: 0.62rem 1rem;
      font-family: var(--font-sans);
      font-size: 0.88rem;
      font-weight: 600;
      color: var(--ink-soft);
      cursor: pointer;
      white-space: nowrap;
    }}
    [role="tab"]:hover {{ color: var(--ink); }}
    [role="tab"]:focus-visible {{
      outline: 2px solid var(--accent);
      outline-offset: -2px;
      border-radius: 6px 6px 0 0;
    }}
    [role="tab"][aria-selected="true"] {{
      color: var(--accent);
    }}
    [role="tab"][aria-selected="true"]::after {{
      content: "";
      position: absolute;
      inset: auto 0 0;
      border-block-end: 3px solid var(--accent);
    }}
    .tabpanel-inner {{
      padding-block-start: 1rem;
    }}
    .contrast-bar {{
      display: flex;
      flex-wrap: wrap;
      align-items: center;
      gap: 0.65rem;
      margin-block-end: 0.9rem;
      padding: 0.65rem 0.85rem;
      background: var(--surface-alt);
      border: 1px solid var(--line);
      border-radius: 10px;
    }}
    .contrast-bar label {{
      font-weight: 700;
      font-size: 0.84rem;
      color: #1c313d;
    }}
    .contrast-select {{
      font-family: var(--font-mono);
      font-size: 0.84rem;
      padding: 0.4rem 0.7rem;
      border: 1px solid var(--line-strong);
      border-radius: 8px;
      background: #ffffff;
      color: var(--ink);
    }}
    details.disclosure {{
      margin-block-start: 0.9rem;
      border: 1px solid var(--line);
      border-radius: 10px;
      background: #fcfbf8;
    }}
    details.disclosure summary {{
      cursor: pointer;
      padding: 0.6rem 0.9rem;
      font-weight: 600;
      font-size: 0.86rem;
      color: #213744;
      user-select: none;
    }}
    details.disclosure summary:focus-visible {{
      outline: 2px solid var(--accent);
      outline-offset: -2px;
      border-radius: 10px;
    }}
    .disclosure-body {{
      padding: 0.2rem 0.95rem 0.85rem;
      font-size: 0.86rem;
      color: var(--ink-soft);
      border-block-start: 1px solid var(--line);
    }}
    .disclosure-body ul {{ margin: 0.4rem 0 0; padding-inline-start: 1.2rem; }}
    /* Light-dismiss modal figure dialog */
    dialog#figureLightbox {{
      border: 1px solid var(--line-strong);
      border-radius: var(--radius-lg);
      padding: 0;
      max-width: min(94vw, 1360px);
      max-height: 92vh;
      background: #ffffff;
      color: var(--ink);
      box-shadow: 0 24px 60px rgba(0, 0, 0, 0.32);
    }}
    dialog#figureLightbox::backdrop {{
      background: rgba(15, 24, 32, 0.68);
      backdrop-filter: blur(3px);
    }}
    .lightbox-bar {{
      display: flex;
      align-items: center;
      justify-content: space-between;
      gap: 1rem;
      padding: 0.75rem 1.1rem;
      background: var(--surface-alt);
      border-block-end: 1px solid var(--line);
    }}
    .lightbox-bar h3 {{ margin: 0; font-size: 1rem; }}
    .lightbox-close {{
      appearance: none;
      border: 1px solid var(--line-strong);
      background: #ffffff;
      color: var(--ink);
      border-radius: 8px;
      padding: 0.35rem 0.75rem;
      font-weight: 600;
      cursor: pointer;
    }}
    .lightbox-body {{
      padding: 1rem;
      overflow: auto;
      max-height: calc(92vh - 58px);
      text-align: center;
    }}
    .lightbox-body img {{
      max-width: 100%;
      height: auto;
    }}
    @media (max-width: 980px) {{
      .shell {{ grid-template-columns: 1fr; padding: 1.1rem; }}
      .toc {{ position: relative; top: auto; max-height: none; }}
      .two-col {{ grid-template-columns: 1fr; }}
      .hero {{ padding: 1.8rem 1.4rem; }}
    }}
  </style>
</head>
<body>
  <header class="hero">
    <div class="hero-inner">
      <span class="eyebrow">PySeqRNA Transcriptomics Executive Report</span>
      <h1>{html.escape(context.title)}</h1>
      <p class="hero-meta">Generated {datetime.now().strftime("%Y-%m-%d %H:%M:%S")} · PySeqRNA v{__version__}</p>
    </div>
  </header>
  <div class="shell">
    <nav class="toc" aria-label="Report sections">
      <span class="toc-title">Report Contents</span>
      <a href="#dashboard">Executive Summary</a>
      <a href="#inputs">Study Design &amp; Parameters</a>
      <a href="#summary">Pipeline Stage Health</a>
      <div class="toc-divider"></div>
      {nav_links}
      <div class="toc-divider"></div>
      <a href="#deliverables">Deliverable Footprint</a>
    </nav>
    <main>
      <section id="dashboard" class="card">
        <div class="section-header">
          <h2>Executive Summary</h2>
          <span class="badge badge-tool">Self-Contained Report</span>
        </div>
        <p class="lead">Overview of sequenced biological samples, completed workflow stages, statistical comparisons, and publication-grade visual diagnostics.</p>
        <div class="metric-grid">{dashboard_cards}</div>
      </section>

      <section id="inputs" class="card">
        <div class="section-header">
          <h2>Study Design &amp; Configuration</h2>
        </div>
        <div class="two-col">
          <div>
            <h3>Pipeline Configuration</h3>
            {self._rows_as_html_table(self._input_rows(context), ["Parameter", "Setting"], caption="Active pipeline configuration parameters")}
          </div>
          <div>
            {self._sample_table_html(context.sample_table)}
          </div>
        </div>
      </section>

      <section id="summary" class="card">
        <div class="section-header">
          <h2>Pipeline Stage Health</h2>
        </div>
        {self._stage_overview_table_html(stage_summary)}
      </section>

      {"".join(stage_cards)}

      <section id="deliverables" class="card">
        <div class="section-header">
          <h2>Deliverable Footprint &amp; Reference Glossary</h2>
        </div>
        <p class="lead">Compact directory-level summary of generated tables and figures across stages.</p>
        {deliverable_table}
        {glossary_html}
      </section>
    </main>
  </div>

  <dialog id="figureLightbox" closedby="any" aria-labelledby="lightboxCaption">
    <form method="dialog" class="lightbox-bar">
      <h3 id="lightboxCaption">Figure Preview</h3>
      <button type="submit" class="lightbox-close">Close (Esc)</button>
    </form>
    <div class="lightbox-body">
      <img id="lightboxImg" src="" alt="">
    </div>
  </dialog>

  <script>
    (() => {{
      // Accessible tablists with keyboard arrow navigation and hidden="until-found" beforematch sync
      document.querySelectorAll('[data-tab-group]').forEach((group) => {{
        const tabs = Array.from(group.querySelectorAll('[role="tab"]'));
        const panels = tabs.map((tab) => document.getElementById(tab.dataset.target));

        function selectTab(nextTab, focusTab = false) {{
          tabs.forEach((tab, idx) => {{
            const active = tab === nextTab;
            tab.setAttribute('aria-selected', active ? 'true' : 'false');
            tab.tabIndex = active ? 0 : -1;
            const panel = panels[idx];
            if (panel) {{
              if (active) {{
                panel.removeAttribute('hidden');
              }} else {{
                panel.setAttribute('hidden', 'until-found');
              }}
            }}
          }});
          if (focusTab) nextTab.focus();
          nextTab.scrollIntoView({{ block: 'nearest', inline: 'nearest' }});
        }}

        tabs.forEach((tab, idx) => {{
          tab.addEventListener('click', () => selectTab(tab, false));
          tab.addEventListener('keydown', (ev) => {{
            if (!['ArrowRight', 'ArrowLeft', 'Home', 'End'].includes(ev.key)) return;
            ev.preventDefault();
            let nextIdx = idx;
            if (ev.key === 'ArrowRight') nextIdx = (idx + 1) % tabs.length;
            if (ev.key === 'ArrowLeft') nextIdx = (idx - 1 + tabs.length) % tabs.length;
            if (ev.key === 'Home') nextIdx = 0;
            if (ev.key === 'End') nextIdx = tabs.length - 1;
            selectTab(tabs[nextIdx], true);
          }});
          const panel = panels[idx];
          if (panel) {{
            panel.addEventListener('beforematch', () => selectTab(tab, false));
          }}
        }});
      }});

      // Pairwise contrast switcher inside Visualization explorer
      document.querySelectorAll('[data-contrast-select]').forEach((sel) => {{
        const containerId = sel.getAttribute('data-contrast-select');
        const container = document.getElementById(containerId);
        if (!container) return;
        sel.addEventListener('change', () => {{
          const chosen = sel.value;
          container.querySelectorAll('[data-contrast-panel]').forEach((panel) => {{
            if (panel.getAttribute('data-contrast-panel') === chosen) {{
              panel.removeAttribute('hidden');
            }} else {{
              panel.setAttribute('hidden', '');
            }}
          }});
        }});
      }});

      // Native modal dialog lightbox with Safari closedby fallback
      const dialog = document.getElementById('figureLightbox');
      const lightImg = document.getElementById('lightboxImg');
      const lightCap = document.getElementById('lightboxCaption');
      if (dialog && lightImg && lightCap) {{
        document.querySelectorAll('[data-zoom-src]').forEach((btn) => {{
          btn.addEventListener('click', () => {{
            lightImg.src = btn.getAttribute('data-zoom-src') || '';
            const cap = btn.getAttribute('data-zoom-caption') || 'Figure Preview';
            lightImg.alt = cap;
            lightCap.textContent = cap;
            dialog.showModal();
          }});
        }});

        if (!('closedBy' in HTMLDialogElement.prototype)) {{
          dialog.addEventListener('click', (event) => {{
            if (event.target !== dialog) return;
            const rect = dialog.getBoundingClientRect();
            const inside = (
              rect.top <= event.clientY &&
              event.clientY <= rect.top + rect.height &&
              rect.left <= event.clientX &&
              event.clientX <= rect.left + rect.width
            );
            if (!inside) dialog.close();
          }});
        }}
      }}
    }})();
  </script>
</body>
</html>
"""
        path.write_text(html_text, encoding="utf-8")
        return str(path)

    def _render_stage_section(self, context: ReportContext, stage: Dict[str, Any]) -> str:
        """Render a clean executive stage card with quantitative summaries, curated plots, and compact notes."""
        stage_id = str(stage["stage"])
        files = [item for item in context.inventory if item["stage"] == stage_id]
        plots = self._stage_plots(files)

        stats_pills = ""
        if stage["summary_stats"]:
            pills = [
                f'<div class="kv-pill"><span class="k">{html.escape(str(k))}</span>'
                f'<span class="v">{html.escape(self._short_value(v, 90))}</span></div>'
                for k, v in stage["summary_stats"].items()
            ]
            stats_pills = '<div class="kv-pills">' + "".join(pills) + "</div>"

        quant_html = self._stage_quantitative_tables_html(context, stage_id)
        visuals_html = self._stage_visuals_html(context, stage_id, plots)
        checks = "".join(f"<li>{html.escape(item)}</li>" for item in stage["action_items"])

        return f"""
        <section id="{html.escape(stage_id)}" class="card">
          <div class="section-header">
            <h2>{html.escape(stage["label"])}</h2>
            <div class="badges">
              <span class="badge badge-tool">{html.escape(str(stage["tool"]))}</span>
              <span class="badge badge-{html.escape(stage["health"])}">{html.escape(stage["health"].upper())}</span>
            </div>
          </div>
          <p class="lead">{html.escape(stage["narrative"])}</p>
          {stats_pills}
          {quant_html}
          {visuals_html}
          <details class="disclosure">
            <summary>Methodology &amp; Quality Notes</summary>
            <div class="disclosure-body">
              <p><strong>Method:</strong> {html.escape(stage["method_explanation"])}</p>
              <p><strong>Assessment:</strong> {html.escape(stage["health_reason"])}</p>
              <p><strong>Deliverables:</strong> {html.escape(str(stage["output"]))}</p>
              <ul>{checks}</ul>
            </div>
          </details>
        </section>
        """

    def _stage_quantitative_tables_html(self, context: ReportContext, stage_id: str) -> str:
        """Render extracted quantitative summary tables matching ``stage_id``."""
        blocks: List[str] = []
        for key, entry in context.quantitative_tables.items():
            if entry.get("stage") != stage_id:
                continue
            title = str(entry.get("title", key))
            count_note = str(entry.get("count_note", "")).strip()
            note_html = (
                f' <small style="font-weight:500;color:var(--ink-soft);font-size:0.84rem;">({html.escape(count_note)})</small>'
                if count_note
                else ""
            )
            table_html = str(entry.get("html", ""))
            blocks.append(
                f"<h3>{html.escape(title)}{note_html}</h3>"
                f'<div tabindex="0" role="region" aria-label="{html.escape(title)}" class="table-wrapper">'
                f"{table_html}</div>"
            )
        return "\n".join(blocks)

    def _stage_visuals_html(
        self,
        context: ReportContext,
        stage_id: str,
        plots: Sequence[Dict[str, Any]],
    ) -> str:
        """Render stage-appropriate curated plots or interactive tabbed explorers."""
        if not plots:
            return ""
        if stage_id == "visualization":
            return self._visualization_explorer_html(context, plots)
        selected = self._curate_stage_plots(stage_id, plots)
        if not selected:
            return ""
        return "<h3>Diagnostic Figures</h3>" + self._plot_gallery_html(context, selected)

    def _curate_stage_plots(
        self,
        stage_id: str,
        plots: Sequence[Dict[str, Any]],
    ) -> List[Dict[str, Any]]:
        """Select high-value non-redundant diagnostic figures for a pipeline stage."""
        priority_keywords = (
            "overview",
            "before_after",
            "retention",
            "statistics_heatmap",
            "mapping_composition",
            "filtered_deg",
            "filtered_mmg",
            "biotype",
            "comparison_boxplot",
            "dendrogram",
            "cluster_heatmap",
            "combined",
            "directional",
            "gsea_nes",
        )
        if stage_id in {"gene_ontology", "pathway_enrichment"}:
            # Balance across sub-categories (GO, Anatomy, InterPro, KEGG, Reactome, GSEA)
            buckets: Dict[str, List[Dict[str, Any]]] = {}
            for item in plots:
                if item["name"].lower().startswith("mmg_"):
                    continue
                parts = Path(item["relative_path"]).parts
                bucket = parts[1] if len(parts) > 2 else "main"
                if "gsea" in item["relative_path"].lower():
                    bucket += "_gsea"
                buckets.setdefault(bucket, []).append(item)
            curated: List[Dict[str, Any]] = []
            for b_items in buckets.values():
                ranked_b = sorted(
                    b_items,
                    key=lambda p: (
                        0 if any(k in p["name"].lower() for k in ("combined", "directional", "gsea", "dotplot")) else 1,
                        p["name"],
                    ),
                )
                curated.extend(ranked_b[:2])
            return curated[:8]

        ranked = sorted(
            plots,
            key=lambda p: (
                0 if any(k in p["name"].lower() for k in priority_keywords) else 1,
                p["relative_path"],
            ),
        )
        return ranked[:6]

    def _visualization_explorer_html(
        self,
        context: ReportContext,
        plots: Sequence[Dict[str, Any]],
    ) -> str:
        """Build an interactive tabbed explorer for Sample QC, Heatmaps/Overlaps, and Pairwise Contrasts."""
        sample_plots = [p for p in plots if "/sample_plots/" in p["relative_path"].replace("\\", "/").lower()]
        heatmap_plots = [p for p in plots if "/heatmaps/" in p["relative_path"].replace("\\", "/").lower()]
        upset_plots = [p for p in plots if "upset" in p["name"].lower()]
        venn_plots = [
            p
            for p in plots
            if "/venn_plots/" in p["relative_path"].replace("\\", "/").lower() and "upset" not in p["name"].lower()
        ]

        unique_contrasts = self._group_contrast_trios(plots, mmg=False)
        mmg_contrasts = self._group_contrast_trios(plots, mmg=True)
        ranked_unique_order = self._rank_contrasts(context, list(unique_contrasts.keys()), mmg=False)[:8]
        ranked_mmg_order = self._rank_contrasts(context, list(mmg_contrasts.keys()), mmg=True)[:6]

        tabs: List[tuple[str, str, str]] = []
        if sample_plots:
            tabs.append(("viz-tab-samples", "Sample Ordination & QC", self._plot_gallery_html(context, sample_plots[:6])))
        overlap_featured = [*heatmap_plots[:2], *upset_plots[:2], *venn_plots[:2]]
        if overlap_featured:
            tabs.append(("viz-tab-overlaps", "Heatmaps & Set Overlaps", self._plot_gallery_html(context, overlap_featured)))
        if ranked_unique_order:
            tabs.append(
                (
                    "viz-tab-unique",
                    f"Gene Contrasts (Top {len(ranked_unique_order)})",
                    self._contrast_switcher_html(context, "uniqueContrastDeck", ranked_unique_order, unique_contrasts),
                )
            )
        if ranked_mmg_order:
            tabs.append(
                (
                    "viz-tab-mmg",
                    f"MMG Contrasts (Top {len(ranked_mmg_order)})",
                    self._contrast_switcher_html(context, "mmgContrastDeck", ranked_mmg_order, mmg_contrasts),
                )
            )

        if not tabs:
            return self._plot_gallery_html(context, plots[:8])

        tab_buttons = []
        tab_panels = []
        for idx, (tab_id, label, body_html) in enumerate(tabs):
            panel_id = f"{tab_id}-panel"
            selected = "true" if idx == 0 else "false"
            tab_idx = "0" if idx == 0 else "-1"
            hidden_attr = "" if idx == 0 else ' hidden="until-found"'
            tab_buttons.append(
                f'<button type="button" role="tab" id="{tab_id}" data-target="{panel_id}" '
                f'aria-selected="{selected}" tabindex="{tab_idx}">{html.escape(label)}</button>'
            )
            tab_panels.append(
                f'<div role="tabpanel" id="{panel_id}" aria-labelledby="{tab_id}"{hidden_attr}>'
                f'<div class="tabpanel-inner">{body_html}</div></div>'
            )

        return (
            '<div class="tabs" data-tab-group="viz">'
            '<div class="tablist" role="tablist" aria-label="Visualization categories">'
            + "".join(tab_buttons)
            + "</div>"
            + "".join(tab_panels)
            + "</div>"
        )

    @staticmethod
    def _group_contrast_trios(
        plots: Sequence[Dict[str, Any]],
        mmg: bool = False,
    ) -> Dict[str, List[Dict[str, Any]]]:
        """Group Volcano, MA, and p-value calibration plots by pairwise contrast name."""
        grouped: Dict[str, List[Dict[str, Any]]] = {}
        suffixes = ("_volcano", "_ma", "_pvalue_histogram")
        for plot in plots:
            stem = Path(plot["name"]).stem
            is_mmg = stem.startswith("MMG_")
            if is_mmg != mmg:
                continue
            clean = stem[4:] if is_mmg else stem
            for sfx in suffixes:
                if clean.endswith(sfx):
                    comp = clean[: -len(sfx)]
                    grouped.setdefault(comp, []).append(plot)
                    break
        order_rank = {"_volcano": 0, "_ma": 1, "_pvalue_histogram": 2}
        for comp, items in grouped.items():
            items.sort(
                key=lambda p: next(
                    (rank for sfx, rank in order_rank.items() if Path(p["name"]).stem.endswith(sfx)),
                    9,
                )
            )
        return grouped

    @staticmethod
    def _rank_contrasts(
        context: ReportContext,
        available: List[str],
        mmg: bool = False,
    ) -> List[str]:
        """Order available contrast names by descending total significant features when summary data exists."""
        key = "differential_mmg" if mmg else "differential_deg"
        entry = context.quantitative_tables.get(key)
        if not entry or "dataframe" not in entry:
            return sorted(available)
        df = entry["dataframe"]
        if "Comparison" not in df.columns:
            return sorted(available)
        available_set = set(available)
        ordered = [str(c) for c in df["Comparison"].tolist() if str(c) in available_set]
        remaining = [c for c in sorted(available) if c not in set(ordered)]
        return ordered + remaining

    def _contrast_switcher_html(
        self,
        context: ReportContext,
        deck_id: str,
        contrasts: Sequence[str],
        grouped: Dict[str, List[Dict[str, Any]]],
    ) -> str:
        """Render an interactive dropdown contrast switcher displaying Volcano, MA, and calibration plots."""
        options = "\n".join(f'<option value="{html.escape(comp)}">{html.escape(comp)}</option>' for comp in contrasts)
        panels = []
        for idx, comp in enumerate(contrasts):
            hidden = "" if idx == 0 else " hidden"
            gallery = self._plot_gallery_html(context, grouped.get(comp, []))
            panels.append(f'<div data-contrast-panel="{html.escape(comp)}"{hidden}>{gallery}</div>')
        select_id = f"{deck_id}-select"
        return (
            f'<div class="contrast-bar">'
            f'<label for="{select_id}">Pairwise Contrast:</label>'
            f'<select id="{select_id}" class="contrast-select" data-contrast-select="{deck_id}">{options}</select>'
            f'<span class="zoom-hint">Click any figure to inspect at full resolution</span>'
            f"</div>"
            f'<div id="{deck_id}">{"".join(panels)}</div>'
        )

    def _stage_overview_table_html(self, stage_summary: Sequence[Dict[str, Any]]) -> str:
        """Render the Pipeline Stage Health overview table with styled status badges."""
        rows_html = []
        for s in stage_summary:
            health = str(s["health"])
            rows_html.append(
                "<tr>"
                f"<td><strong>{html.escape(str(s['label']))}</strong></td>"
                f"<td>{html.escape(str(s['status']).title())}</td>"
                f'<td><span class="badge badge-{html.escape(health)}">{html.escape(health.upper())}</span></td>'
                f"<td>{html.escape(str(s['tool']))}</td>"
                f"<td>{html.escape(self._short_value(s['output'], 110))}</td>"
                "</tr>"
            )
        return (
            '<div tabindex="0" role="region" aria-label="Pipeline stage health summary" class="table-wrapper">'
            "<table><caption>Pipeline stage execution and health summary</caption>"
            "<thead><tr><th>Stage</th><th>Status</th><th>Health</th><th>Engine / Method</th><th>Deliverables</th></tr></thead>"
            "<tbody>" + "\n".join(rows_html) + "</tbody></table></div>"
        )

    def _glossary_details_html(self, context: ReportContext) -> str:
        """Render a single deduplicated column glossary inside an on-demand disclosure block."""
        merged_cols: Dict[str, str] = {}
        for preview in context.previews.values():
            for col, desc in preview.get("column_descriptions", {}).items():
                clean = str(col).split("(")[0].strip()
                if clean and clean not in merged_cols:
                    merged_cols[clean] = str(desc)
        if not merged_cols:
            return ""
        rows = [[k, v] for k, v in sorted(merged_cols.items())]
        return (
            '<details class="disclosure">'
            "<summary>Output Table Column Reference Glossary</summary>"
            '<div class="disclosure-body">'
            + self._rows_as_html_table(rows, ["Column", "Definition"], caption="Output column glossary")
            + "</div></details>"
        )

    def _sample_table_html(self, df: Optional[pd.DataFrame]) -> str:
        """Render the input sample metadata sheet preview inside a responsive table region."""
        if df is None or df.empty:
            return "<h3>Sample Sheet</h3><p class='lead'>Sample metadata sheet was not attached to report context.</p>"
        clean_df = df.head(self.max_preview_rows).copy()
        for col in ("File1", "File2", "File"):
            if col in clean_df.columns:
                clean_df[col] = [Path(str(v)).name if pd.notna(v) else "" for v in clean_df[col].tolist()]
        return (
            f"<h3>Sample Design ({len(df)} samples)</h3>"
            '<div tabindex="0" role="region" aria-label="Sample metadata table" class="table-wrapper">'
            + clean_df.to_html(index=False, classes="data-table", border=0)
            + "</div>"
        )

    def _stage_plots(self, files: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
        """Filter and sort embeddable raster/vector image files for a pipeline stage."""
        plots = [item for item in files if item.get("extension") in IMAGE_EXTENSIONS]
        return sorted(plots, key=lambda item: item["relative_path"])

    @staticmethod
    def _humanize_caption(plot: Dict[str, Any]) -> str:
        """Convert a plot filename into a clean, publication-friendly figure caption without paths."""
        stem = Path(str(plot.get("name", "Figure"))).stem
        stem = re.sub(r"^All_Samples_", "", stem)
        stem = re.sub(r"^All_", "", stem)
        label = stem.replace("_", " ").strip()
        replacements = {
            "sample qc": "Sample Ordination, Correlation & Library QC",
            "rle": "Relative Log Expression (RLE) Diagnostic",
            "PCA plot": "Principal Component Analysis (PCA)",
            "t-SNE plot": "t-SNE Sample Embedding",
            "pvalue histogram": "Raw P-value Calibration",
            "volcano": "Volcano Plot",
            "ma": "MA Plot",
            "UpSet intersections": "UpSet DEG Set Intersections",
        }
        for raw, nice in replacements.items():
            if label.lower() == raw.lower():
                return nice
            if label.lower().endswith(" " + raw.lower()):
                prefix = label[: -(len(raw) + 1)]
                return f"{prefix} · {nice}"
        return label[:1].upper() + label[1:] if label else "Diagnostic Figure"

    def _image_source(self, context: ReportContext, target: str | Path) -> str:
        """Return an inline ``data:`` URI for portable HTML reports, falling back to a relative link for huge files."""
        target_path = Path(target)
        try:
            if target_path.is_file() and target_path.stat().st_size <= MAX_INLINE_IMAGE_BYTES:
                mime, _ = mimetypes.guess_type(str(target_path))
                mime_type = mime or "image/png"
                encoded = base64.b64encode(target_path.read_bytes()).decode("ascii")
                return f"data:{mime_type};base64,{encoded}"
        except OSError:
            pass
        return self._relative_report_link(context, target_path)

    def _plot_gallery_html(self, context: ReportContext, plots: Sequence[Dict[str, Any]]) -> str:
        """Build a responsive, zoomable HTML figure card gallery with clean captions."""
        if not plots:
            return ""
        wide_tokens = (
            "overview",
            "sample_qc",
            "heatmap_clustered",
            "upset",
            "before_after",
            "comparison_boxplot",
            "rle",
        )
        cards = []
        for plot in plots:
            src = html.escape(self._image_source(context, plot["path"]), quote=True)
            caption = html.escape(self._humanize_caption(plot))
            is_wide = any(tok in plot["name"].lower() for tok in wide_tokens) and len(plots) > 1
            cls = "plot-card plot-wide" if is_wide else "plot-card"
            cards.append(
                f'<figure class="{cls}">'
                f'<button type="button" class="plot-btn" data-zoom-src="{src}" data-zoom-caption="{caption}" '
                f'aria-label="Zoom {caption}">'
                f'<img src="{src}" alt="{caption}" loading="lazy">'
                f"</button>"
                f'<figcaption><span>{caption}</span><span class="zoom-hint">Zoom</span></figcaption>'
                f"</figure>"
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

    def _rows_as_html_table(
        self,
        rows: List[List[Any]],
        headers: List[str],
        caption: str = "Summary data table",
    ) -> str:
        """Format two-dimensional rows and headers into an accessible responsive HTML table."""
        head = "".join(f"<th>{html.escape(str(h))}</th>" for h in headers)
        body = "\n".join(
            "<tr>" + "".join(f"<td>{html.escape(self._short_value(cell))}</td>" for cell in row) + "</tr>" for row in rows
        )
        return (
            f'<div tabindex="0" role="region" aria-label="{html.escape(caption)}" class="table-wrapper">'
            f"<table><caption>{html.escape(caption)}</caption>"
            f"<thead><tr>{head}</tr></thead><tbody>{body}</tbody></table></div>"
        )

    def _relative_report_link(self, context: ReportContext, target: str | Path) -> str:
        """Compute a URL-encoded POSIX relative link from the report directory to a target output file."""
        target_path = Path(target).resolve()
        report_root = context.report_dir.resolve()
        try:
            rel_posix = Path(os.path.relpath(target_path, report_root)).as_posix()
            return quote(rel_posix, safe="/")
        except ValueError:
            return target_path.as_uri()

    def _dict_as_html(self, data: Dict[str, Any]) -> str:
        """Render a key-value mapping as a two-column Metric/Value HTML table."""
        return self._rows_as_html_table([[k, self._short_value(v)] for k, v in data.items()], ["Metric", "Value"])


__all__ = ["ReportHtmlRendererMixin"]

__author__ = "Naveen Duhan"
