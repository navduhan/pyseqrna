#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Filesystem Inventory and Table Preview Mixin for PySeqRNA Reporting
===================================================================

Scans a PySeqRNA run output directory to catalog pipeline output files,
infer their originating analysis stage, load checkpoints and sample sheets,
build safe HTML/Markdown table previews with validated external database
links (KEGG, Reactome, InterPro, Planteome/OLS, QuickGO), and attach column
glossary descriptions.

Classes:
    ReportInventoryMixin - Mixin providing file discovery and table preview helpers.

:Created: August 1, 2024
:Updated: October 13, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import html
import json
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional

import numpy as np
import pandas as pd

from .constants import COLUMN_GLOSSARY, FILE_PATTERNS, TABLE_EXTENSIONS, _ReportMixinBase


class ReportInventoryMixin(_ReportMixinBase):
    """Mixin scanning pipeline directories and building preview tables for reporting."""

    def _load_checkpoint(self) -> Dict[str, Any]:
        """Load ``pyseqrna_checkpoint.json`` from the run output directory when available."""
        checkpoint_file = self.output_dir / "pyseqrna_checkpoint.json"
        if not checkpoint_file.exists():
            return {}
        try:
            with checkpoint_file.open("r", encoding="utf-8") as handle:
                data = json.load(handle)
                return data if isinstance(data, dict) else {}
        except Exception as exc:
            self._log("warning", f"Could not read checkpoint file: {exc}")
            return {}

    def _load_sample_table(self, input_file: Optional[str]) -> Optional[pd.DataFrame]:
        """Read the user-supplied sample sheet into a pandas DataFrame when present."""
        if not input_file:
            return None
        path = Path(input_file)
        if not path.exists():
            return None
        try:
            suffix = path.suffix.lower()
            if suffix in {".xlsx", ".xls"}:
                return pd.read_excel(path)
            if suffix == ".csv":
                return pd.read_csv(path, comment="#")
            if suffix == ".tsv":
                try:
                    return pd.read_csv(path, sep="\t", comment="#")
                except Exception:
                    return pd.read_csv(path, sep=r"\s+", comment="#")
            return pd.read_csv(path, sep=r"\s+", comment="#")
        except Exception as exc:
            self._log("warning", f"Could not read sample table for report: {exc}")
            return None

    def _build_inventory(self) -> List[Dict[str, Any]]:
        """Recursively catalog all files in the run output directory outside the report folder."""
        files: List[Dict[str, Any]] = []
        if not self.output_dir.exists():
            return files
        excluded = {self.report_dir.resolve()}
        for path in sorted(self.output_dir.rglob("*")):
            try:
                if not path.is_file():
                    continue
                resolved = path.resolve()
                if any(parent == resolved or parent in resolved.parents for parent in excluded):
                    continue
                rel = path.relative_to(self.output_dir)
                stat = path.stat()
            except OSError:
                continue
            files.append(
                {
                    "path": str(path),
                    "relative_path": str(rel),
                    "name": path.name,
                    "extension": path.suffix.lower(),
                    "size_kb": round(stat.st_size / 1024, 2),
                    "stage": self._infer_stage(rel),
                    "description": self._describe_file(path),
                }
            )
        return files

    def _build_previews(self, inventory: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
        """Build HTML and Markdown table previews for up to 80 prioritized tabular outputs."""
        previews: Dict[str, Dict[str, Any]] = {}
        preview_candidates = sorted(
            [
                item
                for item in inventory
                if Path(item["path"]).suffix.lower() in TABLE_EXTENSIONS
                and "logs/" not in item["relative_path"].replace("\\", "/").lower()
                and not item["name"].lower().endswith((".err", ".out", ".log"))
            ],
            key=lambda item: (
                0 if any(token.lower() in item["name"].lower() for token, _ in FILE_PATTERNS[:18]) else 1,
                item["stage"],
                item["relative_path"],
            ),
        )
        for item in preview_candidates:
            if len(previews) >= 80:
                break
            preview = self._preview_table(Path(item["path"]))
            if preview:
                previews[item["relative_path"]] = preview
        return previews

    @staticmethod
    def _dataframe_to_html(df: pd.DataFrame) -> str:
        """
        Render a DataFrame to an HTML table, converting validated pathway/ontology URLs and GO IDs into safe links.

        Args:
            df: Tabular preview DataFrame.

        Returns:
            Escaped HTML ``<table>`` markup string.
        """
        if df.empty:
            return df.to_html(index=False, classes="data-table", border=0)
        has_special = any(
            c in df.columns
            for c in ("KEGG_URL", "Reactome_URL", "InterPro_URL", "Ontology_URL", "GO ID", "GO_ID")
        )
        if not has_special:
            return df.to_html(index=False, classes="data-table", border=0)

        headers = "".join(f"<th>{html.escape(str(c))}</th>" for c in df.columns)
        body_rows = []
        for _, row in df.iterrows():
            cells = []
            for col_idx, col_name in enumerate(df.columns):
                col = str(col_name)
                val = row.iloc[col_idx]
                if isinstance(val, (list, tuple, dict, set, pd.Series, pd.Index, np.ndarray)):
                    is_missing = False
                else:
                    na_check = pd.isna(val)
                    is_missing = bool(na_check) if isinstance(na_check, (bool, np.bool_)) else False
                text = "" if is_missing else str(val).strip()
                if col == "KEGG_URL" and text.startswith("https://www.kegg.jp/"):
                    safe_url = html.escape(text, quote=True)
                    cells.append(f'<td><a href="{safe_url}" target="_blank" rel="noopener">Open KEGG Map ↗</a></td>')
                elif col == "Reactome_URL" and text.startswith(
                    ("https://reactome.org/", "https://plantreactome.gramene.org/")
                ):
                    safe_url = html.escape(text, quote=True)
                    cells.append(f'<td><a href="{safe_url}" target="_blank" rel="noopener">Open Reactome ↗</a></td>')
                elif col == "InterPro_URL" and text.startswith("https://www.ebi.ac.uk/interpro/"):
                    safe_url = html.escape(text, quote=True)
                    cells.append(f'<td><a href="{safe_url}" target="_blank" rel="noopener">Open InterPro ↗</a></td>')
                elif col == "Ontology_URL" and text.startswith(
                    ("https://browser.planteome.org/", "https://www.ebi.ac.uk/ols4/")
                ):
                    safe_url = html.escape(text, quote=True)
                    cells.append(f'<td><a href="{safe_url}" target="_blank" rel="noopener">Open Ontology ↗</a></td>')
                elif col in {"GO ID", "GO_ID"} and text.startswith("GO:") and text[3:].isdigit():
                    safe_go = html.escape(text, quote=True)
                    cells.append(
                        f'<td><a href="https://www.ebi.ac.uk/QuickGO/term/{safe_go}" '
                        f'target="_blank" rel="noopener">{safe_go}</a></td>'
                    )
                else:
                    cells.append(f"<td>{html.escape(text)}</td>")
            body_rows.append("<tr>" + "".join(cells) + "</tr>")
        return (
            f'<table class="dataframe data-table"><thead><tr>{headers}</tr></thead><tbody>{"".join(body_rows)}</tbody></table>'
        )

    @staticmethod
    def _dataframe_to_markdown(df: pd.DataFrame) -> str:
        """Render a DataFrame preview as a Markdown table without failing when ``tabulate`` is absent."""
        if df.shape[1] == 0:
            return ""
        try:
            md_text = df.to_markdown(index=False)
            return md_text if isinstance(md_text, str) else ""
        except ImportError:
            headers = [str(col).replace("\n", " ").replace("|", "\\|") for col in df.columns]
            header_line = "| " + " | ".join(headers) + " |"
            sep_line = "| " + " | ".join(["---"] * len(headers)) + " |"
            body_lines = []
            for row in df.fillna("").astype(str).to_numpy().tolist():
                escaped = [str(cell).replace("\n", " ").replace("|", "\\|") for cell in row]
                body_lines.append("| " + " | ".join(escaped) + " |")
            return "\n".join([header_line, sep_line, *body_lines])

    def _preview_table(self, path: Path) -> Optional[Dict[str, Any]]:
        """Read the top rows of an Excel, CSV, or TSV file and build HTML/Markdown previews."""
        try:
            suffix = path.suffix.lower()
            if suffix in {".xlsx", ".xls"}:
                with pd.ExcelFile(path) as xls:
                    if not xls.sheet_names:
                        return None
                    sheet = xls.sheet_names[0]
                    df = pd.read_excel(xls, sheet_name=sheet, nrows=self.max_preview_rows)
                    total_rows = (
                        0
                        if df.shape[1] == 0
                        else pd.read_excel(xls, sheet_name=sheet, usecols=[0]).shape[0]
                    )
                    sheet_list = list(xls.sheet_names[:20])
                return {
                    "sheet": str(sheet),
                    "sheets": [str(s) for s in sheet_list],
                    "columns": [str(col) for col in df.columns],
                    "rows_previewed": len(df),
                    "estimated_rows": int(total_rows),
                    "html": self._dataframe_to_html(df),
                    "markdown": self._dataframe_to_markdown(df),
                    "column_descriptions": self._column_descriptions(df.columns),
                }
            if suffix == ".csv":
                df = pd.read_csv(path, nrows=self.max_preview_rows)
            else:
                try:
                    df = pd.read_csv(path, sep="\t", nrows=self.max_preview_rows)
                except Exception:
                    return None
            return {
                "columns": [str(col) for col in df.columns],
                "rows_previewed": len(df),
                "html": self._dataframe_to_html(df),
                "markdown": self._dataframe_to_markdown(df),
                "column_descriptions": self._column_descriptions(df.columns),
            }
        except Exception:
            return None

    def _column_descriptions(self, columns: Iterable[Any]) -> Dict[str, str]:
        """Map table column names (including ``metric(comparison)`` columns) to glossary descriptions."""
        descriptions: Dict[str, str] = {}
        for col in columns:
            name = str(col)
            clean = name.split("(")[0].strip()
            descriptions[name] = COLUMN_GLOSSARY.get(
                name,
                COLUMN_GLOSSARY.get(clean, "Output column generated by the selected PySeqRNA stage."),
            )
        return descriptions

    def _infer_stage(self, rel_path: Path) -> str:
        """Infer the canonical PySeqRNA pipeline stage name from an output file's relative path."""
        text = rel_path.as_posix().lower()
        top = str(rel_path.parts[0]).lower() if rel_path.parts else ""

        if "visualization" in top:
            return "visualization"
        if "gene_ontology" in text or "/go_" in text or text.startswith("go_"):
            return "gene_ontology"
        if "kegg" in text or "pathway" in text:
            return "pathway_enrichment"
        if "multimapped" in text or "pymmg" in text or "raw_mmg" in text or "/mmg" in text:
            return "multimapped_groups"
        if "transcript_assembly" in text or "stringtie" in text:
            return "transcript_assembly"
        if "trim_fastqc" in text or "_val_1_fastqc" in text or "_val_2_fastqc" in text:
            return "quality_trim"
        if (
            "trim_galore" in text
            or "trimmomatic" in text
            or "flexbar" in text
            or "trimming_stats" in text
            or "trimming_statistics" in text
        ):
            return "trimming"
        if "fastqc_results" in text or "_fastqc.html" in text or "_fastqc.zip" in text:
            return "quality"
        if "alignment_stats" in text or "alignment_statistics" in text or "_aligned.bam" in text or ".bai" in text:
            return "alignment"

        mapping = [
            ("alignment", "alignment"),
            ("transcript_assembly", "transcript_assembly"),
            ("multimapped", "multimapped_groups"),
            ("normalization", "normalization"),
            ("coexpression", "coexpression"),
            ("clust", "coexpression"),
            ("clustering", "sample_clustering"),
            ("cluster", "sample_clustering"),
            ("differential", "differential"),
            ("visualization", "visualization"),
            ("gene_ontology", "gene_ontology"),
            ("kegg", "pathway_enrichment"),
            ("quantification", "quantification"),
            ("trimming", "trimming"),
            ("quality", "quality"),
        ]
        for token, stage in mapping:
            if token in top or token in text:
                return stage
        return "general"

    def _describe_file(self, path: Path) -> str:
        """Return a human-readable description for a detected pipeline output file."""
        name = path.name
        for token, description in FILE_PATTERNS:
            if token.lower() in name.lower():
                return description
        if path.suffix.lower() in {".png", ".pdf", ".svg", ".jpg", ".jpeg"}:
            return "Plot or figure generated by PySeqRNA."
        if path.suffix.lower() in {".xlsx", ".csv", ".tsv", ".txt"}:
            return "Tabular result file generated by PySeqRNA."
        return "Pipeline output file."


__all__ = ["ReportInventoryMixin"]

__author__ = "Naveen Duhan"
