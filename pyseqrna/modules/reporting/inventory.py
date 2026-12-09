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
import math
import re
from typing import Any, Dict, Iterable, List, Optional, Tuple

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
                return pd.read_excel(path, dtype=str)
            if suffix == ".csv":
                return pd.read_csv(path, comment="#", dtype=str)
            if suffix == ".tsv":
                try:
                    return pd.read_csv(path, sep="\t", comment="#", dtype=str)
                except Exception:
                    return pd.read_csv(path, sep=r"\s+", comment="#", dtype=str)
            return pd.read_csv(path, sep=r"\s+", comment="#", dtype=str)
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
        """Build HTML and Markdown table previews for up to 8 key top-level summary tables."""
        previews: Dict[str, Dict[str, Any]] = {}
        priority_tokens = (
            "trimming_statistics",
            "alignment_statistics",
            "filtered_degs_summary",
            "filtered_mmgs_summary",
            "deg_biotype_summary",
            "raw_counts",
            "normalized_counts",
            "gene_master_annotation",
        )
        preview_candidates = sorted(
            [
                item
                for item in inventory
                if Path(item["path"]).suffix.lower() in TABLE_EXTENSIONS
                and "logs/" not in item["relative_path"].replace("\\", "/").lower()
                and not item["name"].lower().endswith((".err", ".out", ".log"))
                and any(tok in item["name"].lower() for tok in priority_tokens)
            ],
            key=lambda item: (item["stage"], item["relative_path"]),
        )
        for item in preview_candidates:
            if len(previews) >= 8:
                break
            preview = self._preview_table(Path(item["path"]))
            if preview:
                previews[item["name"]] = preview
        return previews

    def _read_table_flexible(self, path: Path, nrows: Optional[int] = None) -> Optional[pd.DataFrame]:
        """Read a CSV, TSV, or Excel summary table into a DataFrame safely."""
        id_dtypes: Dict[Any, Any] = {
            "Sample_ID": str,
            "Sample": str,
            "Comparisons": str,
            "Comparison": str,
            "Group": str,
        }
        try:
            suffix = path.suffix.lower()
            if suffix in {".xlsx", ".xls"}:
                return pd.read_excel(path, nrows=nrows, dtype=id_dtypes)
            if suffix == ".csv":
                return pd.read_csv(path, nrows=nrows, low_memory=False, dtype=id_dtypes)
            return pd.read_csv(path, sep="\t", nrows=nrows, low_memory=False, dtype=id_dtypes)
        except Exception:
            return None

    _PROB_BOUND_RE = re.compile(r"^(<=|<|>=|>)\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:[eE][+-]?\d+)?)$")

    @classmethod
    def _parse_probability_cell(cls, val: Any) -> Tuple[bool, int, float, int, str]:
        """
        Parse and validate a p-value or FDR cell for both ranking and display.

        Returns:
            Tuple ``(is_missing, invalid_flag, upper_bound_prob, bound_tie, display_text)``:
                - ``is_missing``: True when cell is empty/NaN.
                - ``invalid_flag``: 0 for valid probabilities/bounds in ``[0, 1]``, 1 for invalid entries.
                - ``upper_bound_prob``: Numeric upper bound used for ascending significance ranking.
                - ``bound_tie``: ``-1`` for strict ``< x``, ``0`` for exact ``x`` or ``<= x``, ``1`` for ``> x``/``>= x``.
                - ``display_text``: Formatted string preserving valid documented bounds or flagging ``INVALID (...)``.
        """
        if val is None or (not isinstance(val, str) and pd.isna(val)):
            return True, 1, math.inf, 2, ""
        if isinstance(val, str):
            txt = val.strip()
            if not txt:
                return True, 1, math.inf, 2, ""
            bound_match = cls._PROB_BOUND_RE.match(txt)
            if bound_match:
                op, num_txt = bound_match.group(1), bound_match.group(2)
                try:
                    bval = float(num_txt)
                except ValueError:
                    return False, 1, math.inf, 2, f"INVALID ({txt})"
                if not math.isfinite(bval):
                    return False, 1, math.inf, 2, f"INVALID ({txt})"
                if op == "<" and 0.0 < bval <= 1.0:
                    return False, 0, bval, -1, txt
                if op == "<=" and 0.0 <= bval <= 1.0:
                    return False, 0, bval, 0, txt
                if op == ">" and 0.0 <= bval < 1.0:
                    return False, 0, 1.0, 1, txt
                if op == ">=" and 0.0 <= bval <= 1.0:
                    return False, 0, 1.0, 1, txt
                return False, 1, math.inf, 2, f"INVALID ({txt})"
            try:
                fval = float(txt)
            except ValueError:
                return False, 1, math.inf, 2, f"INVALID ({txt})"
        else:
            fval = float(val)

        if not math.isfinite(fval) or fval < 0.0 or fval > 1.0:
            return False, 1, math.inf, 2, f"INVALID ({fval:g})"
        if fval == 0.0:
            return False, 0, 0.0, 0, "0.00e+00"
        if fval < 1e-3:
            return False, 0, fval, 0, f"{fval:.2e}"
        return False, 0, fval, 0, f"{fval:.4f}"

    @classmethod
    def _format_probability_value(cls, val: Any) -> str:
        """Format a p-value or FDR cell, flagging invalid values outside [0, 1] and preserving documented bounds."""
        return cls._parse_probability_cell(val)[4]

    def _format_display_dataframe(self, df: pd.DataFrame, float_digits: int = 2) -> pd.DataFrame:
        """Format numeric columns cleanly for human-readable report presentation."""
        out = df.copy()
        for col in out.columns:
            series = out[col]
            col_low = str(col).lower()
            is_pval = any(k in col_low for k in ("fdr", "padj", "pval")) and "log" not in col_low
            if is_pval:
                out[col] = [self._format_probability_value(v) for v in series.tolist()]
            elif pd.api.types.is_integer_dtype(series):
                out[col] = [f"{int(v):,}" if pd.notna(v) else "" for v in series.tolist()]
            elif pd.api.types.is_float_dtype(series):
                formatted: List[str] = []
                for val in series.tolist():
                    if pd.isna(val):
                        formatted.append("")
                    else:
                        fval = float(val)
                        if abs(fval - round(fval)) < 1e-9 and abs(fval) >= 100:
                            formatted.append(f"{int(round(fval)):,}")
                        else:
                            formatted.append(f"{fval:.{float_digits}f}")
                out[col] = formatted
        return out

    def _build_quantitative_tables(self, inventory: List[Dict[str, Any]]) -> Dict[str, Dict[str, Any]]:
        """Extract structured scientific summary tables per stage from run outputs on disk."""
        tables: Dict[str, Dict[str, Any]] = {}

        def _register(
            key: str,
            stage: str,
            title: str,
            full_df: pd.DataFrame,
            max_display_rows: Optional[int] = 100,
        ) -> None:
            """Store full vs displayed row counts alongside formatted HTML and Markdown previews."""
            if full_df is None or full_df.empty:
                return
            total_rows = int(len(full_df))
            if max_display_rows is not None and total_rows > max_display_rows:
                shown_df = full_df.head(max_display_rows).reset_index(drop=True)
            else:
                shown_df = full_df.reset_index(drop=True)
            displayed_rows = int(len(shown_df))
            disp = self._format_display_dataframe(shown_df)
            count_note = (
                f"Showing top {displayed_rows:,} of {total_rows:,} entries"
                if displayed_rows < total_rows
                else f"{total_rows:,} {'entry' if total_rows == 1 else 'entries'}"
            )
            tables[key] = {
                "stage": stage,
                "title": title,
                "total_rows": total_rows,
                "displayed_rows": displayed_rows,
                "rows": total_rows,
                "count_note": count_note,
                "html": self._dataframe_to_html(disp),
                "markdown": self._dataframe_to_markdown(disp),
                "dataframe": disp,
            }

        # 1. Trimming statistics (read full summary before display limiting)
        trim_candidates = [
            Path(item["path"])
            for item in inventory
            if item["name"].lower() in {"trimming_statistics.csv", "trimming_statistics.xlsx", "trimming_statistics.tsv"}
        ]
        if trim_candidates:
            tdf = self._read_table_flexible(sorted(trim_candidates)[0])
            if tdf is not None and not tdf.empty:
                rename_trim = {
                    "Sample_ID": "Sample",
                    "Raw_Reads": "Raw Reads",
                    "Trimmed_Reads": "Trimmed Reads",
                    "Read_Retention_Rate": "Read Retention (%)",
                    "Base_Retention_Rate": "Base Retention (%)",
                    "Avg_Raw_Length": "Raw Length (bp)",
                    "Avg_Trimmed_Length": "Trimmed Length (bp)",
                }
                keep_t = [c for c in rename_trim if c in tdf.columns]
                if keep_t:
                    _register(
                        "trimming",
                        "trimming",
                        "Per-Sample Read Trimming Summary",
                        pd.DataFrame(tdf.loc[:, keep_t]).rename(columns=rename_trim),
                        max_display_rows=100,
                    )

        # 2. Alignment statistics (read full summary before display limiting)
        align_candidates = [
            Path(item["path"])
            for item in inventory
            if item["name"].lower() in {"alignment_statistics.csv", "alignment_statistics.tsv", "alignment_statistics.xlsx"}
        ]
        if align_candidates:
            adf = self._read_table_flexible(sorted(align_candidates)[0])
            if adf is not None and not adf.empty:
                rename_aln = {
                    "Sample_ID": "Sample",
                    "Total_Reads": "Input Reads",
                    "Trimmed_Reads": "Trimmed Reads",
                    "Aligned_Reads": "Aligned Reads",
                    "Alignment_Rate": "Aligned (%)",
                    "Unique_Reads": "Unique Reads",
                    "Unique_Rate": "Unique (%)",
                    "Multi_Reads": "Multi-mapped Reads",
                    "Multi_Rate": "Multi-mapped (%)",
                }
                keep_a = [c for c in rename_aln if c in adf.columns]
                if keep_a:
                    _register(
                        "alignment_stats",
                        "alignment_stats",
                        "Per-Sample Genome Alignment Summary",
                        pd.DataFrame(adf.loc[:, keep_a]).rename(columns=rename_aln),
                        max_display_rows=100,
                    )

        # 3. Differential expression summary (read and rank ALL contrasts before display limiting)
        for key, token, title in (
            ("differential_deg", "filtered_degs_summary", "Pairwise Differential Expression Summary (Unique Genes)"),
            ("differential_mmg", "filtered_mmgs_summary", "Pairwise Differential Expression Summary (Multimapped Groups)"),
        ):
            cands = [Path(i["path"]) for i in inventory if token in i["name"].lower() and i["extension"] in TABLE_EXTENSIONS]
            if cands:
                ddf = self._read_table_flexible(sorted(cands)[0])
                if ddf is not None and not ddf.empty:
                    if "Total_DEGs" in ddf.columns:
                        ddf["Total_DEGs"] = (
                            pd.Series(pd.to_numeric(pd.Series(ddf["Total_DEGs"]), errors="coerce"), index=ddf.index)
                            .fillna(0)
                            .astype(int)
                        )
                        ddf = ddf.sort_values("Total_DEGs", ascending=False, kind="mergesort").reset_index(drop=True)
                    rename_de = {
                        "Comparisons": "Comparison",
                        "Total_DEGs": "Total Significant",
                        "Up_DEGs": "Up-regulated",
                        "Down_DEGs": "Down-regulated",
                    }
                    keep_d = [c for c in rename_de if c in ddf.columns]
                    if keep_d:
                        _register(
                            key,
                            "differential",
                            title,
                            pd.DataFrame(ddf.loc[:, keep_d]).rename(columns=rename_de),
                            max_display_rows=100,
                        )

        # 4. DEG Biotype summary (read full biotype summary before aggregation)
        bio_cands = [Path(i["path"]) for i in inventory if i["name"].lower() == "deg_biotype_summary.tsv"]
        if bio_cands:
            bdf = self._read_table_flexible(bio_cands[0])
            if bdf is not None and {"Biotype", "Up_DEGs", "Down_DEGs", "Total_DEGs"}.issubset(bdf.columns):
                agg = (
                    bdf.groupby("Biotype", as_index=False)
                    .agg(
                        Contrasts=("Comparison", "nunique"),
                        Up_DEGs=("Up_DEGs", "sum"),
                        Down_DEGs=("Down_DEGs", "sum"),
                        Total_DEGs=("Total_DEGs", "sum"),
                    )
                    .sort_values("Total_DEGs", ascending=False, kind="mergesort")
                    .reset_index(drop=True)
                )
                agg = agg.rename(
                    columns={
                        "Contrasts": "Active Contrasts",
                        "Up_DEGs": "Cumulative Up",
                        "Down_DEGs": "Cumulative Down",
                        "Total_DEGs": "Cumulative Total",
                    }
                )
                _register("differential_biotype", "differential", "DEG Stratification by Gene Biotype", agg)

        # 5. Top Functional Enrichment Hits across Ontologies & Pathways (read and rank FULL tables first)
        enrichment_categories = [
            ("enrichment_go", "gene_ontology", "gene_ontology", "Top Enriched Gene Ontology Terms"),
            ("enrichment_kegg", "pathway_enrichment", "kegg", "Top Enriched KEGG Pathways"),
            ("enrichment_reactome", "pathway_enrichment", "reactome", "Top Enriched Reactome Pathways"),
            ("enrichment_interpro", "gene_ontology", "interpro", "Top Enriched InterPro Domains"),
            ("enrichment_anatomy", "gene_ontology", "anatomy", "Top Enriched Anatomy / Structure Terms"),
        ]
        for key, stage, folder_tok, title in enrichment_categories:
            summary_cands = [
                Path(i["path"])
                for i in inventory
                if folder_tok in i["relative_path"].lower() and i["name"].lower().endswith("_summary.tsv")
            ]
            rows_collected: List[pd.DataFrame] = []
            if summary_cands:
                sdf = self._read_table_flexible(sorted(summary_cands)[0])
                if sdf is not None and not sdf.empty:
                    sdf_clean = pd.DataFrame(sdf).copy()
                    if "Group" in sdf_clean.columns:
                        keep_ora = ~pd.Series(sdf_clean["Group"]).astype(str).str.endswith("_GSEA")
                        sdf_clean = pd.DataFrame(sdf_clean.loc[keep_ora]).rename(columns={"Group": "Contrast"})
                    rows_collected.append(sdf_clean)
            if not rows_collected:
                cat_files = [
                    Path(i["path"])
                    for i in inventory
                    if folder_tok in i["relative_path"].lower()
                    and i["extension"] in {".tsv", ".csv"}
                    and "gsea" not in i["relative_path"].lower()
                    and not i["name"].lower().endswith("_summary.tsv")
                    and not i["name"].lower().startswith("mmg_")
                ]
                for fpath in cat_files:
                    edf = self._read_table_flexible(fpath)
                    if edf is None or edf.empty:
                        continue
                    contrast = (
                        fpath.stem.split("_GO")[0]
                        .split("_KEGG")[0]
                        .split("_Reactome")[0]
                        .split("_InterPro")[0]
                        .split("_Anatomy")[0]
                    )
                    edf = edf.copy()
                    edf.insert(0, "Contrast", contrast)
                    rows_collected.append(edf)
            if rows_collected:
                merged = pd.concat(rows_collected, ignore_index=True)
                sort_col = "FDR" if "FDR" in merged.columns else ("Pvalues" if "Pvalues" in merged.columns else None)
                if sort_col:
                    parsed_probs = [self._parse_probability_cell(v) for v in merged[sort_col].tolist()]
                    keep_mask = [not item[0] for item in parsed_probs]
                    merged = pd.DataFrame(merged.loc[keep_mask]).copy()
                    kept_probs = [item for item in parsed_probs if not item[0]]
                    merged["_invalid_prob"] = [item[1] for item in kept_probs]
                    merged["_sort_prob"] = [item[2] for item in kept_probs]
                    merged["_bound_tie"] = [item[3] for item in kept_probs]
                    merged = merged.sort_values(
                        ["_invalid_prob", "_sort_prob", "_bound_tie"],
                        ascending=[True, True, True],
                        kind="mergesort",
                    )
                term_candidates = [
                    c
                    for c in (
                        "GO ID",
                        "GO_ID",
                        "GO Term",
                        "GO_Term",
                        "Ontology",
                        "Pathway_ID",
                        "Pathway ID",
                        "Domain_ID",
                        "Ontology_ID",
                        "Description",
                        "Term",
                    )
                    if c in merged.columns
                ]
                stat_candidates = [
                    c
                    for c in (
                        "Counts",
                        "GeneRatio",
                        "FoldEnrichment",
                        "FDR",
                        "Pvalues",
                        "KEGG_URL",
                        "Reactome_URL",
                        "InterPro_URL",
                        "Ontology_URL",
                    )
                    if c in merged.columns
                ]
                cols = ["Contrast", *term_candidates, *stat_candidates]
                cols = list(dict.fromkeys(c for c in cols if c in merged.columns))
                if len(cols) >= 3 and not merged.empty:
                    _register(
                        key,
                        stage,
                        title,
                        pd.DataFrame(merged.loc[:, cols]).reset_index(drop=True),
                        max_display_rows=15,
                    )

        return tables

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
            c in df.columns for c in ("KEGG_URL", "Reactome_URL", "InterPro_URL", "Ontology_URL", "GO ID", "GO_ID")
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
        md_df = df.copy()
        for col in list(md_df.columns):
            col_name = str(col)
            if col_name.endswith("_URL"):
                compact_links: List[str] = []
                for raw in md_df[col].tolist():
                    txt = "" if pd.isna(raw) else str(raw).strip()
                    if txt.startswith("https://www.kegg.jp/") and "?" in txt:
                        pid = txt.split("?", 1)[1].split("/", 1)[0].split("&", 1)[0]
                        label = pid if pid else "KEGG Map"
                        compact_links.append(f"[{label}]({txt})")
                    elif txt.startswith(("https://", "http://")):
                        compact_links.append(f"[Open]({txt})")
                    else:
                        compact_links.append(txt)
                md_df[col] = compact_links
        try:
            md_text = md_df.to_markdown(index=False, disable_numparse=True)
            return md_text if isinstance(md_text, str) else ""
        except (ImportError, TypeError):
            try:
                md_text = md_df.to_markdown(index=False)
                return md_text if isinstance(md_text, str) else ""
            except ImportError:
                headers = [str(col).replace("\n", " ").replace("|", "\\|") for col in md_df.columns]
                header_line = "| " + " | ".join(headers) + " |"
                sep_line = "| " + " | ".join(["---"] * len(headers)) + " |"
                body_lines = []
                for row in md_df.fillna("").astype(str).to_numpy().tolist():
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
                    total_rows = 0 if df.shape[1] == 0 else pd.read_excel(xls, sheet_name=sheet, usecols=[0]).shape[0]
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
        if "clustering" in top:
            return "sample_clustering"
        if "coexpression" in top:
            return "coexpression"
        if "kegg" in text or "reactome" in text or "pathway" in text:
            return "pathway_enrichment"
        if "gene_ontology" in text or "/go_" in text or text.startswith("go_") or "interpro" in text or "anatomy" in text:
            return "gene_ontology"
        if "gene_master_annotation" in text or "deg_biotype" in text:
            return "differential"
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
        if "alignment_stats" in text or "alignment_statistics" in text:
            return "alignment_stats"
        if text.endswith(".bai") or "bam_prep" in text or "_sorted.bam" in text:
            return "bam_preparation"
        if "_aligned.bam" in text or "hisat2_results" in text or "star_results" in text:
            return "alignment"

        mapping = [
            ("alignment", "alignment"),
            ("transcript_assembly", "transcript_assembly"),
            ("multimapped", "multimapped_groups"),
            ("normalization", "normalization"),
            ("clustering", "sample_clustering"),
            ("coexpression", "coexpression"),
            ("clust", "coexpression"),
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
