#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unified Gene Master Annotation Builder and DEG Biotype Distribution Summarizer

This module combines GFF3/GTF structural gene features (biotypes, genomic loci,
isoform counts, and merged union exon lengths) with Ensembl ``xref.tsv.gz``
functional cross-references into unified ``Gene_Master_Annotation`` tables, and
generates per-comparison DEG biotype summary tables and publication-grade stacked
horizontal barplots.

Features:
    - Outer-merge fusion of GFF3/GTF structural metadata with Ensembl xref annotations
    - Version-aware gene subset filtering and canonical column ordering
    - Per-comparison Up/Down/Total DEG biotype summary TSV and Excel export
    - Okabe-Ito colorblind-safe stacked horizontal barplots (PNG 300 DPI and vector PDF)

Configuration:
    Configured via gene lists, ``gff_path``, ``EnsemblXrefBundle``, filtered DEG
    dictionaries, and output directory arguments passed to
    ``build_gene_master_annotation`` and ``summarize_deg_biotypes``.

Dependencies:
    - pandas
    - matplotlib
    - Internal modules: ``pyseqrna.modules.annotation.core``,
      ``pyseqrna.modules.annotation.ensembl.catalog``,
      ``pyseqrna.modules.annotation.ensembl.gff_inspector``

Classes / Functions / Exceptions:
    - build_gene_master_annotation: Merge GFF structural features with Ensembl xref metadata.
    - summarize_deg_biotypes: Export per-comparison DEG biotype tables and stacked barplots.

:Created: May 19, 2026
:Updated: October 22, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional

import matplotlib
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from ....utils.plot_style import SCIENTIFIC_PUBLICATION_RC, apply_scientific_axis_style  # noqa: E402

from ..core import normalize_gene_id  # noqa: E402
from .catalog import EnsemblXrefBundle  # noqa: E402
from .gff_inspector import parse_gff_gene_features  # noqa: E402


def build_gene_master_annotation(
    genes: Optional[Iterable[str]] = None,
    gff_path: Optional[str | Path] = None,
    xref_bundle: Optional[EnsemblXrefBundle] = None,
) -> pd.DataFrame:
    """
    Combine structural GFF3/GTF features (``Biotype``, ``Locus``, ``Exon_Length_bp``,
    ``Isoform_Count``) with Ensembl ``xref.tsv.gz`` functional cross-references into a
    single unified ``Gene_Master_Annotation`` DataFrame.
    """
    gff_df = parse_gff_gene_features(gff_path) if (gff_path and Path(gff_path).exists()) else pd.DataFrame()
    xref_df = xref_bundle.gene_master_df.copy() if xref_bundle is not None else pd.DataFrame()

    if gff_df.empty and xref_df.empty:
        return pd.DataFrame(columns=["Gene", "Name", "Description", "Biotype"])

    if not gff_df.empty and not xref_df.empty:
        merged = pd.merge(gff_df, xref_df, on="Gene", how="outer")
        merged["Name"] = merged["Name"].fillna("").astype(str)
        mask_no_name = merged["Name"].str.strip() == ""
        merged.loc[mask_no_name, "Name"] = merged.loc[mask_no_name, "GFF_Name"].fillna("").astype(str)

        merged["Description"] = merged["Description"].fillna("").astype(str)
        mask_no_desc = merged["Description"].str.strip() == ""
        merged.loc[mask_no_desc, "Description"] = merged.loc[mask_no_desc, "GFF_Description"].fillna("").astype(str)

        if "Entrez_ID" in merged.columns and "Entrez_From_GFF" in merged.columns:
            merged["Entrez_ID"] = merged["Entrez_ID"].fillna("").astype(str)
            mask_no_ent = merged["Entrez_ID"].str.strip() == ""
            merged.loc[mask_no_ent, "Entrez_ID"] = merged.loc[mask_no_ent, "Entrez_From_GFF"].fillna("").astype(str)

        merged = merged.drop(columns=[c for c in ("GFF_Name", "GFF_Description", "Entrez_From_GFF") if c in merged.columns])
    elif not gff_df.empty:
        merged = gff_df.rename(columns={"GFF_Name": "Name", "GFF_Description": "Description", "Entrez_From_GFF": "Entrez_ID"})
    else:
        merged = xref_df.copy()

    if genes is not None:
        wanted_norm = {normalize_gene_id(g, strip_version=False) for g in genes if normalize_gene_id(g, strip_version=False)}
        wanted_unver = {normalize_gene_id(g, strip_version=True) for g in genes if normalize_gene_id(g, strip_version=True)}
        keep_mask = merged["Gene"].map(lambda g: g in wanted_norm or normalize_gene_id(g, strip_version=True) in wanted_unver)
        merged = merged[keep_mask].copy()

    front = [
        c
        for c in (
            "Gene",
            "Name",
            "Synonyms",
            "Biotype",
            "Description",
            "Locus",
            "Chromosome",
            "Start",
            "End",
            "Strand",
            "Gene_Span_bp",
            "Exon_Length_bp",
            "Isoform_Count",
            "Exon_Count",
            "Canonical_Transcript",
            "Entrez_ID",
            "UniProt_SwissProt",
            "UniProt_TrEMBL",
        )
        if c in merged.columns
    ]
    rest = [c for c in merged.columns if c not in front]
    ordered = pd.DataFrame(merged.loc[:, front + rest]).fillna("")
    return pd.DataFrame(ordered).reset_index(drop=True)


def summarize_deg_biotypes(
    filtered_results: Dict[str, Any],
    gff_df: pd.DataFrame,
    out_dir: str | Path,
    gene_column: str = "Gene",
) -> List[str]:
    """
    Build per-comparison Up / Down / Total DEG counts stratified by GFF ``Biotype``
    (e.g. ``protein_coding``, ``lncRNA``, ``miRNA``, ``pseudogene``) and export
    ``DEG_Biotype_Summary.tsv``, ``DEG_Biotype_Summary.xlsx``, and stacked barplots.
    """
    if gff_df is None or gff_df.empty or "Biotype" not in gff_df.columns:
        return []

    out_path = Path(out_dir)
    out_path.mkdir(parents=True, exist_ok=True)

    biotype_map: Dict[str, str] = {}
    for _, r in gff_df[["Gene", "Biotype"]].iterrows():
        g = str(r["Gene"]).strip()
        bt = str(r["Biotype"] or "unknown").strip() or "unknown"
        biotype_map[g] = bt
        biotype_map[normalize_gene_id(g, strip_version=False)] = bt
        biotype_map[normalize_gene_id(g, strip_version=True)] = bt

    def _lookup_bt(gene_val: Any) -> str:
        """Resolve the GFF biotype label for raw, versioned, or unversioned gene IDs."""
        raw = str(gene_val).strip()
        return (
            biotype_map.get(raw)
            or biotype_map.get(normalize_gene_id(raw, strip_version=False))
            or biotype_map.get(normalize_gene_id(raw, strip_version=True))
            or "unknown"
        )

    records = []
    up_dict = filtered_results.get("filteredup", {})
    down_dict = filtered_results.get("filtereddown", {})
    all_comps = list(dict.fromkeys(list(up_dict.keys()) + list(down_dict.keys())))

    for comp in all_comps:
        up_df = up_dict.get(comp)
        down_df = down_dict.get(comp)
        up_counts: Dict[str, int] = defaultdict(int)
        down_counts: Dict[str, int] = defaultdict(int)

        if isinstance(up_df, pd.DataFrame) and not up_df.empty and gene_column in up_df.columns:
            for gv in up_df[gene_column]:
                up_counts[_lookup_bt(gv)] += 1
        if isinstance(down_df, pd.DataFrame) and not down_df.empty and gene_column in down_df.columns:
            for gv in down_df[gene_column]:
                down_counts[_lookup_bt(gv)] += 1

        for bt in sorted(set(up_counts.keys()) | set(down_counts.keys())):
            u = up_counts.get(bt, 0)
            d = down_counts.get(bt, 0)
            records.append(
                {
                    "Comparison": comp,
                    "Biotype": bt,
                    "Up_DEGs": u,
                    "Down_DEGs": d,
                    "Total_DEGs": u + d,
                }
            )

    if not records:
        return []

    summary_df = (
        pd.DataFrame(records).sort_values(["Comparison", "Total_DEGs"], ascending=[True, False]).reset_index(drop=True)
    )
    written: List[str] = []

    tsv_file = out_path / "DEG_Biotype_Summary.tsv"
    summary_df.to_csv(tsv_file, sep="\t", index=False)
    written.append(str(tsv_file))

    xlsx_file = out_path / "DEG_Biotype_Summary.xlsx"
    try:
        summary_df.to_excel(xlsx_file, index=False)
        written.append(str(xlsx_file))
    except Exception:
        pass

    try:
        pivot = summary_df.pivot_table(index="Comparison", columns="Biotype", values="Total_DEGs", aggfunc="sum", fill_value=0)
        if not pivot.empty:
            top_biotypes = pivot.sum(axis=0).sort_values(ascending=False).index.tolist()
            if len(top_biotypes) > 7:
                keep = top_biotypes[:6]
                other_sum = pivot[top_biotypes[6:]].sum(axis=1)
                pivot = pivot[keep].copy()
                pivot["other"] = other_sum
            else:
                pivot = pivot[top_biotypes]

            pivot = pivot.loc[pivot.sum(axis=1).sort_values(ascending=True).index]
            palette = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#999999"]
            fig_h = max(4.2, min(15.5, 0.34 * len(pivot) + 1.8))
            with plt.rc_context(
                {
                    **SCIENTIFIC_PUBLICATION_RC,
                    "font.size": 10,
                    "axes.labelsize": 11,
                    "axes.titlesize": 13,
                    "xtick.labelsize": 9.5,
                    "ytick.labelsize": 9.5,
                }
            ):
                fig, ax = plt.subplots(figsize=(10.2, fig_h))
                pivot.plot(
                    kind="barh",
                    stacked=True,
                    width=0.72,
                    ax=ax,
                    color=palette[: pivot.shape[1]],
                    edgecolor="white",
                    linewidth=0.5,
                )
                ax.grid(axis="x", color="#D9D9D9", linestyle="--", linewidth=0.6, alpha=0.6)
                ax.set_xlabel("Total differentially expressed genes (DEGs)", fontsize=11, fontweight="bold")
                ax.set_ylabel("Comparison", fontsize=11, fontweight="bold")
                ax.set_title("DEG distribution by gene biotype", fontsize=13, fontweight="bold", pad=12)
                apply_scientific_axis_style(ax)
                ax.legend(title="Biotype", bbox_to_anchor=(1.02, 1.0), loc="upper left", frameon=False, fontsize=9)
                fig.tight_layout()
                png_path = out_path / "DEG_Biotype_Distribution.png"
                pdf_path = out_path / "DEG_Biotype_Distribution.pdf"
                fig.savefig(png_path, dpi=300, bbox_inches="tight")
                fig.savefig(pdf_path, bbox_inches="tight")
                plt.close(fig)
            written.extend([str(png_path), str(pdf_path)])
    except Exception:
        plt.close("all")

    return written


__author__ = "Naveen Duhan"

__all__ = [
    "build_gene_master_annotation",
    "summarize_deg_biotypes",
]
