#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Command-line interface (`pydiffexp`) for standalone RNA-seq differential expression analysis.

Features:
    - `pydiffexp run`: End-to-end differential expression from count + metadata tables using any
      statistical preset or custom combination of normalization, dispersion, test, and shrinkage;
      exports per-contrast TSVs, combined multi-contrast TSV, sample normalization factors,
      gene dispersions, reproducible `methods.txt`, and `citations.bib`.
    - `pydiffexp normalize`: Export normalized count matrices and sample scaling factors.
    - `pydiffexp transform`: Export `vst`, `rlog`, or `log_cpm` variance-stabilized matrices.
    - `pydiffexp presets`: Inspect available presets, normalizers, dispersion estimators, and tests.
    - `pydiffexp cite`: Print APA references, Methods prose, or BibTeX entries for selected methods.

Configuration:
    - Installed as console script `pydiffexp = "pydiffexp.cli:main"`.

Dependencies:
    - argparse, pathlib, pandas, pydiffexp.

Classes / Functions / Exceptions:
    - build_parser: Construct CLI ArgumentParser.
    - main: Entry point returning integer exit status.

:Created: March 26, 2026
:Updated: November 14, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path
from typing import List, Optional, Sequence

from .__version__ import __version__
from ....cli.formatter import ModernHelpFormatter
from .citations import format_bibtex, generate_methods_text, get_citations
from .dataset import DiffExpDataset
from .dispersion import available_dispersions
from .normalization import available_normalizations, normalize_counts
from .pipeline import WORKFLOW_PRESETS, DiffExpModel, available_presets
from .postprocess import moderated_log_cpm, rlog, vst
from .testing import available_tests

__author__ = "Naveen Duhan"


class PyDiffExpHelpFormatter(ModernHelpFormatter):
    """Compact two-column CLI help formatter for `pydiffexp` commands."""


def build_parser(prog: str = "pyseqrna pydiffexp") -> argparse.ArgumentParser:
    """Build the top-level `pydiffexp` CLI argument parser.

    Args:
        prog: Program display name for CLI usage output.

    Returns:
        Configured `argparse.ArgumentParser` instance.
    """
    preset_choices = available_presets()
    norm_choices = available_normalizations()
    disp_choices = available_dispersions()
    test_choices = available_tests()

    parser = argparse.ArgumentParser(
        prog=prog,
        description=(
            "PyDiffExp: Unified pure-Python Negative Binomial and Quasi-Likelihood differential expression\n"
            "with interchangeable normalizations, dispersions, GLM tests, and fold-change shrinkage.\n\n"
            "Examples:\n"
            f"  {prog} run -c Raw_Counts.tsv -m samples.tsv -o de_out --contrasts Treated-Control\n"
            f"  {prog} -c Raw_Counts.tsv -m samples.tsv -o de_out --preset tmm_ql_ftest --lfc-shrink cauchy\n"
            f"  {prog} normalize -c Raw_Counts.tsv -m samples.tsv -o TMM_Counts.tsv --method tmm\n"
            f"  {prog} transform -c Raw_Counts.tsv -m samples.tsv -o VST_Matrix.tsv --method vst"
        ),
        formatter_class=PyDiffExpHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"pydiffexp {__version__}")
    sub = parser.add_subparsers(
        dest="subcommand",
        required=True,
        title="subcommands",
        metavar="COMMAND",
    )

    # Subcommand: run
    p_run = sub.add_parser(
        "run",
        help="Run differential expression analysis and export tables + citations",
        description="Fit a composable Negative Binomial / Quasi-Likelihood GLM and export contrast tables.",
        formatter_class=PyDiffExpHelpFormatter,
    )
    g_io = p_run.add_argument_group("input / output")
    g_io.add_argument("-c", "--counts", required=True, metavar="FILE", help="Raw count matrix (TSV/CSV/XLSX/Parquet)")
    g_io.add_argument("-m", "--metadata", required=True, metavar="FILE", help="Sample metadata table (TSV/CSV/XLSX)")
    g_io.add_argument("-o", "--outdir", required=True, metavar="DIR", help="Output directory for DE tables and citations")
    g_io.add_argument("--gene-column", default="Gene", metavar="STR", help="Feature ID column name (default: 'Gene')")
    g_io.add_argument("--sample-column", default=None, metavar="STR", help="Sample ID column name in metadata")
    g_io.add_argument(
        "--legacy-columns",
        action="store_true",
        help="Export logFC/FDR headers instead of log2FC/padj",
    )

    g_design = p_run.add_argument_group("experimental design & contrasts")
    g_design.add_argument(
        "-d",
        "--design",
        default="~ condition",
        metavar="STR",
        help="Wilkinson formula (default: '~ condition')",
    )
    g_design.add_argument(
        "--contrasts",
        nargs="+",
        default=None,
        metavar="STR",
        help="Pairwise contrasts, e.g. Treated-Control KO-WT (default: all vs reference)",
    )
    g_design.add_argument(
        "--reduced-formula",
        default=None,
        metavar="STR",
        help="Nested reduced formula for multi-df LRT / QLF",
    )

    g_stat = p_run.add_argument_group("statistical estimators")
    g_stat.add_argument(
        "--preset",
        default="median_map_wald",
        choices=preset_choices,
        metavar="MODE",
        help=f"Base workflow preset ({', '.join(preset_choices)}; default: median_map_wald)",
    )
    g_stat.add_argument(
        "--normalization",
        default=None,
        choices=norm_choices,
        metavar="MODE",
        help=f"Override normalizer ({', '.join(norm_choices)})",
    )
    g_stat.add_argument(
        "--dispersion",
        default=None,
        choices=disp_choices,
        metavar="MODE",
        help=f"Override dispersion estimator ({', '.join(disp_choices)})",
    )
    g_stat.add_argument(
        "--test",
        default=None,
        choices=test_choices,
        metavar="MODE",
        help=f"Override GLM hypothesis test ({', '.join(test_choices)})",
    )
    g_stat.add_argument(
        "--lfc-shrink",
        default="_UNSET_",
        choices=["cauchy", "normal", "none"],
        metavar="MODE",
        help="Empirical Bayes fold-change shrinkage prior (cauchy, normal, none)",
    )
    g_stat.add_argument(
        "--lfc-threshold",
        type=float,
        default=None,
        metavar="FLOAT",
        help="Minimum log2 fold-change threshold for composite 'treat' test",
    )

    g_filt = p_run.add_argument_group("filtering & multiple testing")
    g_filt.add_argument(
        "--alpha",
        type=float,
        default=0.05,
        metavar="FLOAT",
        help="Target FDR significance cutoff (default: 0.05)",
    )
    g_filt.add_argument(
        "--padj-method",
        default="bh",
        choices=["bh", "by", "bonferroni", "storey_q", "none"],
        metavar="MODE",
        help="P-value adjustment method (bh, by, bonferroni, storey_q, none; default: bh)",
    )
    g_filt.add_argument(
        "--filter-expr",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Enable or disable group-aware CPM expression pre-filtering [default: preset]",
    )
    g_filt.add_argument(
        "--independent-filtering",
        action=argparse.BooleanOptionalAction,
        default=None,
        help="Enable or disable abundance-based independent filtering [default: preset]",
    )

    # Subcommand: normalize
    p_norm = sub.add_parser(
        "normalize",
        help="Normalize raw counts and export scaled counts + sample factors",
        description="Compute sample scaling factors and export normalized count matrices.",
        formatter_class=PyDiffExpHelpFormatter,
    )
    p_norm.add_argument("-c", "--counts", required=True, metavar="FILE", help="Input raw count matrix")
    p_norm.add_argument("-m", "--metadata", required=True, metavar="FILE", help="Sample metadata table")
    p_norm.add_argument("-o", "--output", required=True, metavar="FILE", help="Output normalized count TSV file")
    p_norm.add_argument(
        "--method",
        default="tmm",
        choices=norm_choices,
        metavar="MODE",
        help=f"Normalization strategy ({', '.join(norm_choices)}; default: tmm)",
    )
    p_norm.add_argument("--gene-column", default="Gene", metavar="STR", help="Feature ID column name (default: 'Gene')")
    p_norm.add_argument(
        "--factors-output",
        default=None,
        metavar="FILE",
        help="Optional output TSV path for per-sample scaling factors",
    )

    # Subcommand: transform
    p_tr = sub.add_parser(
        "transform",
        help="Apply vst, rlog, or log_cpm transformation for PCA/clustering",
        description="Compute variance-stabilized or regularized log2 matrices for exploratory visualization.",
        formatter_class=PyDiffExpHelpFormatter,
    )
    p_tr.add_argument("-c", "--counts", required=True, metavar="FILE", help="Input raw count matrix")
    p_tr.add_argument("-m", "--metadata", required=True, metavar="FILE", help="Sample metadata table")
    p_tr.add_argument("-o", "--output", required=True, metavar="FILE", help="Output transformed matrix TSV file")
    p_tr.add_argument(
        "--method",
        default="vst",
        choices=["vst", "rlog", "log_cpm"],
        metavar="MODE",
        help="Transformation method (vst, rlog, log_cpm; default: vst)",
    )
    p_tr.add_argument("--gene-column", default="Gene", metavar="STR", help="Feature ID column name (default: 'Gene')")
    p_tr.add_argument(
        "--design-aware",
        action="store_true",
        help="Disable blind=True unsupervised dispersion estimation",
    )

    # Subcommand: presets
    sub.add_parser(
        "presets",
        help="Display available statistical presets and modular components",
        description="List pre-configured statistical workflow presets and interchangeable estimators.",
        formatter_class=PyDiffExpHelpFormatter,
    )

    # Subcommand: cite
    p_cite = sub.add_parser(
        "cite",
        help="Generate Methods paragraph and citations for selected estimators",
        description="Print reproducible statistical Methods prose and APA/BibTeX citations.",
        formatter_class=PyDiffExpHelpFormatter,
    )
    p_cite.add_argument(
        "--normalization",
        default="median_ratio",
        choices=norm_choices,
        metavar="MODE",
        help=f"Normalization method ({', '.join(norm_choices)}; default: median_ratio)",
    )
    p_cite.add_argument(
        "--dispersion",
        default="map",
        choices=disp_choices,
        metavar="MODE",
        help=f"Dispersion estimator ({', '.join(disp_choices)}; default: map)",
    )
    p_cite.add_argument(
        "--test",
        default="wald",
        choices=test_choices,
        metavar="MODE",
        help=f"Hypothesis test ({', '.join(test_choices)}; default: wald)",
    )
    p_cite.add_argument(
        "--lfc-shrink",
        default=None,
        choices=["cauchy", "normal", "none"],
        metavar="MODE",
        help="Optional fold-change shrinkage prior (cauchy, normal, none)",
    )
    p_cite.add_argument("--bibtex", action="store_true", help="Print BibTeX entries instead of APA text")

    return parser


def _cmd_run(args: argparse.Namespace) -> int:
    """Execute `pydiffexp run` workflow and save all output artifacts."""
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    contrasts_dir = outdir / "contrasts"
    contrasts_dir.mkdir(exist_ok=True)

    ds = DiffExpDataset(
        counts=args.counts,
        sample_metadata=args.metadata,
        gene_column=args.gene_column,
        sample_column=args.sample_column,
    )

    test_kw: dict[str, object] = {}
    if args.lfc_threshold is not None:
        test_kw["lfc_threshold"] = args.lfc_threshold
    if args.reduced_formula is not None:
        test_kw["reduced_formula"] = args.reduced_formula

    shrink_arg: Optional[str] = args.lfc_shrink
    if shrink_arg == "none":
        shrink_arg = None

    model = DiffExpModel(
        dataset=ds,
        design=args.design,
        preset=args.preset,
        normalization=args.normalization,
        dispersion=args.dispersion,
        test=args.test,
        lfc_shrink=shrink_arg,
        independent_filtering=args.independent_filtering,
        filter_expr=args.filter_expr,
        alpha=args.alpha,
        padj_method=args.padj_method,
        test_kwargs=test_kw,
    ).fit()

    assert model.normalization_result_ is not None
    assert model.dispersion_result_ is not None
    assert model.active_dataset_ is not None

    model.normalization_result_.to_sample_dataframe(model.active_dataset_.sample_names).to_csv(
        outdir / "sample_normalization_factors.tsv", sep="\t", index=False
    )
    model.dispersion_result_.to_gene_dataframe(model.active_dataset_.gene_names).to_csv(
        outdir / "gene_dispersions.tsv", sep="\t", index=False
    )

    target_contrasts: List[str] = args.contrasts or model.default_contrasts()
    for c_name in target_contrasts:
        df_c = model.results_dataframe(contrast=c_name, legacy_columns=args.legacy_columns)
        safe_name = c_name.replace("/", "_")
        df_c.to_csv(contrasts_dir / f"{safe_name}.tsv", sep="\t", index=False)

    wide_df = model.all_contrasts_dataframe(contrasts=target_contrasts, legacy_columns=args.legacy_columns)
    wide_df.to_csv(outdir / "combined_differential_expression.tsv", sep="\t", index=False)

    (outdir / "methods.txt").write_text(model.methods_text() + "\n", encoding="utf-8")
    (outdir / "citations.bib").write_text(model.bibtex() + "\n", encoding="utf-8")
    return 0


def _cmd_normalize(args: argparse.Namespace) -> int:
    """Execute `pydiffexp normalize` subcommand."""
    ds = DiffExpDataset(counts=args.counts, sample_metadata=args.metadata, gene_column=args.gene_column)
    res = normalize_counts(ds, method=args.method)
    import pandas as pd

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    norm_df = pd.DataFrame(res.normalized_counts.T, index=ds.gene_names, columns=ds.sample_names).reset_index(
        names=args.gene_column
    )
    norm_df.to_csv(out_path, sep="\t", index=False)

    if args.factors_output:
        fac_path = Path(args.factors_output)
        fac_path.parent.mkdir(parents=True, exist_ok=True)
        res.to_sample_dataframe(ds.sample_names).to_csv(fac_path, sep="\t", index=False)
    return 0


def _cmd_transform(args: argparse.Namespace) -> int:
    """Execute `pydiffexp transform` subcommand."""
    ds = DiffExpDataset(counts=args.counts, sample_metadata=args.metadata, gene_column=args.gene_column)
    blind = not args.design_aware
    if args.method == "vst":
        df = vst(ds, blind=blind, as_dataframe=True)
    elif args.method == "rlog":
        df = rlog(ds, blind=blind, as_dataframe=True)
    else:
        df = moderated_log_cpm(ds, as_dataframe=True)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.reset_index().to_csv(out_path, sep="\t", index=False)
    return 0


def _cmd_presets() -> int:
    """Print available presets and orthogonal components to stdout."""
    print("Available Statistical Presets:")
    for name, cfg in WORKFLOW_PRESETS.items():
        print(
            f"  - {name:18s}: normalization={cfg['normalization']}, dispersion={cfg['dispersion']}, "
            f"test={cfg['test']}, lfc_shrink={cfg['lfc_shrink']}, filter_expr={cfg['filter_expr']}"
        )
    print(f"\nNormalizers : {', '.join(available_normalizations())}")
    print(f"Dispersions : {', '.join(available_dispersions())}")
    print(f"Tests       : {', '.join(available_tests())}")
    print("LFC Shrink  : cauchy, normal, none")
    print("Transforms  : vst, rlog, log_cpm")
    return 0


def _cmd_cite(args: argparse.Namespace) -> int:
    """Print reproducible Methods paragraph and bibliographic references."""
    shrink = None if args.lfc_shrink in {None, "none"} else args.lfc_shrink
    entries = get_citations(
        normalization=args.normalization,
        dispersion=args.dispersion,
        test=args.test,
        lfc_shrink=shrink,
    )
    if args.bibtex:
        print(format_bibtex(entries))
    else:
        print("Suggested Methods Text:")
        print("-----------------------")
        print(
            generate_methods_text(
                normalization=args.normalization,
                dispersion=args.dispersion,
                test=args.test,
                lfc_shrink=shrink,
            )
        )
        print("\nFoundational References:")
        print("------------------------")
        for entry in entries:
            print(f"- {entry.format_apa()}")
    return 0


def main(argv: Optional[Sequence[str]] = None, prog: str = "pyseqrna pydiffexp") -> int:
    """Entry point for the `pydiffexp` command-line tool.

    Args:
        argv: Optional list of CLI arguments (defaults to `sys.argv[1:]`).
        prog: Program display name for `--help` output.

    Returns:
        Exit code (`0` on success).
    """
    tokens = list(argv) if argv is not None else list(sys.argv[1:])
    known_subcommands = {"run", "normalize", "transform", "presets", "cite"}
    if tokens and tokens[0] not in known_subcommands and tokens[0] not in {"-h", "--help", "--version"}:
        if tokens[0].startswith("-"):
            tokens = ["run"] + tokens
    parser = build_parser(prog=prog)
    args = parser.parse_args(tokens)

    if args.subcommand == "run":
        return _cmd_run(args)
    if args.subcommand == "normalize":
        return _cmd_normalize(args)
    if args.subcommand == "transform":
        return _cmd_transform(args)
    if args.subcommand == "presets":
        return _cmd_presets()
    if args.subcommand == "cite":
        return _cmd_cite(args)
    parser.print_help()
    return 1


if __name__ == "__main__":
    sys.exit(main())
