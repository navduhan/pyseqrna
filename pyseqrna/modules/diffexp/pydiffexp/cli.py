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
from .citations import format_bibtex, generate_methods_text, get_citations
from .dataset import DiffExpDataset
from .dispersion import available_dispersions
from .normalization import available_normalizations, normalize_counts
from .pipeline import WORKFLOW_PRESETS, DiffExpModel, available_presets
from .postprocess import moderated_log_cpm, rlog, vst
from .testing import available_tests

__author__ = "Naveen Duhan"


def build_parser(prog: str = "pyseqrna pydiffexp") -> argparse.ArgumentParser:
    """Build the top-level `pydiffexp` CLI argument parser.

    Args:
        prog: Program display name for CLI usage output.

    Returns:
        Configured `argparse.ArgumentParser` instance.
    """
    parser = argparse.ArgumentParser(
        prog=prog,
        description=(
            "PyDiffExp: Unified pure-Python Negative Binomial and Quasi-Likelihood differential expression "
            "with interchangeable normalizations, dispersions, GLM tests, and fold-change shrinkage.\n\n"
            "Tip: Invoke an explicit action (`run`, `normalize`, `transform`, `presets`, `cite`) "
            "or pass `run` flags directly (e.g. `pyseqrna pydiffexp -c Raw_Counts.tsv -m samples.tsv -o de_out`)."
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument("--version", action="version", version=f"pydiffexp {__version__}")
    sub = parser.add_subparsers(dest="subcommand", required=True)

    # Subcommand: run
    p_run = sub.add_parser("run", help="Run differential expression analysis and export tables + citations")
    p_run.add_argument("-c", "--counts", required=True, help="Input raw count matrix (TSV/CSV/XLSX)")
    p_run.add_argument("-m", "--metadata", required=True, help="Sample metadata table (TSV/CSV/XLSX)")
    p_run.add_argument("-o", "--outdir", required=True, help="Output directory")
    p_run.add_argument("-d", "--design", default="~ condition", help="Wilkinson formula (default: '~ condition')")
    p_run.add_argument("--gene-column", default="Gene", help="Gene identifier column name (default: 'Gene')")
    p_run.add_argument("--sample-column", default=None, help="Sample identifier column name in metadata")
    p_run.add_argument(
        "--contrasts",
        nargs="+",
        default=None,
        help="Contrasts to extract, e.g. Treated-Control KO-WT (default: all vs reference)",
    )
    p_run.add_argument(
        "--preset",
        default="median_map_wald",
        choices=available_presets(),
        help="Base statistical preset (individual flags below override preset components)",
    )
    p_run.add_argument("--normalization", default=None, choices=available_normalizations(), help="Override normalizer")
    p_run.add_argument("--dispersion", default=None, choices=available_dispersions(), help="Override dispersion engine")
    p_run.add_argument("--test", default=None, choices=available_tests(), help="Override hypothesis test")
    p_run.add_argument(
        "--lfc-shrink",
        default="_UNSET_",
        choices=["cauchy", "normal", "none"],
        help="Empirical Bayes fold-change shrinkage prior",
    )
    p_run.add_argument("--lfc-threshold", type=float, default=None, help="Composite fold-change threshold for 'treat'")
    p_run.add_argument("--reduced-formula", default=None, help="Nested reduced formula for omnibus LRT / QLF")
    p_run.add_argument("--alpha", type=float, default=0.05, help="Target FDR significance threshold (default: 0.05)")
    p_run.add_argument(
        "--padj-method",
        default="bh",
        choices=["bh", "by", "bonferroni", "storey_q", "none"],
        help="Multiple-testing adjustment method",
    )
    p_run.add_argument("--filter-expr", dest="filter_expr", action="store_true", default=None, help="Enable CPM pre-filter")
    p_run.add_argument("--no-filter-expr", dest="filter_expr", action="store_false", help="Disable CPM pre-filter")
    p_run.add_argument(
        "--independent-filtering",
        dest="independent_filtering",
        action="store_true",
        default=None,
        help="Enable abundance independent filtering",
    )
    p_run.add_argument(
        "--no-independent-filtering",
        dest="independent_filtering",
        action="store_false",
        help="Disable abundance independent filtering",
    )
    p_run.add_argument("--legacy-columns", action="store_true", help="Export logFC/FDR headers instead of log2FC/padj")

    # Subcommand: normalize
    p_norm = sub.add_parser("normalize", help="Normalize raw counts and export scaled counts + sample factors")
    p_norm.add_argument("-c", "--counts", required=True, help="Input raw count matrix")
    p_norm.add_argument("-m", "--metadata", required=True, help="Sample metadata table")
    p_norm.add_argument("-o", "--output", required=True, help="Output normalized count TSV file")
    p_norm.add_argument("--method", default="tmm", choices=available_normalizations(), help="Normalization strategy")
    p_norm.add_argument("--gene-column", default="Gene", help="Gene identifier column name")
    p_norm.add_argument("--factors-output", default=None, help="Optional path to save per-sample scaling factors TSV")

    # Subcommand: transform
    p_tr = sub.add_parser("transform", help="Apply vst, rlog, or log_cpm transformation for PCA/clustering")
    p_tr.add_argument("-c", "--counts", required=True, help="Input raw count matrix")
    p_tr.add_argument("-m", "--metadata", required=True, help="Sample metadata table")
    p_tr.add_argument("-o", "--output", required=True, help="Output transformed TSV path")
    p_tr.add_argument("--method", default="vst", choices=["vst", "rlog", "log_cpm"], help="Transformation method")
    p_tr.add_argument("--gene-column", default="Gene", help="Gene identifier column name")
    p_tr.add_argument("--design-aware", action="store_true", help="Disable blind=True dispersion estimation")

    # Subcommand: presets
    sub.add_parser("presets", help="Display available statistical presets and modular components")

    # Subcommand: cite
    p_cite = sub.add_parser("cite", help="Generate Methods paragraph and citations for selected estimators")
    p_cite.add_argument("--normalization", default="median_ratio", choices=available_normalizations())
    p_cite.add_argument("--dispersion", default="map", choices=available_dispersions())
    p_cite.add_argument("--test", default="wald", choices=available_tests())
    p_cite.add_argument("--lfc-shrink", default=None, choices=["cauchy", "normal", "none"])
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
