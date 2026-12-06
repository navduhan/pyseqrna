#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
PySeqRNA CLI Functional Annotation Command

This module implements the standalone ``pyseqrna annotation`` subcommand for the PySeqRNA CLI.
It reads target DEG lists and executes Gene Ontology (GO), KEGG Pathway, Reactome / Plant Reactome,
InterPro Protein Domain, and Anatomy / Plant Structure Ontology (``PO:``) enrichment analyses.

Features:
    - Standalone command-line runner for GO, KEGG, Reactome, InterPro, and Anatomy enrichment
    - Official Ensembl FTP ``xref.tsv.gz`` + ``go-basic.obo`` support with assembly/version selectors
    - Extracts gene identifiers from ``.txt``, ``.csv``, ``.tsv``, or ``.xlsx`` files and optional background universes
    - Configures significance cutoffs, multiple-testing methods, GO evidence tiers, and plots
    - Supports dry-run simulation mode to verify parsed options and input files prior to execution

Configuration:
    Configured via parsed command-line arguments from ``ArgumentManager.parse_annotation_args()``.

Dependencies:
    - Python standard library: ``pathlib``
    - Internal modules: ``pyseqrna.cli.utils``, ``pyseqrna.modules.annotation.factory``, ``pyseqrna.utils.dry_run_manager``

Classes / Functions / Exceptions:
    - run_annotation_subcommand: Entry point for executing standalone functional annotation.

:Created: May 20, 2021
:Updated: December 5, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from pathlib import Path

from ..utils import (
    _collect_annotation_gene_files,
    _prepare_annotation_inputs,
    _read_gene_ids_for_annotation,
)


def run_annotation_subcommand(args, pyseqrna_logger) -> int:
    """
    Run standalone GO, KEGG, Reactome, InterPro, and/or Anatomy functional annotation.

    Args:
        args: Parsed command-line namespace from ``ArgumentManager.parse_annotation_args()``.
        pyseqrna_logger: Initialized ``LogManager`` instance.

    Returns:
        int: Process exit code (``0`` on success).

    Raises:
        ValueError: If input gene files or optional background files are missing.
    """
    from ...modules.annotation.factory import (
        create_gene_ontology,
        create_pathway,
        create_xref_enricher,
    )
    from ...utils.dry_run_manager import DryRunManager

    gene_files = _collect_annotation_gene_files(args)
    if not gene_files:
        raise ValueError("No annotation input files found.")

    missing = [str(path) for path in gene_files if not path.exists()]
    if missing:
        raise ValueError("Annotation input file(s) not found: " + ", ".join(missing))

    background_genes = None
    if getattr(args, "background_file", None):
        bg_path = Path(args.background_file)
        if not bg_path.exists():
            raise ValueError(f"Background gene file not found: {bg_path}")
        background_genes = _read_gene_ids_for_annotation(bg_path)

    outdir = Path(args.outdir)
    go_dir = outdir / "6.Functional_Annotation" / "Gene_Ontology"
    kegg_dir = outdir / "6.Functional_Annotation" / "KEGG_Pathway"
    reactome_dir = outdir / "6.Functional_Annotation" / "Reactome_Pathway"
    interpro_dir = outdir / "6.Functional_Annotation" / "InterPro_Domains"
    anatomy_dir = outdir / "6.Functional_Annotation" / "Anatomy_Ontology"

    run_reactome = bool(getattr(args, "reactome", False))
    run_interpro = bool(getattr(args, "interpro", False))
    run_anatomy = bool(getattr(args, "anatomy", False))

    if not args.dryrun:
        outdir.mkdir(parents=True, exist_ok=True)
        if args.go:
            go_dir.mkdir(parents=True, exist_ok=True)
        if args.kegg:
            kegg_dir.mkdir(parents=True, exist_ok=True)
        if run_reactome:
            reactome_dir.mkdir(parents=True, exist_ok=True)
        if run_interpro:
            interpro_dir.mkdir(parents=True, exist_ok=True)
        if run_anatomy:
            anatomy_dir.mkdir(parents=True, exist_ok=True)
    else:
        pyseqrna_logger.info(f"DRYRUN: Would create annotation output directory: {outdir}")

    pyseqrna_logger.info("Running standalone functional annotation")
    pyseqrna_logger.info(f"Species: {args.species or 'custom'}")
    pyseqrna_logger.info(f"Organism type: {args.organism_type}")
    pyseqrna_logger.info(f"Gene ID / key type: {args.key_type}")

    prepared_inputs = _prepare_annotation_inputs(gene_files, outdir, args.dryrun)
    dry_run_manager = DryRunManager(enabled=args.dryrun, logger=pyseqrna_logger.logger)

    if args.dryrun:
        for item in prepared_inputs:
            if args.go:
                pyseqrna_logger.info(
                    "DRYRUN: Would run GO enrichment for %s (%d genes) -> %s",
                    item["source"].name,
                    item["gene_count"],
                    go_dir,
                )
            if args.kegg:
                pyseqrna_logger.info(
                    "DRYRUN: Would run KEGG enrichment for %s (%d genes) -> %s",
                    item["source"].name,
                    item["gene_count"],
                    kegg_dir,
                )
            for flag_on, label, target_d in (
                (run_reactome, "Reactome", reactome_dir),
                (run_interpro, "InterPro", interpro_dir),
                (run_anatomy, "Anatomy", anatomy_dir),
            ):
                if flag_on:
                    pyseqrna_logger.info(
                        "DRYRUN: Would run %s enrichment for %s (%d genes) -> %s",
                        label,
                        item["source"].name,
                        item["gene_count"],
                        target_d,
                    )
        pyseqrna_logger.info("Standalone functional annotation dry-run completed successfully")
        return 0

    ens_asm = getattr(args, "ensembl_assembly", None)
    ens_ver = getattr(args, "ensembl_version", "default")
    xref_file = getattr(args, "xref_file", None)
    gff_file = getattr(args, "gff", None)
    cache_dir = getattr(args, "cache_dir", None)

    go_analyzer = None
    pathway_analyzer = None
    xref_analyzers = {}

    if args.go:
        go_analyzer = create_gene_ontology(
            species=args.species,
            organism_type=args.organism_type,
            key_type=args.key_type,
            taxid=getattr(args, "taxid", None),
            gff=gff_file,
            gaf_file=getattr(args, "gaf_file", None),
            gmt_file=getattr(args, "gmt_file", None),
            obo_file=getattr(args, "go_obo_file", None),
            ensembl_assembly=ens_asm,
            ensembl_version=ens_ver,
            xref_file=xref_file,
            go_evidence=getattr(args, "go_evidence", "all"),
            cache_dir=cache_dir,
            dryrun=args.dryrun,
            logger=pyseqrna_logger.logger,
            dry_run_manager=dry_run_manager,
        )
    if args.kegg:
        pathway_analyzer = create_pathway(
            species=args.species,
            organism_type=args.organism_type,
            key_type=args.key_type,
            gff=gff_file,
            kegg_species=getattr(args, "kegg_species", None),
            gmt_file=getattr(args, "gmt_file", None),
            ensembl_assembly=ens_asm,
            ensembl_version=ens_ver,
            xref_file=xref_file,
            cache_dir=cache_dir,
            dryrun=args.dryrun,
            logger=pyseqrna_logger.logger,
            dry_run_manager=dry_run_manager,
        )

    for flag_on, cat_name, target_d in (
        (run_reactome, "reactome", reactome_dir),
        (run_interpro, "interpro", interpro_dir),
        (run_anatomy, "anatomy", anatomy_dir),
    ):
        if flag_on:
            xref_analyzers[cat_name] = (
                create_xref_enricher(
                    category=cat_name,
                    species=args.species,
                    organism_type=args.organism_type,
                    taxid=getattr(args, "taxid", None),
                    ensembl_assembly=ens_asm,
                    ensembl_version=ens_ver,
                    xref_file=xref_file,
                    gff=gff_file,
                    gmt_file=getattr(args, "gmt_file", None),
                    cache_dir=cache_dir,
                    dryrun=args.dryrun,
                    logger=pyseqrna_logger.logger,
                    dry_run_manager=dry_run_manager,
                ),
                target_d,
            )

    go_success = 0
    kegg_success = 0
    adjust_method = getattr(args, "adjust_method", "fdr_bh")
    min_gs = getattr(args, "min_geneset_size", 5)
    max_gs = getattr(args, "max_geneset_size", 500)
    go_test_method = getattr(args, "go_test_method", "hypergeom")

    for item in prepared_inputs:
        pyseqrna_logger.info(f"Processing annotation input: {item['source'].name} ({item['gene_count']} genes)")
        if go_analyzer:
            result = go_analyzer.enrichGO(
                file=str(item["go_file"]),
                pvalueCutoff=args.go_pvalue_threshold,
                fdrCutoff=getattr(args, "go_fdr_threshold", 0.05),
                adjustMethod=adjust_method,
                background_genes=background_genes,
                minGSSize=min_gs,
                maxGSSize=max_gs,
                simplify_cutoff=getattr(args, "go_simplify", None),
                test_method=go_test_method,
                plot=not args.no_plots,
                plotType=args.plot_type,
                nrows=args.nrows,
                outdir=str(go_dir),
                colorBy=args.color_by,
                sample_name=item["source"].stem,
            )
            if result and not result.empty:
                go_success += 1
        if pathway_analyzer:
            result = pathway_analyzer.enrichKEGG(
                file=str(item["kegg_file"]),
                pvalueCutoff=args.kegg_pvalue_threshold,
                fdrCutoff=getattr(args, "kegg_fdr_threshold", 0.05),
                adjustMethod=adjust_method,
                background_genes=background_genes,
                minGSSize=min_gs,
                maxGSSize=max_gs,
                plot=not args.no_plots,
                plotType=args.plot_type,
                nrows=args.nrows,
                outdir=str(kegg_dir),
                colorBy=args.color_by,
                sample_name=item["source"].stem,
            )
            if result and not result.empty:
                kegg_success += 1
        for cat_name, (x_enricher, x_dir) in xref_analyzers.items():
            x_enricher.enrich(
                file=str(item["go_file"]),
                pvalueCutoff=args.go_pvalue_threshold,
                fdrCutoff=getattr(args, "go_fdr_threshold", 0.05),
                adjustMethod=adjust_method,
                background_genes=background_genes,
                minGSSize=min_gs,
                maxGSSize=max_gs,
                plot=not args.no_plots,
                plotType=args.plot_type,
                nrows=args.nrows,
                outdir=str(x_dir),
                colorBy=args.color_by,
                sample_name=item["source"].stem,
            )

    if args.go:
        pyseqrna_logger.info(f"GO enrichment completed for {go_success}/{len(prepared_inputs)} files")
    if args.kegg:
        pyseqrna_logger.info(f"KEGG enrichment completed for {kegg_success}/{len(prepared_inputs)} files")
    pyseqrna_logger.info("Standalone functional annotation completed successfully")
    return 0


__author__ = "Naveen Duhan"
