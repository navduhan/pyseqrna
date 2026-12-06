"""
PySeqRNA CLI Functional Annotation Command

Implements the standalone ``pyseqrna annotation`` subcommand supporting
Ensembl, NCBI, KEGG REST, and offline custom GMT/GAF/OBO functional enrichment.
"""

from pathlib import Path

from ..utils import (
    _collect_annotation_gene_files,
    _prepare_annotation_inputs,
    _read_gene_ids_for_annotation,
)


def run_annotation_subcommand(args, pyseqrna_logger) -> int:
    """Run standalone GO and/or KEGG functional annotation."""
    from ...modules.annotation.factory import create_gene_ontology, create_pathway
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
    if not args.dryrun:
        outdir.mkdir(parents=True, exist_ok=True)
        if args.go:
            go_dir.mkdir(parents=True, exist_ok=True)
        if args.kegg:
            kegg_dir.mkdir(parents=True, exist_ok=True)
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
        pyseqrna_logger.info("Standalone functional annotation dry-run completed successfully")
        return 0

    go_analyzer = None
    pathway_analyzer = None
    if args.go:
        go_analyzer = create_gene_ontology(
            species=args.species,
            organism_type=args.organism_type,
            key_type=args.key_type,
            taxid=getattr(args, "taxid", None),
            gff=getattr(args, "gff", None),
            gaf_file=getattr(args, "gaf_file", None),
            gmt_file=getattr(args, "gmt_file", None),
            obo_file=getattr(args, "go_obo_file", None),
            cache_dir=getattr(args, "cache_dir", None),
            dryrun=args.dryrun,
            logger=pyseqrna_logger.logger,
            dry_run_manager=dry_run_manager,
        )
    if args.kegg:
        pathway_analyzer = create_pathway(
            species=args.species,
            organism_type=args.organism_type,
            key_type=args.key_type,
            gff=getattr(args, "gff", None),
            kegg_species=getattr(args, "kegg_species", None),
            gmt_file=getattr(args, "gmt_file", None),
            cache_dir=getattr(args, "cache_dir", None),
            dryrun=args.dryrun,
            logger=pyseqrna_logger.logger,
            dry_run_manager=dry_run_manager,
        )

    go_success = 0
    kegg_success = 0
    adjust_method = getattr(args, "adjust_method", "fdr_bh")
    min_gs = getattr(args, "min_geneset_size", 5)
    max_gs = getattr(args, "max_geneset_size", 500)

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

    if args.go:
        pyseqrna_logger.info(f"GO enrichment completed for {go_success}/{len(prepared_inputs)} files")
    if args.kegg:
        pyseqrna_logger.info(f"KEGG enrichment completed for {kegg_success}/{len(prepared_inputs)} files")
    pyseqrna_logger.info("Standalone functional annotation completed successfully")
    return 0
