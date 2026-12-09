#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Unit and Integration Tests for Functional Annotation Modules

Covers Ensembl FTP ``xref.tsv.gz`` + GFF3/GTF resolution, Gene Ontology (GO) ORA/GSEA,
KEGG Pathway ORA/GSEA, Reactome, InterPro domains, Anatomy/Plant Ontology (``PO:``),
species registry resolution, and standalone CLI execution.

:Created: May 20, 2021
:Updated: November 4, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from unittest.mock import patch

import matplotlib
import numpy as np
import pandas as pd
import pytest
import scipy.stats as stats
from statsmodels.stats.multitest import multipletests

from pyseqrna.modules.annotation.enrichment_base import (
    adjust_pvalues,
    parse_gff_id_mapping,
    parse_go_obo,
    run_ora_enrichment,
    run_preranked_gsea,
)
from pyseqrna.modules.annotation.gene_description import GeneAnnotator, GeneDescriptionService
from pyseqrna.modules.annotation.gene_ontology import GeneOntology
from pyseqrna.modules.annotation.pathway import Pathway
from pyseqrna.modules.reporting.report import ReportGenerator
from pyseqrna.utils.supported_species import resolve_species_info

matplotlib.use("Agg")


@pytest.fixture
def mock_go_config():
    """Return minimal mock configuration dictionary for GO tests."""
    return {"gene_ontology": {"species": "hsapiens"}}


@patch("pyseqrna.modules.annotation.gene_ontology.GeneOntology._query_biomart")
@patch("pyseqrna.modules.annotation.gene_ontology.GeneOntology._preprocess_biomart")
def test_go_initialization_and_auto_division_routing(mock_preprocess, mock_query, mock_go_config, temp_outdir):
    """GeneOntology preserves legacy initialization while auto-routing hsapiens to animals."""
    mock_query.return_value = pd.DataFrame()
    mock_preprocess.return_value = (pd.DataFrame(columns=["ID", "Term", "Ontology", "Gene", "Gene_length"]), 100)

    go = GeneOntology(species="hsapiens", use_cache=False)

    assert go.species == "hsapiens"
    assert go.organism_type == "animals"
    assert go.species_info.kegg_code == "hsa"
    assert go.species_info.taxid == "9606"


def test_species_registry_supports_plants_animals_fungi_protists_and_codes():
    """Species registry resolves Ensembl codes, KEGG 3-letter codes, and TaxIDs across divisions."""
    ath_from_ens = resolve_species_info("athaliana", allow_network=False)
    ath_from_kegg = resolve_species_info("ath", allow_network=False)
    ath_from_tax = resolve_species_info("3702", allow_network=False)
    assert ath_from_ens.kegg_code == "ath"
    assert ath_from_ens.taxid == "3702"
    assert ath_from_kegg.ensembl_code == "athaliana"
    assert ath_from_tax.ensembl_code == "athaliana"
    assert ath_from_ens.division == "plants"

    fungus = resolve_species_info("afumigatus", organism_type="plants", allow_network=False)
    assert fungus.division == "fungi"
    assert fungus.biomart_schema == "fungi_mart"
    assert "fungi.ensembl.org" in fungus.biomart_url
    assert fungus.kegg_code == "afm"

    protist = resolve_species_info("gultimum", allow_network=False)
    assert protist.division == "protists"
    assert protist.biomart_schema == "protists_mart"


def test_ora_exact_set_matching_prevents_substring_collisions_and_keeps_single_row():
    """
    Regression test for:
      1. Numeric/prefix substring false positives ('42' must NEVER match '1042' or '420').
      2. Versioned gene IDs ('AT1G01010.1' matches unversioned 'AT1G01010').
      3. Single enriched GO term (shape[0] == 1) is retained rather than dropped.
    """
    terms_df = pd.DataFrame(
        [
            ["GO:0000001", "Substring trap term", "BP", ["1042", "4200", "AT1G010100"], 3],
            ["GO:0000002", "True target term", "BP", ["42", "AT1G01010", "AT1G01020"], 3],
            ["GO:0000003", "Background filler", "MF", [f"BG{i}" for i in range(20)], 20],
        ],
        columns=["ID", "Term", "Ontology", "Gene", "Gene_length"],
    )

    res = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["42", "gene:AT1G01010.1"],
        pvalue_cutoff=0.05,
        min_geneset_size=2,
    )

    assert not res.empty
    assert len(res.df) == 1  # Single-row result is preserved!
    assert res.df.iloc[0]["GO ID"] == "GO:0000002"
    assert res.df.iloc[0]["Counts"] == 2

    # Verify exact hypergeometric p-value: N=26, K=3, n=2, k=2
    expected_p = stats.hypergeom.sf(2 - 1, 26, 3, 2)
    assert np.isclose(res.df.iloc[0]["Pvalues"], expected_p)


def test_fdr_computed_across_all_tested_sets_before_pvalue_cutoff():
    """
    Regression test: Benjamini-Hochberg FDR must be computed across ALL tested gene sets
    BEFORE filtering by pvalue_cutoff, and must be monotonic.
    """
    # 1 moderately enriched set + 39 non-overlapping sets (M = 40 total sets tested)
    rows = [["GO:0000001", "Signal term", "BP", ["G1", "G2", "G3", "G4", "G5"], 5]]
    for idx in range(2, 41):
        genes = [f"T{idx}_G{j}" for j in range(5)]
        rows.append([f"GO:{idx:07d}", f"Noise {idx}", "BP", genes, 5])
    terms_df = pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"])

    # Pick 2 hits in GO:0000001 and 3 hits in noise sets so raw p of GO:0000001 < 0.05,
    # while M=40 adjustment scales FDR by 40x!
    res = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["G1", "G2", "T2_G0", "T3_G0", "T4_G0"],
        pvalue_cutoff=0.05,
        fdr_cutoff=None,
        min_geneset_size=5,
    )

    assert res.tested_terms == 40
    assert len(res.df) == 1
    raw_p = res.df.iloc[0]["Pvalues"]
    fdr_val = res.df.iloc[0]["FDR"]
    assert raw_p < 0.05
    # Under the old post-filter bug, 1 surviving row got FDR == raw_p; true BH with M=40 gives min(1, 40 * raw_p)
    assert np.isclose(fdr_val, min(1.0, raw_p * 40))

    # Monotonicity check on adjust_pvalues
    unsorted_p = [0.04, 0.001, 0.039, 0.20, 0.01]
    bh = adjust_pvalues(unsorted_p, method="fdr_bh")
    expected_bh = multipletests(unsorted_p, method="fdr_bh")[1]
    assert expected_bh is not None
    assert np.allclose(bh, expected_bh)

    bonf = adjust_pvalues(unsorted_p, method="bonferroni")
    expected_bonf = multipletests(unsorted_p, method="bonferroni")[1]
    assert expected_bonf is not None
    assert np.allclose(bonf, expected_bonf)


def test_expressed_background_universe_and_wallenius_length_mode():
    """Conditioning on expressed background_genes updates BgRatio and FoldEnrichment."""
    rows = [
        ["GO:0001", "Pathway A", "BP", [f"G{i}" for i in range(1, 11)], 10],
        ["GO:0002", "Unexpressed genome genes", "BP", [f"SILENT_{i}" for i in range(1, 101)], 100],
        ["GO:0003", "Expressed housekeeping", "BP", [f"EXP_{i}" for i in range(1, 41)], 40],
    ]
    terms_df = pd.DataFrame(rows, columns=["ID", "Term", "Ontology", "Gene", "Gene_length"])
    expressed_bg = [f"G{i}" for i in range(1, 11)] + [f"EXP_{i}" for i in range(1, 41)]

    res_bg = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["G1", "G2", "G3", "G4", "EXP_1"],
        background_genes=expressed_bg,
        min_geneset_size=5,
    )
    assert res_bg.background_genes_total == 50  # 100 silent genes excluded from universe!
    assert res_bg.tested_terms == 2
    assert res_bg.df.iloc[0]["BgRatio"] == "10/50"

    lengths = {g: 4500.0 if g.startswith("G") else 800.0 for g in expressed_bg}
    res_wal = run_ora_enrichment(
        terms_df=terms_df,
        raw_query_genes=["G1", "G2", "G3", "G4", "EXP_1"],
        background_genes=expressed_bg,
        gene_lengths=lengths,
        test_method="wallenius",
        min_geneset_size=5,
    )
    assert not res_wal.empty
    # Because G* genes are much longer (higher odds), Wallenius p-value is more conservative than standard hypergeom
    assert res_wal.df.iloc[0]["Pvalues"] > res_bg.df.iloc[0]["Pvalues"]


def test_go_obo_propagation_gaf_and_simplification(tmp_path):
    """GO OBO ancestor propagation and Jaccard simplification collapse redundant terms."""
    obo_file = tmp_path / "mini_go.obo"
    obo_file.write_text(
        "format-version: 1.2\n\n"
        "[Term]\n"
        "id: GO:0006950\n"
        "name: response to stress\n"
        "namespace: biological_process\n\n"
        "[Term]\n"
        "id: GO:0009628\n"
        "name: response to abiotic stimulus\n"
        "namespace: biological_process\n"
        "is_a: GO:0006950 ! response to stress\n\n"
        "[Term]\n"
        "id: GO:0009414\n"
        "name: response to water deprivation\n"
        "namespace: biological_process\n"
        "relationship: part_of GO:0009628 ! response to abiotic stimulus\n",
        encoding="utf-8",
    )

    gaf_lines = ["!gaf-version: 2.2"]
    for i in range(1, 7):
        gaf_lines.append(
            f"TAIR\tAT1G010{i}0\tRD29_{i}\t\tGO:0009414\tPMID:1\tIDA\t\tP\tdesc\t\tprotein\ttaxon:3702\t20260101\tTAIR"
        )
    for i in range(1, 31):
        gaf_lines.append(
            f"TAIR\tAT2G{i:04d}0\tHK_{i}\t\tGO:0006950\tPMID:1\tIEA\t\tP\tdesc\t\tprotein\ttaxon:3702\t20260101\tTAIR"
        )
    # Negated 'NOT' annotation must be ignored
    gaf_lines.append("TAIR\tAT9G99990\tBAD\tNOT\tGO:0009414\tPMID:1\tIDA\t\tP\tdesc\t\tprotein\ttaxon:3702\t20260101\tTAIR")

    gaf_file = tmp_path / "mini.gaf"
    gaf_file.write_text("\n".join(gaf_lines) + "\n", encoding="utf-8")

    term_info, ancestors = parse_go_obo(obo_file)
    assert "GO:0006950" in ancestors["GO:0009414"]
    assert "GO:0009628" in ancestors["GO:0009414"]

    go = GeneOntology(gaf_file=str(gaf_file), obo_file=str(obo_file), use_cache=False)
    # GO:0009628 had 0 direct GAF rows, but inherited all 6 genes from child GO:0009414!
    assert go.df is not None
    parent_row = go.df[go.df["ID"] == "GO:0009628"].iloc[0]
    assert parent_row["Gene_length"] == 6
    assert "AT9G99990" not in parent_row["Gene"]

    query_file = tmp_path / "degs.txt"
    query_file.write_text("\n".join([f"AT1G010{i}0" for i in range(1, 6)]) + "\n", encoding="utf-8")

    res_unsimplified = go.enrichGO(file=str(query_file), outdir=str(tmp_path / "out1"), plot=False)
    # Both GO:0009414 and GO:0009628 have identical 6-gene sets (Jaccard = 1.0)
    assert {"GO:0009414", "GO:0009628"}.issubset(set(res_unsimplified.df["GO ID"]))

    res_simplified = go.enrichGO(
        file=str(query_file),
        outdir=str(tmp_path / "out2"),
        simplify_cutoff=0.7,
        plot=True,
        plotType="all",
    )
    # Redundant duplicate collapsed to 1 representative term, and plots + PDFs written!
    assert len(res_simplified.df[res_simplified.df["GO ID"].isin(["GO:0009414", "GO:0009628"])]) == 1
    assert (tmp_path / "out2" / "degs" / "degs_dotplot.png").exists()
    assert (tmp_path / "out2" / "degs" / "degs_dotplot.pdf").exists()


def test_preranked_gsea_detects_activated_and_suppressed_pathways():
    """Preranked GSEA identifies positive NES for top-ranked sets and negative NES for bottom-ranked sets."""
    genes = [f"GENE_{i:03d}" for i in range(200)]
    scores = pd.Series(np.linspace(5.0, -5.0, 200), index=genes)

    terms_df = pd.DataFrame(
        [
            ["map00010", "Activated Pathway", genes[:15], 15],
            ["map00020", "Suppressed Pathway", genes[-15:], 15],
            ["map00030", "Random Pathway", genes[90:105], 15],
        ],
        columns=["ID", "Term", "Gene", "Gene_length"],
    )

    gsea_res = run_preranked_gsea(
        terms_df=terms_df,
        ranked_scores=scores,
        min_geneset_size=5,
        max_geneset_size=100,
        n_perm=300,
        fdr_cutoff=0.25,
        has_ontology=False,
        id_col_name="Pathway_ID",
        term_col_name="Description",
    )

    assert not gsea_res.empty
    by_id = gsea_res.df.set_index("Pathway_ID")
    assert "map00010" in by_id.index and by_id.loc["map00010", "NES"] > 1.2
    assert "map00020" in by_id.index and by_id.loc["map00020", "NES"] < -1.2


def test_gff_and_gtf_id_mapping_formats_and_bulk_kegg_rest(tmp_path):
    """
    Verify:
      1. RefSeq GFF3 (Dbxref=GeneID:...), Ensembl GFF3, and GTF parsing.
      2. Pathway._kegg_list uses bulk list + link endpoints (no N+1 per-pathway calls).
      3. Interactive KEGG_URL + Report HTML link rendering.
    """
    gff_path = tmp_path / "refseq.gff3"
    gff_path.write_text(
        "##gff-version 3\n"
        "NC_000001.11\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-LOC1001;Dbxref=GeneID:1001,HGNC:5;Name=TP53\n"
        "NC_000001.11\tRefSeq\tgene\t600\t900\t.\t+\t.\tID=gene-LOC1002;Dbxref=GeneID:1002;Name=BRCA1\n"
        'NC_000001.11\tEnsembl\tgene\t1000\t1400\t.\t-\t.\tgene_id "LOC1003"; gene_name "MYC"; db_xref "GeneID:1003";\n',
        encoding="utf-8",
    )
    mapping = parse_gff_id_mapping(gff_path)
    assert {"LOC1001", "LOC1002", "LOC1003", "TP53"}.issubset(set(mapping["Gene"]))

    calls = []

    def fake_q_text(op, arg1, arg2=None):
        """Verify or execute fake q text."""
        calls.append((op, arg1, arg2))
        if op == "list":
            return "path:hsa04110\tCell cycle - Homo sapiens (human)\npath:hsa04115\tp53 signaling pathway - Homo sapiens (human)\n"
        if op == "link":
            rows = ["path:hsa04115\thsa:1001", "path:hsa04115\thsa:1002", "path:hsa04115\thsa:1003"]
            rows += [f"path:hsa04110\thsa:{2000 + i}" for i in range(30)]
            return "\n".join(rows) + "\n"
        if op == "conv":
            return ""
        raise AssertionError(f"Unexpected KEGG API call: {op}")

    with patch.object(Pathway, "_q_text", side_effect=fake_q_text):
        pw = Pathway(species="hsapiens", keyType="ncbi", gff=str(gff_path), use_cache=False)

    # Confirm species='hsapiens' auto-resolved to 'hsa' and NO per-pathway 'get' calls occurred!
    assert pw.kegg_species == "hsa"
    assert ("list", "pathway", "hsa") in calls
    assert ("link", "hsa", "pathway") in calls
    assert not any(op == "get" for op, _, _ in calls)

    deg_file = tmp_path / "human_degs.txt"
    deg_file.write_text("LOC1001\nLOC1002\n", encoding="utf-8")

    res = pw.enrichKEGG(
        file=str(deg_file),
        outdir=str(tmp_path / "kegg_out"),
        gene_directions={"LOC1001": "up", "LOC1002": "down"},
        plot=True,
    )
    assert not res.empty
    top = res.df.iloc[0]
    assert top["Pathway_ID"] == "hsa04115"
    assert top["Description"] == "p53 signaling pathway"
    # Entrez IDs were mapped back to user Gene IDs and GFF symbols!
    assert set(top["Genes"].split(",")) == {"LOC1001", "LOC1002"}
    assert set(top["Gene_Name"].split(",")) == {"TP53", "BRCA1"}
    assert top["KEGG_URL"].startswith("https://www.kegg.jp/kegg-bin/show_pathway?hsa04115/")
    assert "%23d95f02" in top["KEGG_URL"] and "%231f78b4" in top["KEGG_URL"]

    html_table = ReportGenerator._dataframe_to_html(res.df)
    assert "Open KEGG Map" in html_table


def test_gene_annotator_versioned_ids_no_row_duplication():
    """GeneAnnotator matches versioned Ensembl IDs without duplicating rows."""
    svc = GeneDescriptionService(species="athaliana", use_cache=False)
    svc._gene_descriptions = pd.DataFrame(
        {
            "Gene": ["AT1G01010", "AT1G01020"],
            "Name": ["NAC001", "ARV1"],
            "Description": ["NAC domain protein", "ARV1 family protein"],
        }
    )
    annotator = GeneAnnotator(svc)
    df = pd.DataFrame({"Gene": ["AT1G01010.1", "gene:AT1G01020", "UNKNOWN_GENE"], "logFC": [2.1, -1.5, 0.8]})
    out = annotator.add_descriptions_to_dataframe(df)
    assert len(out) == 3
    assert out["Name"].tolist() == ["NAC001", "ARV1", ""]


def test_standalone_annotation_cli_subcommand_with_gmt_and_background(tmp_path, monkeypatch):
    """End-to-end test of 'pyseqrna annotation' subcommand using offline GMT + background universe."""
    from pyseqrna.cli.argument_manager import ArgumentManager
    from pyseqrna.cli.commands.annotation import run_annotation_subcommand
    from pyseqrna.utils.log_manager import LogManager

    gmt_file = tmp_path / "custom.gmt"
    gmt_file.write_text(
        "map00100\tPhotosynthesis\t" + "\t".join([f"AT1G{i:04d}0" for i in range(1, 11)]) + "\n"
        "map00200\tRibosome\t" + "\t".join([f"AT2G{i:04d}0" for i in range(1, 41)]) + "\n",
        encoding="utf-8",
    )
    bg_file = tmp_path / "expressed.txt"
    bg_file.write_text(
        "\n".join([f"AT1G{i:04d}0" for i in range(1, 11)] + [f"AT2G{i:04d}0" for i in range(1, 41)]) + "\n",
        encoding="utf-8",
    )
    deg_file = tmp_path / "M1-A1.txt"
    deg_file.write_text("\n".join([f"AT1G{i:04d}0.1" for i in range(1, 7)]) + "\n", encoding="utf-8")

    out_dir = tmp_path / "cli_annot_out"
    monkeypatch.setattr(
        "sys.argv",
        [
            "pyseqrna",
            "annotation",
            "--gmt-file",
            str(gmt_file),
            "--background-file",
            str(bg_file),
            "--gene-files",
            str(deg_file),
            "--kegg",
            "--outdir",
            str(out_dir),
        ],
    )
    args = ArgumentManager().parse_annotation_args()
    log_mgr = LogManager(print_end_banner=False)
    try:
        rc = run_annotation_subcommand(args, log_mgr)
    finally:
        log_mgr.close_logger()

    assert rc == 0
    kegg_csv = out_dir / "6.Functional_Annotation" / "KEGG_Pathway" / "M1-A1_KEGG.csv"
    assert kegg_csv.exists()
    res_df = pd.read_csv(kegg_csv)
    assert res_df.iloc[0]["Pathway_ID"] == "map00100"
    assert res_df.iloc[0]["Counts"] == 6


def _write_sample_ensembl_xref_and_gff(tmp_path):
    """Create realistic Ensembl FTP xref.tsv.gz, GFF3 (with #! headers), and mini OBO fixtures."""
    import gzip

    gff_path = tmp_path / "genes.gff3"
    gff_lines = [
        "##gff-version 3",
        "#!genome-version TAIR10",
        "#!genome-build-accession GCA_000001735.1",
        "#!genebuild-last-updated 2010-09",
    ]
    # 6 stress/jasmonate protein_coding genes (long exons: 3000 bp) + 2 lncRNA + 1 miRNA + 25 short background genes
    for i in range(1, 7):
        gid = f"AT1G010{i}0"
        gff_lines.extend(
            [
                f"1\taraport11\tgene\t{i * 5000}\t{i * 5000 + 3999}\t.\t+\t.\tID=gene:{gid};Name=JAZ{i};biotype=protein_coding;description=Jasmonate ZIM-domain {i} [Source:NCBI gene%3BAcc:{839500 + i}];gene_id={gid}",
                f"1\taraport11\tmRNA\t{i * 5000}\t{i * 5000 + 3999}\t.\t+\t.\tID=transcript:{gid}.1;Parent=gene:{gid};biotype=protein_coding;tag=Ensembl_canonical;transcript_id={gid}.1",
                f"1\taraport11\tmRNA\t{i * 5000}\t{i * 5000 + 2500}\t.\t+\t.\tID=transcript:{gid}.2;Parent=gene:{gid};biotype=protein_coding;transcript_id={gid}.2",
                f"1\taraport11\texon\t{i * 5000}\t{i * 5000 + 1499}\t.\t+\t.\tParent=transcript:{gid}.1;exon_id={gid}.e1",
                f"1\taraport11\texon\t{i * 5000 + 2000}\t{i * 5000 + 3499}\t.\t+\t.\tParent=transcript:{gid}.1;exon_id={gid}.e2",
            ]
        )
    gff_lines.extend(
        [
            "1\taraport11\tncRNA_gene\t50000\t50499\t.\t-\t.\tID=gene:AT1G03987;Name=LNC1;biotype=lncRNA;description=Long non-coding RNA 1;gene_id=AT1G03987",
            "1\taraport11\tlnc_RNA\t50000\t50499\t.\t-\t.\tID=transcript:AT1G03987.1;Parent=gene:AT1G03987;biotype=lncRNA;tag=Ensembl_canonical",
            "1\taraport11\tncRNA_gene\t52000\t52199\t.\t+\t.\tID=gene:AT1G01046;Name=MIR838;biotype=miRNA;description=microRNA ath-MIR838;gene_id=AT1G01046",
            "1\taraport11\tmiRNA\t52000\t52199\t.\t+\t.\tID=transcript:AT1G01046.1;Parent=gene:AT1G01046;biotype=miRNA;tag=Ensembl_canonical",
        ]
    )
    for j in range(1, 26):
        bg_id = f"AT2G{j:04d}0"
        gff_lines.extend(
            [
                f"2\taraport11\tgene\t{j * 2000}\t{j * 2000 + 599}\t.\t+\t.\tID=gene:{bg_id};Name=HK{j};biotype=protein_coding;description=Housekeeping {j};gene_id={bg_id}",
                f"2\taraport11\tmRNA\t{j * 2000}\t{j * 2000 + 599}\t.\t+\t.\tID=transcript:{bg_id}.1;Parent=gene:{bg_id};biotype=protein_coding",
                f"2\taraport11\texon\t{j * 2000}\t{j * 2000 + 599}\t.\t+\t.\tParent=transcript:{bg_id}.1",
            ]
        )
    gff_path.write_text("\n".join(gff_lines) + "\n", encoding="utf-8")

    xref_path = tmp_path / "xref.tsv.gz"
    header = [
        "gene_stable_id",
        "transcript_stable_id",
        "protein_stable_id",
        "xref_id",
        "xref_label",
        "description",
        "db_name",
        "info_type",
        "source",
        "ensembl_identity",
        "xref_identity",
    ]
    rows = ["\t".join(header)]
    for i in range(1, 7):
        gid = f"AT1G010{i}0"
        ent = str(839500 + i)
        rows.extend(
            [
                f"{gid}\t{gid}.1\t{gid}.1\t{ent}\tJAZ{i}\tJasmonate ZIM-domain protein {i}\tNCBI gene (formerly Entrezgene)\tDEPENDENT\tRefSeq mRNA:NM_{i}\t\t",
                f"{gid}\t{gid}.1\t{gid}.1\tANAC00{i}\tANAC00{i}\t\tTAIR Gene Name\tDIRECT\t\t\t",
                f"{gid}\t{gid}.1\t{gid}.1\tQ0WV9{i}\tQ0WV9{i}.1\tJasmonate regulator {i}\tUniProtKB/Swiss-Prot\tSEQUENCE_MATCH\t\t\t",
                f"{gid}\t{gid}.1\t{gid}.1\t2LRS\t2LRS\t\tPDB\tDEPENDENT\tUniProtKB/Swiss-Prot:Q0WV9{i}\t\t",
                # Experimental IDA GO term + IEA-only GO term with embedded InterPro IPR003441
                f"{gid}\t{gid}.1\t{gid}.1\tGO:0009753\tGO:0009753\tresponse to jasmonic acid\tGO\tDIRECT\tUniProtKB/Swiss-Prot:Q0WV9{i}:IDA\t\t",
                f"{gid}\t{gid}.1\t{gid}.1\tGO:0003700\tGO:0003700\tDNA-binding transcription factor activity\tGO\tDEPENDENT\tInterPro:IPR003441:IEA\t\t",
                # Plant Reactome pathway + Plant Structure Ontology
                f"{gid}\t{gid}.1\t{gid}.1\tR-ATH-6787011\tJasmonic acid signaling\t\tPlant Reactome Pathway ID\tDIRECT\t\t\t",
                f"{gid}\t{gid}.1\t{gid}.1\tPO:0000293\tPO:0000293\tguard cell\tPlant Structure Ontology\tDEPENDENT\tTAIR:{gid}\t\t",
            ]
        )
    # ncRNA cross-refs
    rows.append("AT1G01046\tAT1G01046.1\t\tMI0005394\tath-MIR838\tath-MIR838\tmiRBase\tMISC\t\t\t")
    rows.append("AT1G03987\tAT1G03987.1\t\tURS000005EC5E\tURS000005EC5E\t\tRNAcentral\tCHECKSUM\t\t\t")

    # Background genes across GO, Reactome, InterPro, and PO so N >= 30
    for j in range(1, 26):
        bg_id = f"AT2G{j:04d}0"
        ent_bg = str(900000 + j)
        rows.extend(
            [
                f"{bg_id}\t{bg_id}.1\t{bg_id}.1\t{ent_bg}\tHK{j}\tHousekeeping gene {j}\tNCBI gene (formerly Entrezgene)\tDIRECT\t\t\t",
                f"{bg_id}\t{bg_id}.1\t{bg_id}.1\tGO:0005737\tGO:0005737\tcytoplasm\tGO\tDIRECT\tUniProtKB:P{j:05d}:IDA\t\t",
                f"{bg_id}\t{bg_id}.1\t{bg_id}.1\tR-ATH-1000001\tBasal metabolism\t\tPlant Reactome Pathway ID\tDIRECT\t\t\t",
                f"{bg_id}\t{bg_id}.1\t{bg_id}.1\tIPR999999\tHousekeeping domain\tHousekeeping domain\tInterPro\tDIRECT\t\t\t",
                f"{bg_id}\t{bg_id}.1\t{bg_id}.1\tPO:0009005\tPO:0009005\troot\tPlant Structure Ontology\tDIRECT\t\t\t",
            ]
        )

    with gzip.open(xref_path, "wt", encoding="utf-8") as gz:
        gz.write("\n".join(rows) + "\n")

    obo_path = tmp_path / "go-mini.obo"
    obo_path.write_text(
        "format-version: 1.2\n\n"
        "[Term]\nid: GO:0009753\nname: response to jasmonic acid\nnamespace: biological_process\n\n"
        "[Term]\nid: GO:0003700\nname: DNA-binding transcription factor activity\nnamespace: molecular_function\n\n"
        "[Term]\nid: GO:0005737\nname: cytoplasm\nnamespace: cellular_component\n",
        encoding="utf-8",
    )
    return xref_path, gff_path, obo_path


def test_ensembl_ftp_resolver_catalog_gff_header_and_interactive_prompt(tmp_path):
    """
    Verify EnsemblFTPResolver:
      1. Resolves canonical defaults instantly from bundled ensembl_organisms_catalog.json
      2. Auto-matches assembly + version from #! headers in user's GFF3
      3. Filters by explicit --ensembl-assembly / --ensembl-version
      4. Supports interactive --ensembl-version ask selection
    """
    from pyseqrna.modules.annotation.ensembl_ftp import EnsemblFTPResolver

    resolver = EnsemblFTPResolver(cache_dir=str(tmp_path / "cache"), use_cache=False)

    ath_def = resolver.resolve_release(species="athaliana")
    assert ath_def.assembly_name == "TAIR10"
    assert ath_def.assembly_accession == "GCA_000001735.1"
    assert ath_def.version == "2010_09"
    assert ath_def.xref_url.endswith("GCA/000/001/735/1/community_araport11/2010_09/geneset/xref.tsv.gz")

    hs_def = resolver.resolve_release(species="hsapiens")
    assert hs_def.assembly_name == "GRCh38.p14"
    assert hs_def.assembly_accession == "GCA_000001405.29"

    # Explicit historical version on Rice IRGSP-1.0
    osa_2019 = resolver.resolve_release(species="osativa", ensembl_version="2019_06")
    assert osa_2019.assembly_name == "IRGSP-1.0"
    assert osa_2019.version == "2019_06"
    assert osa_2019.selection_reason == "explicit_version"

    # Auto-detect from GFF3 #! headers
    _, gff_path, _ = _write_sample_ensembl_xref_and_gff(tmp_path)
    from_gff = resolver.resolve_release(species="athaliana", gff_path=str(gff_path))
    assert from_gff.selection_reason == "gff_header_match"
    assert from_gff.assembly_accession == "GCA_000001735.1"

    # Interactive 'ask' selection picking option #2
    asked = resolver.resolve_release(
        species="athaliana",
        ensembl_version="ask",
        interactive=True,
        input_fn=lambda _prompt: "2",
    )
    assert asked.selection_reason == "interactive_prompt"
    assert asked.assembly_accession != "GCA_000001735.1"


def test_ensembl_xref_gff_master_annotation_biotype_summary_and_deg_filter(tmp_path):
    """
    Verify GFF3 + xref.tsv.gz master gene annotation, exon-length union calculation,
    DEGFilter preservation of rich metadata columns, and DEG Biotype Summary + Plot.
    """
    from pyseqrna.modules.annotation import (
        create_gene_annotator,
        parse_gff_gene_features,
        summarize_deg_biotypes,
    )
    from pyseqrna.modules.diffexp.deg_filter import DEGFilter

    xref_path, gff_path, _ = _write_sample_ensembl_xref_and_gff(tmp_path)
    gff_df = parse_gff_gene_features(gff_path)
    by_gene = gff_df.set_index("Gene")

    # Two non-overlapping 1500 bp exons = 3000 bp merged exon length; 2 mRNA isoforms
    assert by_gene.loc["AT1G01010", "Exon_Length_bp"] == 3000
    assert by_gene.loc["AT1G01010", "Isoform_Count"] == 2
    assert by_gene.loc["AT1G01010", "Biotype"] == "protein_coding"
    assert by_gene.loc["AT1G03987", "Biotype"] == "lncRNA"
    assert by_gene.loc["AT1G01046", "Biotype"] == "miRNA"

    annotator = create_gene_annotator(
        species="athaliana",
        xref_file=str(xref_path),
        gff_file=str(gff_path),
        use_cache=False,
    )
    de_df = pd.DataFrame(
        {
            "Gene": ["AT1G01010", "AT1G03987", "AT1G01046", "AT2G00010"],
            "logFC(T-C)": [3.2, 2.4, -2.1, 0.1],
            "FDR(T-C)": [0.001, 0.002, 0.004, 0.90],
        }
    )
    rich_de = annotator.add_descriptions_to_dataframe(de_df, include_rich_metadata=True)
    for expected_col in (
        "Name",
        "Description",
        "Biotype",
        "Locus",
        "Exon_Length_bp",
        "Isoform_Count",
        "Entrez_ID",
        "UniProt_SwissProt",
    ):
        assert expected_col in rich_de.columns

    deg_filter = DEGFilter(fdr_threshold=0.05, fold_threshold=2.0, extra_columns=True)
    filtered = deg_filter.filter_degs(rich_de, ["T-C"], create_plot=False)
    filt_tc = filtered["filtered"]["T-C"]
    assert len(filt_tc) == 3
    assert set(filt_tc["Biotype"]) == {"protein_coding", "lncRNA", "miRNA"}

    master_files = annotator.export_gene_master_table(tmp_path / "de_out", genes=de_df["Gene"].tolist())
    assert any(f.endswith("Gene_Master_Annotation.tsv") for f in master_files)
    master_tsv = pd.read_csv(tmp_path / "de_out" / "Gene_Master_Annotation.tsv", sep="\t")
    assert "PDB_IDs" in master_tsv.columns and "miRBase_ID" in master_tsv.columns and "RNAcentral_ID" in master_tsv.columns

    bt_files = summarize_deg_biotypes(filtered, gff_df, tmp_path / "de_out")
    assert (tmp_path / "de_out" / "DEG_Biotype_Summary.tsv").exists()
    assert (tmp_path / "de_out" / "DEG_Biotype_Distribution.png").exists()
    assert len(bt_files) >= 3


def test_ensembl_xref_go_evidence_kegg_crosswalk_and_new_enrichers(tmp_path, monkeypatch):
    """
    End-to-end test of Ensembl FTP xref-powered:
      1. GeneOntology ORA + GO evidence filtering ('all' vs 'experimental') + GFF exon-length Wallenius
      2. Pathway KEGG REST + Ensembl xref Entrez crosswalk (mapping numeric KEGG IDs -> Ensembl IDs)
      3. Reactome, InterPro domain, and Plant Structure Ontology (PO:) enrichment + CLI subcommand
    """
    from pyseqrna.cli.argument_manager import ArgumentManager
    from pyseqrna.cli.commands.annotation import run_annotation_subcommand
    from pyseqrna.modules.annotation import create_xref_enricher
    from pyseqrna.utils.log_manager import LogManager

    xref_path, gff_path, obo_path = _write_sample_ensembl_xref_and_gff(tmp_path)
    deg_genes = [f"AT1G010{i}0" for i in range(1, 6)]
    deg_file = tmp_path / "Stress-Ctrl.txt"
    deg_file.write_text("\n".join(deg_genes) + "\n", encoding="utf-8")

    # 1. GO with all evidence vs experimental-only evidence + automatic GFF Wallenius
    go_all = GeneOntology(
        species="athaliana",
        xref_file=str(xref_path),
        gff=str(gff_path),
        obo_file=str(obo_path),
        go_evidence="all",
        use_cache=False,
    )
    res_all = go_all.enrichGO(file=deg_genes, outdir=str(tmp_path / "go_all"), plot=False, test_method="wallenius")
    assert {"GO:0009753", "GO:0003700"}.issubset(set(res_all.df["GO ID"]))

    go_exp = GeneOntology(
        species="athaliana",
        xref_file=str(xref_path),
        gff=str(gff_path),
        obo_file=str(obo_path),
        go_evidence="experimental",
        use_cache=False,
    )
    res_exp = go_exp.enrichGO(file=deg_genes, outdir=str(tmp_path / "go_exp"), plot=False)
    # GO:0003700 only had IEA evidence, so experimental filter drops it while retaining IDA-supported GO:0009753!
    assert "GO:0009753" in set(res_exp.df["GO ID"])
    assert "GO:0003700" not in set(res_exp.df["GO ID"])

    # 2. KEGG REST + Ensembl xref Entrez crosswalk (KEGG returns numeric Entrez IDs 839501..839506 -> mapped to AT1G010x0!)
    def fake_kegg_q_text(op, arg1, arg2=None):
        """Verify or execute fake kegg q text."""
        if op == "list":
            return "path:ath00592\talpha-Linolenic acid metabolism - Arabidopsis thaliana\npath:ath01100\tMetabolic pathways - Arabidopsis thaliana\n"
        if op == "link":
            links = [f"path:ath00592\tath:{839500 + i}" for i in range(1, 7)]
            links += [f"path:ath01100\tath:{900000 + j}" for j in range(1, 26)]
            return "\n".join(links) + "\n"
        if op == "conv":
            return ""
        raise AssertionError(f"Unexpected op: {op}")

    with patch.object(Pathway, "_q_text", side_effect=fake_kegg_q_text):
        pw = Pathway(species="athaliana", keyType="ensembl", xref_file=str(xref_path), use_cache=False)
    kegg_res = pw.enrichKEGG(file=deg_genes, outdir=str(tmp_path / "kegg_xref"), plot=False)
    assert not kegg_res.empty
    assert kegg_res.df.iloc[0]["Pathway_ID"] == "ath00592"
    assert "AT1G01010" in kegg_res.df.iloc[0]["Genes"]
    assert "JAZ1" in kegg_res.df.iloc[0]["Gene_Name"]

    # 3. Direct Reactome, InterPro, and Plant Structure Ontology (PO:) enrichers + HTML links
    for cat, expected_id, url_col, link_label in (
        ("reactome", "R-ATH-6787011", "Reactome_URL", "Open Reactome"),
        ("interpro", "IPR003441", "InterPro_URL", "Open InterPro"),
        ("anatomy", "PO:0000293", "Ontology_URL", "Open Ontology"),
    ):
        enr = create_xref_enricher(
            category=cat,
            species="athaliana",
            xref_file=str(xref_path),
            use_cache=False,
            resolve_interpro_names=False,
        )
        r = enr.enrich(file=deg_genes, outdir=str(tmp_path / f"out_{cat}"), plot=True)
        assert not r.empty
        assert r.df.iloc[0][enr.id_col] == expected_id
        assert r.df.iloc[0][url_col].startswith("https://")
        assert link_label in ReportGenerator._dataframe_to_html(r.df)

    # 4. Standalone CLI subcommand running --go --reactome --interpro --anatomy from --xref-file
    cli_out = tmp_path / "cli_xref_all"
    monkeypatch.setattr(
        "sys.argv",
        [
            "pyseqrna",
            "annotation",
            "--species",
            "athaliana",
            "--xref-file",
            str(xref_path),
            "--gff",
            str(gff_path),
            "--go-obo-file",
            str(obo_path),
            "--gene-files",
            str(deg_file),
            "--go",
            "--reactome",
            "--interpro",
            "--anatomy",
            "--outdir",
            str(cli_out),
        ],
    )
    args = ArgumentManager().parse_annotation_args()
    log_mgr = LogManager(print_end_banner=False)
    try:
        rc = run_annotation_subcommand(args, log_mgr)
    finally:
        log_mgr.close_logger()
    assert rc == 0
    assert (cli_out / "6.Functional_Annotation" / "Gene_Ontology" / "Stress-Ctrl" / "Stress-Ctrl_GO_all.csv").exists()
    assert (cli_out / "6.Functional_Annotation" / "Reactome_Pathway" / "Stress-Ctrl_Reactome.csv").exists()
    assert (cli_out / "6.Functional_Annotation" / "InterPro_Domains" / "Stress-Ctrl_Interpro.csv").exists()
    assert (cli_out / "6.Functional_Annotation" / "Anatomy_Ontology" / "Stress-Ctrl_Anatomy.csv").exists()


__author__ = "Naveen Duhan"
