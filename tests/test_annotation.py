"""Comprehensive unit and regression tests for Gene Ontology, KEGG Pathway, GSEA, and species resolution."""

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
    assert np.allclose(bh, expected_bh)

    bonf = adjust_pvalues(unsorted_p, method="bonferroni")
    expected_bonf = multipletests(unsorted_p, method="bonferroni")[1]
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
