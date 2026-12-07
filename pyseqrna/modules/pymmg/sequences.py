#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
``PyMMG`` Reference Genome Slicer, Paralog Classification, and FASTA/BED Export.

Extracts spliced 5'->3' member transcripts, canonical representatives, and shared
multi-mapping alignment footprints (FASTA + BED), computes pairwise sequence identity,
and subsets FASTA files to differentially expressed MMGs.

:Created: February 16, 2026
:Updated: November 26, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
import difflib
import gzip
import multiprocessing
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple, Union

import pandas as pd

from .bam_counter import collect_bam_footprints_worker
from .collapsing import normalize_group_key

pysam: Any = None
try:
    import pysam as _pysam  # type: ignore[import-not-found]

    pysam = _pysam
    HAS_PYSAM = True
except ImportError:
    HAS_PYSAM = False

_REVCOMP_TABLE = str.maketrans("ACGTUacgtuNn", "TGCAAtgcaaNn")


def reverse_complement(seq: str) -> str:
    """Return the reverse-complement of a DNA/RNA nucleotide sequence."""
    return seq.translate(_REVCOMP_TABLE)[::-1]


def wrap_fasta_sequence(seq: str, width: int = 80) -> str:
    """Wrap a nucleotide sequence into fixed-width FASTA lines."""
    if not seq:
        return ""
    step = max(1, int(width))
    return "\n".join(seq[i : i + step] for i in range(0, len(seq), step))


def estimate_pairwise_identity_pct(sequences: List[str]) -> Optional[float]:
    """Compute mean pairwise nucleotide sequence identity (%) across up to 8 MMG member sequences."""
    clean_seqs = [s.upper() for s in sequences if s]
    if len(clean_seqs) < 2:
        return None

    sampled = clean_seqs[:8]
    scores: List[float] = []
    k = 15
    for idx_a in range(len(sampled)):
        seq_a = sampled[idx_a]
        for idx_b in range(idx_a + 1, len(sampled)):
            seq_b = sampled[idx_b]
            if max(len(seq_a), len(seq_b)) <= 6000:
                matcher = difflib.SequenceMatcher(None, seq_a, seq_b, autojunk=False)
                scores.append(matcher.ratio() * 100.0)
            else:
                kmers_a = {seq_a[i : i + k] for i in range(0, max(1, len(seq_a) - k + 1), 2)}
                kmers_b = {seq_b[i : i + k] for i in range(0, max(1, len(seq_b) - k + 1), 2)}
                union_len = len(kmers_a | kmers_b)
                if union_len > 0:
                    jaccard = len(kmers_a & kmers_b) / float(union_len)
                    scores.append(
                        min(100.0, (2.0 * jaccard / (1.0 + jaccard)) ** (1.0 / k) * 100.0 if jaccard > 0 else 0.0)
                    )
    return round(float(sum(scores) / len(scores)), 2) if scores else None


class GenomeSequenceAccessor:
    """Reference FASTA sequence slicer supporting ``pysam.FastaFile`` and pure-Python fallback."""

    def __init__(self, fasta_path: Union[str, Path]) -> None:
        """Open ``fasta_path`` via ``pysam.FastaFile`` or stream into memory when ``.gz``/unindexed."""
        self.fasta_path = Path(fasta_path)
        self._pysam_fasta: Any = None
        self._memory_seqs: Dict[str, str] = {}
        self._contig_alias: Dict[str, str] = {}

        if HAS_PYSAM and not str(self.fasta_path).endswith(".gz"):
            try:
                fasta_handle: Any = pysam.FastaFile(str(self.fasta_path))
                self._pysam_fasta = fasta_handle
                for ref in fasta_handle.references:
                    self._register_contig(ref)
                return
            except Exception:
                self._pysam_fasta = None

        self._load_fasta_into_memory()

    def _register_contig(self, contig: str) -> None:
        """Register exact and ``chr``-prefix aliases for ``contig``."""
        self._contig_alias[contig] = contig
        if contig.startswith("chr"):
            self._contig_alias.setdefault(contig[3:], contig)
            if contig == "chrM":
                self._contig_alias.setdefault("MT", contig)
        else:
            self._contig_alias.setdefault(f"chr{contig}", contig)
            if contig == "MT":
                self._contig_alias.setdefault("chrM", contig)

    def _load_fasta_into_memory(self) -> None:
        """Load uncompressed or ``.gz`` FASTA contigs into memory."""
        open_fn = gzip.open if str(self.fasta_path).endswith(".gz") else open
        current_name: Optional[str] = None
        chunks: List[str] = []
        with open_fn(self.fasta_path, "rt", encoding="utf-8", errors="replace") as handle:
            for raw_line in handle:
                line = raw_line.strip()
                if not line:
                    continue
                if line.startswith(">"):
                    if current_name is not None:
                        self._memory_seqs[current_name] = "".join(chunks)
                        self._register_contig(current_name)
                    current_name = line[1:].split()[0]
                    chunks = []
                else:
                    chunks.append(line)
            if current_name is not None:
                self._memory_seqs[current_name] = "".join(chunks)
                self._register_contig(current_name)

    def fetch(self, chrom: str, start0: int, end0: int) -> str:
        """Fetch a 0-based half-open ``[start0, end0)`` slice from ``chrom``."""
        resolved = self._contig_alias.get(chrom)
        if resolved is None or end0 <= start0:
            return ""
        s0 = max(0, int(start0))
        e0 = max(s0, int(end0))
        if self._pysam_fasta is not None:
            try:
                return self._pysam_fasta.fetch(resolved, s0, e0).upper()
            except Exception:
                return ""
        seq = self._memory_seqs.get(resolved, "")
        return seq[s0:e0].upper() if seq else ""

    def fetch_spliced(self, intervals: List[Tuple[str, int, int, str]]) -> str:
        """Extract and splice 0-based half-open intervals in 5'->3' transcription orientation."""
        if not intervals:
            return ""
        ordered = sorted(intervals, key=lambda iv: iv[1])
        strand = ordered[0][3]
        raw_seq = "".join(self.fetch(chrom, s0, e0) for chrom, s0, e0, _st in ordered)
        if not raw_seq:
            return ""
        return reverse_complement(raw_seq) if strand == "-" else raw_seq

    def close(self) -> None:
        """Close any open ``pysam.FastaFile`` handle."""
        if self._pysam_fasta is not None:
            try:
                self._pysam_fasta.close()
            except Exception:
                pass
            self._pysam_fasta = None


def classify_mmg_locus_structure(
    genes: Tuple[str, ...],
    gene_loci: Dict[str, Tuple[str, int, int, str]],
    tandem_window_bp: int = 100_000,
) -> Tuple[str, str]:
    """Classify an MMG into ``cis_overlap``, ``tandem_paralog``, or ``trans_paralog``."""
    loci = [gene_loci[g] for g in genes if g in gene_loci]
    if len(loci) < 2:
        chroms = sorted({loc[0] for loc in loci})
        return "unclassified", ",".join(chroms)

    chroms = sorted({loc[0] for loc in loci})
    if len(chroms) > 1:
        return "trans_paralog", ",".join(chroms)

    ordered = sorted(loci, key=lambda loc: (loc[1], loc[2]))
    has_overlap = False
    max_gap = 0
    prev_end = ordered[0][2]
    for _c, s0, e0, _st in ordered[1:]:
        if s0 < prev_end:
            has_overlap = True
        else:
            max_gap = max(max_gap, s0 - prev_end)
        prev_end = max(prev_end, e0)

    if has_overlap:
        return "cis_overlap", chroms[0]
    if max_gap <= tandem_window_bp:
        return "tandem_paralog", chroms[0]
    return "trans_paralog", chroms[0]


def collect_shared_footprints(
    target_genes: Set[str],
    gene_loci: Dict[str, Tuple[str, int, int, str]],
    bam_files: Dict[str, str],
    include_ambiguous_unique: bool = True,
    max_workers: int = 1,
) -> Dict[str, List[Tuple[int, int]]]:
    """Collect unioned multi-mapping read alignment footprints across indexed BAMs for ``target_genes``."""
    target_loci = {gid: gene_loci[gid] for gid in target_genes if gid in gene_loci}
    if not target_loci or not HAS_PYSAM or not bam_files:
        return {}

    indexed_bams = [
        b
        for b in bam_files.values()
        if Path(b).exists() and (Path(f"{b}.bai").exists() or Path(b).with_suffix(".bai").exists())
    ]
    if not indexed_bams:
        return {}

    raw_by_gene: Dict[str, List[Tuple[int, int]]] = defaultdict(list)
    workers = max(1, min(len(indexed_bams), max_workers))
    if workers > 1 and len(indexed_bams) > 1:
        try:
            mp_ctx = multiprocessing.get_context("spawn")
            with ProcessPoolExecutor(max_workers=workers, mp_context=mp_ctx) as executor:
                futures = [
                    executor.submit(collect_bam_footprints_worker, bam_path, target_loci, include_ambiguous_unique)
                    for bam_path in indexed_bams
                ]
                for fut in as_completed(futures):
                    for gid, ivs in fut.result().items():
                        raw_by_gene[gid].extend(ivs)
        except (PermissionError, OSError):
            for bam_path in indexed_bams:
                for gid, ivs in collect_bam_footprints_worker(
                    bam_path, target_loci, include_ambiguous_unique
                ).items():
                    raw_by_gene[gid].extend(ivs)
    else:
        for bam_path in indexed_bams:
            for gid, ivs in collect_bam_footprints_worker(
                bam_path, target_loci, include_ambiguous_unique
            ).items():
                raw_by_gene[gid].extend(ivs)

    merged_footprints: Dict[str, List[Tuple[int, int]]] = {}
    for gid, ivs in raw_by_gene.items():
        if not ivs:
            continue
        ivs.sort()
        merged: List[List[int]] = [[ivs[0][0], ivs[0][1]]]
        for s0, e0 in ivs[1:]:
            if s0 <= merged[-1][1]:
                merged[-1][1] = max(merged[-1][1], e0)
            else:
                merged.append([s0, e0])
        merged_footprints[gid] = [(m[0], m[1]) for m in merged]
    return merged_footprints


def export_mmg_sequences_and_metadata(
    results_df: pd.DataFrame,
    out_dir: Path,
    gene_loci: Dict[str, Tuple[str, int, int, str]],
    gene_exons: Dict[str, List[Tuple[str, int, int, str]]],
    bam_files: Dict[str, str],
    reference_genome: Optional[str] = None,
    export_fasta: bool = True,
    include_ambiguous_unique: bool = True,
    max_workers: int = 1,
    group_delimiter: str = ";",
    dryrun: bool = False,
    logger: Optional[Any] = None,
) -> Tuple[pd.DataFrame, Dict[str, str], List[str]]:
    """
    Compute MMG structural/sequence metadata and export FASTA/BED deliverables.

    Returns ``(metadata_df, sequence_files_dict, created_file_paths)``.
    """
    if results_df.empty or dryrun:
        return pd.DataFrame(), {}, []

    created_files: List[str] = []
    sequence_files: Dict[str, str] = {}
    sample_cols = [c for c in results_df.columns if c not in ("MMG", "Gene")]

    genome_accessor: Optional[GenomeSequenceAccessor] = None
    if export_fasta and reference_genome and Path(reference_genome).is_file():
        try:
            genome_accessor = GenomeSequenceAccessor(reference_genome)
        except Exception as exc:
            if logger is not None:
                logger.warning("Could not open reference genome %s for MMG FASTA export: %s", reference_genome, exc)
            genome_accessor = None

    all_member_genes: Set[str] = set()
    parsed_groups: List[Tuple[str, str, Tuple[str, ...], int, int]] = []
    for _, row in results_df.iterrows():
        mmg_id = str(row["MMG"])
        gene_str = str(row["Gene"])
        members = normalize_group_key(gene_str, delimiter=group_delimiter)
        all_member_genes.update(members)
        total_cnt = int(row[sample_cols].sum()) if sample_cols else 0
        detected_n = int((row[sample_cols] > 0).sum()) if sample_cols else 0
        parsed_groups.append((mmg_id, gene_str, members, total_cnt, detected_n))

    footprints_by_gene = (
        collect_shared_footprints(
            target_genes=all_member_genes,
            gene_loci=gene_loci,
            bam_files=bam_files,
            include_ambiguous_unique=include_ambiguous_unique,
            max_workers=max_workers,
        )
        if genome_accessor is not None
        else {}
    )

    seq_dir = out_dir / "sequences"
    member_fa_lines: List[str] = []
    rep_fa_lines: List[str] = []
    foot_fa_lines: List[str] = []
    foot_bed_lines: List[str] = []
    meta_rows: List[Dict[str, Any]] = []

    try:
        for mmg_id, gene_str, members, total_cnt, detected_n in parsed_groups:
            group_class, chrom_summary = classify_mmg_locus_structure(members, gene_loci)
            member_seqs: Dict[str, str] = {}
            member_locus_labels: Dict[str, str] = {}

            if genome_accessor is not None:
                for gid in members:
                    exons = gene_exons.get(gid)
                    if not exons and gid in gene_loci:
                        c, s0, e0, st = gene_loci[gid]
                        exons = [(c, s0, e0, st)]
                    if exons:
                        seq = genome_accessor.fetch_spliced(exons)
                        if seq:
                            member_seqs[gid] = seq
                    if gid in gene_loci:
                        c, s0, e0, st = gene_loci[gid]
                        member_locus_labels[gid] = f"{c}:{s0 + 1}-{e0}({st})"
                    else:
                        member_locus_labels[gid] = "unknown"

            identity_pct = estimate_pairwise_identity_pct(list(member_seqs.values())) if member_seqs else None
            if member_seqs:
                rep_gene = max(members, key=lambda g: (len(member_seqs.get(g, "")), g))
                rep_seq = member_seqs.get(rep_gene, "")
            else:
                rep_gene = members[0] if members else ""
                rep_seq = ""

            footprint_bp = 0
            for gid in members:
                if gid in member_seqs:
                    seq = member_seqs[gid]
                    loc_str = member_locus_labels.get(gid, "unknown")
                    member_fa_lines.append(
                        f">{mmg_id}|{gid}|locus={loc_str}|length={len(seq)}bp|"
                        f"group_size={len(members)}|class={group_class}|total_reads={total_cnt}\n"
                        f"{wrap_fasta_sequence(seq)}"
                    )

                if genome_accessor is not None and gid in gene_loci:
                    chrom, g_s0, g_e0, strand = gene_loci[gid]
                    blocks = footprints_by_gene.get(gid)
                    if not blocks:
                        exons = gene_exons.get(gid)
                        blocks = [(iv[1], iv[2]) for iv in exons] if exons else [(g_s0, g_e0)]
                    gene_fp_ivs: List[Tuple[str, int, int, str]] = []
                    for b_s0, b_e0 in blocks:
                        footprint_bp += max(0, b_e0 - b_s0)
                        foot_bed_lines.append(f"{chrom}\t{b_s0}\t{b_e0}\t{mmg_id}|{gid}\t{total_cnt}\t{strand}")
                        gene_fp_ivs.append((chrom, b_s0, b_e0, strand))
                    fp_seq = genome_accessor.fetch_spliced(gene_fp_ivs)
                    if fp_seq:
                        foot_fa_lines.append(
                            f">{mmg_id}|{gid}|footprint_segments={len(gene_fp_ivs)}|length={len(fp_seq)}bp|"
                            f"class={group_class}|total_reads={total_cnt}\n"
                            f"{wrap_fasta_sequence(fp_seq)}"
                        )

            if rep_seq:
                id_tag = f"{identity_pct:.2f}%" if identity_pct is not None else "NA"
                rep_fa_lines.append(
                    f">{mmg_id}|rep={rep_gene}|genes={gene_str}|length={len(rep_seq)}bp|"
                    f"group_size={len(members)}|class={group_class}|identity={id_tag}|total_reads={total_cnt}\n"
                    f"{wrap_fasta_sequence(rep_seq)}"
                )

            meta_rows.append(
                {
                    "MMG": mmg_id,
                    "Gene": gene_str,
                    "Group_Size": len(members),
                    "Group_Class": group_class,
                    "Chromosomes": chrom_summary,
                    "Representative_Gene": rep_gene,
                    "Representative_Length_bp": len(rep_seq) if rep_seq else None,
                    "Mean_Seq_Identity_Pct": identity_pct,
                    "Footprint_Span_bp": footprint_bp if footprint_bp > 0 else None,
                    "Total_Counts": total_cnt,
                    "Samples_Detected": detected_n,
                }
            )
    finally:
        if genome_accessor is not None:
            genome_accessor.close()

    metadata_df = pd.DataFrame(meta_rows)
    meta_tsv = out_dir / "multimapped_groups_metadata.tsv"
    metadata_df.to_csv(meta_tsv, sep="\t", index=False)
    created_files.append(str(meta_tsv))
    if logger is not None:
        logger.info("Saved MMG structural and sequence metadata to: %s", meta_tsv)

    if member_fa_lines or rep_fa_lines:
        seq_dir.mkdir(parents=True, exist_ok=True)
        if member_fa_lines:
            member_fa = seq_dir / "mmg_member_transcripts.fa"
            member_fa.write_text("\n".join(member_fa_lines) + "\n", encoding="utf-8")
            created_files.append(str(member_fa))
            sequence_files["member_transcripts_fasta"] = str(member_fa)
        if rep_fa_lines:
            rep_fa = seq_dir / "mmg_representatives.fa"
            rep_fa.write_text("\n".join(rep_fa_lines) + "\n", encoding="utf-8")
            created_files.append(str(rep_fa))
            sequence_files["representatives_fasta"] = str(rep_fa)
        if foot_bed_lines:
            foot_bed = seq_dir / "mmg_shared_footprints.bed"
            foot_bed.write_text("\n".join(foot_bed_lines) + "\n", encoding="utf-8")
            created_files.append(str(foot_bed))
            sequence_files["shared_footprints_bed"] = str(foot_bed)
        if foot_fa_lines:
            foot_fa = seq_dir / "mmg_shared_footprints.fa"
            foot_fa.write_text("\n".join(foot_fa_lines) + "\n", encoding="utf-8")
            created_files.append(str(foot_fa))
            sequence_files["shared_footprints_fasta"] = str(foot_fa)

    return metadata_df, sequence_files, created_files


def filter_mmg_fasta_by_ids(
    source_fasta: Union[str, Path],
    output_fasta: Union[str, Path],
    mmg_to_comparisons: Dict[str, List[str]],
) -> Optional[Path]:
    """Subset an MMG FASTA file to records belonging to differentially expressed ``MMG_*`` IDs."""
    src = Path(source_fasta)
    if not src.is_file() or not mmg_to_comparisons:
        return None

    kept_chunks: List[str] = []
    keep_current = False
    with open(src, "r", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            if raw_line.startswith(">"):
                header = raw_line[1:].strip()
                mmg_id = header.split("|", 1)[0].strip()
                if mmg_id in mmg_to_comparisons:
                    keep_current = True
                    comps = ",".join(sorted(set(mmg_to_comparisons[mmg_id])))
                    kept_chunks.append(f">{header}|deg_comparisons={comps}\n")
                else:
                    keep_current = False
            elif keep_current:
                kept_chunks.append(raw_line)

    if not kept_chunks:
        return None

    dst = Path(output_fasta)
    dst.parent.mkdir(parents=True, exist_ok=True)
    dst.write_text("".join(kept_chunks), encoding="utf-8")
    return dst


__author__ = "Naveen Duhan"
