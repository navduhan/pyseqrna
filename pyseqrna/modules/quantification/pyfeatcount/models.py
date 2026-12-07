#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
Data Models and Constants for ``PyFeatCount``.

Defines ``OverlapMode``, ``GenomicInterval``, ``Transcript``, ``Gene``, ``ReadAlignment``,
and genomic bin / assignment summary constants used across the single-pass feature
quantification subpackage.

:Created: May 20, 2021
:Updated: September 16, 2026
:Author: Naveen Duhan
:Version: 2.0.0
"""

from __future__ import annotations

from dataclasses import dataclass, field
from enum import Enum
from typing import Dict, List, Optional, Tuple

BIN_SIZE: int = 4096

SUMMARY_KEYS: Tuple[str, ...] = (
    "Assigned",
    "Unassigned_NoFeatures",
    "Unassigned_Ambiguity",
    "Unassigned_MultiMapping",
    "Unassigned_LowQual",
    "Unassigned_WrongStrand",
    "Unassigned_Unmapped",
    "Unassigned_Secondary_Supplementary",
)


class OverlapMode(Enum):
    """Overlap set-algebra modes for genomic feature quantification."""

    UNION = "Union"
    INTERSECTION_STRICT = "IntersectionStrict"
    INTERSECTION_NOT_EMPTY = "IntersectionNotEmpty"


@dataclass
class GenomicInterval:
    """Represents a 1-based inclusive genomic interval with chromosome, start, end, and strand."""

    chromosome: str
    start: int
    end: int
    strand: str = "."

    def __post_init__(self) -> None:
        """Validate interval coordinate ordering."""
        if self.start > self.end:
            raise ValueError(f"Start ({self.start}) cannot be greater than end ({self.end})")

    @property
    def length(self) -> int:
        """Return the 1-based inclusive length of this genomic interval."""
        return self.end - self.start + 1

    def overlaps(self, other: "GenomicInterval") -> bool:
        """Check if this interval overlaps with another interval on the same chromosome."""
        if self.chromosome != other.chromosome:
            return False
        return not (self.end < other.start or self.start > other.end)

    def intersection(self, other: "GenomicInterval") -> Optional["GenomicInterval"]:
        """Return the intersection of two intervals, or ``None`` if disjoint."""
        if not self.overlaps(other):
            return None
        return GenomicInterval(
            chromosome=self.chromosome,
            start=max(self.start, other.start),
            end=min(self.end, other.end),
            strand=self.strand,
        )

    def contains(self, other: "GenomicInterval") -> bool:
        """Check if this interval completely contains ``other``."""
        if self.chromosome != other.chromosome:
            return False
        return self.start <= other.start and self.end >= other.end


@dataclass
class Transcript:
    """Represents an annotated transcript containing sorted exonic intervals."""

    transcript_id: str
    gene_id: str = ""
    chromosome: str = ""
    strand: str = "."
    exons: List[GenomicInterval] = field(default_factory=list)

    def add_exon(self, exon: GenomicInterval) -> None:
        """Append an exon and maintain start-coordinate order."""
        self.exons.append(exon)
        self.exons.sort(key=lambda x: x.start)

    @property
    def exonic_regions(self) -> List[GenomicInterval]:
        """Return a shallow copy of this transcript's exons."""
        return self.exons.copy()


@dataclass
class Gene:
    """Represents a gene locus aggregating one or more transcripts."""

    gene_id: str
    gene_name: str = ""
    chromosome: str = ""
    strand: str = "."
    transcripts: Dict[str, Transcript] = field(default_factory=dict)

    def add_transcript(self, transcript: Transcript) -> None:
        """Register a transcript with this gene."""
        self.transcripts[transcript.transcript_id] = transcript
        transcript.gene_id = self.gene_id

    @property
    def exonic_regions(self) -> List[GenomicInterval]:
        """Return merged non-overlapping exonic intervals across all transcripts of this gene."""
        all_exons: List[GenomicInterval] = []
        for transcript in self.transcripts.values():
            all_exons.extend(transcript.exons)
        if not all_exons:
            return []

        all_exons.sort(key=lambda x: (x.chromosome, x.start, x.end))
        merged = [all_exons[0]]
        for current in all_exons[1:]:
            last = merged[-1]
            if current.chromosome == last.chromosome and current.start <= last.end + 1:
                merged[-1] = GenomicInterval(
                    chromosome=last.chromosome,
                    start=last.start,
                    end=max(last.end, current.end),
                    strand=last.strand,
                )
            else:
                merged.append(current)
        return merged


@dataclass
class ReadAlignment:
    """Represents a spliced read alignment as a collection of exonic reference segments."""

    read_id: str
    chromosome: str
    strand: str
    segments: List[GenomicInterval] = field(default_factory=list)
    is_paired: bool = False
    mapping_quality: int = 0

    def add_segment(self, segment: GenomicInterval) -> None:
        """Append an aligned CIGAR block segment in coordinate order."""
        self.segments.append(segment)
        self.segments.sort(key=lambda x: x.start)

    @property
    def total_span(self) -> Optional[GenomicInterval]:
        """Return the outer bounding genomic interval of this alignment."""
        if not self.segments:
            return None
        return GenomicInterval(
            chromosome=self.chromosome,
            start=min(seg.start for seg in self.segments),
            end=max(seg.end for seg in self.segments),
            strand=self.strand,
        )


__author__ = "Naveen Duhan"
