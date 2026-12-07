#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Foundational statistical literature registry and citation generator for pydiffexp.

Features:
    - Curated metadata and BibTeX entries for the statistical estimators implemented in pydiffexp
      (median-of-ratios scaling, TMM, TMMwsp, upper-quartile scaling, Cox-Reid adjusted profile
      likelihood, empirical Bayes MAP and weighted-likelihood dispersion shrinkage, quasi-likelihood
      F-tests, thresholded TREAT composite tests, adaptive Cauchy/Normal fold-change shrinkage,
      and variance-stabilizing transformations).
    - Generates reproducible plain-text Methods paragraphs and BibTeX bibliographies tailored to
      the exact combination of normalization, dispersion, hypothesis test, and post-processing used.

Configuration:
    - Queried via get_citations(), format_bibtex(), and generate_methods_text().

Dependencies:
    - Python standard library only.

Classes / Functions / Exceptions:
    - CitationEntry: Immutable record representing a foundational statistical reference.
    - CITATION_REGISTRY: Mapping of internal citation keys to CitationEntry records.
    - get_citations: Retrieve CitationEntry objects for a configured workflow.
    - format_bibtex: Render BibTeX entries for selected components.
    - generate_methods_text: Generate a publication-ready statistical Methods paragraph.

References:
    - Anders, S., & Huber, W. (2010). Differential expression analysis for sequence count data.
      Genome Biology, 11(10), R106.
    - Robinson, M. D., & Oshlack, A. (2010). A scaling normalization method for differential
      expression analysis of RNA-seq data. Genome Biology, 11(3), R25.
    - Robinson, M. D., McCarthy, D. J., & Smyth, G. K. (2010). edgeR: a Bioconductor package for
      differential expression analysis of digital gene expression data. Bioinformatics, 26(1), 139-140.
    - Bullard, J. H., Purdom, E., Hansen, K. D., & Dudoit, S. (2010). Evaluation of statistical
      methods for normalization and differential expression in mRNA-Seq experiments.
      BMC Bioinformatics, 11, 94.
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.
    - Lun, A. T. L., Chen, Y., & Smyth, G. K. (2016). It's DE-licious: A recipe for differential
      expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR.
      Methods in Molecular Biology, 1418, 391-416.
    - Smyth, G. K. (2004). Linear models and empirical bayes methods for assessing differential
      expression in microarray experiments. Statistical Applications in Genetics and Molecular
      Biology, 3(1), Article 3.
    - McCarthy, D. J., & Smyth, G. K. (2009). Testing significance relative to a fold-change
      threshold is a TREAT. Bioinformatics, 25(6), 765-771.
    - Zhu, A., Ibrahim, J. G., & Love, M. I. (2019). Heavy-tailed prior distributions for
      sequence count data: removing the noise and preserving large differences.
      Bioinformatics, 35(12), 2084-2092.
    - Benjamini, Y., & Hochberg, Y. (1995). Controlling the false discovery rate: a practical
      and powerful approach to multiple testing. Journal of the Royal Statistical Society:
      Series B, 57(1), 289-300.
    - Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K. (2025). edgeR v4:
      powerful differential analysis of sequencing data with expanded functionality and
      improved support for small counts and larger datasets. Nucleic Acids Research, 53(2), gkaf018.

:Created: February 24, 2026
:Updated: October 20, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, List, Optional

__author__ = "Naveen Duhan"


@dataclass(frozen=True)
class CitationEntry:
    """Immutable bibliographic entry for a statistical method implemented in pydiffexp.

    Args:
        key: Unique citation identifier.
        authors: Formatted author string.
        year: Publication year.
        title: Article title.
        journal: Journal title and volume/page details.
        doi: Digital Object Identifier.
        bibtex: Complete BibTeX record string.
    """

    key: str
    authors: str
    year: int
    title: str
    journal: str
    doi: str
    bibtex: str

    def format_apa(self) -> str:
        """Format the citation entry as a concise APA-style reference line.

        Returns:
            Formatted reference string including DOI.
        """
        return f"{self.authors} ({self.year}). {self.title}. {self.journal}. https://doi.org/{self.doi}"


CITATION_REGISTRY: dict[str, CitationEntry] = {
    "anders2010": CitationEntry(
        key="anders2010",
        authors="Anders, S., & Huber, W.",
        year=2010,
        title="Differential expression analysis for sequence count data",
        journal="Genome Biology, 11(10), R106",
        doi="10.1186/gb-2010-11-10-r106",
        bibtex=(
            "@article{anders2010differential,\n"
            "  author = {Anders, Simon and Huber, Wolfgang},\n"
            "  title = {Differential expression analysis for sequence count data},\n"
            "  journal = {Genome Biology},\n"
            "  year = {2010},\n"
            "  volume = {11},\n"
            "  number = {10},\n"
            "  pages = {R106},\n"
            "  doi = {10.1186/gb-2010-11-10-r106}\n"
            "}"
        ),
    ),
    "robinson2010tmm": CitationEntry(
        key="robinson2010tmm",
        authors="Robinson, M. D., & Oshlack, A.",
        year=2010,
        title="A scaling normalization method for differential expression analysis of RNA-seq data",
        journal="Genome Biology, 11(3), R25",
        doi="10.1186/gb-2010-11-3-r25",
        bibtex=(
            "@article{robinson2010tmm,\n"
            "  author = {Robinson, Mark D. and Oshlack, Alicia},\n"
            "  title = {A scaling normalization method for differential expression analysis of RNA-seq data},\n"
            "  journal = {Genome Biology},\n"
            "  year = {2010},\n"
            "  volume = {11},\n"
            "  number = {3},\n"
            "  pages = {R25},\n"
            "  doi = {10.1186/gb-2010-11-3-r25}\n"
            "}"
        ),
    ),
    "robinson2010edger": CitationEntry(
        key="robinson2010edger",
        authors="Robinson, M. D., McCarthy, D. J., & Smyth, G. K.",
        year=2010,
        title="edgeR: a Bioconductor package for differential expression analysis of digital gene expression data",
        journal="Bioinformatics, 26(1), 139-140",
        doi="10.1093/bioinformatics/btp616",
        bibtex=(
            "@article{robinson2010edger,\n"
            "  author = {Robinson, Mark D. and McCarthy, Davis J. and Smyth, Gordon K.},\n"
            "  title = {edgeR: a Bioconductor package for differential expression analysis of digital gene expression data},\n"
            "  journal = {Bioinformatics},\n"
            "  year = {2010},\n"
            "  volume = {26},\n"
            "  number = {1},\n"
            "  pages = {139--140},\n"
            "  doi = {10.1093/bioinformatics/btp616}\n"
            "}"
        ),
    ),
    "bullard2010": CitationEntry(
        key="bullard2010",
        authors="Bullard, J. H., Purdom, E., Hansen, K. D., & Dudoit, S.",
        year=2010,
        title="Evaluation of statistical methods for normalization and differential expression in mRNA-Seq experiments",
        journal="BMC Bioinformatics, 11, 94",
        doi="10.1186/1471-2105-11-94",
        bibtex=(
            "@article{bullard2010evaluation,\n"
            "  author = {Bullard, James H. and Purdom, Elizabeth and Hansen, Kasper D. and Dudoit, Sandrine},\n"
            "  title = {Evaluation of statistical methods for normalization and differential expression in mRNA-Seq experiments},\n"
            "  journal = {BMC Bioinformatics},\n"
            "  year = {2010},\n"
            "  volume = {11},\n"
            "  pages = {94},\n"
            "  doi = {10.1186/1471-2105-11-94}\n"
            "}"
        ),
    ),
    "mccarthy2012": CitationEntry(
        key="mccarthy2012",
        authors="McCarthy, D. J., Chen, Y., & Smyth, G. K.",
        year=2012,
        title="Differential expression analysis of multifactor RNA-Seq experiments with respect to biological variation",
        journal="Nucleic Acids Research, 40(10), 4288-4297",
        doi="10.1093/nar/gks042",
        bibtex=(
            "@article{mccarthy2012multifactor,\n"
            "  author = {McCarthy, Davis J. and Chen, Yunshun and Smyth, Gordon K.},\n"
            "  title = {Differential expression analysis of multifactor RNA-Seq experiments with respect to biological variation},\n"
            "  journal = {Nucleic Acids Research},\n"
            "  year = {2012},\n"
            "  volume = {40},\n"
            "  number = {10},\n"
            "  pages = {4288--4297},\n"
            "  doi = {10.1093/nar/gks042}\n"
            "}"
        ),
    ),
    "love2014": CitationEntry(
        key="love2014",
        authors="Love, M. I., Huber, W., & Anders, S.",
        year=2014,
        title="Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2",
        journal="Genome Biology, 15(12), 550",
        doi="10.1186/s13059-014-0550-8",
        bibtex=(
            "@article{love2014moderated,\n"
            "  author = {Love, Michael I. and Huber, Wolfgang and Anders, Simon},\n"
            "  title = {Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2},\n"
            "  journal = {Genome Biology},\n"
            "  year = {2014},\n"
            "  volume = {15},\n"
            "  number = {12},\n"
            "  pages = {550},\n"
            "  doi = {10.1186/s13059-014-0550-8}\n"
            "}"
        ),
    ),
    "lun2016": CitationEntry(
        key="lun2016",
        authors="Lun, A. T. L., Chen, Y., & Smyth, G. K.",
        year=2016,
        title="It's DE-licious: A recipe for differential expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR",
        journal="Methods in Molecular Biology, 1418, 391-416",
        doi="10.1007/978-1-4939-3578-9_19",
        bibtex=(
            "@incollection{lun2016delicious,\n"
            "  author = {Lun, Aaron T. L. and Chen, Yunshun and Smyth, Gordon K.},\n"
            "  title = {It's DE-licious: A recipe for differential expression analyses of RNA-seq experiments using quasi-likelihood methods in edgeR},\n"
            "  booktitle = {Statistical Genomics},\n"
            "  series = {Methods in Molecular Biology},\n"
            "  volume = {1418},\n"
            "  pages = {391--416},\n"
            "  year = {2016},\n"
            "  doi = {10.1007/978-1-4939-3578-9_19}\n"
            "}"
        ),
    ),
    "smyth2004": CitationEntry(
        key="smyth2004",
        authors="Smyth, G. K.",
        year=2004,
        title="Linear models and empirical bayes methods for assessing differential expression in microarray experiments",
        journal="Statistical Applications in Genetics and Molecular Biology, 3(1), Article 3",
        doi="10.2202/1544-6115.1027",
        bibtex=(
            "@article{smyth2004linear,\n"
            "  author = {Smyth, Gordon K.},\n"
            "  title = {Linear models and empirical bayes methods for assessing differential expression in microarray experiments},\n"
            "  journal = {Statistical Applications in Genetics and Molecular Biology},\n"
            "  year = {2004},\n"
            "  volume = {3},\n"
            "  number = {1},\n"
            "  pages = {Article 3},\n"
            "  doi = {10.2202/1544-6115.1027}\n"
            "}"
        ),
    ),
    "mccarthy2009treat": CitationEntry(
        key="mccarthy2009treat",
        authors="McCarthy, D. J., & Smyth, G. K.",
        year=2009,
        title="Testing significance relative to a fold-change threshold is a TREAT",
        journal="Bioinformatics, 25(6), 765-771",
        doi="10.1093/bioinformatics/btp053",
        bibtex=(
            "@article{mccarthy2009treat,\n"
            "  author = {McCarthy, Davis J. and Smyth, Gordon K.},\n"
            "  title = {Testing significance relative to a fold-change threshold is a TREAT},\n"
            "  journal = {Bioinformatics},\n"
            "  year = {2009},\n"
            "  volume = {25},\n"
            "  number = {6},\n"
            "  pages = {765--771},\n"
            "  doi = {10.1093/bioinformatics/btp053}\n"
            "}"
        ),
    ),
    "zhu2019": CitationEntry(
        key="zhu2019",
        authors="Zhu, A., Ibrahim, J. G., & Love, M. I.",
        year=2019,
        title="Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences",
        journal="Bioinformatics, 35(12), 2084-2092",
        doi="10.1093/bioinformatics/bty895",
        bibtex=(
            "@article{zhu2019heavy,\n"
            "  author = {Zhu, Anqi and Ibrahim, Joseph G. and Love, Michael I.},\n"
            "  title = {Heavy-tailed prior distributions for sequence count data: removing the noise and preserving large differences},\n"
            "  journal = {Bioinformatics},\n"
            "  year = {2019},\n"
            "  volume = {35},\n"
            "  number = {12},\n"
            "  pages = {2084--2092},\n"
            "  doi = {10.1093/bioinformatics/bty895}\n"
            "}"
        ),
    ),
    "chen2025": CitationEntry(
        key="chen2025",
        authors="Chen, Y., Chen, L., Lun, A. T. L., Baldoni, P. L., & Smyth, G. K.",
        year=2025,
        title="edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets",
        journal="Nucleic Acids Research, 53(2), gkaf018",
        doi="10.1093/nar/gkaf018",
        bibtex=(
            "@article{chen2025edger4,\n"
            "  author = {Chen, Yunshun and Chen, Lizhong and Lun, Aaron T. L. and Baldoni, Pedro L. and Smyth, Gordon K.},\n"
            "  title = {edgeR v4: powerful differential analysis of sequencing data with expanded functionality and improved support for small counts and larger datasets},\n"
            "  journal = {Nucleic Acids Research},\n"
            "  year = {2025},\n"
            "  volume = {53},\n"
            "  number = {2},\n"
            "  pages = {gkaf018},\n"
            "  doi = {10.1093/nar/gkaf018}\n"
            "}"
        ),
    ),
    "benjamini1995": CitationEntry(
        key="benjamini1995",
        authors="Benjamini, Y., & Hochberg, Y.",
        year=1995,
        title="Controlling the false discovery rate: a practical and powerful approach to multiple testing",
        journal="Journal of the Royal Statistical Society: Series B, 57(1), 289-300",
        doi="10.1111/j.2517-6161.1995.tb02031.x",
        bibtex=(
            "@article{benjamini1995controlling,\n"
            "  author = {Benjamini, Yoav and Hochberg, Yosef},\n"
            "  title = {Controlling the false discovery rate: a practical and powerful approach to multiple testing},\n"
            "  journal = {Journal of the Royal Statistical Society: Series B},\n"
            "  year = {1995},\n"
            "  volume = {57},\n"
            "  number = {1},\n"
            "  pages = {289--300},\n"
            "  doi = {10.1111/j.2517-6161.1995.tb02031.x}\n"
            "}"
        ),
    ),
}

_NORM_CITATIONS: dict[str, list[str]] = {
    "median_ratio": ["anders2010", "love2014"],
    "poscounts": ["love2014"],
    "iterative": ["love2014"],
    "tmm": ["robinson2010tmm", "robinson2010edger"],
    "tmmwsp": ["robinson2010tmm", "chen2025"],
    "upper_quartile": ["bullard2010"],
    "total_count": ["bullard2010"],
    "offset": ["love2014", "mccarthy2012"],
}

_DISP_CITATIONS: dict[str, list[str]] = {
    "map": ["love2014", "mccarthy2012"],
    "common": ["robinson2010edger", "mccarthy2012"],
    "trended": ["mccarthy2012"],
    "tagwise": ["robinson2010edger", "mccarthy2012"],
    "ql": ["smyth2004", "lun2016", "chen2025"],
    "fixed_bcv": ["robinson2010edger", "mccarthy2012"],
}

_TEST_CITATIONS: dict[str, list[str]] = {
    "wald": ["love2014"],
    "lrt": ["mccarthy2012", "love2014"],
    "qlf": ["lun2016", "smyth2004", "chen2025"],
    "treat": ["mccarthy2009treat", "love2014"],
}

_SHRINK_CITATIONS: dict[str, list[str]] = {
    "cauchy": ["zhu2019"],
    "normal": ["love2014"],
}


def get_citations(
    normalization: Optional[str] = None,
    dispersion: Optional[str] = None,
    test: Optional[str] = None,
    lfc_shrink: Optional[str] = None,
    transform: Optional[str] = None,
) -> List[CitationEntry]:
    """Return deduplicated CitationEntry records for the selected statistical components.

    Args:
        normalization: Normalization method name (e.g., 'median_ratio', 'tmm', 'tmmwsp').
        dispersion: Dispersion method name (e.g., 'map', 'tagwise', 'ql').
        test: Hypothesis test name (e.g., 'wald', 'lrt', 'qlf', 'treat').
        lfc_shrink: Optional LFC shrinkage method ('cauchy' or 'normal').
        transform: Optional variance-stabilizing transform ('vst' or 'rlog').

    Returns:
        Ordered list of CitationEntry objects corresponding to the active workflow.
    """
    if all(v is None for v in (normalization, dispersion, test, lfc_shrink, transform)):
        return list(CITATION_REGISTRY.values())

    keys: list[str] = []
    if normalization:
        keys.extend(_NORM_CITATIONS.get(normalization.lower(), []))
    if dispersion:
        keys.extend(_DISP_CITATIONS.get(dispersion.lower(), []))
    if test:
        keys.extend(_TEST_CITATIONS.get(test.lower(), []))
    if lfc_shrink:
        keys.extend(_SHRINK_CITATIONS.get(lfc_shrink.lower(), []))
    if transform and transform.lower() in {"vst", "rlog"}:
        keys.extend(["anders2010", "love2014"])
    keys.append("benjamini1995")

    seen: set[str] = set()
    ordered: list[CitationEntry] = []
    for key in keys:
        if key in CITATION_REGISTRY and key not in seen:
            ordered.append(CITATION_REGISTRY[key])
            seen.add(key)
    return ordered


def format_bibtex(entries: Optional[Iterable[CitationEntry]] = None) -> str:
    """Render a collection of CitationEntry objects as a BibTeX string.

    Args:
        entries: Iterable of CitationEntry records. Defaults to all registered citations.

    Returns:
        Multi-entry BibTeX string separated by blank lines.
    """
    records = list(entries) if entries is not None else list(CITATION_REGISTRY.values())
    return "\n\n".join(entry.bibtex for entry in records)


def generate_methods_text(
    normalization: str = "median_ratio",
    dispersion: str = "map",
    test: str = "wald",
    lfc_shrink: Optional[str] = None,
    independent_filtering: bool = True,
    filter_expr: bool = False,
) -> str:
    """Generate a reproducible statistical Methods paragraph citing the estimators used.

    Args:
        normalization: Normalization method identifier.
        dispersion: Dispersion estimation method identifier.
        test: Hypothesis testing method identifier.
        lfc_shrink: Optional fold-change shrinkage identifier.
        independent_filtering: Whether post-hoc abundance independent filtering was enabled.
        filter_expr: Whether pre-fit minimum CPM expression filtering was applied.

    Returns:
        Publication-ready Methods paragraph with inline author-year citations.
    """
    norm_desc = {
        "median_ratio": "median-of-ratios size factor scaling (Anders & Huber, 2010; Love et al., 2014)",
        "poscounts": "positive-count geometric-mean ratio scaling (Love et al., 2014)",
        "iterative": "alternating negative binomial likelihood size-factor optimization (Love et al., 2014)",
        "tmm": "trimmed mean of M-values (TMM) compositional library scaling (Robinson & Oshlack, 2010)",
        "tmmwsp": "TMM with singleton pairing (TMMwsp) compositional scaling (Robinson & Oshlack, 2010; Chen et al., 2025)",
        "upper_quartile": "upper-quartile library scaling (Bullard et al., 2010)",
        "total_count": "total library-size scaling (Bullard et al., 2010)",
        "offset": "gene- and sample-specific log-offset normalization (McCarthy et al., 2012; Love et al., 2014)",
    }.get(normalization.lower(), f"{normalization} scaling")

    disp_desc = {
        "map": "Cox-Reid adjusted profile likelihood gene-wise dispersion estimation with Empirical Bayes maximum a posteriori (MAP) shrinkage toward a mean-dispersion trend (McCarthy et al., 2012; Love et al., 2014)",
        "tagwise": "Cox-Reid adjusted profile likelihood dispersion estimation with weighted-likelihood Empirical Bayes tagwise moderation toward a local abundance trend (Robinson et al., 2010; McCarthy et al., 2012)",
        "trended": "Cox-Reid adjusted profile likelihood abundance-trended dispersion estimation (McCarthy et al., 2012)",
        "common": "global Cox-Reid adjusted profile likelihood common dispersion estimation (McCarthy et al., 2012)",
        "ql": "negative binomial trended dispersion combined with Empirical Bayes F-squeezed quasi-likelihood residual deviance dispersion estimation (Smyth, 2004; Lun et al., 2016; Chen et al., 2025)",
        "fixed_bcv": "fixed biological coefficient of variation dispersion parameterization (Robinson et al., 2010)",
    }.get(dispersion.lower(), f"{dispersion} dispersion estimation")

    test_desc = {
        "wald": "two-sided Negative Binomial generalized linear model (GLM) Wald tests (Love et al., 2014)",
        "lrt": "Negative Binomial GLM likelihood ratio tests (McCarthy et al., 2012; Love et al., 2014)",
        "qlf": "quasi-likelihood F-tests accounting for dispersion estimation uncertainty (Lun et al., 2016; Chen et al., 2025)",
        "treat": "composite thresholded fold-change hypothesis tests relative to a minimum biological effect threshold (McCarthy & Smyth, 2009; Love et al., 2014)",
    }.get(test.lower(), f"{test} hypothesis tests")

    parts = ["Differential expression analysis was performed in Python using pydiffexp (v1.0.0)."]
    if filter_expr:
        parts.append(
            "Lowly expressed features were filtered prior to model fitting based on minimum counts-per-million thresholds across biological replicates (Chen et al., 2025)."
        )
    parts.append(f"Sequencing depth and compositional biases were normalized via {norm_desc}.")
    parts.append(f"Overdispersion across biological replicates was modeled using {disp_desc}, followed by {test_desc}.")
    if lfc_shrink and lfc_shrink.lower() != "none":
        if lfc_shrink.lower() == "cauchy":
            parts.append(
                "Effect sizes (log2 fold changes) were moderated using heavy-tailed adaptive Cauchy Empirical Bayes MAP shrinkage (Zhu et al., 2019)."
            )
        elif lfc_shrink.lower() == "normal":
            parts.append(
                "Effect sizes (log2 fold changes) were moderated using zero-centered Normal Empirical Bayes MAP shrinkage (Love et al., 2014)."
            )
    if independent_filtering:
        parts.append(
            "Multiple-testing correction was performed via the Benjamini-Hochberg false discovery rate procedure (Benjamini & Hochberg, 1995) with abundance-based independent filtering (Love et al., 2014)."
        )
    else:
        parts.append(
            "P-values were adjusted for multiple testing using the Benjamini-Hochberg false discovery rate procedure (Benjamini & Hochberg, 1995)."
        )
    return " ".join(parts)
