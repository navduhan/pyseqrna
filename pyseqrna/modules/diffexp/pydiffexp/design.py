#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Wilkinson design formula builder, rank validation, and contrast resolver for pydiffexp.

Features:
    - Zero-external-dependency native Wilkinson formula compiler supporting intercepts (`~ 1`),
      cell-means (`~ 0 + condition`), multi-factor additive designs (`~ batch + condition`),
      interactions (`~ genotype * time`, `~ genotype:time`), continuous covariates, and explicit
      reference-level specification (`C(condition, ref='WT')` or `reference_levels={'condition': 'WT'}`).
    - Full-rank verification, residual degrees-of-freedom inspection, null-space projection
      basis construction ($X_0 = X N_c$ such that $c^T \\beta = 0$) for exact 1-df or multi-df
      contrast likelihood ratio and quasi-likelihood F tests under arbitrary multi-factor designs.
    - Flexible contrast specification parser supporting `'GroupA-GroupB'`,
      `('condition', 'GroupA', 'GroupB')`, coefficient names, and numeric 1D/2D contrast arrays.

Configuration:
    - Used by DiffExpModel, dispersion estimators, and GLM hypothesis testers.

Dependencies:
    - numpy, pandas, scipy.

Classes / Functions / Exceptions:
    - DesignSpec: Compiled design matrix, column names, factor level metadata, and rank diagnostics.
    - ContrastSpec: Resolved contrast vector/matrix and display metadata.
    - build_design_matrix: Compile a Wilkinson formula and sample DataFrame into a DesignSpec.
    - resolve_contrast: Resolve string, tuple, or numeric contrast specifications against a DesignSpec.
    - build_null_design: Project a full design matrix onto the linear null space $C^T \\beta = 0$.

References:
    - McCarthy, D. J., Chen, Y., & Smyth, G. K. (2012). Differential expression analysis of
      multifactor RNA-Seq experiments with respect to biological variation.
      Nucleic Acids Research, 40(10), 4288-4297.
    - Love, M. I., Huber, W., & Anders, S. (2014). Moderated estimation of fold change and
      dispersion for RNA-seq data with DESeq2. Genome Biology, 15(12), 550.

:Created: September 9, 2024
:Updated: August 24, 2026
:Author: Naveen Duhan
:Version: 1.0.0
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
from scipy.linalg import null_space

from .exceptions import DesignMatrixError

__author__ = "Naveen Duhan"

_QUOTED_COL_RE = re.compile(r"^Q\(\s*['\"]([^'\"]+)['\"]\s*\)$")
_TREATMENT_REF_RE = re.compile(
    r"^(?:ref|reference)\s*=\s*['\"]?([^'\")]+)['\"]?$|^Treatment\(\s*(?:(?:ref|reference)\s*=\s*)?['\"]?([^'\")]+)['\"]?\s*\)$"
)


@dataclass
class DesignSpec:
    """Compiled design matrix and factor encoding metadata.

    Args:
        matrix: Full-rank design matrix of shape (n_samples, n_params).
        column_names: Ordered list of parameter names of length n_params.
        formula: Normalized Wilkinson formula string.
        has_intercept: Whether an explicit intercept column is present.
        factor_levels: Mapping of categorical factor name to ordered list of levels (index 0 is reference
            when treatment coding is used).
        factor_coding: Mapping of categorical factor name to 'treatment' or 'cell_means'.
    """

    matrix: np.ndarray
    column_names: List[str]
    formula: str
    has_intercept: bool
    factor_levels: Dict[str, List[str]] = field(default_factory=dict)
    factor_coding: Dict[str, str] = field(default_factory=dict)

    @property
    def n_samples(self) -> int:
        """Return number of samples (rows) in the design matrix."""
        return int(self.matrix.shape[0])

    @property
    def n_params(self) -> int:
        """Return number of model coefficients (columns) in the design matrix."""
        return int(self.matrix.shape[1])

    @property
    def df_residual(self) -> int:
        """Return residual degrees of freedom `n_samples - n_params`."""
        return int(self.n_samples - self.n_params)


@dataclass
class ContrastSpec:
    """Resolved linear contrast $C^T \\beta$ for hypothesis testing.

    Args:
        name: Human-readable contrast label (e.g., 'Treated-Control').
        vector: 1D contrast vector of shape (n_params,) for 1-df tests, or 2D matrix (n_params, df_test)
            for multi-df omnibus tests.
        factor: Optional categorical factor name when derived from a pairwise group comparison.
        numerator: Optional numerator group level.
        denominator: Optional denominator group level.
    """

    name: str
    vector: np.ndarray
    factor: Optional[str] = None
    numerator: Optional[str] = None
    denominator: Optional[str] = None

    @property
    def is_multi_df(self) -> bool:
        """Return True if the contrast tests multiple degrees of freedom simultaneously."""
        return self.vector.ndim == 2 and self.vector.shape[1] > 1

    @property
    def df_test(self) -> int:
        """Return numerator degrees of freedom tested by this contrast."""
        if self.vector.ndim == 1:
            return 1
        return int(self.vector.shape[1])


def _split_top_level_char(expr: str, sep: str) -> List[str]:
    """Split `expr` on single-character separator `sep` outside parentheses and quotes."""
    tokens: list[str] = []
    depth = 0
    in_quote: Optional[str] = None
    current: list[str] = []
    for ch in expr:
        if in_quote is not None:
            current.append(ch)
            if ch == in_quote:
                in_quote = None
            continue
        if ch in {"'", '"'}:
            in_quote = ch
            current.append(ch)
        elif ch == "(":
            depth += 1
            current.append(ch)
        elif ch == ")":
            depth = max(0, depth - 1)
            current.append(ch)
        elif ch == sep and depth == 0:
            tok = "".join(current).strip()
            if tok:
                tokens.append(tok)
            current = []
        else:
            current.append(ch)
    tail = "".join(current).strip()
    if tail:
        tokens.append(tail)
    return tokens


def _split_top_level_plus(rhs: str) -> List[str]:
    """Split a formula right-hand side on '+' outside parentheses."""
    return _split_top_level_char(rhs, "+")


def _expand_interactions(raw_terms: Sequence[str]) -> List[Tuple[str, ...]]:
    """Expand main effects, `a*b` crossings, and `a:b` interactions preserving order."""
    from itertools import combinations

    expanded: list[Tuple[str, ...]] = []
    seen: set[Tuple[str, ...]] = set()

    def _add(term_tuple: Tuple[str, ...]) -> None:
        """Append unique interaction tuple in hierarchical order."""
        if term_tuple not in seen:
            expanded.append(term_tuple)
            seen.add(term_tuple)

    for raw in raw_terms:
        star_parts = _split_top_level_char(raw, "*")
        if len(star_parts) > 1:
            for r in range(1, len(star_parts) + 1):
                for comb in combinations(star_parts, r):
                    _add(tuple(comb))
        else:
            colon_parts = _split_top_level_char(raw, ":")
            if len(colon_parts) > 1:
                _add(tuple(p for p in colon_parts if p))
            else:
                _add((raw.strip(),))
    return expanded


def _extract_column_series(df: pd.DataFrame, col_name: str) -> pd.Series:
    """Return a single pandas Series for `col_name` from `df`."""
    obj = df[col_name]
    if isinstance(obj, pd.DataFrame):
        return obj.iloc[:, 0]
    return obj


def _unwrap_quoted_column(raw_col: str) -> str:
    """Unwrap optional `Q('col')` quoting around a column identifier."""
    q_match = _QUOTED_COL_RE.match(raw_col.strip())
    if q_match:
        return q_match.group(1).strip()
    return raw_col.strip()


def _parse_single_variable(
    token: str,
    sample_metadata: pd.DataFrame,
    reference_levels: Dict[str, str],
) -> Tuple[str, bool, Optional[str]]:
    """Parse a single term token into `(column_name, is_categorical, ref_level)`.

    Supports bare variable names, `Q('var')`, and `C(var)` / `C(var, ref='WT')` /
    `C(var, reference='WT')` / `C(var, Treatment('WT'))` / `C(var, Treatment(reference='WT'))`.
    """
    stripped = token.strip()
    if stripped.startswith("C(") and stripped.endswith(")"):
        inner = stripped[2:-1].strip()
        args = _split_top_level_char(inner, ",")
        if not args:
            raise DesignMatrixError(f"Empty categorical term '{token}' in design formula")
        col_name = _unwrap_quoted_column(args[0])
        inline_ref: Optional[str] = None
        for extra in args[1:]:
            extra_clean = extra.strip()
            if not extra_clean or extra_clean == "Treatment":
                continue
            ref_match = _TREATMENT_REF_RE.match(extra_clean)
            if ref_match:
                inline_ref = (ref_match.group(1) or ref_match.group(2) or "").strip() or None
            else:
                raise DesignMatrixError(
                    f"Unsupported categorical modifier '{extra_clean}' in '{token}'; "
                    "expected ref='Level' or Treatment(reference='Level')"
                )
        if col_name not in sample_metadata.columns:
            raise DesignMatrixError(
                f"Design variable '{col_name}' not found in sample_metadata columns {list(sample_metadata.columns)}"
            )
        col_series = _extract_column_series(sample_metadata, col_name)
        if bool(col_series.isna().any()):
            raise DesignMatrixError(f"Missing values detected in design metadata column '{col_name}'")
        return col_name, True, inline_ref or reference_levels.get(col_name)

    col_name = _unwrap_quoted_column(stripped)
    if col_name not in sample_metadata.columns:
        raise DesignMatrixError(
            f"Design variable '{col_name}' not found in sample_metadata columns {list(sample_metadata.columns)}"
        )
    series = _extract_column_series(sample_metadata, col_name)
    if bool(series.isna().any()):
        raise DesignMatrixError(f"Missing values detected in design metadata column '{col_name}'")
    is_cat = (
        not pd.api.types.is_numeric_dtype(series)
        or isinstance(series.dtype, pd.CategoricalDtype)
        or pd.api.types.is_bool_dtype(series)
        or col_name in reference_levels
    )
    return col_name, is_cat, reference_levels.get(col_name)


def _ordered_levels(series: pd.Series, ref_level: Optional[str]) -> List[str]:
    """Determine deterministic factor levels with optional explicit reference level first."""
    if isinstance(series.dtype, pd.CategoricalDtype):
        levels = [str(x) for x in series.cat.categories if str(x) in set(series.astype(str))]
    else:
        levels = sorted(series.astype(str).unique().tolist())
    if len(levels) < 2:
        raise DesignMatrixError(f"Categorical design variable '{series.name}' must have at least 2 distinct levels")
    if ref_level is not None:
        ref_str = str(ref_level)
        if ref_str not in levels:
            raise DesignMatrixError(f"Reference level '{ref_str}' not found in levels {levels} of '{series.name}'")
        levels = [ref_str] + [lv for lv in levels if lv != ref_str]
    return levels


def build_design_matrix(
    sample_metadata: pd.DataFrame,
    formula: str = "~ condition",
    reference_levels: Optional[Dict[str, str]] = None,
    check_full_rank: bool = True,
) -> DesignSpec:
    """Compile a Wilkinson formula and sample metadata DataFrame into a validated DesignSpec.

    Supports intercept (`~ 1`), no-intercept cell-means (`~ 0 + condition` or `~ -1 + condition`),
    additive multi-factor models (`~ batch + condition`), interaction models (`~ genotype * treatment`),
    continuous numeric covariates, and custom reference levels.

    Args:
        sample_metadata: Sample covariate DataFrame of length n_samples.
        formula: Wilkinson-style formula string (leading `~` optional).
        reference_levels: Optional dict mapping categorical column names to their baseline level.
        check_full_rank: If True, raise DesignMatrixError if the resulting matrix is rank-deficient.

    Returns:
        Compiled DesignSpec instance.

    Raises:
        DesignMatrixError: If the formula syntax, columns, or matrix rank are invalid.
    """
    if sample_metadata is None or sample_metadata.empty:
        raise DesignMatrixError("sample_metadata cannot be empty")

    refs = dict(reference_levels or {})
    clean_formula = str(formula).strip()
    if clean_formula.startswith("~"):
        rhs = clean_formula[1:].strip()
    else:
        rhs = clean_formula
        clean_formula = f"~ {rhs}"

    if not rhs:
        raise DesignMatrixError("Design formula cannot be empty")

    # Handle '- 1' removal of intercept cleanly
    has_intercept = True
    rhs_normalized = re.sub(r"\s*-\s*1\b", " + 0", rhs)
    raw_tokens = _split_top_level_plus(rhs_normalized)
    filtered_tokens: list[str] = []
    for tok in raw_tokens:
        if tok == "0" or tok == "-1":
            has_intercept = False
        elif tok == "1":
            has_intercept = True
        else:
            filtered_tokens.append(tok)

    n_samples = len(sample_metadata)
    columns: list[np.ndarray] = []
    col_names: list[str] = []
    factor_levels: dict[str, list[str]] = {}
    factor_coding: dict[str, str] = {}

    if has_intercept:
        columns.append(np.ones(n_samples, dtype=np.float64))
        col_names.append("Intercept")

    expanded_terms = _expand_interactions(filtered_tokens)
    first_categorical_seen = False

    for term_tuple in expanded_terms:
        if len(term_tuple) == 1:
            col_name, is_cat, ref_lvl = _parse_single_variable(term_tuple[0], sample_metadata, refs)
            col_series = _extract_column_series(sample_metadata, col_name)
            if is_cat:
                levels = _ordered_levels(col_series, ref_lvl)
                factor_levels[col_name] = levels
                vals = col_series.astype(str).to_numpy()
                if not has_intercept and not first_categorical_seen:
                    first_categorical_seen = True
                    factor_coding[col_name] = "cell_means"
                    for lv in levels:
                        columns.append((vals == lv).astype(np.float64))
                        col_names.append(f"{col_name}[{lv}]")
                else:
                    first_categorical_seen = True
                    factor_coding[col_name] = "treatment"
                    ref = levels[0]
                    for lv in levels[1:]:
                        columns.append((vals == lv).astype(np.float64))
                        col_names.append(f"{col_name}_{lv}_vs_{ref}")
            else:
                num_s = pd.Series(pd.to_numeric(col_series, errors="raise"), dtype=float)
                vec = np.asarray(num_s.to_numpy(dtype=float), dtype=np.float64)
                if not np.all(np.isfinite(vec)):
                    raise DesignMatrixError(f"Numeric covariate '{col_name}' contains NaN or Inf")
                columns.append(vec)
                col_names.append(col_name)
        else:
            # Interaction term: product of component contrast/numeric columns
            component_blocks: list[List[Tuple[str, np.ndarray]]] = []
            for sub_tok in term_tuple:
                col_name, is_cat, ref_lvl = _parse_single_variable(sub_tok, sample_metadata, refs)
                col_series = _extract_column_series(sample_metadata, col_name)
                if is_cat:
                    levels = factor_levels.get(col_name) or _ordered_levels(col_series, ref_lvl)
                    factor_levels.setdefault(col_name, levels)
                    vals = col_series.astype(str).to_numpy()
                    ref = levels[0]
                    sub_cols: List[Tuple[str, np.ndarray]] = [
                        (f"{col_name}_{lv}_vs_{ref}", (vals == lv).astype(np.float64)) for lv in levels[1:]
                    ]
                    component_blocks.append(sub_cols)
                else:
                    num_s = pd.Series(pd.to_numeric(col_series, errors="raise"), dtype=float)
                    vec = np.asarray(num_s.to_numpy(dtype=float), dtype=np.float64)
                    if not np.all(np.isfinite(vec)):
                        raise DesignMatrixError(f"Numeric covariate '{col_name}' contains NaN or Inf")
                    component_blocks.append([(col_name, vec)])

            from itertools import product

            for combo in product(*component_blocks):
                inter_name = ":".join(item[0] for item in combo)
                inter_vec = np.ones(n_samples, dtype=np.float64)
                for _, v in combo:
                    inter_vec = inter_vec * v
                columns.append(inter_vec)
                col_names.append(inter_name)

    if not columns:
        raise DesignMatrixError(f"Formula '{formula}' produced zero design columns")

    mat = np.column_stack(columns)
    if check_full_rank:
        rank = int(np.linalg.matrix_rank(mat))
        if rank < mat.shape[1]:
            raise DesignMatrixError(
                f"Design matrix from '{clean_formula}' is rank-deficient (rank {rank} < {mat.shape[1]} columns: {col_names})"
            )
        if mat.shape[1] > mat.shape[0]:
            raise DesignMatrixError(
                f"More design parameters ({mat.shape[1]}) than samples ({mat.shape[0]}) in '{clean_formula}'"
            )

    return DesignSpec(
        matrix=np.ascontiguousarray(mat, dtype=np.float64),
        column_names=col_names,
        formula=clean_formula,
        has_intercept=has_intercept,
        factor_levels=factor_levels,
        factor_coding=factor_coding,
    )


def _match_hyphenated_levels(comparison: str, levels: Sequence[str]) -> Optional[Tuple[str, str]]:
    """Match `'GroupA-GroupB'` unambiguously even when factor levels themselves contain hyphens."""
    comp = comparison.strip()
    lvl_set = set(levels)
    matches = [
        (comp[:idx], comp[idx + 1 :])
        for idx, ch in enumerate(comp)
        if ch == "-" and comp[:idx] in lvl_set and comp[idx + 1 :] in lvl_set
    ]
    if len(matches) == 1:
        return matches[0]
    return None


def _pairwise_factor_vector(design: DesignSpec, factor: str, numerator: str, denominator: str) -> np.ndarray:
    """Construct exact parameter contrast vector for `numerator` vs `denominator` of `factor`."""
    if factor not in design.factor_levels:
        raise DesignMatrixError(
            f"Factor '{factor}' is not a categorical variable in design {list(design.factor_levels.keys())}"
        )
    levels = design.factor_levels[factor]
    if numerator not in levels or denominator not in levels:
        raise DesignMatrixError(
            f"Levels ('{numerator}', '{denominator}') not found in factor '{factor}' levels {levels}"
        )
    if numerator == denominator:
        raise DesignMatrixError(f"Contrast numerator and denominator cannot be identical ('{numerator}')")

    vec = np.zeros(design.n_params, dtype=np.float64)
    coding = design.factor_coding.get(factor, "treatment")
    if coding == "cell_means":
        vec[design.column_names.index(f"{factor}[{numerator}]")] = 1.0
        vec[design.column_names.index(f"{factor}[{denominator}]")] = -1.0
        return vec

    ref = levels[0]
    if numerator != ref:
        col_num = f"{factor}_{numerator}_vs_{ref}"
        vec[design.column_names.index(col_num)] = 1.0
    if denominator != ref:
        col_den = f"{factor}_{denominator}_vs_{ref}"
        vec[design.column_names.index(col_den)] = -1.0
    return vec


def resolve_contrast(
    design: DesignSpec,
    contrast: Union[str, Sequence[Union[str, float]], np.ndarray],
    default_factor: Optional[str] = "condition",
) -> ContrastSpec:
    """Resolve a user contrast specification into a canonical ContrastSpec.

    Accepts:
        - Direct parameter name in `design.column_names` (e.g., `'age'` or `'condition_B_vs_A'`).
        - Pairwise shorthand `'GroupA-GroupB'` or `'GroupA_vs_GroupB'` resolved against `default_factor`
          (or the sole categorical factor in `design`).
        - 3-element tuple/list `('factor', 'Numerator', 'Denominator')`.
        - Numeric 1D contrast vector `(n_params,)` or 2D contrast matrix `(n_params, q)`.

    Args:
        design: Compiled DesignSpec instance.
        contrast: Contrast specification.
        default_factor: Default categorical factor name for `'A-B'` strings.

    Returns:
        Validated ContrastSpec instance.
    """
    if isinstance(contrast, np.ndarray) or (
        isinstance(contrast, (list, tuple)) and len(contrast) > 0 and isinstance(contrast[0], (int, float, np.number))
    ):
        arr = np.asarray(contrast, dtype=np.float64)
        if arr.ndim == 1:
            if arr.shape[0] != design.n_params:
                raise DesignMatrixError(f"Contrast vector length {arr.shape[0]} != n_params ({design.n_params})")
            if np.allclose(arr, 0.0):
                raise DesignMatrixError("Contrast vector cannot be all zeros")
        elif arr.ndim == 2:
            if arr.shape[0] != design.n_params:
                raise DesignMatrixError(
                    f"Contrast matrix shape {arr.shape} must have first dimension n_params ({design.n_params})"
                )
        else:
            raise DesignMatrixError("Numeric contrast must be 1D or 2D")
        return ContrastSpec(name="custom_contrast", vector=arr)

    if isinstance(contrast, (list, tuple)) and len(contrast) == 3 and all(isinstance(x, str) for x in contrast):
        factor, num, den = str(contrast[0]), str(contrast[1]), str(contrast[2])
        vec = _pairwise_factor_vector(design, factor, num, den)
        return ContrastSpec(name=f"{num}-{den}", vector=vec, factor=factor, numerator=num, denominator=den)

    if isinstance(contrast, str):
        label = contrast.strip()
        if label in design.column_names:
            vec = np.zeros(design.n_params, dtype=np.float64)
            vec[design.column_names.index(label)] = 1.0
            return ContrastSpec(name=label, vector=vec)

        candidate_factors: list[str] = []
        if default_factor and default_factor in design.factor_levels:
            candidate_factors.append(default_factor)
        for fac in design.factor_levels:
            if fac not in candidate_factors:
                candidate_factors.append(fac)

        if "_vs_" in label:
            left, right = label.split("_vs_", 1)
            for fac in candidate_factors:
                prefix = f"{fac}_"
                cand_left = left[len(prefix) :] if left.startswith(prefix) else left
                if cand_left in design.factor_levels[fac] and right in design.factor_levels[fac]:
                    vec = _pairwise_factor_vector(design, fac, cand_left, right)
                    return ContrastSpec(
                        name=f"{cand_left}-{right}",
                        vector=vec,
                        factor=fac,
                        numerator=cand_left,
                        denominator=right,
                    )

        if "-" in label:
            for fac in candidate_factors:
                matched = _match_hyphenated_levels(label, design.factor_levels[fac])
                if matched is not None:
                    num, den = matched
                    vec = _pairwise_factor_vector(design, fac, num, den)
                    return ContrastSpec(name=label, vector=vec, factor=fac, numerator=num, denominator=den)

        raise DesignMatrixError(
            f"Could not resolve contrast '{contrast}' against design columns {design.column_names} "
            f"or factor levels {design.factor_levels}"
        )

    raise DesignMatrixError(f"Unsupported contrast specification: {contrast!r}")


def build_null_design(full_matrix: np.ndarray, contrast_vector: np.ndarray) -> np.ndarray:
    """Construct the reduced design matrix $X_0 = X N_c$ satisfying $C^T \\beta = 0$.

    Projects the full parameter space onto the orthogonal null space of $C^T$, enabling exact
    contrast-specific likelihood ratio and quasi-likelihood F tests even in complex multi-factor
    designs (`~ batch + age + condition`) where simple column dropping does not apply.

    Args:
        full_matrix: Full design matrix $X$ of shape (n_samples, n_params).
        contrast_vector: 1D vector `(n_params,)` or 2D matrix `(n_params, q)` defining $H_0: C^T \\beta = 0$.

    Returns:
        Reduced design matrix $X_0$ of shape `(n_samples, n_params - rank(C))`.
    """
    c_mat = np.asarray(contrast_vector, dtype=np.float64)
    if c_mat.ndim == 1:
        c_mat = c_mat[None, :]
    else:
        c_mat = c_mat.T  # shape (q, n_params)

    basis = null_space(c_mat)  # shape (n_params, n_params - rank(C))
    if basis.shape[1] == 0:
        return np.zeros((full_matrix.shape[0], 0), dtype=np.float64)
    return np.ascontiguousarray(full_matrix @ basis, dtype=np.float64)
