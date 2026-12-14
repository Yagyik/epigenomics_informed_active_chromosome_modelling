"""Figure 6a chromosome-pair signatures and cosine similarity."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd


def normalized_pair_matrix(
    dataframe: pd.DataFrame,
    value_column: str,
    *,
    chromosome_ids: Sequence[int] = tuple(range(23)),
) -> np.ndarray:
    """Build and independently min--max normalize a symmetric pair matrix.

    Missing values and the diagonal are assigned the minimum finite pair
    value, matching ``general_analysis_IM.ipynb``.  Chromosome identifiers in
    the input table are the zero-based identifiers used by the analysis CSVs.
    """

    required = {"Chrom1-id", "Chrom2-id", value_column}
    missing = required.difference(dataframe.columns)
    if missing:
        raise KeyError(f"missing required columns: {sorted(missing)}")
    if not chromosome_ids:
        raise ValueError("at least one chromosome identifier is required")

    chromosome_index = {
        int(chromosome_id): index
        for index, chromosome_id in enumerate(chromosome_ids)
    }
    if len(chromosome_index) != len(chromosome_ids):
        raise ValueError("chromosome identifiers must be unique")

    matrix = np.full(
        (len(chromosome_ids), len(chromosome_ids)), np.nan, dtype=float
    )
    for chromosome_a, chromosome_b, value in dataframe[
        ["Chrom1-id", "Chrom2-id", value_column]
    ].itertuples(index=False, name=None):
        chromosome_a = int(chromosome_a)
        chromosome_b = int(chromosome_b)
        if chromosome_a not in chromosome_index or chromosome_b not in chromosome_index:
            continue
        row = chromosome_index[chromosome_a]
        column = chromosome_index[chromosome_b]
        matrix[row, column] = float(value)
        matrix[column, row] = float(value)

    finite = matrix[np.isfinite(matrix)]
    if finite.size == 0:
        raise ValueError(f"no finite values in {value_column}")
    minimum = float(finite.min())
    matrix = np.nan_to_num(matrix, nan=minimum, posinf=minimum, neginf=minimum)
    value_range = float(matrix.max() - matrix.min())
    if np.isclose(value_range, 0.0):
        raise ValueError(f"constant matrix in {value_column}")
    return (matrix - matrix.min()) / value_range


def ternary_deviation_signature(
    matrix: np.ndarray,
    *,
    standard_deviation_fraction: float = 0.25,
) -> np.ndarray:
    """Return the signed upper-triangle signature used in Figure 6a.

    Entries above ``mean + fraction * SD`` are +1, entries below
    ``mean - fraction * SD`` are -1, and the remaining entries are zero.
    """

    values = np.asarray(matrix, dtype=float)
    if values.ndim != 2 or values.shape[0] != values.shape[1]:
        raise ValueError("matrix must be square")
    if not np.isfinite(values).all():
        raise ValueError("matrix must contain only finite values")
    if standard_deviation_fraction < 0:
        raise ValueError("standard_deviation_fraction must be non-negative")

    mean = float(values.mean())
    standard_deviation = float(values.std())
    signature_matrix = np.where(
        values > mean + standard_deviation_fraction * standard_deviation,
        1.0,
        np.where(
            values < mean - standard_deviation_fraction * standard_deviation,
            -1.0,
            0.0,
        ),
    )
    return signature_matrix[np.triu_indices_from(signature_matrix, k=1)]


def cosine_similarity(left: np.ndarray, right: np.ndarray) -> float:
    """Return cosine similarity between two nonzero, aligned signatures."""

    left_values = np.asarray(left, dtype=float).ravel()
    right_values = np.asarray(right, dtype=float).ravel()
    if left_values.shape != right_values.shape:
        raise ValueError("signatures must have the same shape")
    if not np.isfinite(left_values).all() or not np.isfinite(right_values).all():
        raise ValueError("signatures must contain only finite values")
    denominator = float(
        np.linalg.norm(left_values) * np.linalg.norm(right_values)
    )
    if denominator == 0:
        raise ValueError("cosine similarity is undefined for a zero signature")
    return float(np.dot(left_values, right_values) / denominator)


def pair_signature_similarity(
    reference: pd.DataFrame,
    candidate: pd.DataFrame,
    *,
    reference_column: str,
    candidate_column: str,
    chromosome_ids: Sequence[int] = tuple(range(23)),
    standard_deviation_fraction: float = 0.25,
) -> float:

    reference_signature = ternary_deviation_signature(
        normalized_pair_matrix(
            reference, reference_column, chromosome_ids=chromosome_ids
        ),
        standard_deviation_fraction=standard_deviation_fraction,
    )
    candidate_signature = ternary_deviation_signature(
        normalized_pair_matrix(
            candidate, candidate_column, chromosome_ids=chromosome_ids
        ),
        standard_deviation_fraction=standard_deviation_fraction,
    )
    return cosine_similarity(reference_signature, candidate_signature)


def weighted_intermingling_index(
    tables: Sequence[pd.DataFrame],
    value_column: str,
    *,
    snapshots: int,
    weight_column: str = "InteractionStrength",
    chromosome_ids: Sequence[int] = tuple(range(23)),
    floor: float = 1e-6,
    bootstrap_draws: np.ndarray | None = None,
) -> float | np.ndarray:
    """Average linear pair intermingling with replicate-averaged IAD weights.

    The logged entries store the signal summed over the selected snapshots.
    Convert them to linear units before taking replicate means. Optional draws
    contain one row of replicate indices per bootstrap sample.
    """
    if not tables or snapshots <= 0 or floor <= 0:
        raise ValueError("Provide pair tables, a positive snapshot count and a positive floor")
    ids = list(chromosome_ids)
    if len(ids) != len(set(ids)) or ids != sorted(ids):
        raise ValueError("Chromosome IDs must be unique and sorted")
    pairs = pd.MultiIndex.from_tuples(
        [(i, j) for offset, i in enumerate(ids) for j in ids[offset + 1:]],
        names=["Chrom1-id", "Chrom2-id"],
    )
    linear_values = []
    for table in tables:
        indexed = table.set_index(list(pairs.names))
        if not indexed.index.is_unique:
            raise ValueError("A pair table contains duplicate chromosome pairs")
        ordered = indexed.reindex(pairs)
        values = ordered[[weight_column, value_column]].to_numpy(dtype=float)
        if not len(values) or not np.isfinite(values).all():
            raise ValueError("Each requested chromosome pair needs finite weight and signal")
        linear_values.append(np.maximum(np.exp(values) - floor, 0.0))
    data = np.stack(linear_values)
    if not np.isfinite(data).all():
        raise ValueError("Pair signal overflowed in conversion to linear units")
    if bootstrap_draws is not None:
        draws = np.asarray(bootstrap_draws)
        if (draws.ndim != 2 or not draws.size or draws.dtype.kind not in "iu"
                or draws.min() < 0 or draws.max() >= len(data)):
            raise ValueError("Bootstrap draws must contain valid replicate indices")
        averaged = data[draws].mean(axis=1)
    else:
        averaged = data.mean(axis=0)
    weight, signal = averaged[..., 0], averaged[..., 1] / snapshots
    total_weight = weight.sum(axis=-1)
    if np.any(total_weight <= 0):
        raise ValueError("The IAD-weighted index needs a positive sum of weights")
    index = (weight * signal).sum(axis=-1) / total_weight
    return index if bootstrap_draws is not None else float(index)
