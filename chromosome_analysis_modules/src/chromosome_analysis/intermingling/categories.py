"""Discretisation and chromosome-pair categories used in Figures 3, 5 and 6.

These definitions are ported from the saved, figure-generating versions of
``general_analysis_IM.ipynb`` and ``general_IM_to_matrix.ipynb``. They supersede
older duplicate helpers where notebook-local definitions differ.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd


COMMON_INTERMINGLING_BOUNDS = (-15.0, -9.0, -3.0, 4.0)
INTERACTION_STRENGTH_BOUNDS = (-14.0, -8.0, -1.0, 3.0)
INTERACTION_STRENGTH_FLOOR = 1e-6
NON_AVERAGED_COLUMNS = ("Chrom1-id", "Chrom2-id", "Specific")

CATEGORY_TO_VALUE = {
    "matching_im_is": 0,
    "extreme_opposite": 1,
    "interaction_above_intermingling": 2,
    "interaction_below_intermingling": 3,
}
BIN_LABELS = {0: "low", 1: "medium", 2: "high"}
UPSET_CELL_LABELS = tuple(f"IM{i}/IS{j}" for i in range(3) for j in range(3))


def discretize_columns(
    dataframe: pd.DataFrame,
    column_suffix: str,
    n_bins: int,
    bin_edges: Sequence[float] | None = None,
) -> pd.DataFrame:
    """Discretize all columns ending in ``column_suffix``.

    The historical convention supplies ``n_bins=4`` to obtain three labelled
    bins. Explicit edges, as used in the current figures, take precedence.
    """

    if n_bins < 2:
        raise ValueError("n_bins must be at least two")
    result = dataframe.copy()
    columns = [column for column in result.columns if column.endswith(column_suffix)]
    for column in columns:
        bins: int | Sequence[float] = n_bins - 1 if bin_edges is None else bin_edges
        values = pd.cut(result[column], bins=bins, labels=False, include_lowest=True)
        result[f"{column}_discretized"] = values.astype("Int64")
    return result


def get_intermingling_columns(dataframe: pd.DataFrame) -> list[str]:
    return [
        column
        for column in dataframe.columns
        if "Intermingling" in column and not column.endswith("_discretized")
    ]


def global_value_range(
    dataframe: pd.DataFrame,
    columns: Sequence[str],
) -> tuple[float, float]:
    if not columns:
        raise ValueError("at least one column is required")
    values = dataframe[list(columns)].to_numpy(dtype=float)
    if np.isnan(values).all():
        raise ValueError("selected columns contain no finite values")
    return float(np.nanmin(values)), float(np.nanmax(values))


def rescale_columns_to_reference_range(
    dataframe: pd.DataFrame,
    columns: Sequence[str],
    target_range: tuple[float, float],
) -> pd.DataFrame:
    """Linearly map a shared set of columns onto a target global range."""

    result = dataframe.copy()
    source_min, source_max = global_value_range(result, columns)
    target_min, target_max = target_range
    if np.isclose(source_max, source_min):
        raise ValueError("cannot rescale a source range with zero width")
    scale = (target_max - target_min) / (source_max - source_min)
    for column in columns:
        result[column] = target_min + (result[column] - source_min) * scale
    return result


def rescale_interaction_strength(
    dataframe: pd.DataFrame,
    scale_factor: float = 1.0,
    column: str = "InteractionStrength",
    *,
    floor: float = INTERACTION_STRENGTH_FLOOR,
) -> pd.DataFrame:
    """Rescale log interaction strength in linear space, as in Fig. 5."""

    if scale_factor <= 0:
        raise ValueError("scale_factor must be positive")
    result = dataframe.copy()
    if scale_factor == 1.0:
        return result
    linear = np.clip(np.exp(result[column]) - floor, a_min=0.0, a_max=None)
    result[column] = np.log(floor + linear / scale_factor)
    return result


def discretize_interaction_strength(
    dataframe: pd.DataFrame,
    column: str = "InteractionStrength",
    bounds: Sequence[float] = INTERACTION_STRENGTH_BOUNDS,
) -> pd.DataFrame:

    if len(bounds) != 4 or any(a >= b for a, b in zip(bounds, bounds[1:])):
        raise ValueError("bounds must contain four strictly increasing values")
    result = dataframe.copy()
    values = result[column]
    low = (values >= bounds[0]) & (values < bounds[1])
    medium = (values >= bounds[1]) & (values < bounds[2])
    high = values >= bounds[2]
    discretized = np.select([low, medium, high], [0, 1, 2], default=np.nan)
    result[f"{column}_discretized"] = pd.Series(
        discretized, index=result.index, dtype="Int64"
    )
    return result


def classify_pair(
    intermingling_bin: int | float | None,
    interaction_bin: int | float | None,
) -> str | None:
    """Classify one pair of low/medium/high IM and interaction bins."""

    if pd.isna(intermingling_bin) or pd.isna(interaction_bin):
        return None
    pair = int(intermingling_bin), int(interaction_bin)
    if pair in {(0, 0), (1, 1), (2, 2)}:
        return "matching_im_is"
    if pair in {(0, 2), (2, 0)}:
        return "extreme_opposite"
    if pair in {(0, 1), (1, 2)}:
        return "interaction_above_intermingling"
    if pair in {(2, 1), (1, 0)}:
        return "interaction_below_intermingling"
    return None


def upset_membership_table(
    dataframe: pd.DataFrame,
    target_column: str,
    *,
    intermingling_bounds: Sequence[float] = COMMON_INTERMINGLING_BOUNDS,
    interaction_column: str = "InteractionStrength",
    interaction_bounds: Sequence[float] = INTERACTION_STRENGTH_BOUNDS,
) -> pd.DataFrame:

    result = discretize_columns(
        dataframe,
        target_column,
        n_bins=len(intermingling_bounds),
        bin_edges=intermingling_bounds,
    )
    result = discretize_interaction_strength(
        result,
        column=interaction_column,
        bounds=interaction_bounds,
    ).rename(
        columns={
            f"{target_column}_discretized": "intermingling_bin",
            f"{interaction_column}_discretized": "interaction_bin",
        }
    )
    result["cell"] = [
        f"IM{int(im_bin)}/IS{int(interaction_bin)}"
        if not pd.isna(im_bin) and not pd.isna(interaction_bin)
        else "unclassified"
        for im_bin, interaction_bin in zip(
            result["intermingling_bin"], result["interaction_bin"]
        )
    ]
    return result


def upset_population_counts(
    membership_table: pd.DataFrame,
    *,
    labels: Sequence[str] = UPSET_CELL_LABELS,
) -> pd.Series:
    """Count chromosome pairs in each of the nine ordered UpSet cells."""

    if "cell" not in membership_table:
        raise KeyError("membership table is missing the cell column")
    counts = membership_table.groupby("cell").size()
    return pd.Series(
        [int(counts.get(label, 0)) for label in labels],
        index=pd.Index(labels, name="cell"),
        name="pair_count",
        dtype=np.int64,
    )


def compare_upset_memberships(
    reference: pd.DataFrame,
    candidate: pd.DataFrame,
    *,
    labels: Sequence[str] = UPSET_CELL_LABELS,
) -> dict[str, float | int]:
    """Compare pair identities and nine-cell populations between two tables."""

    required = {"Chrom1-id", "Chrom2-id", "intermingling_bin", "interaction_bin", "cell"}
    for name, table in (("reference", reference), ("candidate", candidate)):
        missing = required.difference(table.columns)
        if missing:
            raise KeyError(f"{name} table is missing columns: {sorted(missing)}")
    joined = reference[list(required)].merge(
        candidate[list(required)],
        on=["Chrom1-id", "Chrom2-id"],
        suffixes=("_reference", "_candidate"),
        validate="one_to_one",
    )
    if len(joined) != len(reference) or len(joined) != len(candidate):
        raise ValueError("membership tables do not contain the same chromosome pairs")

    same_im = joined["intermingling_bin_reference"] == joined["intermingling_bin_candidate"]
    same_interaction = joined["interaction_bin_reference"] == joined["interaction_bin_candidate"]
    same_cell = joined["cell_reference"] == joined["cell_candidate"]
    reference_counts = upset_population_counts(reference, labels=labels).to_numpy(float)
    candidate_counts = upset_population_counts(candidate, labels=labels).to_numpy(float)
    if np.isclose(reference_counts.std(), 0.0) or np.isclose(candidate_counts.std(), 0.0):
        correlation = np.nan
    else:
        correlation = float(np.corrcoef(reference_counts, candidate_counts)[0, 1])
    return {
        "pair_count": len(joined),
        "same_intermingling_bin_fraction": float(same_im.mean()),
        "same_interaction_bin_fraction": float(same_interaction.mean()),
        "same_full_membership_fraction": float(same_cell.mean()),
        "changed_full_membership": int((~same_cell).sum()),
        "population_vector_pearson_r": correlation,
        "population_vector_l1_difference": int(
            np.abs(reference_counts - candidate_counts).sum()
        ),
    }


def build_pair_matrix(
    dataframe: pd.DataFrame,
    target_column: str,
    *,
    interaction_column: str = "InteractionStrength_discretized",
    chromosome_ids: Sequence[int] = tuple(range(22)),
) -> tuple[np.ndarray, pd.DataFrame]:
    """Build the symmetric categorical chromosome-pair matrix."""

    required = {"Chrom1-id", "Chrom2-id", target_column, interaction_column}
    missing = required.difference(dataframe.columns)
    if missing:
        raise KeyError(f"missing required columns: {sorted(missing)}")
    chromosome_index = {
        int(chromosome_id): index for index, chromosome_id in enumerate(chromosome_ids)
    }
    matrix = np.full((len(chromosome_ids), len(chromosome_ids)), np.nan)
    records: list[dict[str, int | str]] = []

    subset = dataframe[
        ["Chrom1-id", "Chrom2-id", target_column, interaction_column]
    ]
    for chromosome_a, chromosome_b, im_bin, interaction_bin in subset.itertuples(
        index=False, name=None
    ):
        chromosome_a = int(chromosome_a)
        chromosome_b = int(chromosome_b)
        if chromosome_a not in chromosome_index or chromosome_b not in chromosome_index:
            continue
        category = classify_pair(im_bin, interaction_bin)
        if category is None:
            continue
        row = chromosome_index[chromosome_a]
        column = chromosome_index[chromosome_b]
        matrix[row, column] = CATEGORY_TO_VALUE[category]
        matrix[column, row] = CATEGORY_TO_VALUE[category]
        records.append(
            {
                "chrom1": chromosome_a + 1,
                "chrom2": chromosome_b + 1,
                "category": category,
                "intermingling_bin": BIN_LABELS[int(im_bin)],
                "interaction_bin": BIN_LABELS[int(interaction_bin)],
            }
        )
    np.fill_diagonal(matrix, np.nan)
    records_frame = pd.DataFrame(
        records,
        columns=[
            "chrom1",
            "chrom2",
            "category",
            "intermingling_bin",
            "interaction_bin",
        ],
    )
    if not records_frame.empty:
        records_frame = records_frame.sort_values(["chrom1", "chrom2"]).reset_index(
            drop=True
        )
    return matrix, records_frame


def average_replicate_tables(
    tables: Sequence[pd.DataFrame],
    *,
    non_averaged_columns: Sequence[str] = NON_AVERAGED_COLUMNS,
) -> pd.DataFrame:
    """Average aligned numeric columns across replicate/set tables.

    Identifier columns must agree exactly. Non-numeric columns are copied from
    the first table. This is the reusable form of the averaging loop in
    ``general_analysis_IM.ipynb`` and ``general_IM_to_matrix.ipynb``.
    """

    if not tables:
        raise ValueError("at least one replicate table is required")
    first = tables[0].reset_index(drop=True).copy()
    identifiers = [column for column in non_averaged_columns if column in first.columns]
    numeric = [
        column
        for column in first.select_dtypes(include=[np.number]).columns
        if column not in identifiers
    ]
    accumulator = np.zeros((len(first), len(numeric)), dtype=np.float64)

    for replicate_index, table in enumerate(tables):
        aligned = table.reset_index(drop=True)
        if list(aligned.columns) != list(first.columns) or len(aligned) != len(first):
            raise ValueError(
                f"replicate {replicate_index} does not have the same rows/columns as replicate 0"
            )
        if identifiers and not aligned[identifiers].equals(first[identifiers]):
            raise ValueError(
                f"replicate {replicate_index} has different identifier columns"
            )
        accumulator += aligned[numeric].to_numpy(dtype=np.float64)

    first[numeric] = accumulator / len(tables)
    return first
