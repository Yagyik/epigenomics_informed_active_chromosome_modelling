"""Inter-particle-distance (IPD) adherence and PCC observables."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Literal, Sequence

import numpy as np
import pandas as pd


@dataclass(frozen=True, slots=True)
class ConstraintSeries:
    """Reference constraints, calculation flags, and a sampled IPD series."""

    reference: np.ndarray | None
    flags: np.ndarray | None
    timesteps: np.ndarray
    values: np.ndarray

    def __post_init__(self) -> None:
        if self.timesteps.ndim != 1:
            raise ValueError("timesteps must be one-dimensional")
        if self.values.ndim != 2 or self.values.shape[0] != len(self.timesteps):
            raise ValueError("values must have shape (time, constraints)")
        width = self.values.shape[1]
        for name, vector in (("reference", self.reference), ("flags", self.flags)):
            if vector is not None and (vector.ndim != 1 or len(vector) != width):
                raise ValueError(f"{name} must have one value per constraint")


def constraint_count(n_chromosome_types: int) -> int:
    """Return the upper-triangle-plus-lamina IPD vector width."""

    if n_chromosome_types <= 0:
        raise ValueError("n_chromosome_types must be positive")
    return (
        n_chromosome_types * (n_chromosome_types + 1) // 2
        + n_chromosome_types
    )


def read_constraint_series(
    path: str | Path,
    n_constraints: int,
    *,
    start: float = 0.0,
    stop: float | None = None,
    step: int | None = None,
    reference_marker: float = 1.1,
    flag_marker: float = 1.2,
    time_offset: float = 1.0,
    drop_final_data_row: bool = False,
    extra_field_policy: Literal["error", "legacy"] = "error",
) -> ConstraintSeries:
    """Read a ``Conf-Constraints*.dat`` vector time series.

    Rows at ``reference_marker`` and ``flag_marker`` are metadata.  Ordinary
    rows at or after ``start`` are returned in file order, optionally filtered
    to ``time < stop`` and integer multiples of ``step``.  A malformed final
    line is ignored, matching the figure-generating scripts' treatment of
    append-in-progress files; malformed interior rows raise an error.
    ``drop_final_data_row`` reproduces their unconditional ``lines[:-1]`` for
    an already complete file and is enabled by the public reproduction CLI.

    ``extra_field_policy="error"`` requires exactly ``n_constraints`` values
    after the timestep.  ``"legacy"`` reproduces ``analyse_IPD_tbs.py``: one
    or two trailing fields are ignored, while rows with more than two trailing
    fields are treated as corrupted append records and skipped.  The explicit
    policy avoids silently accepting arbitrarily oversized rows.
    """

    if n_constraints <= 0:
        raise ValueError("n_constraints must be positive")
    if step is not None and step <= 0:
        raise ValueError("step must be positive")
    if extra_field_policy not in {"error", "legacy"}:
        raise ValueError("extra_field_policy must be 'error' or 'legacy'")
    input_path = Path(path).expanduser()
    lines = input_path.read_text(encoding="utf-8").splitlines()
    if drop_final_data_row and lines:
        # the physical input before validation: if the final append record is
        # already malformed, do not also discard the preceding valid row.
        lines = lines[:-1]
    reference: np.ndarray | None = None
    flags: np.ndarray | None = None
    times: list[float] = []
    rows: list[np.ndarray] = []

    for line_index, line in enumerate(lines):
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        fields = line.split()
        expected_fields = n_constraints + 1
        if len(fields) < expected_fields:
            if line_index == len(lines) - 1:
                continue
            raise ValueError(
                f"{input_path}:{line_index + 1}: expected at least "
                f"{expected_fields} fields"
            )
        trailing_fields = len(fields) - expected_fields
        if trailing_fields:
            if extra_field_policy == "error":
                raise ValueError(
                    f"{input_path}:{line_index + 1}: expected exactly "
                    f"{expected_fields} fields, found {len(fields)}"
                )
            if trailing_fields > 2:
                continue
        try:
            time = float(fields[0])
            vector = np.asarray(fields[1 : n_constraints + 1], dtype=np.float64)
        except ValueError as exc:
            raise ValueError(f"{input_path}:{line_index + 1}: non-numeric value") from exc
        if np.isclose(time, reference_marker):
            reference = vector
            continue
        if np.isclose(time, flag_marker):
            flags = vector
            continue
        if time < start or (stop is not None and time >= stop):
            continue
        if step is not None and int(time) % step != 0:
            continue
        times.append(time + time_offset)
        rows.append(vector)

    values = (
        np.vstack(rows)
        if rows
        else np.empty((0, n_constraints), dtype=np.float64)
    )
    return ConstraintSeries(
        reference=reference,
        flags=flags,
        timesteps=np.asarray(times, dtype=np.float64),
        values=values,
    )


def adherence_vectors(
    values: np.ndarray,
    reference: np.ndarray,
    flags: np.ndarray,
    *,
    tolerance: float = 0.1,
) -> np.ndarray:

    values = np.asarray(values, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    flags = np.asarray(flags, dtype=np.float64)
    if values.ndim != 2 or reference.ndim != 1 or flags.ndim != 1:
        raise ValueError("values must be 2-D and reference/flags must be 1-D")
    if values.shape[1] != len(reference) or len(reference) != len(flags):
        raise ValueError("constraint-vector widths do not agree")
    if tolerance < 0:
        raise ValueError("tolerance must be non-negative")
    adherence = (values > reference - tolerance).astype(np.float64)
    adherence[:, flags == 0] = 0.0
    return adherence


def _pearson_rows(left: np.ndarray, right: np.ndarray) -> np.ndarray:
    if left.shape != right.shape or left.ndim != 2:
        raise ValueError("left and right must be equally shaped 2-D arrays")
    left_c = left - np.mean(left, axis=1, keepdims=True)
    right_c = right - np.mean(right, axis=1, keepdims=True)
    numerator = np.sum(left_c * right_c, axis=1)
    denominator = np.sqrt(
        np.sum(left_c * left_c, axis=1) * np.sum(right_c * right_c, axis=1)
    )
    with np.errstate(divide="ignore", invalid="ignore"):
        return numerator / denominator


def ipd_metrics(
    values: np.ndarray,
    timesteps: Sequence[float],
    reference: np.ndarray,
    flags: np.ndarray,
    *,
    tolerance: float = 0.1,
    overlap_reference_index: int = 0,
) -> pd.DataFrame:

    values = np.asarray(values, dtype=np.float64)
    timesteps = np.asarray(timesteps, dtype=np.float64)
    reference = np.asarray(reference, dtype=np.float64)
    flags = np.asarray(flags, dtype=np.float64)
    if values.ndim != 2 or values.shape[0] != len(timesteps):
        raise ValueError("values must have shape (len(timesteps), constraints)")
    if values.shape[0] == 0:
        return pd.DataFrame(columns=["timestep", "pcc", "q", "linf"])
    if not 0 <= overlap_reference_index < values.shape[0]:
        raise IndexError("overlap_reference_index is outside the time series")
    active = flags > 0
    if not np.any(active):
        raise ValueError("at least one calculation flag must be active")

    adherence = adherence_vectors(values, reference, flags, tolerance=tolerance)
    flag_rows = np.broadcast_to(flags, adherence.shape)
    pcc = _pearson_rows(flag_rows, adherence)
    q = 1.0 - np.mean(
        np.abs(values[:, active] - values[overlap_reference_index, active])
        > tolerance,
        axis=1,
    )
    below_reference = values[:, active] <= reference[active]
    linf = np.max(
        np.abs(values[:, active] * below_reference - reference[active] * below_reference),
        axis=1,
    )
    return pd.DataFrame(
        {"timestep": timesteps, "pcc": pcc, "q": q, "linf": linf}
    )



def scale_ipd_pcc(pcc: np.ndarray | float, *, reference: float = 0.4304) -> np.ndarray:
    """Apply the Figure 4 presentation scaling with unit geometric gain.

    The empirical display reference maps to zero and PCC equal to one maps
    to one. Values below the display reference remain negative.
    Callers retain the raw PCC for downstream statistical analyses.
    """
    if not -1 <= reference < 1:
        raise ValueError("the display reference must be in [-1, 1)")
    return (np.asarray(pcc, dtype=float) - reference) / (1 - reference)

def pairwise_ipd_pcc(
    values: np.ndarray,
    reference: np.ndarray,
    flags: np.ndarray,
    *,
    tolerance: float = 0.1,
) -> np.ndarray:
    """Return the pairwise PCC matrix of binarized IPD adherence vectors."""

    binary = adherence_vectors(values, reference, flags, tolerance=tolerance)
    centred = binary - np.mean(binary, axis=1, keepdims=True)
    norms = np.linalg.norm(centred, axis=1)
    denominator = np.outer(norms, norms)
    with np.errstate(divide="ignore", invalid="ignore"):
        return (centred @ centred.T) / denominator


def constraint_vector_to_matrix(
    vector: np.ndarray,
    n_chromosome_types: int,
) -> np.ndarray:
    """Map the legacy IPD vector onto its symmetric chromosome/lamina matrix.

    The vector enumerates the upper triangle of a matrix with one extra lamina
    row/column, except for the final lamina-lamina diagonal. This is the index
    mapping used for the block matrices written by ``analyse_IPD_tbs.py``.
    """

    vector = np.asarray(vector)
    expected = constraint_count(n_chromosome_types)
    if vector.ndim != 1 or len(vector) != expected:
        raise ValueError(f"constraint vector must have length {expected}")
    size = n_chromosome_types + 1
    matrix = np.zeros((size, size), dtype=vector.dtype)
    pairs = [
        (row, column)
        for row in range(size)
        for column in range(row, size)
        if not (row == size - 1 and column == size - 1)
    ]
    for value, (row, column) in zip(vector, pairs):
        matrix[row, column] = value
        matrix[column, row] = value
    return matrix


def average_metric_tables(
    tables: Sequence[pd.DataFrame],
    *,
    time_column: str = "timestep",
) -> pd.DataFrame:
    """Average aligned IPD tables and retain per-observable uncertainty/count."""

    if not tables:
        raise ValueError("at least one metric table is required")
    observables = ["pcc", "q", "linf"]
    pieces: list[pd.DataFrame] = []
    for replicate, table in enumerate(tables):
        missing = {time_column, *observables}.difference(table.columns)
        if missing:
            raise KeyError(f"replicate {replicate} lacks columns {sorted(missing)}")
        piece = table[[time_column, *observables]].copy()
        piece["replicate"] = replicate
        pieces.append(piece)
    combined = pd.concat(pieces, ignore_index=True)
    grouped = combined.groupby(time_column, sort=True)[observables]
    mean = grouped.mean().add_suffix("_mean")
    std = grouped.std(ddof=0).add_suffix("_std")
    count = grouped.count().min(axis=1).rename("n_replicates")
    return pd.concat([mean, std, count], axis=1).reset_index()
