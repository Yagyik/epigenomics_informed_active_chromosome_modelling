
from __future__ import annotations

from collections.abc import Mapping, Sequence

import numpy as np
import pandas as pd


def phase_table(
    traces: Sequence[pd.DataFrame],
    parameters: Sequence[Mapping[str, object]],
    *,
    observable: str,
    tail_rows: int,
    replicate_column: str = "replicate",
    transform: str = "identity",
) -> pd.DataFrame:
    """Reduce per-run traces to phase cells in tidy long form.

    Each trace must correspond to the mapping at the same index.  Rows are
    pooled exactly as in the saved phase notebooks: the final ``tail_rows``
    from all replicates at a condition contribute to the cell mean/std.
    ``transform='one_minus'`` supplies the displayed PCC decorrelation value
    while retaining the untransformed mean and standard deviation.
    """

    if len(traces) != len(parameters) or not traces:
        raise ValueError("traces and parameters must be non-empty and equally sized")
    if tail_rows <= 0:
        raise ValueError("tail_rows must be positive")
    if transform not in {"identity", "one_minus"}:
        raise ValueError("transform must be 'identity' or 'one_minus'")

    records: list[dict[str, object]] = []
    parameter_names: list[str] = []
    for index, (trace, parameter) in enumerate(zip(traces, parameters)):
        if observable not in trace.columns:
            raise KeyError(f"trace {index} lacks observable {observable!r}")
        if index == 0:
            parameter_names = list(parameter)
            if not parameter_names:
                raise ValueError("each trace requires at least one phase parameter")
        elif list(parameter) != parameter_names:
            raise ValueError("all parameter mappings must have the same ordered keys")
        values = trace[observable].tail(tail_rows).to_numpy(dtype=np.float64)
        values = values[np.isfinite(values)]
        if len(values) == 0:
            continue
        record: dict[str, object] = dict(parameter)
        record.update(
            {
                "observable": observable,
                "mean": float(np.mean(values)),
                "std": float(np.std(values)),
                "n_samples": int(len(values)),
                "source_index": index,
            }
        )
        if replicate_column in trace.columns:
            record["n_replicates"] = int(trace[replicate_column].nunique())
        else:
            record["n_replicates"] = 1
        records.append(record)

    result = pd.DataFrame(records)
    if result.empty:
        return pd.DataFrame(
            columns=[
                *parameter_names,
                "observable",
                "mean",
                "std",
                "n_samples",
                "n_replicates",
                "source_index",
                "display_mean",
            ]
        )
    result["display_mean"] = (
        1.0 - result["mean"] if transform == "one_minus" else result["mean"]
    )
    return result


def combine_phase_cells(
    phase_cells: pd.DataFrame,
    *,
    group_columns: Sequence[str],
) -> pd.DataFrame:
    """Pool duplicate condition cells using sample-count weighted moments."""

    required = {*group_columns, "mean", "std", "n_samples"}
    missing = required.difference(phase_cells.columns)
    if missing:
        raise KeyError(f"phase table lacks columns {sorted(missing)}")
    rows: list[dict[str, object]] = []
    for keys, group in phase_cells.groupby(list(group_columns), sort=True, dropna=False):
        if not isinstance(keys, tuple):
            keys = (keys,)
        count = group["n_samples"].to_numpy(dtype=np.float64)
        means = group["mean"].to_numpy(dtype=np.float64)
        variances = group["std"].to_numpy(dtype=np.float64) ** 2
        total = float(np.sum(count))
        pooled_mean = float(np.sum(count * means) / total)
        pooled_variance = float(
            np.sum(count * (variances + (means - pooled_mean) ** 2)) / total
        )
        row = dict(zip(group_columns, keys))
        row.update(
            mean=pooled_mean,
            std=float(np.sqrt(pooled_variance)),
            n_samples=int(total),
            n_sources=int(len(group)),
        )
        rows.append(row)
    return pd.DataFrame(rows)


def pivot_phase_table(
    phase_cells: pd.DataFrame,
    *,
    x: str,
    y: str,
    value: str = "display_mean",
) -> pd.DataFrame:
    """Pivot a tidy phase table into the matrix consumed by heatmap tools."""

    required = {x, y, value}
    missing = required.difference(phase_cells.columns)
    if missing:
        raise KeyError(f"phase table lacks columns {sorted(missing)}")
    if phase_cells.duplicated([x, y]).any():
        raise ValueError("phase table contains duplicate x/y cells; combine them first")
    return phase_cells.pivot(index=y, columns=x, values=value).sort_index().sort_index(axis=1)


def threshold_phase_table(
    phase_cells: pd.DataFrame,
    threshold: float,
    *,
    value: str = "mean",
    below: int = 0,
    above: int = 1,
) -> pd.DataFrame:
    """Add a binary regime column using the phase notebooks' strict threshold."""

    if value not in phase_cells.columns:
        raise KeyError(value)
    result = phase_cells.copy()
    result["regime"] = np.where(result[value] < threshold, below, above)
    return result
