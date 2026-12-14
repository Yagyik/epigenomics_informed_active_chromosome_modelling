
from __future__ import annotations

from collections.abc import Sequence
import math

import numpy as np
import pandas as pd


def log_bin_replicates(
    traces: Sequence[pd.DataFrame],
    *,
    value_column: str = "intermingling_energy",
    time_column: str = "timestep",
    n_bins: int,
    log_base: float,
    sampling_step: int,
) -> pd.DataFrame:
    """Average replicates into logarithmic bins."""

    if not traces:
        raise ValueError("at least one trace is required")
    if n_bins <= 0 or log_base <= 1 or sampling_step <= 0:
        raise ValueError("n_bins and sampling_step must be positive; log_base must exceed 1")

    times: list[np.ndarray] = []
    values: list[np.ndarray] = []
    for index, trace in enumerate(traces):
        missing = {time_column, value_column}.difference(trace.columns)
        if missing:
            raise KeyError(f"trace {index} lacks columns {sorted(missing)}")
        selected = trace.loc[trace[time_column] % sampling_step == 0]
        if selected.empty:
            raise ValueError(f"trace {index} has no rows at sampling_step={sampling_step}")
        times.append(selected[time_column].to_numpy(dtype=float))
        values.append(selected[value_column].to_numpy(dtype=float))

    maximum_length = max(len(value) for value in values)
    minimum_length = min(len(value) for value in values)
    start = float(times[0][0])
    # Reproduce the legacy growing-denominator mean-time array to establish the
    # final time used for logarithmic bin widths.
    time_sum = np.zeros(maximum_length, dtype=float)
    time_count = np.zeros(maximum_length, dtype=float)
    for time in times:
        time_sum[: len(time)] += time
        time_count[: len(time)] += 1.0
    average_time = np.divide(
        time_sum,
        time_count,
        out=np.zeros_like(time_sum),
        where=time_count > 0,
    )
    stop = float(average_time[-1])
    if stop <= start:
        raise ValueError("trace duration must be positive")
    logarithmic_width = math.log(stop - start, log_base) / n_bins
    if logarithmic_width <= 0:
        raise ValueError("trace is too short for the requested logarithmic scale")

    aligned = np.vstack([value[:minimum_length] for value in values])
    pointwise_std = np.std(aligned, axis=0)
    replicate_sums = np.zeros((len(values), n_bins), dtype=float)
    replicate_counts = np.zeros((len(values), n_bins), dtype=float)
    std_sums = np.zeros(n_bins, dtype=float)
    std_counts = np.zeros(n_bins, dtype=float)

    def bin_index(sample_index: int) -> int:
        if sample_index == 0:
            return 0
        return int(
            math.log(sample_index * sampling_step, log_base) / logarithmic_width
        )

    for replicate, value in enumerate(values):
        for sample_index, sample in enumerate(value):
            target = bin_index(sample_index)
            if target < n_bins:
                replicate_sums[replicate, target] += sample
                replicate_counts[replicate, target] += 1.0
    for sample_index, sample_std in enumerate(pointwise_std):
        target = bin_index(sample_index)
        if target < n_bins:
            std_sums[target] += sample_std
            std_counts[target] += 1.0

    with np.errstate(divide="ignore", invalid="ignore"):
        replicate_means = replicate_sums / replicate_counts
        replicate_means[replicate_counts == 0] = np.nan
    contributing_replicates = np.sum(replicate_counts > 0, axis=0)
    means = np.divide(
        np.nansum(replicate_means, axis=0),
        contributing_replicates,
        out=np.full(n_bins, np.nan),
        where=contributing_replicates > 0,
    )
    std = np.divide(
        std_sums,
        std_counts,
        out=np.full(n_bins, np.nan),
        where=std_counts > 0,
    )
    centres = np.asarray(
        [
            start + log_base ** ((index + 0.5) * logarithmic_width)
            for index in range(n_bins)
        ]
    )
    keep = np.isfinite(means) & np.isfinite(std)
    return pd.DataFrame(
        {
            "time": centres[keep],
            "mean": means[keep],
            "std": std[keep],
            "n_replicates": contributing_replicates[keep],
        }
    )
