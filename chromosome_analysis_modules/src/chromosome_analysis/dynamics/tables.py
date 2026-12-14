"""Tidy raw and replicate-averaged dynamics tables."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np
import pandas as pd

from chromosome_analysis.dynamics.msd import displacements, split_msd
from chromosome_analysis.models import Configuration


MSD_COLUMNS = (
    "all_particles",
    "chromosome_centres",
    "domains",
    "lamina_domains",
)


def msd_table(
    configurations: Sequence[Configuration],
    *,
    time_scale: float = 1.0,
) -> pd.DataFrame:
    """Return MSD components relative to the first supplied configuration."""

    if not configurations:
        raise ValueError("at least one configuration is required")
    if time_scale <= 0:
        raise ValueError("time_scale must be positive")
    reference = configurations[0]
    displacement_series = np.stack(
        [displacements(reference, configuration) for configuration in configurations]
    )
    components = split_msd(reference, displacement_series)
    return pd.DataFrame(
        {
            "timestep": [configuration.timestep for configuration in configurations],
            "time": [
                (configuration.timestep - reference.timestep) * time_scale
                for configuration in configurations
            ],
            **{name: values for name, values in zip(MSD_COLUMNS, components)},
        }
    )


def concatenate_replicate_tables(
    tables: Sequence[pd.DataFrame],
    *,
    replicate_ids: Sequence[str | int] | None = None,
) -> pd.DataFrame:
    """Add stable replicate IDs and concatenate raw time-series tables."""

    if not tables:
        raise ValueError("at least one table is required")
    if replicate_ids is None:
        replicate_ids = tuple(range(len(tables)))
    if len(replicate_ids) != len(tables) or len(set(replicate_ids)) != len(tables):
        raise ValueError("replicate_ids must be unique and match the table count")
    pieces: list[pd.DataFrame] = []
    for replicate_id, table in zip(replicate_ids, tables):
        piece = table.copy()
        piece.insert(0, "replicate", replicate_id)
        pieces.append(piece)
    return pd.concat(pieces, ignore_index=True)


def average_time_series(
    raw_table: pd.DataFrame,
    *,
    time_column: str,
    value_columns: Sequence[str],
    replicate_column: str = "replicate",
) -> pd.DataFrame:
    """Average values by exact time and expose population std and sample count."""

    required = {time_column, replicate_column, *value_columns}
    missing = required.difference(raw_table.columns)
    if missing:
        raise KeyError(f"time-series table lacks columns {sorted(missing)}")
    grouped = raw_table.groupby(time_column, sort=True)[list(value_columns)]
    mean = grouped.mean().add_suffix("_mean")
    std = grouped.std(ddof=0).add_suffix("_std")
    n_samples = grouped.count().min(axis=1).rename("n_samples")
    n_replicates = raw_table.groupby(time_column, sort=True)[replicate_column].nunique()
    n_replicates.name = "n_replicates"
    return pd.concat([mean, std, n_samples, n_replicates], axis=1).reset_index()
