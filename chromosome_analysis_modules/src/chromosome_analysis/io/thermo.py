"""Reader for compact ``Conf-thermo.dat`` simulation time series."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd


THERMO_COLUMNS = (
    "timestep",
    "intermingling_energy",
    "potential_energy",
    "kinetic_energy",
    "ella",
    "ellb",
    "ellc",
    "current_sigma_x",
    "current_sigma_z",
    "sigma_theta",
    "active_accumulation",
)


def read_thermo(
    path: str | Path,
    *,
    step_multiple: int | None = None,
    drop_backtracking: bool = True,
) -> pd.DataFrame:
    """Read a thermodynamic trace into named columns.

    ``step_multiple`` implements the old log-binning script's timestep filter.
    ``drop_backtracking`` retains only records whose timestep is no smaller than
    the last accepted record, protecting analysis of append/restart files.
    """

    if step_multiple is not None and step_multiple <= 0:
        raise ValueError("step_multiple must be positive")
    thermo_path = Path(path).expanduser()
    values = np.loadtxt(thermo_path, dtype=np.float64, ndmin=2)
    if values.shape[1] != len(THERMO_COLUMNS):
        raise ValueError(
            f"{thermo_path}: expected {len(THERMO_COLUMNS)} columns, "
            f"found {values.shape[1]}"
        )
    table = pd.DataFrame(values, columns=THERMO_COLUMNS)
    table["timestep"] = table["timestep"].astype(np.int64)
    table["active_accumulation"] = table["active_accumulation"].astype(np.int64)

    if step_multiple is not None:
        table = table.loc[table["timestep"] % step_multiple == 0]
    if drop_backtracking and not table.empty:
        accepted = np.zeros(len(table), dtype=bool)
        previous = -np.inf
        for index, timestep in enumerate(table["timestep"].to_numpy()):
            if timestep >= previous:
                accepted[index] = True
                previous = timestep
        table = table.loc[accepted]
    return table.reset_index(drop=True)

