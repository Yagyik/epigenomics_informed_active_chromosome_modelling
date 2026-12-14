"""Tidy spatial tables generated directly from configurations."""

from __future__ import annotations

from collections.abc import Iterable

import numpy as np
import pandas as pd

from chromosome_analysis.intermingling.core import contact_matrix, decompaction_matrix
from chromosome_analysis.models import Configuration


def decompaction_table(configurations: Iterable[Configuration]) -> pd.DataFrame:
    """Return per-domain decompaction values for a configuration series."""

    rows: list[dict[str, float | int]] = []
    for configuration in configurations:
        values = decompaction_matrix(configuration)
        for chromosome_id, chromosome in enumerate(configuration.chromarr):
            for domain_id in range(1, chromosome.active_patch_count + 1):
                rows.append(
                    {
                        "timestep": int(configuration.timestep),
                        "chromosome_id": chromosome_id,
                        "chromosome_type": int(chromosome.chrtype),
                        "domain_id": domain_id,
                        "points_to": int(chromosome.patchpointer[domain_id]),
                        "decompaction": float(values[chromosome_id, domain_id]),
                    }
                )
    return pd.DataFrame(rows)


def contact_table(
    configurations: Iterable[Configuration],
    *,
    separation_cutoff: float,
    decay: float,
    manuscript_compatible: bool = True,
) -> pd.DataFrame:
    """Return tidy type-pair contact matrices for a configuration series."""

    rows: list[dict[str, float | int]] = []
    for configuration in configurations:
        matrix = contact_matrix(
            configuration,
            separation_cutoff,
            decay,
            manuscript_compatible=manuscript_compatible,
        )
        for chromosome_a, chromosome_b in np.ndindex(matrix.shape):
            rows.append(
                {
                    "timestep": int(configuration.timestep),
                    "chromosome_type_a": chromosome_a,
                    "chromosome_type_b": chromosome_b,
                    "contact": float(matrix[chromosome_a, chromosome_b]),
                }
            )
    return pd.DataFrame(rows)
