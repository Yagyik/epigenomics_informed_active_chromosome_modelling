"""Tidy geometry and hull tables for public workflows."""

from __future__ import annotations

from collections.abc import Iterable, Sequence

import numpy as np
import pandas as pd

from chromosome_analysis.geometry.hulls import augment_chromosome_points
from chromosome_analysis.geometry.metrics import calculate_geometry
from chromosome_analysis.models import Configuration


GEOMETRY_COLUMNS = (
    "timestep",
    "r1",
    "r2",
    "r3",
    "radius_of_gyration",
    "shape_anisotropy",
    "asphericity",
    "centrality",
    "decompaction",
    "orientation_degrees",
)


def geometry_table(
    configurations: Iterable[Configuration],
    *,
    from_hull: bool = False,
) -> pd.DataFrame:
    """Calculate one tidy geometry row per snapshot and chromosome."""

    rows: list[dict[str, float | int]] = []
    for configuration in configurations:
        for chromosome in configuration.chromarr:
            values = calculate_geometry(
                chromosome, configuration.axes, from_hull=from_hull
            )
            row: dict[str, float | int] = dict(zip(GEOMETRY_COLUMNS, values))
            row["timestep"] = int(row["timestep"])
            row["chromosome_id"] = int(chromosome.chrid)
            row["chromosome_type"] = int(chromosome.chrtype)
            rows.append(row)
    return pd.DataFrame(
        rows,
        columns=["timestep", "chromosome_id", "chromosome_type", *GEOMETRY_COLUMNS[1:]],
    )


def expand_diploid_pair(
    chromosome_type_a: int,
    chromosome_type_b: int,
    *,
    nchrom: int = 46,
) -> tuple[int, int, int, int]:
    """Return concrete IDs for both homologs of two zero-based chromosome types."""

    if nchrom <= 0 or nchrom % 2:
        raise ValueError("nchrom must be positive and even")
    half = nchrom // 2
    if not (0 <= chromosome_type_a < half and 0 <= chromosome_type_b < half):
        raise ValueError(f"chromosome types must be in [0, {half})")
    return (
        chromosome_type_a,
        chromosome_type_b,
        chromosome_type_a + half,
        chromosome_type_b + half,
    )


def chromosome_pair_hull_tables(
    configuration: Configuration,
    concrete_chromosome_ids: Sequence[int],
    *,
    include_surface: bool = True,
    real_surface: int | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Return hull support points, triangle faces, and optional nucleus points.

    The tables are renderer-neutral inputs for the chromosome-pair panels.
    Figure 3g uses concrete IDs ``[1, 20, 24, 43]`` and Figure 3h uses
    ``[18, 20, 41, 43]``.  IDs are zero-based, matching the generating
    notebook and configuration reader.
    """

    if not concrete_chromosome_ids:
        raise ValueError("at least one concrete chromosome ID is required")
    if len(set(int(value) for value in concrete_chromosome_ids)) != len(
        concrete_chromosome_ids
    ):
        raise ValueError("concrete chromosome IDs must be unique")

    point_rows: list[pd.DataFrame] = []
    face_rows: list[pd.DataFrame] = []
    for chromosome_id in concrete_chromosome_ids:
        chromosome_id = int(chromosome_id)
        if not 0 <= chromosome_id < configuration.nchrom:
            raise IndexError(f"chromosome ID {chromosome_id} is outside configuration")
        chromosome = configuration.chromarr[chromosome_id]
        augmented = augment_chromosome_points(chromosome)
        from scipy.spatial import ConvexHull

        hull = ConvexHull(augmented[:, :3])
        point_table = pd.DataFrame(
            augmented,
            columns=["x", "y", "z", "display_radius", "point_type", "decompaction"],
        )
        point_table.insert(0, "point_id", np.arange(len(point_table), dtype=np.int64))
        point_table.insert(0, "chromosome_type", int(chromosome.chrtype))
        point_table.insert(0, "chromosome_id", chromosome_id)
        point_table.insert(0, "timestep", int(configuration.timestep))
        point_rows.append(point_table)

        faces = np.asarray(sorted({tuple(sorted(face)) for face in hull.simplices}))
        face_table = pd.DataFrame(faces, columns=["point_i", "point_j", "point_k"])
        face_table.insert(0, "face_id", np.arange(len(face_table), dtype=np.int64))
        face_table.insert(0, "chromosome_type", int(chromosome.chrtype))
        face_table.insert(0, "chromosome_id", chromosome_id)
        face_table.insert(0, "timestep", int(configuration.timestep))
        face_rows.append(face_table)

    if include_surface:
        limit = configuration.nsurf if real_surface is None else int(real_surface)
        if not 1 <= limit <= configuration.nsurf:
            raise ValueError(f"real_surface must be in [1, {configuration.nsurf}]")
        surface = pd.DataFrame(
            {
                "timestep": int(configuration.timestep),
                "surface_id": configuration.surfid[:limit],
                "x": configuration.surfx[:limit],
                "y": configuration.surfy[:limit],
                "z": configuration.surfz[:limit],
            }
        )
    else:
        surface = pd.DataFrame(columns=["timestep", "surface_id", "x", "y", "z"])
    return (
        pd.concat(point_rows, ignore_index=True),
        pd.concat(face_rows, ignore_index=True),
        surface,
    )
