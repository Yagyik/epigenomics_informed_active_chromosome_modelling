
from __future__ import annotations

from typing import NamedTuple

import numpy as np

from chromosome_analysis.geometry.hulls import chromosome_hull
from chromosome_analysis.models import Chromosome, Configuration


class GeometryResult(NamedTuple):
    timestep: int
    r1: float
    r2: float
    r3: float
    radius_of_gyration: float
    shape_anisotropy: float
    asphericity: float
    centrality: float
    decompaction: float
    orientation_degrees: float


def calculate_geometry(
    chromosome: Chromosome,
    axes: tuple[float, float, float],
    *,
    from_hull: bool = False,
) -> GeometryResult:

    active_count = chromosome.active_patch_count
    if active_count <= 0:
        raise ValueError("geometry requires at least one active chromosome domain")

    if from_hull:
        hull, points = chromosome_hull(chromosome)
        coordinates = points[hull.vertices]
        denominator = len(hull.vertices)
    else:
        coordinates = np.zeros((active_count + 1, 3), dtype=np.float64)
        coordinates[0] = (
            chromosome.chrcentx,
            chromosome.chrcenty,
            chromosome.chrcentz,
        )
        coordinates[1:] = np.column_stack(
            (
                chromosome.patchx[1 : active_count + 1],
                chromosome.patchy[1 : active_count + 1],
                chromosome.patchz[1 : active_count + 1],
            )
        )
        denominator = active_count + 1

    centre = np.mean(coordinates, axis=0)
    centred = coordinates - centre
    gyration_tensor = centred.T @ centred / denominator
    eigenvalues, eigenvectors = np.linalg.eigh(gyration_tensor)

    eigenvalue_sum = float(np.sum(eigenvalues))
    if eigenvalue_sum <= 0:
        raise ValueError("degenerate chromosome coordinates have zero gyration")

    # The extra denominator and eigenvector row reproduce the figure-generating
    # implementation; do not replace them without updating regression baselines.
    radius_of_gyration = float(np.sqrt(eigenvalue_sum / denominator))
    shape_anisotropy = float(
        1.5 * np.sum(eigenvalues**2) / eigenvalue_sum**2 - 0.5
    )
    asphericity = float(1.5 * eigenvalues[2] - 0.5 * radius_of_gyration**2)

    ella, ellb, ellc = axes
    if min(ella, ellb, ellc) <= 0:
        raise ValueError("all confinement axes must be positive")
    centrality = float(
        1.0
        - np.sqrt(
            (chromosome.chrcentx / ella) ** 2
            + (chromosome.chrcenty / ellb) ** 2
            + (chromosome.chrcentz / ellc) ** 2
        )
    )

    chromosome_centre = np.asarray(
        [chromosome.chrcentx, chromosome.chrcenty, chromosome.chrcentz]
    )
    domain_coordinates = np.column_stack(
        (
            chromosome.patchx[1 : active_count + 1],
            chromosome.patchy[1 : active_count + 1],
            chromosome.patchz[1 : active_count + 1],
        )
    )
    if chromosome.chrrad <= 0:
        raise ValueError("chromosome radius must be positive")
    decompaction = float(
        np.mean(np.linalg.norm(domain_coordinates - chromosome_centre, axis=1))
        / chromosome.chrrad
    )

    orientation_vector = eigenvectors[2]
    cosine = float(
        np.dot(orientation_vector, np.asarray([1.0, 0.0, 0.0]))
        / np.linalg.norm(orientation_vector)
    )
    orientation = float(np.degrees(abs(np.arccos(np.clip(cosine, -1.0, 1.0)))))

    return GeometryResult(
        chromosome.timestep,
        float(np.sqrt(3.0 * eigenvalues[2])),
        float(np.sqrt(3.0 * eigenvalues[1])),
        float(np.sqrt(3.0 * eigenvalues[0])),
        radius_of_gyration,
        shape_anisotropy,
        asphericity,
        centrality,
        decompaction,
        orientation,
    )


def calculate_all_geometries(
    configuration: Configuration,
    *,
    from_hull: bool = False,
) -> np.ndarray:
    """Return one geometry row per chromosome in configuration order."""

    rows = [
        calculate_geometry(chromosome, configuration.axes, from_hull=from_hull)
        for chromosome in configuration.chromarr
    ]
    return np.asarray(rows, dtype=np.float64)

