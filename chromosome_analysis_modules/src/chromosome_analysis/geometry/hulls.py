
from __future__ import annotations

import numpy as np
from scipy.spatial import ConvexHull

from chromosome_analysis.models import Chromosome, Configuration


def augment_chromosome_points(chromosome: Chromosome) -> np.ndarray:
    """Expand each chromosome sphere/domain to seven hull-support points."""

    active_count = chromosome.active_patch_count
    if not 0 <= active_count <= chromosome.npatch:
        raise ValueError(
            f"active patch count {active_count} is outside [0, {chromosome.npatch}]"
        )
    if chromosome.chrrad <= 0:
        raise ValueError("chromosome radius must be positive")

    points = np.zeros((7 * (active_count + 1), 6), dtype=np.float64)
    offsets = np.asarray(
        [
            [0.0, 0.0, 0.0],
            [-1.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, -1.0],
            [0.0, 0.0, 1.0],
        ],
        dtype=np.float64,
    )

    for domain_id in range(active_count + 1):
        if domain_id == 0:
            position = np.asarray(
                [chromosome.chrcentx, chromosome.chrcenty, chromosome.chrcentz],
                dtype=np.float64,
            )
            radius = chromosome.chrrad
            point_type = 0.0
            decompaction = 0.0
        else:
            position = np.asarray(
                [
                    chromosome.patchx[domain_id],
                    chromosome.patchy[domain_id],
                    chromosome.patchz[domain_id],
                ],
                dtype=np.float64,
            )
            radius = float(chromosome.patchrad[domain_id])
            point_type = 1.0 if domain_id < active_count else 2.0
            decompaction = float(np.linalg.norm(position - np.asarray(
                [chromosome.chrcentx, chromosome.chrcenty, chromosome.chrcentz]
            )) / chromosome.chrrad)

        block = slice(7 * domain_id, 7 * (domain_id + 1))
        points[block, :3] = position + radius * offsets
        points[block, 3] = 0.0005 * radius
        points[7 * domain_id, 3] = radius
        points[block, 4] = point_type
        points[block, 5] = decompaction

    return points


def chromosome_hull(chromosome: Chromosome) -> tuple[ConvexHull, np.ndarray]:
    """Return the chromosome convex hull and its augmented XYZ point array."""

    xyz = augment_chromosome_points(chromosome)[:, :3]
    return ConvexHull(xyz), xyz


def membrane_hull(
    configuration: Configuration,
    real_surface: int = 2500,
) -> tuple[ConvexHull, np.ndarray]:
    """Return the inward-shifted membrane hull used in the legacy analysis."""

    if not 1 <= real_surface <= configuration.nsurf:
        raise ValueError(
            f"real_surface must be in [1, {configuration.nsurf}], got {real_surface}"
        )
    surface_points = np.column_stack(
        (
            configuration.surfx[:real_surface],
            configuration.surfy[:real_surface],
            configuration.surfz[:real_surface],
        )
    )
    axes = np.asarray(configuration.axes, dtype=np.float64)
    axis_norm = np.linalg.norm(axes)
    if axis_norm == 0:
        raise ValueError("membrane axes must not all be zero")
    shift = axes * configuration.surfrad / axis_norm
    shifted = surface_points - np.sign(surface_points) * shift
    shifted_with_legacy_anchor = np.vstack((surface_points[0], shifted))
    return ConvexHull(shifted_with_legacy_anchor), shifted_with_legacy_anchor


def compute_hull_single_chrom(chromosome: Chromosome) -> tuple[ConvexHull, np.ndarray]:
    """Snake-case compatibility name for the legacy hull routine."""

    return chromosome_hull(chromosome)


def compute_hull_membrane(
    configuration: Configuration,
    real_surface: int = 2500,
) -> tuple[ConvexHull, np.ndarray]:
    """Snake-case compatibility name for the legacy membrane routine."""

    return membrane_hull(configuration, real_surface=real_surface)

