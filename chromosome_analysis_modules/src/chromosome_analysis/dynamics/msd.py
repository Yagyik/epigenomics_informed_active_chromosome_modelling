"""MSD and chromosome-overlap calculations used for SI Figures S10-S11."""

from __future__ import annotations

from typing import NamedTuple

import numpy as np

from chromosome_analysis.models import Configuration


class MSDComponents(NamedTuple):
    all_particles: np.ndarray
    chromosome_centres: np.ndarray
    domains: np.ndarray
    lamina_domains: np.ndarray


def chromosome_overlaps(configuration: Configuration) -> tuple[np.ndarray, float]:
    """Return directional normalized sphere overlap and mean total overlap."""

    n = configuration.nchrom
    matrix = np.zeros((n, n), dtype=np.float64)
    total = 0.0
    pair_count = 0
    for first in range(n - 1):
        chromosome_a = configuration.chromarr[first]
        position_a = np.asarray(
            [chromosome_a.chrcentx, chromosome_a.chrcenty, chromosome_a.chrcentz]
        )
        for second in range(first + 1, n):
            chromosome_b = configuration.chromarr[second]
            position_b = np.asarray(
                [chromosome_b.chrcentx, chromosome_b.chrcenty, chromosome_b.chrcentz]
            )
            separation = float(np.linalg.norm(position_b - position_a))
            if separation < chromosome_a.chrrad + chromosome_b.chrrad:
                if separation == 0:
                    raise ValueError(
                        f"chromosomes {first} and {second} have coincident centres"
                    )
                intersection = (
                    separation**2
                    - chromosome_a.chrrad**2
                    + chromosome_b.chrrad**2
                ) / (2.0 * separation)
                height_a = chromosome_a.chrrad - intersection
                height_b = chromosome_b.chrrad - (separation - intersection)
                overlap_a = abs(height_a / chromosome_a.chrrad)
                overlap_b = abs(height_b / chromosome_b.chrrad)
                matrix[first, second] = overlap_a
                matrix[second, first] = overlap_b
                total += overlap_a + overlap_b
            pair_count += 1
    return matrix, total / pair_count


def displacements(
    initial: Configuration,
    final: Configuration,
) -> np.ndarray:
    """Return centre/domain displacement vectors in legacy particle order."""

    if (initial.nchrom, initial.npatch) != (final.nchrom, final.npatch):
        raise ValueError(
            f"configuration mismatch at timesteps {initial.timestep} and {final.timestep}"
        )
    vectors = np.zeros(
        (initial.nchrom * (initial.npatch + 1), 3), dtype=np.float64
    )
    particle = 0
    for chromosome_id in range(initial.nchrom):
        initial_chromosome = initial.chromarr[chromosome_id]
        final_chromosome = final.chromarr[chromosome_id]
        if initial_chromosome.active_patch_count != final_chromosome.active_patch_count:
            raise ValueError(f"active domain count changed for chromosome {chromosome_id}")
        for domain_id in range(initial_chromosome.active_patch_count + 1):
            if domain_id == 0:
                old = np.asarray(
                    [
                        initial_chromosome.chrcentx,
                        initial_chromosome.chrcenty,
                        initial_chromosome.chrcentz,
                    ]
                )
                new = np.asarray(
                    [
                        final_chromosome.chrcentx,
                        final_chromosome.chrcenty,
                        final_chromosome.chrcentz,
                    ]
                )
            else:
                old = np.asarray(
                    [
                        initial_chromosome.patchx[domain_id],
                        initial_chromosome.patchy[domain_id],
                        initial_chromosome.patchz[domain_id],
                    ]
                )
                new = np.asarray(
                    [
                        final_chromosome.patchx[domain_id],
                        final_chromosome.patchy[domain_id],
                        final_chromosome.patchz[domain_id],
                    ]
                )
            vectors[particle] = new - old
            particle += 1
    if particle != vectors.shape[0]:
        raise ValueError(
            "MSD particle ordering requires every chromosome to have npatch active domains"
        )
    return vectors


def split_msd(
    reference: Configuration,
    displacement_series: np.ndarray,
) -> MSDComponents:
    """Split a displacement time series into centre/domain/lamina MSDs."""

    expected_particles = reference.nchrom * (reference.npatch + 1)
    if displacement_series.ndim != 3 or displacement_series.shape[1:] != (
        expected_particles,
        3,
    ):
        raise ValueError(
            "displacement_series must have shape "
            f"(time, {expected_particles}, 3)"
        )

    particle_types = np.zeros(expected_particles, dtype=np.int8)
    particle = 0
    for chromosome in reference.chromarr:
        if chromosome.active_patch_count != reference.npatch:
            raise ValueError(
                "MSD particle typing requires every chromosome to have npatch active domains"
            )
        for domain_id in range(chromosome.active_patch_count + 1):
            if domain_id == 0:
                particle_types[particle] = 0
            elif domain_id < chromosome.active_patch_count:
                particle_types[particle] = 1
            else:
                particle_types[particle] = 2
            particle += 1

    squared_displacement = np.sum(displacement_series**2, axis=2)
    return MSDComponents(
        np.mean(squared_displacement, axis=1),
        np.mean(squared_displacement[:, particle_types == 0], axis=1),
        np.mean(squared_displacement[:, particle_types == 1], axis=1),
        np.mean(squared_displacement[:, particle_types == 2], axis=1),
    )

