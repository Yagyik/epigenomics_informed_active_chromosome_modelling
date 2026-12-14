"""Core spatial intermingling calculations."""

from __future__ import annotations

import numpy as np

from chromosome_analysis.models import Configuration


def decompaction_matrix(configuration: Configuration) -> np.ndarray:
    """Return normalized centre-to-domain distances by chromosome and domain."""

    matrix = np.zeros(
        (configuration.nchrom, configuration.npatch + 1), dtype=np.float64
    )
    for chromosome_id, chromosome in enumerate(configuration.chromarr):
        active_count = chromosome.active_patch_count
        for domain_id in range(1, active_count + 1):
            displacement = np.asarray(
                [
                    chromosome.patchx[domain_id] - chromosome.chrcentx,
                    chromosome.patchy[domain_id] - chromosome.chrcenty,
                    chromosome.patchz[domain_id] - chromosome.chrcentz,
                ]
            )
            denominator = chromosome.chrrad + chromosome.patchrad[domain_id]
            if denominator <= 0:
                raise ValueError(
                    f"chromosome {chromosome_id}, domain {domain_id} has "
                    "non-positive combined radius"
                )
            matrix[chromosome_id, domain_id] = np.linalg.norm(displacement) / denominator
    return matrix


def intermingling_tensor(
    configuration: Configuration,
    interaction_matrix: np.ndarray,
    separation_scale: float,
    interaction_threshold: float,
    *,
    manuscript_compatible: bool = True,
) -> np.ndarray:
    """Return interaction strength and sigmoid proximity for domain pairs."""

    if separation_scale <= 0:
        raise ValueError("separation_scale must be positive")
    expected_size = configuration.nchrom * (configuration.npatch + 1)
    if interaction_matrix.shape != (expected_size, expected_size):
        raise ValueError(
            f"interaction matrix has shape {interaction_matrix.shape}; expected "
            f"({expected_size}, {expected_size})"
        )

    tensor = np.zeros(
        (
            configuration.nchrom,
            configuration.nchrom,
            configuration.npatch + 1,
            configuration.npatch + 1,
            2,
        ),
        dtype=np.float64,
    )
    chromosome_stop = configuration.nchrom - 1 if manuscript_compatible else configuration.nchrom
    domains: dict[tuple[int, int], tuple[np.ndarray, float]] = {}
    for chromosome_id in range(chromosome_stop):
        chromosome = configuration.chromarr[chromosome_id]
        # The source loops over the configured domain count, not patchlist[0].
        for domain_id in range(1, configuration.npatch + 1):
            domains[(chromosome_id, domain_id)] = (
                np.asarray(
                    [
                        chromosome.patchx[domain_id],
                        chromosome.patchy[domain_id],
                        chromosome.patchz[domain_id],
                    ]
                ),
                float(chromosome.patchrad[domain_id]),
            )

    for (chromosome_a, domain_a), (position_a, radius_a) in domains.items():
        for (chromosome_b, domain_b), (position_b, radius_b) in domains.items():
            if chromosome_a == chromosome_b and domain_a == domain_b:
                continue
            distance = np.linalg.norm(position_a - position_b)
            domain_radius = separation_scale * (radius_a + radius_b)
            global_a = int(configuration.chromarr[chromosome_a].patchlist[domain_a])
            global_b = int(configuration.chromarr[chromosome_b].patchlist[domain_b])
            strength = interaction_matrix[global_a, global_b]
            exponent = np.clip((distance - 2.0 * domain_radius) * 10.0, -700.0, 700.0)
            proximity = 1.0 / (1.0 + np.exp(exponent))
            tensor[chromosome_a, chromosome_b, domain_a, domain_b, 0] = strength
            tensor[chromosome_a, chromosome_b, domain_a, domain_b, 1] = proximity

    # Retained in the signature for semantic parity with the source code: the
    # threshold classified rows for a discarded DataFrame but did not alter the
    # returned tensor.
    _ = interaction_threshold
    return tensor


def contact_matrix(
    configuration: Configuration,
    separation_cutoff: float,
    decay: float,
    *,
    manuscript_compatible: bool = True,
) -> np.ndarray:
    """Aggregate smooth inter-chromosome domain contacts by chromosome type."""

    if separation_cutoff <= 0 or decay <= 0:
        raise ValueError("separation_cutoff and decay must be positive")
    ntypes = configuration.nchrom // 2
    matrix = np.zeros((ntypes, ntypes), dtype=np.float64)

    for chromosome_a_id in range(configuration.nchrom - 1):
        chromosome_a = configuration.chromarr[chromosome_a_id]
        for chromosome_b_id in range(chromosome_a_id + 1, configuration.nchrom):
            chromosome_b = configuration.chromarr[chromosome_b_id]
            if chromosome_a.chrtype == chromosome_b.chrtype:
                continue
            end_a = chromosome_a.active_patch_count + (0 if manuscript_compatible else 1)
            end_b = chromosome_b.active_patch_count + (0 if manuscript_compatible else 1)
            for domain_a in range(1, end_a):
                position_a = np.asarray(
                    [
                        chromosome_a.patchx[domain_a],
                        chromosome_a.patchy[domain_a],
                        chromosome_a.patchz[domain_a],
                    ]
                )
                for domain_b in range(1, end_b):
                    position_b = np.asarray(
                        [
                            chromosome_b.patchx[domain_b],
                            chromosome_b.patchy[domain_b],
                            chromosome_b.patchz[domain_b],
                        ]
                    )
                    separation = np.linalg.norm(position_b - position_a)
                    value = 0.5 - 0.5 * np.tanh(
                        (separation - separation_cutoff)
                        / (decay * separation_cutoff)
                    )
                    matrix[chromosome_a.chrtype, chromosome_b.chrtype] += value
                    matrix[chromosome_b.chrtype, chromosome_a.chrtype] += value
    return matrix


def mean_contact_matrix(contact_series: np.ndarray) -> np.ndarray:
    """Average a time/replicate series of contact matrices over axis zero."""

    if contact_series.ndim < 3 or contact_series.shape[0] == 0:
        raise ValueError("contact_series must contain at least one matrix")
    return np.mean(contact_series, axis=0)

