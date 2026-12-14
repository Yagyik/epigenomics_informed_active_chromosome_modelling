"""Pair-separation scores for the linear overdamped interaction network."""

import numpy as np
import pandas as pd


def pair_stability_scores(weights, radii, *, drag=None, include_contact_width=False,
                          margin="fixed", persistence="short"):
    """Return isolated-pair and collective crossover scores, up to a common drive scale.

    The short-persistence limit omits the common factor of persistence time.
    A finite persistence time uses independent unit-variance node velocities
    with an exponential time correlation.
    """
    weights = np.asarray(weights, dtype=float)
    radii = np.asarray(radii, dtype=float)
    drag = np.ones_like(radii) if drag is None else np.asarray(drag, dtype=float)
    if (radii.ndim != 1 or len(radii) < 2 or drag.shape != radii.shape
            or weights.shape != (len(radii), len(radii))):
        raise ValueError("Provide a square interaction matrix and one radius and drag per node")
    if (not all(np.isfinite(values).all() for values in (radii, drag, weights))
            or np.any(radii <= 0) or np.any(drag <= 0) or np.any(weights < 0)
            or not np.allclose(weights, weights.T, atol=1e-12, rtol=0)):
        raise ValueError("Expected finite symmetric nonnegative weights and positive radii and drags")
    width = radii[:, None] + radii[None, :]
    stiffness = weights / width**2 if include_contact_width else weights.copy()
    np.fill_diagonal(stiffness, 0)
    first, second = np.triu_indices(len(radii), k=1)
    margins = np.ones(len(first))
    if margin == "radius_fraction":
        margins = width[first, second]
    elif margin != "fixed":
        raise ValueError("margin must be fixed or radius_fraction")

    laplacian = np.diag(stiffness.sum(axis=1)) - stiffness
    inverse_drag_sqrt = 1 / np.sqrt(drag)
    rates, modes = np.linalg.eigh(inverse_drag_sqrt[:, None] * laplacian * inverse_drag_sqrt[None, :])
    tolerance = np.finfo(float).eps * len(rates) * np.max(np.abs(rates))
    if np.count_nonzero(rates > tolerance) != len(rates) - 1:
        raise ValueError("A connected network with one translational null mode is required")
    rates, modes = rates[1:], modes[:, 1:]
    physical_modes = inverse_drag_sqrt[:, None] * modes
    projected_drive = modes.T @ (drag[:, None] * modes)
    distance_projection = physical_modes[first] - physical_modes[second]
    pair_rates = stiffness[first, second] * (1 / drag[first] + 1 / drag[second])
    if persistence == "short":
        covariance = 2 * projected_drive / (rates[:, None] + rates[None, :])
        isolated = margins * np.sqrt(pair_rates / 2)
    elif persistence == "long":
        covariance = projected_drive / (rates[:, None] * rates[None, :])
        isolated = margins * pair_rates / np.sqrt(2)
    else:
        tau = float(persistence)
        if not np.isfinite(tau) or tau <= 0:
            raise ValueError("Persistence must be short, long or a positive time")
        inverse = 1 / (rates + 1 / tau)
        covariance = projected_drive * (inverse[:, None] + inverse[None, :]) / (rates[:, None] + rates[None, :])
        isolated = margins * np.sqrt(pair_rates * (pair_rates + 1 / tau) / 2)
    compliance = np.einsum("ik,kl,il->i", distance_projection, covariance, distance_projection)
    return pd.DataFrame(dict(
        node_i=first, node_j=second, weight=weights[first, second], relative_rate=pair_rates,
        isolated=isolated, collective=margins / np.sqrt(compliance),
    ))
