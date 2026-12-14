"""Activity minima from complete replicate curves and nested realisations."""

import numpy as np
import pandas as pd


def _minimum(activities, energy, quadratic):
    index = np.argmin(energy)
    if not quadratic or index == 0 or index == len(activities) - 1:
        return activities[index]
    slc = slice(index - 1, index + 2)
    x = activities[slc] - activities[index]
    a, b, _ = np.polyfit(x, energy[slc], 2)
    if a > 0 and x[0] <= -b / (2 * a) <= x[-1]:
        return activities[index] - b / (2 * a)
    return activities[index]


def bootstrap_activity_minimum(
    table: pd.DataFrame,
    *,
    activity: str = "v_a",
    replicate: str = "replicate",
    topology: str | None = None,
    energy: str = "E_IM",
    samples: int = 10000,
    seed: int = 20261130,
    quadratic: bool = False,
) -> tuple[dict, np.ndarray]:
    """Resample entire curves, with seed curves sampled within each topology draw."""
    labels = [replicate] if topology is None else [topology, replicate]
    curves = table.pivot(index=activity, columns=labels, values=energy).sort_index()
    activities = curves.index.to_numpy(dtype=float)
    matrix = curves.to_numpy(dtype=float)
    if samples < 2 or len(activities) < 2 or not np.isfinite(matrix).all():
        raise ValueError("Provide complete activity curves and at least two bootstrap draws")
    groups = [np.arange(matrix.shape[1])]
    if topology is not None:
        ids = curves.columns.get_level_values(0)
        groups = [np.flatnonzero(ids == label) for label in ids.unique()]
    rng = np.random.default_rng(seed)
    draws = np.empty(samples)
    for index in range(samples):
        labels = rng.integers(len(groups), size=len(groups)) if topology is not None else range(1)
        chosen = np.concatenate([rng.choice(groups[j], size=len(groups[j]), replace=True) for j in labels])
        draws[index] = _minimum(activities, matrix[:, chosen].mean(axis=1), quadratic)
    mean, sd = draws.mean(), draws.std(ddof=1)
    lo, hi = np.quantile(draws, (0.025, 0.975))
    summary = {
        "minimum": _minimum(activities, matrix.mean(axis=1), quadratic),
        "bootstrap_mean": mean, "bootstrap_sd": sd,
        "lo": lo, "hi": hi, "cv": sd / mean if mean else np.nan,
        "n_curves": matrix.shape[1], "n_topologies": len(groups) if topology is not None else np.nan,
        "bootstrap_samples": samples, "seed": seed,
    }
    return summary, draws
