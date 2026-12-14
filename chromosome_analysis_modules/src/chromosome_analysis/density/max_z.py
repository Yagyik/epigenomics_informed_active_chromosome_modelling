"""Numerical preparation for the maximum-z projection panels.

The normal-distance iteration, upper-quartile mask, and weighted radial
histogram are ported from the final cells of
``notebooks/maxz_intensity_histo.ipynb`` that generated Figure 2h-j.
"""

from __future__ import annotations

from collections.abc import Iterable
from typing import NamedTuple

import numpy as np
import pandas as pd

from chromosome_analysis.models import Configuration


class IntensityProfile(NamedTuple):
    bin_edges: np.ndarray
    weighted_counts: np.ndarray
    distances: np.ndarray
    mask: np.ndarray


def mean_maximum_z_projection(
    configurations: Iterable[Configuration],
    axes: tuple[float, float, float],
    *,
    spacing: float,
    amplitude: float = 8.0,
) -> pd.DataFrame:
    """Average the Gaussian intensity fields, then project their maximum along z."""
    dimensions = np.asarray(axes, dtype=float)
    if dimensions.shape != (3,) or np.any(dimensions <= 0) or spacing <= 0 or amplitude <= 0:
        raise ValueError("Provide positive axes, lattice spacing and amplitude")
    samples = (2 * dimensions / spacing).astype(int)
    if np.any(samples < 1):
        raise ValueError("Lattice spacing exceeds an envelope dimension")
    x, y, z = [(-axis + (0.5 + np.arange(count)) * spacing) for axis, count in zip(dimensions, samples)]
    Z, Y, X = np.ix_(z, y, x)
    density = np.zeros((len(z), len(y), len(x)))
    count = 0
    for configuration in configurations:
        count += 1
        for chromosome in configuration.chromarr:
            beads = [(chromosome.chrcentx, chromosome.chrcenty, chromosome.chrcentz, chromosome.chrrad)]
            beads.extend(zip(chromosome.patchx[1:chromosome.patchlist[0]+1],
                             chromosome.patchy[1:chromosome.patchlist[0]+1],
                             chromosome.patchz[1:chromosome.patchlist[0]+1],
                             chromosome.patchrad[1:chromosome.patchlist[0]+1]))
            for px, py, pz, radius in beads:
                if radius > 0:
                    distance_squared = (X - px)**2 + (Y - py)**2 + (Z - pz)**2
                    density += amplitude * radius * np.exp(-distance_squared / (1.04 * radius))
    if not count:
        raise ValueError("At least one configuration is required")
    grid_x, grid_y = np.meshgrid(x, y)
    return pd.DataFrame(dict(x=grid_x.ravel(), y=grid_y.ravel(), intensity=density.max(axis=0).ravel() / count))


def read_intensity_projection(path: str) -> pd.DataFrame:
    """Read a three-column ``x y intensity`` projection table."""

    table = pd.read_csv(
        path,
        sep=r"\s+",
        header=None,
        names=["x", "y", "intensity"],
    )
    if table.empty:
        raise ValueError(f"intensity projection is empty: {path}")
    return table


def ellipse_normal_distance(
    x: np.ndarray | pd.Series,
    y: np.ndarray | pd.Series,
    semi_axis_x: float,
    semi_axis_y: float,
    *,
    iterations: int = 3,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Approximate distance to an ellipse along its boundary normal.

    Returns distance and the boundary-intersection x/y coordinates. Three
    iterations reproduce the figure notebook and the matching C routine.
    """

    if semi_axis_x <= 0 or semi_axis_y <= 0:
        raise ValueError("ellipse semi-axes must be positive")
    if iterations < 1:
        raise ValueError("iterations must be positive")
    px, py = np.broadcast_arrays(
        np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
    )
    sign_x = np.sign(px)
    sign_y = np.sign(py)
    sign_x = np.where(sign_x == 0, 1.0, sign_x)
    sign_y = np.where(sign_y == 0, 1.0, sign_y)
    positive_x = np.abs(px)
    positive_y = np.abs(py)
    angle = np.full(px.shape, np.pi / 4.0)

    for _ in range(iterations):
        cosine, sine = np.cos(angle), np.sin(angle)
        boundary_x = semi_axis_x * cosine
        boundary_y = semi_axis_y * sine
        evolute_x = (
            (semi_axis_x**2 - semi_axis_y**2)
            * cosine**3
            / semi_axis_x
        )
        evolute_y = (
            (semi_axis_y**2 - semi_axis_x**2)
            * sine**3
            / semi_axis_y
        )
        radius_x, radius_y = boundary_x - evolute_x, boundary_y - evolute_y
        query_x, query_y = positive_x - evolute_x, positive_y - evolute_y
        radius = np.sqrt(radius_x**2 + radius_y**2)
        query = np.sqrt(query_x**2 + query_y**2)
        denominator = radius * query
        with np.errstate(invalid="ignore", divide="ignore"):
            cross = radius_x * query_y - radius_y * query_x
            ratio = np.zeros_like(cross)
            valid = denominator > 0
            ratio[valid] = np.clip(cross[valid] / denominator[valid], -1.0, 1.0)
            correction_distance = np.zeros_like(angle)
            correction_distance[valid] = radius[valid] * np.arcsin(ratio[valid])
            angle_denominator = np.sqrt(
                semi_axis_x**2
                + semi_axis_y**2
                - boundary_x**2
                - boundary_y**2
            )
            delta = np.zeros_like(angle)
            valid_angle = angle_denominator > 0
            delta[valid_angle] = (
                correction_distance[valid_angle] / angle_denominator[valid_angle]
            )
        angle = np.clip(angle + delta, 0.0, np.pi / 2.0)

    intersection_x = np.abs(semi_axis_x * np.cos(angle)) * sign_x
    intersection_y = np.abs(semi_axis_y * np.sin(angle)) * sign_y
    distance = np.sqrt(
        (px - intersection_x) ** 2 + (py - intersection_y) ** 2
    )
    return distance, intersection_x, intersection_y


def masked_intensity_profile(
    data: pd.DataFrame,
    semi_axis_x: float,
    semi_axis_y: float,
    *,
    n_bin_edges: int = 15,
    intensity_quantile: float = 0.75,
) -> IntensityProfile:

    required = {"x", "y", "intensity"}
    missing = required.difference(data.columns)
    if missing:
        raise KeyError(f"missing intensity columns: {sorted(missing)}")
    if n_bin_edges < 2:
        raise ValueError("n_bin_edges must be at least two")
    if not 0.0 <= intensity_quantile <= 1.0:
        raise ValueError("intensity_quantile must lie in [0, 1]")
    distances, _, _ = ellipse_normal_distance(
        data["x"].to_numpy(),
        data["y"].to_numpy(),
        semi_axis_x,
        semi_axis_y,
    )
    mask = data["intensity"].to_numpy() > data["intensity"].quantile(
        intensity_quantile
    )
    bin_edges = np.linspace(distances.min(), distances.max(), n_bin_edges)
    weighted_counts = np.histogram(
        distances,
        bins=bin_edges,
        weights=mask.astype(np.int64),
    )[0]
    return IntensityProfile(bin_edges, weighted_counts, distances, mask)

