#!/usr/bin/env python3
"""Plot fixed-seed LAS masks and newly admitted cells for a chromosome pair."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd

from aggregate_las import regions
from config_utils import filtered_contact_path, load_pipeline_config, resolve_configured_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--pair", nargs=2, type=int, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    config, root = load_pipeline_config(args.config)
    las_root = resolve_configured_path(config, root, "las_output_root")
    filtered = resolve_configured_path(config, root, "hic_pairwise_filt_dir")
    first, second = args.pair
    if not 1 <= first < second <= 22:
        parser.error("--pair requires 1 <= first < second <= 22")
    frame = pd.read_csv(filtered_contact_path(filtered, first, second), index_col=0)
    factors = config["las"]["factors"]
    levels = sorted(factors, key=factors.get)
    rows = {int(position): index for index, position in enumerate(frame.index)}
    columns = {int(position): index for index, position in enumerate(frame.columns)}
    fig, axes = plt.subplots(1, len(levels), figsize=(3.1 * len(levels), 3),
                             sharex=True, sharey=True, squeeze=False, layout="constrained")
    previous = set()
    summaries = []
    for ax, label in zip(axes[0], levels):
        rectangle_count, binned_cells = regions(las_root / label / "las_regions", first, second)
        cells = {(i, j) for i, j, _, _ in binned_cells}
        if not previous <= cells:
            raise ValueError(f"{label} mask does not include all cells in the preceding mask")
        image = ax.imshow(frame, cmap="Reds", origin="lower", aspect="auto")
        overlay = np.zeros(frame.shape, dtype=np.int8)
        for i, j in cells:
            overlay[rows[i], columns[j]] = 1 if not summaries or (i, j) in previous else 2
        ax.imshow(np.ma.masked_equal(overlay, 0), cmap=ListedColormap(["black", "cyan"]),
                  vmin=1, vmax=2, origin="lower", aspect="auto")
        baseline = summaries[0]["regions"] if summaries else rectangle_count
        previous_regions = summaries[-1]["regions"] if summaries else rectangle_count
        summaries.append(dict(
            threshold=label, alpha_multiplier=factors[label], regions=rectangle_count,
            unique_cells=len(cells), added_cells=len(cells - previous) if summaries else 0,
            added_regions=rectangle_count - previous_regions,
            percent_region_change=100 * (rectangle_count - baseline) / baseline if baseline else np.nan,
        ))
        previous = cells
        ax.set_xlabel(label)
    fig.colorbar(image, ax=axes[0], label="Transformed contact frequency")
    args.output.parent.mkdir(exist_ok=True, parents=True)
    fig.savefig(args.output, dpi=220)
    plt.close(fig)
    pd.DataFrame(summaries).to_csv(args.output.with_suffix(".csv"), index=False)


if __name__ == "__main__":
    main()
