#!/usr/bin/env python3
"""Verify LAS masks and aggregate them into chromosome-level Hi-C inputs."""

import argparse
import csv
from itertools import combinations
from pathlib import Path

import pandas as pd

from config_utils import (
    expand_config_path,
    filtered_contact_path,
    load_pipeline_config,
    resolve_configured_path,
    resolve_path,
)


def regions(directory, first, second):
    stem = f"intermingling_regions.chr{first}_chr{second}"
    with (directory / f"{stem}.avg_filt.csv").open(newline="") as stream:
        rectangles = sum(1 for _ in csv.DictReader(stream))
    with (directory / f"{stem}.binned.csv").open(newline="") as stream:
        cells = []
        for row in csv.DictReader(stream):
            if (int(row["chr1"]), int(row["chr2"])) != (first, second):
                raise ValueError(f"{directory}/{stem}: incorrect chromosome labels")
            cell = tuple(float(row[field]) for field in ("start row", "start col", "stop row", "stop col"))
            if any(coordinate < 0 or coordinate % 250000 for coordinate in cell):
                raise ValueError(f"{directory}/{stem}: unaligned bin coordinates")
            cells.append(cell)
    return rectangles, cells


def aggregate(target, comparisons, contacts, output, summary):
    rows = []
    for first, second in combinations(range(1, 23), 2):
        counts = {directory: regions(directory, first, second) for directory in {target, *comparisons}}
        for parent, child in zip(comparisons, comparisons[1:]):
            parent_cells, child_cells = counts[parent][1], counts[child][1]
            if child_cells[:len(parent_cells)] != parent_cells:
                raise ValueError(f"Fixed-seed masks differ before the cutoff for {first}, {second}")
        count, cells = counts[target]
        contact_file = filtered_contact_path(contacts, first, second)
        row_bins = set(pd.read_csv(contact_file, usecols=[0]).iloc[:, 0])
        col_bins = {float(label) for label in pd.read_csv(contact_file, nrows=0).columns[1:]}
        # A LAS bin contributes only when its rectangle maps onto the contact grid.
        mapped = sum(
            i in row_bins and j in col_bins and end_i in row_bins and end_j in col_bins
            for i, j, end_i, end_j in cells
        )
        unique = len({(i, j) for i, j, _, _ in cells})
        rows.append((first, second, count, len(cells), unique, mapped))

    output.parent.mkdir(parents=True, exist_ok=True)
    summary.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as matrix, summary.open("w", newline="") as stream:
        counts = csv.writer(stream)
        counts.writerow(["chr1", "chr2", "regions", "binned_rows", "unique_cells", "mapped_rows"])
        counts.writerows(rows)
        for first, second, _, _, _, mapped in rows:
            matrix.write(f"{first - 1} {second - 1} {mapped:.6f}\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    args = parser.parse_args()
    config, root = load_pipeline_config(args.config)
    paths = config["paths"]
    target = resolve_configured_path(config, root, "hic_pairwise_las_dir")
    contacts = resolve_configured_path(config, root, "hic_pairwise_filt_dir")
    output = resolve_path(root, expand_config_path(config["files"]["hic_experiment_matrix"], paths))
    output_root = resolve_configured_path(config, root, "las_output_root")
    factors = config.get("las", {}).get("factors", {})
    comparisons = [output_root / name / "las_regions" for name in sorted(factors, key=factors.get)]
    aggregate(target, comparisons if target in comparisons else [], contacts, output, output.with_name("LAS_counts.csv"))


if __name__ == "__main__":
    main()
