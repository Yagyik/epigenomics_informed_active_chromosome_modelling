#!/usr/bin/env python3
"""Fixed-seed contiguous LAS search, following the Belyaeva implementation."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
import math
import random
import sys
import time
from itertools import combinations
from dataclasses import asdict, dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import erfcx, gammaln
from scipy.stats import norm

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline.config_utils import filtered_contact_path, load_pipeline_config, resolve_configured_path

BASELINE_P = 0.999999999999999
ALPHA_FACTORS = {
    "baseline": 1,
    "las_relax_moderate": 100,
    "las_relax_strong": 1_000_000,
}
RESOLUTION_BP = 250_000
MAX_REGION_BINS = 40
RESTARTS = 100


@dataclass(frozen=True)
class Region:
    start_row_index: int
    stop_row_index: int
    start_col_index: int
    stop_col_index: int
    score: float
    average: float
    scaled_average: float

    @property
    def row_size(self) -> int:
        return self.stop_row_index - self.start_row_index + 1

    @property
    def col_size(self) -> int:
        return self.stop_col_index - self.start_col_index + 1


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def threshold_for_factor(factor: int) -> tuple[float, float]:
    alpha = (1.0 - BASELINE_P) * factor
    pvalue = 1.0 - alpha
    return pvalue, float(norm.ppf(pvalue))


def score_sum(total: float, k: int, length: int, shape: tuple[int, int]) -> float:
    rows, cols = shape
    choose_rows = gammaln(rows + 1) - gammaln(k + 1) - gammaln(rows - k + 1)
    choose_cols = (
        gammaln(cols + 1)
        - gammaln(length + 1)
        - gammaln(cols - length + 1)
    )
    ar = total / math.sqrt(k * length)
    rest = -(ar * ar) / 2.0 + math.log(float(erfcx(ar / math.sqrt(2.0))) * 0.5)
    return -rest - choose_rows - choose_cols


def grouped_sum(values: np.ndarray, width: int) -> np.ndarray:
    length = len(values) - width + 1
    result = np.zeros(length)
    for offset in range(width):
        result += values[offset : length + offset]
    return result


def enumerate_adjacent(
    data: np.ndarray,
    one_dimensional_sum: np.ndarray,
    k: int,
    length: int,
    axis: str,
) -> tuple[int, int, float]:
    starts: list[int] = []
    scores: list[float] = []
    maximum = min(MAX_REGION_BINS, len(one_dimensional_sum))
    for candidate_size in range(1, maximum + 1):
        adjacent = grouped_sum(one_dimensional_sum, candidate_size)
        if axis == "row":
            candidate_scores = [
                score_sum(value, candidate_size, length, data.shape)
                for value in adjacent
            ]
        else:
            candidate_scores = [
                score_sum(value, k, candidate_size, data.shape)
                for value in adjacent
            ]
        start, best = max(enumerate(candidate_scores), key=lambda item: item[1])
        starts.append(start)
        scores.append(best)
    size_index, best_score = max(enumerate(scores), key=lambda item: item[1])
    return starts[size_index], size_index + 1, best_score


def search_fixed(data: np.ndarray, k: int, length: int, rng: random.Random) -> tuple[np.ndarray, np.ndarray]:
    start_col = rng.randint(0, data.shape[1] - length)
    col_set = data[:, start_col : start_col + length]
    previous = -1_000_000.0
    current = 0.0
    iterations = 0
    while previous != current:
        row_sums = np.asarray(
            [np.sum(col_set[i : i + k, :]) for i in range(col_set.shape[0] - k + 1)]
        )
        start_row = int(np.argmax(row_sums))
        row_set = data[start_row : start_row + k, :]
        col_sums = np.asarray(
            [np.sum(row_set[:, j : j + length]) for j in range(row_set.shape[1] - length + 1)]
        )
        start_col = int(np.argmax(col_sums))
        col_set = data[:, start_col : start_col + length]
        previous = current
        current = float(np.mean(data[start_row : start_row + k, start_col : start_col + length]))
        iterations += 1
        if iterations > 10_000:
            raise RuntimeError("fixed-size LAS coordinate search did not converge")
    return row_set, col_set


def search(data: np.ndarray, rng: random.Random) -> tuple[int, int, int, int, float]:
    k = rng.randint(1, min(MAX_REGION_BINS, data.shape[0]))
    length = rng.randint(1, min(MAX_REGION_BINS, data.shape[1]))
    row_set, col_set = search_fixed(data, k, length, rng)
    previous = -1_000_000.0
    current = 0.0
    iterations = 0
    while previous != current:
        row_summed = np.sum(col_set, axis=1)
        start_row, k, _ = enumerate_adjacent(data, row_summed, k, length, "row")
        row_set = data[start_row : start_row + k, :]
        col_summed = np.sum(row_set, axis=0)
        start_col, length, current_score = enumerate_adjacent(
            data, col_summed, k, length, "col"
        )
        col_set = data[:, start_col : start_col + length]
        previous = current
        current = current_score
        iterations += 1
        if iterations > 10_000:
            raise RuntimeError("variable-size LAS coordinate search did not converge")
    return start_row, k, start_col, length, current


def best_of_restarts(data: np.ndarray, rng: random.Random, restarts: int) -> tuple[int, int, int, int, float]:
    candidates = (search(data, rng) for _ in range(restarts))
    return max(candidates, key=lambda item: item[4])


def write_variant(
    output_root: Path,
    variant: str,
    chr1: int,
    chr2: int,
    regions: list[Region],
    row_labels: np.ndarray,
    col_labels: np.ndarray,
) -> dict[str, object]:
    las_dir = output_root / variant / "las_regions"
    las_dir.mkdir(parents=True, exist_ok=True)
    stem = f"intermingling_regions.chr{chr1}_chr{chr2}"
    avg_path = las_dir / f"{stem}.avg_filt.csv"
    binned_path = las_dir / f"{stem}.binned.csv"

    with avg_path.open("w", encoding="utf-8", newline="") as handle:
        fieldnames = [
            "", "start col", "start row", "stop col", "score", "avg",
            "stop row", "column size", "row size", "sqrt(k*l)*avg",
        ]
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for index, region in enumerate(regions):
            writer.writerow(
                {
                    "": index,
                    "start col": float(col_labels[region.start_col_index]),
                    "start row": int(row_labels[region.start_row_index]),
                    "stop col": float(col_labels[region.stop_col_index]),
                    "score": format(region.score, ".12g"),
                    "avg": format(region.average, ".12g"),
                    "stop row": int(row_labels[region.stop_row_index]),
                    "column size": float(region.col_size),
                    "row size": float(region.row_size),
                    "sqrt(k*l)*avg": format(region.scaled_average, ".12g"),
                }
            )

    binned_rows = 0
    unique_cells: set[tuple[int, int]] = set()
    with binned_path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["", "start row", "start col", "chr1", "chr2", "stop row", "stop col"])
        row_number = 0
        for region in regions:
            for row_index in range(region.start_row_index, region.stop_row_index + 1):
                for col_index in range(region.start_col_index, region.stop_col_index + 1):
                    start_row = int(row_labels[row_index])
                    start_col = int(float(col_labels[col_index]))
                    writer.writerow(
                        [row_number, start_row, start_col, chr1, chr2,
                         start_row + RESOLUTION_BP, start_col + RESOLUTION_BP]
                    )
                    row_number += 1
                    binned_rows += 1
                    unique_cells.add((row_index, col_index))
    return {
        "variant": variant,
        "regions": len(regions),
        "binned_rows": binned_rows,
        "unique_mask_cells": len(unique_cells),
        "avg_sha256": sha256(avg_path),
        "binned_sha256": sha256(binned_path),
    }


def calculate_pair(chr1, chr2, input_dir, output_root, base_seed=20261013,
                   factors=None, restarts=RESTARTS, maximum_regions=1000):
    if not (1 <= chr1 < chr2 <= 22):
        raise ValueError("require 1 <= chr1 < chr2 <= 22")
    factors = ALPHA_FACTORS if factors is None else dict(factors)
    if not factors or restarts < 1 or maximum_regions < 1:
        raise ValueError("Provide thresholds, positive restart count, and positive region limit")
    if any(not name or Path(name).name != name or name in (".", "..") or
           not 1 <= factor < 1 / (1.0 - BASELINE_P)
           for name, factor in factors.items()):
        raise ValueError("Invalid threshold name or alpha factor")
    started = time.monotonic()
    input_path = filtered_contact_path(input_dir, chr1, chr2)
    frame = pd.read_csv(input_path, index_col=0)
    data = frame.values.astype(np.float64, copy=True)
    if min(data.shape) < MAX_REGION_BINS:
        raise ValueError(f"matrix unexpectedly smaller than 40 bins: {data.shape}")
    if not np.isfinite(data).all():
        raise ValueError(f"{input_path}: nonfinite contacts")
    for coordinates in (frame.index.to_numpy(dtype=float), frame.columns.to_numpy(dtype=float)):
        if not np.all(np.diff(coordinates) == RESOLUTION_BP):
            raise ValueError(f"{input_path}: expected regularly spaced 250 kb bins")
    pair_seed = base_seed + chr1 * 100 + chr2
    rng = random.Random(pair_seed)

    thresholds = {
        name: threshold_for_factor(factor)[1]
        for name, factor in factors.items()
    }
    weakest = min(thresholds.values())
    cutoff_counts: dict[str, int | None] = dict.fromkeys(factors)
    first_failing: dict[str, float | None] = dict.fromkeys(factors)
    regions: list[Region] = []
    candidate_log: list[dict[str, object]] = []

    while len(regions) < maximum_regions:
        start_row, k, start_col, length, best_score = best_of_restarts(data, rng, restarts)
        block = data[start_row : start_row + k, start_col : start_col + length]
        average = float(np.mean(block))
        scaled = math.sqrt(k * length) * average
        candidate_log.append(
            {
                "candidate": len(candidate_log),
                "start_row_index": start_row,
                "row_size": k,
                "start_col_index": start_col,
                "column_size": length,
                "score": best_score,
                "average": average,
                "scaled_average": scaled,
            }
        )
        for name, threshold in thresholds.items():
            if cutoff_counts[name] is None and scaled <= threshold:
                cutoff_counts[name] = len(regions)
                first_failing[name] = scaled
        if scaled <= weakest:
            break
        regions.append(
            Region(
                start_row,
                start_row + k - 1,
                start_col,
                start_col + length - 1,
                best_score,
                average,
                scaled,
            )
        )
        data[start_row : start_row + k, start_col : start_col + length] -= average
    else:
        raise RuntimeError(f"reached maximum of {maximum_regions} accepted regions")

    if any(value is None for value in cutoff_counts.values()):
        raise RuntimeError(f"missing threshold cutoff: {cutoff_counts}")

    outputs = []
    for name in factors:
        outputs.append(
            write_variant(
                output_root,
                name,
                chr1,
                chr2,
                regions[: int(cutoff_counts[name])],
                frame.index.values,
                frame.columns.values,
            )
        )

    audit_dir = output_root / "audit" / "pairs"
    audit_dir.mkdir(parents=True, exist_ok=True)
    audit = {
        "chr1": chr1,
        "chr2": chr2,
        "base_seed": base_seed,
        "pair_seed": pair_seed,
        "input": input_path.name,
        "input_sha256": sha256(input_path),
        "shape": list(frame.shape),
        "resolution_bp": RESOLUTION_BP,
        "maximum_region_bins": MAX_REGION_BINS,
        "search_restarts": restarts,
        "thresholds": {
            name: {
                "alpha_factor": factors[name],
                "pvalue": threshold_for_factor(factors[name])[0],
                "z_cutoff": thresholds[name],
                "accepted_regions": cutoff_counts[name],
                "first_failing_scaled_average": first_failing[name],
            }
            for name in factors
        },
        "outputs": outputs,
        "candidates": candidate_log,
        "accepted_strong_regions": [asdict(region) for region in regions],
        "wall_seconds": time.monotonic() - started,
        "status": "PASS",
    }
    audit_path = audit_dir / f"chr{chr1}_chr{chr2}.json"
    audit_path.write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    print(
        f"PASS chr{chr1}_chr{chr2}: "
        + ", ".join(f"{name}={cutoff_counts[name]}" for name in factors),
        flush=True,
    )


def _calculate(task):
    first, second, input_dir, output_root, params = task
    calculate_pair(first, second, input_dir, output_root, **params)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--pair", nargs=2, type=int)
    args = parser.parse_args()
    config, root = load_pipeline_config(args.config)
    input_dir = resolve_configured_path(config, root, "hic_pairwise_filt_dir")
    output_root = resolve_configured_path(config, root, "las_output_root")
    params = dict(config.get("las", {}))
    workers = int(params.pop("workers", 1))
    pairs = [args.pair] if args.pair else combinations(range(1, 23), 2)
    tasks = [(first, second, input_dir, output_root, params) for first, second in pairs]
    with ProcessPoolExecutor(max_workers=workers) as pool:
        list(pool.map(_calculate, tasks))


if __name__ == "__main__":
    main()
