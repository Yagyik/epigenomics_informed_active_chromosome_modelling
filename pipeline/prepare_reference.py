#!/usr/bin/env python3
"""Prepare hg19 feature bins and Hi-C matrices for the chromosome pipeline."""

import argparse
import gzip
import hashlib
import json
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd

from config_utils import expand_config_path, load_pipeline_config, resolve_path


AUTOSOMES = tuple(f"chr{i}" for i in range(1, 23))
RESOLUTION = 250_000


def read_sizes(path):
    sizes = pd.read_csv(path, sep=r"[\s,]+", engine="python", header=None, names=["chrom", "size"])
    sizes = sizes.set_index("chrom")["size"]
    if not sizes.index.is_unique:
        raise ValueError(f"{path}: duplicate chromosome lengths")
    ordered = sizes.loc[[*AUTOSOMES, "chrX"]].astype(int).to_dict()
    if any(size < RESOLUTION for size in ordered.values()):
        raise ValueError(f"{path}: expected autosome and X lengths in bases")
    return ordered


def read_intervals(path, columns, *, header=None):
    return pd.read_csv(path, sep="\t", header=header, usecols=columns, comment="#")


def build_feature_tables(sizes, track_list, output, unnormalized):
    tracks = pd.read_csv(track_list, keep_default_na=False)
    if not {"name", "filename"} <= set(tracks.columns):
        raise ValueError(f"{track_list}: expected name and filename columns")
    if tracks["name"].duplicated().any() or not {"RNAseq", "H3K9me3", "LMNB1"} <= set(tracks["name"]):
        raise ValueError("Provide unique feature names including RNAseq, H3K9me3 and LMNB1")
    counts = {
        chrom: pd.DataFrame(0, index=tracks["name"], columns=np.arange(0, size + RESOLUTION, RESOLUTION))
        for chrom, size in sizes.items() if chrom in AUTOSOMES
    }
    audit = []
    for row in tracks.to_dict("records"):
        path = track_list.parent / row["filename"]
        column = int(row.get("distinct_column") or 4) - 1
        if column < 0:
            raise ValueError(f"{path}: distinct_column must be one-based")
        # A peak contributes once per bin it overlaps, using the configured BED identifier.
        open_track = gzip.open if path.suffix == ".gz" else open
        occupied = {chrom: {} for chrom in AUTOSOMES}
        clipped = 0
        with open_track(path, "rt", encoding="utf-8") as stream:
            for line in stream:
                if not line.strip() or line.startswith(("#", "track ", "browser ")):
                    continue
                fields = line.rstrip().split("\t")
                chrom = fields[0]
                if chrom not in occupied:
                    continue
                start, stop = int(fields[1]), int(fields[2])
                if start < 0 or stop <= start:
                    raise ValueError(f"{path}: invalid interval {chrom}:{start}-{stop}")
                # The original interval map only counted the portion overlapping modeled bins.
                limit = len(counts[chrom].columns) * RESOLUTION
                clipped += int(stop > limit)
                stop = min(stop, limit)
                for index in range(start // RESOLUTION, (stop - 1) // RESOLUTION + 1):
                    occupied[chrom].setdefault(index, set()).add(fields[column])
        for chrom, bins in occupied.items():
            for index, ids in bins.items():
                counts[chrom].loc[row["name"], index * RESOLUTION] = len(ids)
        digest = hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda: stream.read(1024 * 1024), b""):
                digest.update(block)
        audit.append({**row, "sha256": digest.hexdigest(), "clipped_intervals": clipped})

    unnormalized.mkdir(parents=True, exist_ok=True)
    all_loci = []
    for chrom, table in counts.items():
        table.to_csv(unnormalized / f"features_matrix_{chrom}.csv")
        all_loci.append(table.add_prefix(f"chr_{chrom[3:]}_loc_"))
    combined = np.log1p(pd.concat(all_loci, axis=1) * (1_000_000 / RESOLUTION))
    spread = combined.std(axis=1)
    normalized = combined.sub(combined.mean(axis=1), axis=0).div(spread.replace(0, 1), axis=0)
    output.parent.mkdir(parents=True, exist_ok=True)
    normalized.to_csv(output)
    output.with_suffix(".manifest.json").write_text(json.dumps({
        "bin_size": RESOLUTION, "loci": combined.shape[1], "feature_tracks": audit,
    }, indent=2) + "\n")


def repeat_masks(sizes, repeats_path, centromeres_path):
    repeats = read_intervals(repeats_path, [5, 6, 7]).set_axis(["chrom", "start", "end"], axis=1)
    centromeres = pd.read_csv(centromeres_path, sep="\t")
    masks = {}
    for chrom in AUTOSOMES:
        counts = np.zeros(sizes[chrom] // RESOLUTION + 1, dtype=int)
        regions = repeats.loc[repeats.chrom.eq(chrom), ["start", "end"]].sort_values("start")
        last_end = 0
        for start, end in regions.itertuples(index=False, name=None):
            start = max(start, last_end)
            end = min(end, sizes[chrom])
            if end <= start:
                continue
            last_end = end
            for index in range(start // RESOLUTION, (end - 1) // RESOLUTION + 1):
                counts[index] += min(end, (index + 1) * RESOLUTION) - max(start, index * RESOLUTION)
        mask = counts / RESOLUTION >= 0.6300976
        coordinates = np.arange(len(mask)) * RESOLUTION
        centromere = centromeres.loc[centromeres.chrom.eq(chrom), ["chromStart", "chromEnd"]]
        if len(centromere) != 1:
            raise ValueError(f"{centromeres_path}: expected one centromere for {chrom}")
        start, end = centromere.iloc[0]
        lower = start // RESOLUTION * RESOLUTION - 2_000_000
        upper = -(-end // RESOLUTION) * RESOLUTION + 2_000_000
        masks[chrom] = mask | ((coordinates >= lower) & (coordinates <= upper))
    return masks


def filter_contacts(path, rows, columns):
    raw = np.loadtxt(path, ndmin=2)
    if raw.shape[1] != 3 or not np.isfinite(raw[:, :2]).all() or np.any(raw[:, :2] % RESOLUTION):
        raise ValueError(f"{path}: expected three columns and aligned 250 kb coordinates")
    if np.any(raw[:, :2] < 0):
        raise ValueError(f"{path}: negative contact coordinate")
    i, j = (raw[:, :2].astype(int) // RESOLUTION).T
    matrix = np.zeros((len(rows), len(columns)))
    np.add.at(matrix, (i, j), np.nan_to_num(raw[:, 2], nan=0, posinf=0, neginf=0))
    matrix -= matrix.min()
    matrix[rows, :] = 0
    matrix[:, columns] = 0
    np.log1p(matrix, out=matrix)
    for sums, axis in ((matrix.sum(axis=1), 0), (matrix.sum(axis=0), 1)):
        positive = sums[sums > 0]
        if len(positive):
            q1, q3 = np.percentile(positive, [25, 75])
            outlier = sums > q3 + 1.5 * (q3 - q1)
            if axis == 0:
                matrix[outlier, :] = 0
            else:
                matrix[:, outlier] = 0
    return matrix


def prepare_hic(sizes, raw_dir, repeats_path, centromeres_path, output):
    masks = repeat_masks(sizes, repeats_path, centromeres_path)
    output.mkdir(parents=True, exist_ok=True)
    count = total = squares = 0
    pairs = list(combinations(AUTOSOMES, 2))
    for first, second in pairs:
        stem = f"{first}_{second}"
        matrix = filter_contacts(raw_dir / f"{stem}.txt", masks[first], masks[second])
        count += np.count_nonzero(matrix)
        total += matrix.sum()
        squares += np.square(matrix).sum()
        np.save(output / f"{stem}.filtered.npy", matrix)
    if count == 0:
        raise ValueError("No nonzero contacts survived filtering")
    mean = total / count
    spread = np.sqrt(squares / count - mean**2)
    if not np.isfinite(spread) or spread <= 0:
        raise ValueError("Nonzero contacts have no finite spread")
    for first, second in pairs:
        stem = f"{first}_{second}"
        matrix_path = output / f"{stem}.filtered.npy"
        matrix = np.load(matrix_path)
        row_bins, col_bins = [np.arange(n) * RESOLUTION for n in matrix.shape]
        pd.DataFrame((matrix - mean) / spread, index=row_bins, columns=col_bins).to_csv(
            output / f"{stem}.zscore.txt",
        )
        matrix_path.unlink()
    (output / "normalization.csv").write_text(f"nonzero_contacts,mean,std\n{count},{mean},{spread}\n")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("stage", choices=("hic", "features"))
    args = parser.parse_args(argv)
    config, root = load_pipeline_config(args.config)
    paths = config["paths"]
    files = config["files"]

    def file(key):
        return resolve_path(root, expand_config_path(files[key], paths))

    def location(key):
        return resolve_path(root, expand_config_path(paths[key], paths))

    sizes = read_sizes(file("chromosome_sizes"))
    if args.stage == "features":
        build_feature_tables(sizes, file("feature_tracks"), file("features_matrix_norm"), location("chromwise_unorm_dir"))
    else:
        prepare_hic(sizes, location("hic_raw_dir"), file("repeatmasker"), file("centromeres"),
                    location("hic_pairwise_filt_dir"))


if __name__ == "__main__":
    main()
