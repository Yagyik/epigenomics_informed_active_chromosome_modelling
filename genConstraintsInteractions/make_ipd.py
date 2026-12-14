#!/usr/bin/env python3
import argparse
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline.config_utils import expand_config_path, load_pipeline_config, resolve_path


def _require_contiguous_labels(
    labels: set[int], *, first: int, source: Path, label_name: str
) -> None:
    if not labels:
        raise ValueError(f"No {label_name} labels parsed from {source}")
    expected = set(range(first, max(labels) + 1))
    if labels != expected:
        missing = sorted(expected - labels)
        unexpected = sorted(labels - expected)
        raise ValueError(
            f"{source}: {label_name} labels must be contiguous from {first}; "
            f"missing={missing}, unexpected={unexpected}"
        )


def read_chrom_props(chrom_props_path: Path) -> dict[int, dict[str, float]]:
    chrom_props: dict[int, dict[str, float]] = {}
    with chrom_props_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            tokens = line.split()
            if len(tokens) < 6:
                raise ValueError(
                    f"{chrom_props_path}:{line_number}: expected at least 6 fields, "
                    f"found {len(tokens)}"
                )
            try:
                fraction_start = 5 if len(tokens) == 8 else 3
                chrom_id = int(tokens[2])
                metadata = {
                    "length": float(tokens[1]),
                    "ec_frac": float(tokens[fraction_start]),
                    "hc_frac": float(tokens[fraction_start + 1]),
                    "lmn_frac": float(tokens[fraction_start + 2]),
                }
            except ValueError as exc:
                raise ValueError(
                    f"{chrom_props_path}:{line_number}: malformed chromosome metadata"
                ) from exc
            if chrom_id < 1:
                raise ValueError(
                    f"{chrom_props_path}:{line_number}: chromosome type must be one-based"
                )
            if not all(math.isfinite(value) for value in metadata.values()):
                raise ValueError(
                    f"{chrom_props_path}:{line_number}: chromosome metadata must be finite"
                )
            previous = chrom_props.get(chrom_id)
            if previous is not None and any(
                not math.isclose(previous[key], value, rel_tol=1e-12, abs_tol=1e-12)
                for key, value in metadata.items()
            ):
                raise ValueError(
                    f"{chrom_props_path}:{line_number}: conflicting metadata for "
                    f"chromosome type {chrom_id}"
                )
            chrom_props[chrom_id] = metadata
    if not chrom_props:
        raise ValueError(f"No chromosome entries parsed from {chrom_props_path}")
    _require_contiguous_labels(
        set(chrom_props),
        first=1,
        source=chrom_props_path,
        label_name="chromosome-type",
    )
    return chrom_props


def read_hic_triplet_matrix(hic_path: Path) -> np.ndarray:
    entries: dict[tuple[int, int], float] = {}
    labels: set[int] = set()
    with hic_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            tokens = line.split()
            if len(tokens) != 3:
                raise ValueError(
                    f"{hic_path}:{line_number}: expected 3 fields, found {len(tokens)}"
                )
            try:
                i = int(tokens[0])
                j = int(tokens[1])
                value = float(tokens[2])
            except ValueError as exc:
                raise ValueError(
                    f"{hic_path}:{line_number}: malformed Hi-C triplet"
                ) from exc
            if i < 0 or j < 0:
                raise ValueError(
                    f"{hic_path}:{line_number}: Hi-C labels must be zero-based and "
                    "non-negative"
                )
            if not math.isfinite(value) or value < 0.0:
                raise ValueError(
                    f"{hic_path}:{line_number}: Hi-C value must be finite and non-negative"
                )
            labels.update((i, j))
            key = (min(i, j), max(i, j))
            previous = entries.get(key)
            if previous is not None and not math.isclose(
                previous, value, rel_tol=1e-12, abs_tol=1e-12
            ):
                raise ValueError(
                    f"{hic_path}:{line_number}: conflicting values for pair {key}"
                )
            entries[key] = value
    if not entries:
        raise ValueError(f"No matrix entries found in {hic_path}")

    _require_contiguous_labels(
        labels, first=0, source=hic_path, label_name="Hi-C chromosome"
    )
    observed_count = max(labels) + 1
    missing_pairs = [
        (i, j)
        for i in range(observed_count)
        for j in range(i + 1, observed_count)
        if (i, j) not in entries
    ]
    if missing_pairs:
        preview = ", ".join(str(pair) for pair in missing_pairs[:8])
        suffix = " ..." if len(missing_pairs) > 8 else ""
        raise ValueError(
            f"{hic_path}: incomplete Hi-C matrix; missing {len(missing_pairs)} "
            f"off-diagonal pairs: {preview}{suffix}"
        )

    mat = np.zeros((observed_count, observed_count), dtype=np.float64)
    for (i, j), value in entries.items():
        mat[i, j] = value
        mat[j, i] = value
    return mat


def read_chromosome_sizes(chrom_sizes_path: Path, resolution: int) -> dict[int, int]:
    if resolution <= 0:
        raise ValueError("resolution must be positive")
    sizes: dict[int, int] = {}
    with chrom_sizes_path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            tokens = [token.strip() for token in line.split(",")]
            if len(tokens) != 2:
                raise ValueError(
                    f"{chrom_sizes_path}:{line_number}: expected '<chromosome>,<size>'"
                )
            label = tokens[0]
            if label.lower().startswith("chr"):
                label = label[3:]
            try:
                chrom_id = 23 if label.upper() == "X" else int(label)
                base_pairs = int(tokens[1])
            except ValueError as exc:
                raise ValueError(
                    f"{chrom_sizes_path}:{line_number}: malformed chromosome size row"
                ) from exc
            if chrom_id < 1 or base_pairs <= 0:
                raise ValueError(
                    f"{chrom_sizes_path}:{line_number}: chromosome label and size "
                    "must be positive"
                )
            if chrom_id in sizes:
                raise ValueError(
                    f"{chrom_sizes_path}:{line_number}: duplicate chromosome type {chrom_id}"
                )
            sizes[chrom_id] = 1 + math.ceil(base_pairs / resolution)

    _require_contiguous_labels(
        set(sizes),
        first=1,
        source=chrom_sizes_path,
        label_name="chromosome-size",
    )
    return sizes


def derive_expected_chromosome_count(
    chrom_props: dict[int, dict[str, float]],
    size_loci: dict[int, int],
    configured_count: int | None = None,
) -> int:
    props_count = len(chrom_props)
    sizes_count = len(size_loci)
    if props_count != sizes_count:
        raise ValueError(
            "Chromosome metadata disagree: ChromPartitionProps defines "
            f"{props_count} types but chromosome_sizes defines {sizes_count}"
        )
    if configured_count is not None:
        if isinstance(configured_count, bool) or configured_count < 1:
            raise ValueError("ipd_hic.expected_chromosome_count must be a positive integer")
        if configured_count != props_count:
            raise ValueError(
                "Configured expected chromosome count does not match metadata: "
                f"configured={configured_count}, metadata={props_count}"
            )
    return props_count


def build_ipd_matrix(
    hic_matrix: np.ndarray,
    size_loci: dict[int, int],
    expected_chromosome_count: int,
    *,
    zero_out_last_chromosome: bool,
) -> np.ndarray:
    if (
        isinstance(expected_chromosome_count, bool)
        or not isinstance(expected_chromosome_count, int)
        or expected_chromosome_count < 1
    ):
        raise ValueError("expected_chromosome_count must be a positive integer")
    if hic_matrix.ndim != 2 or hic_matrix.shape[0] != hic_matrix.shape[1]:
        raise ValueError("Hi-C matrix must be square")
    observed_count = hic_matrix.shape[0]
    required_observed_count = (
        expected_chromosome_count - 1
        if zero_out_last_chromosome
        else expected_chromosome_count
    )
    if observed_count != required_observed_count:
        final_note = (
            " (the final chromosome type is represented by an explicit zero row/column)"
            if zero_out_last_chromosome
            else ""
        )
        raise ValueError(
            f"Hi-C matrix defines {observed_count} chromosome labels; expected "
            f"{required_observed_count} from {expected_chromosome_count} metadata "
            f"chromosome types{final_note}"
        )
    missing_sizes = [
        chrom_id for chrom_id in range(1, observed_count + 1) if chrom_id not in size_loci
    ]
    if missing_sizes:
        raise ValueError(f"Missing chromosome sizes for types {missing_sizes}")

    loci = np.asarray(
        [size_loci[chrom_id] for chrom_id in range(1, observed_count + 1)],
        dtype=np.float64,
    )
    matsize = np.outer(loci, loci)
    transformed = -np.log1p(hic_matrix) / np.sqrt(matsize)
    np.fill_diagonal(transformed, np.nan)
    min_value = float(np.nanmin(transformed))
    max_value = float(np.nanmax(transformed))
    if not math.isfinite(min_value) or not math.isfinite(max_value):
        raise ValueError("Hi-C transformation produced no finite off-diagonal values")
    if math.isclose(min_value, max_value, rel_tol=0.0, abs_tol=0.0):
        raise ValueError("Hi-C transformation has zero off-diagonal range")

    observed_ipd = 0.5 * (transformed - min_value) / (max_value - min_value)
    np.fill_diagonal(observed_ipd, 0.0)

    output = np.zeros(
        (expected_chromosome_count, expected_chromosome_count), dtype=np.float64
    )
    output[:observed_count, :observed_count] = observed_ipd
    return output


def write_triplet_matrix(output_path: Path, matrix: np.ndarray) -> None:
    if matrix.ndim != 2 or matrix.shape[0] != matrix.shape[1]:
        raise ValueError("IPD output matrix must be square")
    if not np.all(np.isfinite(matrix)):
        raise ValueError("IPD output matrix must contain only finite values")
    with output_path.open("w", encoding="utf-8") as handle:
        for i in range(matrix.shape[0]):
            for j in range(matrix.shape[1]):
                handle.write(f"{i + 1} {j + 1} {matrix[i, j]:.6f}\n")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--config",
        default="pipeline/pipeline_config.json",
        help="Path to global pipeline JSON config.",
    )
    parser.add_argument(
        "--output-file",
        default=None,
        help="Override output IPD file path.",
    )
    parser.add_argument(
        "--resolution",
        type=int,
        default=250000,
        help="Bin resolution used to convert chromosome sizes to loci counts.",
    )
    args = parser.parse_args()

    config_path = Path(args.config).resolve()
    config, project_root = load_pipeline_config(config_path)

    files_cfg = config.get("files", {})
    paths_cfg = config.get("paths", {})
    ipd_cfg = config.get("ipd_hic", {})

    chrom_props_path = resolve_path(
        project_root,
        expand_config_path(files_cfg["chrom_props"], paths_cfg),
    )
    hic_path = resolve_path(
        project_root,
        expand_config_path(files_cfg["hic_experiment_matrix"], paths_cfg),
    )
    chrom_sizes_path = resolve_path(
        project_root,
        expand_config_path(files_cfg["chromosome_sizes"], paths_cfg),
    )
    output_path = (
        resolve_path(project_root, args.output_file)
        if args.output_file
        else resolve_path(
            project_root,
            expand_config_path(files_cfg["ipd_hic_basic"], paths_cfg),
        )
    )
    output_path.parent.mkdir(parents=True, exist_ok=True)

    chrom_props = read_chrom_props(chrom_props_path)
    size_loci = read_chromosome_sizes(chrom_sizes_path, args.resolution)
    configured_count = ipd_cfg.get("expected_chromosome_count")
    if configured_count is not None and not isinstance(configured_count, int):
        raise ValueError("ipd_hic.expected_chromosome_count must be an integer")
    zero_out_last = ipd_cfg.get("zero_out_last_chromosome", True)
    if not isinstance(zero_out_last, bool):
        raise ValueError("ipd_hic.zero_out_last_chromosome must be a boolean")
    expected_count = derive_expected_chromosome_count(
        chrom_props, size_loci, configured_count
    )
    mat1 = read_hic_triplet_matrix(hic_path)
    mat2_use = build_ipd_matrix(
        mat1,
        size_loci,
        expected_count,
        zero_out_last_chromosome=zero_out_last,
    )

    write_triplet_matrix(output_path, mat2_use)
    print(
        f"Wrote IPD matrix: {output_path} "
        f"({mat2_use.shape[0]}x{mat2_use.shape[1]})"
    )


if __name__ == "__main__":
    main()
