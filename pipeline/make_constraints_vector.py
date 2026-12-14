#!/usr/bin/env python3
"""Build the MD ConstraintsVector file from the current IPD triplets.

The output deliberately follows the historical initializer format: the upper
triangle of an expected-distance matrix followed by the matching ``toCalc``
mask.  A final, inactive row/column is retained for the historical centroid
slot.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline.config_utils import expand_config_path, load_pipeline_config, resolve_path


def read_ipd_triplets(path: Path) -> tuple[list[list[float]], int]:
    """Read a symmetric, one-based ``chrom_i chrom_j distance`` table."""
    entries: dict[tuple[int, int], float] = {}
    max_index = 0

    with path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            fields = line.split()
            if len(fields) != 3:
                raise ValueError(
                    f"{path}:{line_number}: expected 3 fields, found {len(fields)}"
                )
            try:
                chrom_i = int(fields[0])
                chrom_j = int(fields[1])
                distance = float(fields[2])
            except ValueError as exc:
                raise ValueError(
                    f"{path}:{line_number}: invalid IPD triplet {fields!r}"
                ) from exc
            if chrom_i < 1 or chrom_j < 1:
                raise ValueError(
                    f"{path}:{line_number}: chromosome indices must be one-based"
                )
            if not math.isfinite(distance):
                raise ValueError(f"{path}:{line_number}: distance must be finite")

            max_index = max(max_index, chrom_i, chrom_j)
            for key in ((chrom_i - 1, chrom_j - 1), (chrom_j - 1, chrom_i - 1)):
                previous = entries.get(key)
                if previous is not None and not math.isclose(
                    previous, distance, rel_tol=1e-12, abs_tol=1e-12
                ):
                    raise ValueError(
                        f"{path}:{line_number}: conflicting values for chromosome pair "
                        f"({key[0] + 1}, {key[1] + 1}): {previous} and {distance}"
                    )
                entries[key] = distance

    if max_index == 0:
        raise ValueError(f"{path}: no IPD triplets found")

    matrix = [[0.0 for _ in range(max_index)] for _ in range(max_index)]
    missing: list[tuple[int, int]] = []
    for chrom_i in range(max_index):
        for chrom_j in range(chrom_i, max_index):
            key = (chrom_i, chrom_j)
            if key not in entries:
                missing.append((chrom_i + 1, chrom_j + 1))
            else:
                matrix[chrom_i][chrom_j] = entries[key]
                matrix[chrom_j][chrom_i] = entries[key]
    if missing:
        preview = ", ".join(f"({i}, {j})" for i, j in missing[:8])
        suffix = " ..." if len(missing) > 8 else ""
        raise ValueError(
            f"{path}: incomplete IPD matrix; missing {len(missing)} upper-triangle "
            f"entries: {preview}{suffix}"
        )

    return matrix, max_index


def read_homologue_distances(path: Path, chromosome_types: int) -> list[float]:
    """Read optional historical diagonal values (one-based type, distance)."""
    values: list[float | None] = [None] * chromosome_types
    with path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            fields = line.split()
            if len(fields) != 2:
                raise ValueError(
                    f"{path}:{line_number}: expected chromosome type and distance"
                )
            try:
                chrom_type = int(fields[0])
                distance = float(fields[1])
            except ValueError as exc:
                raise ValueError(
                    f"{path}:{line_number}: invalid homologue-distance row {fields!r}"
                ) from exc
            if not 1 <= chrom_type <= chromosome_types:
                raise ValueError(
                    f"{path}:{line_number}: chromosome type {chrom_type} is outside "
                    f"1..{chromosome_types}"
                )
            if not math.isfinite(distance):
                raise ValueError(f"{path}:{line_number}: distance must be finite")
            if values[chrom_type - 1] is not None:
                raise ValueError(
                    f"{path}:{line_number}: duplicate chromosome type {chrom_type}"
                )
            values[chrom_type - 1] = distance

    missing = [index + 1 for index, value in enumerate(values) if value is None]
    if missing:
        raise ValueError(f"{path}: missing homologue distances for types {missing}")
    return [float(value) for value in values]


def read_centroid_distances(path: Path, chromosome_types: int) -> list[float]:
    """Read optional inactive centroid placeholders from a legacy table.

    Accepted rows are either ``chromosome_type distance`` or the historical
    chromosome-properties layout, whose third and fourth columns are type and
    centroid distance. Duplicate homologue rows must agree.
    """
    values: list[float | None] = [None] * chromosome_types
    with path.open("r", encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.split("#", 1)[0].strip()
            if not line:
                continue
            fields = line.split()
            try:
                if len(fields) == 2:
                    chrom_type = int(fields[0])
                    distance = float(fields[1])
                elif len(fields) >= 5:
                    chrom_type = int(fields[2])
                    distance = float(fields[3])
                else:
                    raise ValueError
            except ValueError as exc:
                raise ValueError(
                    f"{path}:{line_number}: expected '<type> <distance>' or a "
                    "legacy chromosome-properties row"
                ) from exc
            if not 1 <= chrom_type <= chromosome_types:
                raise ValueError(
                    f"{path}:{line_number}: chromosome type {chrom_type} is outside "
                    f"1..{chromosome_types}"
                )
            if not math.isfinite(distance):
                raise ValueError(f"{path}:{line_number}: distance must be finite")
            previous = values[chrom_type - 1]
            if previous is not None and not math.isclose(
                previous, distance, rel_tol=1e-12, abs_tol=1e-12
            ):
                raise ValueError(
                    f"{path}:{line_number}: conflicting centroid distances for "
                    f"chromosome type {chrom_type}"
                )
            values[chrom_type - 1] = distance

    missing = [index + 1 for index, value in enumerate(values) if value is None]
    if missing:
        raise ValueError(f"{path}: missing centroid distances for types {missing}")
    return [float(value) for value in values]


def build_constraints_vectors(
    ipd_matrix: list[list[float]],
    *,
    ipd_scale: float = 1.0,
    mask_last_chromosome: bool = True,
    homologue_distances: list[float] | None = None,
    centroid_distances: list[float] | None = None,
) -> tuple[list[float], list[int]]:
    """Return historical upper-triangle expected values and calculation mask."""
    chromosome_types = len(ipd_matrix)
    if chromosome_types == 0 or any(
        len(row) != chromosome_types for row in ipd_matrix
    ):
        raise ValueError("IPD matrix must be non-empty and square")
    if not math.isfinite(ipd_scale) or ipd_scale <= 0.0:
        raise ValueError("ipd_scale must be finite and positive")
    if homologue_distances is not None and len(homologue_distances) != chromosome_types:
        raise ValueError(
            "homologue distance count must match the number of chromosome types"
        )
    if centroid_distances is not None and len(centroid_distances) != chromosome_types:
        raise ValueError(
            "centroid distance count must match the number of chromosome types"
        )

    # The final row/column is the inactive centroid placeholder retained by the
    # C initializer and the downstream MD reader.
    matrix_size = chromosome_types + 1
    expected = [[0.0 for _ in range(matrix_size)] for _ in range(matrix_size)]
    to_calc = [[0 for _ in range(matrix_size)] for _ in range(matrix_size)]

    excluded = chromosome_types - 1 if mask_last_chromosome else None
    for chrom_i in range(chromosome_types):
        for chrom_j in range(chromosome_types):
            if chrom_i == chrom_j:
                diagonal = (
                    homologue_distances[chrom_i]
                    if homologue_distances is not None
                    else ipd_matrix[chrom_i][chrom_i]
                )
                expected[chrom_i][chrom_j] = ipd_scale * diagonal
                continue
            expected[chrom_i][chrom_j] = ipd_scale * ipd_matrix[chrom_i][chrom_j]
            if excluded is None or (chrom_i != excluded and chrom_j != excluded):
                to_calc[chrom_i][chrom_j] = 1
        if centroid_distances is not None:
            expected[chrom_i][chromosome_types] = (
                ipd_scale * centroid_distances[chrom_i]
            )
            expected[chromosome_types][chrom_i] = (
                ipd_scale * centroid_distances[chrom_i]
            )

    expected_upper: list[float] = []
    mask_upper: list[int] = []
    for chrom_i in range(matrix_size):
        for chrom_j in range(chrom_i, matrix_size):
            expected_upper.append(expected[chrom_i][chrom_j])
            mask_upper.append(to_calc[chrom_i][chrom_j])
    return expected_upper, mask_upper


def write_constraints_vector(
    path: Path, expected_upper: list[float], mask_upper: list[int]
) -> None:
    if len(expected_upper) != len(mask_upper):
        raise ValueError("expected vector and mask lengths differ")
    path.parent.mkdir(parents=True, exist_ok=True)
    expected_line = "1.100000 " + " ".join(
        f"{value:.6f}" for value in expected_upper
    ) + " 1.000000\n"
    mask_line = "1.200000 " + " ".join(str(value) for value in mask_upper) + " 1.000000\n"
    path.write_text(expected_line + mask_line, encoding="utf-8")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Generate ConstraintsVector.dat directly from triplet-format IPD.dat."
    )
    parser.add_argument("--config", default="pipeline/pipeline_config.json")
    parser.add_argument("--input-file", default=None, help="Override IPD.dat path.")
    parser.add_argument("--output-file", default=None, help="Override output path.")
    parser.add_argument(
        "--homologue-distances-file",
        default=None,
        help=(
            "Optional two-column legacy diagonal values. These inactive values are "
            "only needed for byte/numeric reproduction of historical vectors."
        ),
    )
    parser.add_argument(
        "--centroid-distances-file",
        default=None,
        help=(
            "Optional legacy inactive centroid placeholders, as a two-column "
            "table or historical chromosome-properties file."
        ),
    )
    parser.add_argument("--ipd-scale", type=float, default=1.0)
    parser.add_argument(
        "--include-last-chromosome",
        action="store_true",
        help="Include off-diagonal constraints involving the final chromosome type.",
    )
    args = parser.parse_args()

    config_path = Path(args.config).resolve()
    config, project_root = load_pipeline_config(config_path)
    files_cfg = config.get("files", {})
    paths_cfg = config.get("paths", {})

    input_path = (
        resolve_path(project_root, args.input_file)
        if args.input_file
        else resolve_path(
            project_root,
            expand_config_path(files_cfg["ipd_hic_basic"], paths_cfg),
        )
    )
    output_path = (
        resolve_path(project_root, args.output_file)
        if args.output_file
        else resolve_path(
            project_root,
            expand_config_path(files_cfg["expected_mat"], paths_cfg),
        )
    )

    homologue_path: Path | None = None
    if args.homologue_distances_file:
        homologue_path = resolve_path(project_root, args.homologue_distances_file)
    elif files_cfg.get("ipd_homologue"):
        homologue_path = resolve_path(
            project_root,
            expand_config_path(files_cfg["ipd_homologue"], paths_cfg),
        )

    centroid_path: Path | None = None
    if args.centroid_distances_file:
        centroid_path = resolve_path(project_root, args.centroid_distances_file)
    elif files_cfg.get("centroid_distances"):
        centroid_path = resolve_path(
            project_root,
            expand_config_path(files_cfg["centroid_distances"], paths_cfg),
        )

    ipd_matrix, chromosome_types = read_ipd_triplets(input_path)
    homologue_distances = (
        read_homologue_distances(homologue_path, chromosome_types)
        if homologue_path is not None
        else None
    )
    centroid_distances = (
        read_centroid_distances(centroid_path, chromosome_types)
        if centroid_path is not None
        else None
    )
    expected_upper, mask_upper = build_constraints_vectors(
        ipd_matrix,
        ipd_scale=args.ipd_scale,
        mask_last_chromosome=not args.include_last_chromosome,
        homologue_distances=homologue_distances,
        centroid_distances=centroid_distances,
    )
    write_constraints_vector(output_path, expected_upper, mask_upper)
    print(
        f"Wrote {len(expected_upper)} expected values and mask entries "
        f"from {input_path} to {output_path}"
    )


if __name__ == "__main__":
    main()
