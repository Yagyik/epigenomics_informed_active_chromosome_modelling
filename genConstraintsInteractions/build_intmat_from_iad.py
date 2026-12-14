#!/usr/bin/env python3
"""Project an IAD onto the fixed particle topology encoded by a SimStart."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True)
class Patch:
    particle: int
    chromosome: int
    chromosome_type: int
    patch_index: int
    target_type: int


def read_iad(
    path: Path, *, epsij_rescale: float = 1.0
) -> dict[tuple[int, int], float]:
    """Min-max normalize positive IAD strengths to [0, epsij_rescale]."""

    if epsij_rescale <= 0.0:
        raise ValueError("epsij_rescale must be positive")
    raw_interactions: dict[tuple[int, int], float] = {}
    for line_number, raw in enumerate(path.read_text(encoding="utf-8").splitlines(), 1):
        line = raw.strip()
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if len(fields) != 3:
            raise ValueError(f"{path}:{line_number}: expected 3 columns")
        first, second = int(fields[0]) - 1, int(fields[1]) - 1
        value = max(0.0, float(fields[2]))
        if not (0 <= first < second < 23):
            raise ValueError(f"{path}:{line_number}: invalid chromosome-type pair")
        raw_interactions[(first, second)] = value

    positive = [value for value in raw_interactions.values() if value > 0.0]
    if not positive:
        return {}
    minimum, maximum = min(positive), max(positive)
    if maximum <= minimum:
        raise ValueError(f"{path}: positive IAD range is degenerate")
    return {
        pair: epsij_rescale * (value - minimum) / (maximum - minimum)
        for pair, value in raw_interactions.items()
        if value > 0.0
    }


def read_patches(path: Path) -> list[Patch]:
    lines = [
        line.split()
        for line in path.read_text(encoding="utf-8").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    if len(lines) != 1105 or len(lines[0]) != 1:
        raise ValueError(f"{path}: expected one header plus 1104 particle rows")

    patches: list[Patch] = []
    current_chromosome = -1
    current_type = -1
    patch_index = 0
    target_types: list[int] = []
    for particle, fields in enumerate(lines[1:]):
        if len(fields) != 13:
            raise ValueError(f"{path}: particle row {particle} does not have 13 columns")
        chromosome = int(fields[0]) - 1
        row_type = int(fields[1])
        if row_type != 0:
            current_chromosome = chromosome
            current_type = row_type - 1
            patch_index = 0
            target_types = [value for value in range(23) if value != current_type]
            continue
        if chromosome != current_chromosome:
            raise ValueError(f"{path}: patch row {particle} changed chromosome unexpectedly")
        patch_index += 1
        if patch_index <= 22:
            patches.append(
                Patch(
                    particle=particle,
                    chromosome=current_chromosome,
                    chromosome_type=current_type,
                    patch_index=patch_index,
                    target_type=target_types[patch_index - 1],
                )
            )
        elif patch_index != 23:
            raise ValueError(f"{path}: too many patches for chromosome {chromosome + 1}")

    if len(patches) != 46 * 22:
        raise ValueError(f"{path}: expected 1012 interaction patches, found {len(patches)}")
    return patches


def intmat_text(
    simstart: Path,
    iad: Path,
    *,
    epsij_rescale: float = 1.0,
) -> str:
    interactions = read_iad(iad, epsij_rescale=epsij_rescale)
    patches = read_patches(simstart)
    rows: list[str] = []
    for offset, first in enumerate(patches[:-1]):
        for second in patches[offset + 1 :]:
            if first.chromosome == second.chromosome:
                continue
            if first.chromosome_type == second.chromosome_type:
                continue
            if first.target_type != second.chromosome_type:
                continue
            if second.target_type != first.chromosome_type:
                continue
            pair = tuple(sorted((first.chromosome_type, second.chromosome_type)))
            value = interactions.get(pair, 0.0)
            if value <= 0.01:
                continue
            rows.append(
                f"{first.particle} {second.particle} "
                f"{first.chromosome} {first.patch_index} "
                f"{second.chromosome} {second.patch_index} {value:f}\n"
            )
    return "".join(rows)


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--simstart", type=Path, required=True)
    parser.add_argument("--iad", type=Path, required=True)
    parser.add_argument("--epsij-rescale", type=float, default=1.0)
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--output", type=Path)
    action.add_argument("--verify", type=Path)
    args = parser.parse_args()

    expected = intmat_text(
        args.simstart,
        args.iad,
        epsij_rescale=args.epsij_rescale,
    )
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(expected, encoding="utf-8")
        print(f"wrote {len(expected.splitlines())} rows to {args.output}")
        return 0

    observed = args.verify.read_text(encoding="utf-8")
    if observed != expected:
        raise SystemExit(f"FAIL: {args.verify} is not the exact projected IntMat")
    print(f"PASS: {args.verify} ({len(expected.splitlines())} rows)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
