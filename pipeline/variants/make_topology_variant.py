#!/usr/bin/env python3
"""Perturb masses and radii in a SimStart."""

from __future__ import annotations

import argparse
import random
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from pipeline.variants.topology import (
    apply_domain_volume_perturbation,
    apply_homologue_volume_perturbation,
    read_simstart,
    write_simstart,
)


def main() -> None:
    methods = {
        "domain_volume": apply_domain_volume_perturbation,
        "homologue_volume": apply_homologue_volume_perturbation,
    }
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", required=True, choices=methods)
    parser.add_argument("--input-simstart", required=True, type=Path)
    parser.add_argument("--output-simstart", required=True, type=Path)
    parser.add_argument("--set-id", required=True, type=int)
    parser.add_argument("--input-intmat", type=Path)
    parser.add_argument("--output-intmat", type=Path)
    parser.add_argument("--seed", type=int, help="Defaults to the set ID")
    parser.add_argument("--volume-fraction", type=float, default=0.20)
    parser.add_argument("--expected-active-patches", type=int, default=22)
    args = parser.parse_args()
    if args.set_id < 1 or args.expected_active_patches < 1:
        parser.error("--set-id and --expected-active-patches must be positive")
    if (args.input_intmat is None) != (args.output_intmat is None):
        parser.error("--input-intmat and --output-intmat must be provided together")

    inputs = [args.input_simstart.resolve()]
    outputs = [args.output_simstart.resolve()]
    if args.input_intmat is not None:
        inputs.append(args.input_intmat.resolve())
        outputs.append(args.output_intmat.resolve())
    if set(inputs).intersection(outputs) or len(set(outputs)) != len(outputs):
        parser.error("Output paths must differ from each other and from input paths")
    for path in inputs:
        if not path.is_file():
            parser.error(f"Missing input file: {path}")

    seed = args.set_id if args.seed is None else args.seed
    topology = read_simstart(inputs[0])
    variant = methods[args.mode](
        topology, rng=random.Random(seed), fraction=args.volume_fraction,
        expected_active_patches=args.expected_active_patches,
    )
    write_simstart(outputs[0], variant)
    print(f"Wrote {outputs[0]}")
    if args.input_intmat is not None:
        outputs[1].parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(inputs[1], outputs[1])
        print(f"Wrote {outputs[1]}")


if __name__ == "__main__":
    main()
