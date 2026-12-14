#!/usr/bin/env python3
"""Verify canonical inputs and run the short local MD benchmark."""

import argparse
import hashlib
import json
import math
import subprocess
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd

from chromosome_analysis.io import read_thermo


HERE = Path(__file__).resolve().parent
REPO = HERE.parent
REFERENCE = HERE / "reference"
PROCESSED = REPO / "processed_HiC_epigenomic_data"
ACTIVITIES = (0.04, 0.5, 1.0)
SMOKE_MESH = {"n_surf_basic_points": 250, "n_surf_cyc_points": 90, "refine_rounds": 1}

sys.path.insert(0, str(REPO))
from pipeline.verify_inputs import bundles, partitions, processed


def verify_inputs():
    for row in (HERE / "inputs.sha256").read_text().splitlines():
        expected, relative = row.split("  ", 1)
        path = REFERENCE / relative
        if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Canonical input checksum mismatch: {path}")
    files, _ = processed({
        "paths": {},
        "files": dict(zip(
            ("hic_experiment_matrix", "ipd_hic_basic", "iad_rnaseq_hicmask", "chrom_props", "expected_mat"),
            (str(PROCESSED / f"{stem}.dat") for stem in
             ("HiC_expt_mat", "IPD", "IAD", "ChromPartitionProps", "ConstraintsVector")),
        )),
    }, REPO)
    for geometry in ("ell", "sph"):
        bundles(REFERENCE / "inputs" / geometry, files["iad_rnaseq_hicmask"],
                partitions(files["chrom_props"]), geometry=geometry)


def rebuild_inputs(output, smoke, fresh_las):
    data = output / "prepared"
    config = {
        "core_config": str(REPO / "pipeline/pipeline_config.json"),
        "paths": {
            "project_root": str(REPO), "data_root": str(data),
            "hic_pairwise_filt_dir": str(REPO / "HiC_LAS_data/filtered"),
        },
        "files": {
            "features_matrix_norm": str(REPO / "sequence_data/features_matrix_all_loci_norm.csv.gz"),
            "chromosome_sizes": str(REFERENCE / "matrices/chromosome_sizes.sizes"),
        },
        "stages": {
            "init_positions_ell": {"params": {"nset": 1, "MCiter": 1000}},
            "prep_surf_meshes_ell": {"params": {"nset": 1}},
        },
    }
    stages = []
    if fresh_las:
        config["las"] = {"factors": {"baseline": 1}}
        stages.extend(("las", "aggregate_las"))
    else:
        config["files"]["hic_experiment_matrix"] = str(PROCESSED / "HiC_expt_mat.dat")
        regions = data / "las/baseline/las_regions"
        regions.mkdir(parents=True)
        with tarfile.open(REPO / "HiC_LAS_data/baseline_regions.tar.gz") as archive:
            for member in archive:
                if not member.isfile() or Path(member.name).name != member.name:
                    raise ValueError(f"Invalid LAS archive member: {member.name}")
                with archive.extractfile(member) as stream:
                    (regions / member.name).write_bytes(stream.read())
    if smoke:
        config["stages"]["prep_surf_meshes_ell"]["params"].update(
            SMOKE_MESH,
            initial_relaxation_sweeps=100, refinement_relaxation_sweeps=100,
        )
    config_path = output / "prepare.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n")
    with (output / "prepare.log").open("w") as log:
        subprocess.run([
            sys.executable, str(REPO / "pipeline/run_pipeline.py"), "--config", str(config_path),
            "--stages", *stages, "chrom_props", "ipd_hic_basic", "iad_rnaseq_hicmask",
            "expected_mat", "verify_processed", "init_positions_ell", "prep_surf_meshes_ell", "verify_ell",
        ], stdout=log, stderr=subprocess.STDOUT, check=True)
    if not fresh_las:
        for stem in ("IPD", "IAD", "ConstraintsVector"):
            regenerated = data / "processed/baseline" / f"{stem}.dat"
            if regenerated.read_bytes() != (PROCESSED / regenerated.name).read_bytes():
                raise ValueError(f"Regenerated {stem} differs from the reference")
        regenerated_partition = partitions(data / "processed/baseline/ChromPartitionProps.dat")
        np.testing.assert_array_equal(regenerated_partition, partitions(PROCESSED / "ChromPartitionProps.dat"))
    return data / "surface_meshes", data / "processed/baseline/ConstraintsVector.dat"


def run(output, smoke, starts, constraints, mesh):
    activities = ACTIVITIES[:1] if smoke else ACTIVITIES
    steps = 100 if smoke else 3000
    passive = 100 if smoke else 20000
    params = {
        "set_id": 1, "pref": "ell", "in_suffix": "3", "tp": "0.0001",
        "starts_root": str(starts), "surface_root": str(starts), "simlength": steps,
        "compiler_flags": ["-O3"],
        "passive_init_steps": passive, "thermo": 50, "dump": 100 if smoke else 1000,
        "epsblob": 8, "eps_diffu": 4.0, "lmn": 0.1, "sgactau": 2.0,
        "sfdf": 0.001, "sigdel": 0.001, "t_sim": 0.0001,
        "workers": len(activities), "md_seeds": {"0.04": 1014, "0.5": 1060, "1": 1110},
        "sweep": {"actscale": activities, "sigactdel": [0.001], "epsij_mult": [0.75]},
    }
    params.update(mesh)
    config = {
        "paths": {"project_root": str(REPO), "dediff_runs_dir": str(output / "runs")},
        "files": {"expected_mat": str(constraints)},
        "stages": {"dediff_simulation_test": {"params": params}},
    }
    config_path = output / "run.json"
    config_path.write_text(json.dumps(config, indent=2) + "\n")
    with (output / "run.log").open("w") as log:
        subprocess.run(
            [sys.executable, str(REPO / "run_test.py"), "--config", str(config_path)],
            stdout=log, stderr=subprocess.STDOUT, check=True,
        )

    tables = []
    for activity in activities:
        directory, = (output / "runs").glob(f"Set_*/*_as{activity:g}")
        table = read_thermo(directory / "Conf-thermo.dat")
        series = table[["timestep", "intermingling_energy"]].rename(columns={"intermingling_energy": "E_IM"})
        if not np.array_equal(series.timestep, np.arange(0, steps, 50)) or not np.isfinite(series.E_IM).all():
            raise ValueError(f"Nonfinite or incomplete thermo output in {directory}")
        tables.append(series.assign(v_a=activity)[["v_a", "timestep", "E_IM"]])
    return pd.concat(tables, ignore_index=True)


def plot(table, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(6, 3.2), layout="constrained")
    for activity, series in table.groupby("v_a"):
        ax.plot(series.timestep, series.E_IM, label=f"{activity:g}")
    ax.set(xlabel="Production MD step", ylabel=r"$E_{\rm IM}$")
    ax.legend(title=r"$v_a$", frameon=False)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--smoke", action="store_true")
    mode.add_argument("--verify-inputs", action="store_true")
    mode.add_argument("--capture-reference", action="store_true",
                      help="Export a candidate reference without replacing the shipped files")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--rebuild-inputs", action="store_true",
                        help="Use the reference Hi-C and LAS regions to regenerate MD inputs")
    inputs.add_argument("--fresh-las", action="store_true",
                        help="Run LAS on the packaged contact matrices and regenerate MD inputs")
    parser.add_argument("--atol", type=float, default=0.005)
    args = parser.parse_args()
    verify_inputs()
    print("Canonical input checksums verified.", flush=True)
    if args.verify_inputs:
        return
    if args.out is None:
        parser.error("--out must identify a fresh output directory")
    if not math.isfinite(args.atol) or args.atol < 0:
        parser.error("--atol must be finite and nonnegative")
    output = args.out.resolve()
    output.mkdir(parents=True, exist_ok=False)
    rebuilt = args.rebuild_inputs or args.fresh_las
    if rebuilt:
        starts, constraints = rebuild_inputs(output, args.smoke, args.fresh_las)
    else:
        starts, constraints = REFERENCE / "inputs/ell", PROCESSED / "ConstraintsVector.dat"
    table = run(output, args.smoke, starts, constraints, SMOKE_MESH if rebuilt and args.smoke else {})
    table.to_csv(output / "energy.csv", index=False, float_format="%.6f")
    if args.smoke:
        print(f"Smoke test passed. See {output / 'run.log'}.")
        return

    plot(table, output / "energy.png")
    if args.capture_reference:
        return
    expected = pd.read_csv(REFERENCE / "energy.csv")
    pd.testing.assert_frame_equal(table[["v_a", "timestep"]], expected[["v_a", "timestep"]])
    difference = np.abs(table.E_IM - expected.E_IM)
    if rebuilt:
        table.assign(reference_E_IM=expected.E_IM, difference=table.E_IM - expected.E_IM).to_csv(
            output / "comparison.csv", index=False,
        )
        print(f"Maximum absolute difference from the prepared-start reference: {difference.max():.6g}")
        return
    print(f"Maximum absolute E_IM difference: {difference.max():.6g} (tolerance {args.atol:g})")
    if not np.all(difference <= args.atol):
        raise SystemExit(f"Benchmark tolerance exceeded. Inspect {output / 'energy.csv'}.")
    print(f"Benchmark passed. See {output / 'energy.png'}.")


if __name__ == "__main__":
    main()
