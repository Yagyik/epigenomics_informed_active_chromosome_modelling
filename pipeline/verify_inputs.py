#!/usr/bin/env python3
"""Verify processed matrices and prepared MD input bundles."""

import argparse
import hashlib
import json
import sys
from itertools import combinations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from genConstraintsInteractions.build_intmat_from_iad import intmat_text
from pipeline.config_utils import expand_config_path, load_pipeline_config, load_stage_params, resolve_configured_path, resolve_path


AUTOSOMAL_PAIRS = set(combinations(range(1, 23), 2))
CHROMOSOME_PAIRS = {(i, j) for i in range(1, 24) for j in range(1, 24)}


def describe(path):
    with path.open("rb") as stream:
        digest = hashlib.sha256()
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return {"bytes": path.stat().st_size, "sha256": digest.hexdigest()}


def verify_matrix(path, pairs, offset=0):
    table = np.loadtxt(path, ndmin=2)
    if table.shape != (len(pairs), 3) or not np.isfinite(table).all():
        raise ValueError(f"{path}: incorrect shape or nonfinite matrix entries")
    keys = table[:, :2] + offset
    if set(map(tuple, keys.tolist())) != pairs:
        raise ValueError(f"{path}: invalid, duplicate or missing chromosome pairs")
    return describe(path)


def partitions(path):
    table = np.loadtxt(path, ndmin=2)
    if table.shape not in ((23, 8), (46, 8)) or not np.isfinite(table).all():
        raise ValueError(f"{path}: expected 23 or 46 finite eight-column chromosome rows")
    if not np.all(table[:, 2] == np.resize(np.arange(1, 24), len(table))):
        raise ValueError(f"{path}: unexpected chromosome type order")
    if np.any(table[:, 1] <= 0) or np.any(table[:, 5:] < 0):
        raise ValueError(f"{path}: invalid masses or fractions")
    return table if len(table) == 46 else np.tile(table, (2, 1))


def verify_start(path, partition, *, mass_scale, ec_surface, lamin_surface):
    particles = np.loadtxt(path, skiprows=1, ndmin=2)
    if particles.shape != (46 * 24, 13) or not np.isfinite(particles).all():
        raise ValueError(f"{path}: invalid SimStart shape or values")
    groups = particles.reshape(46, 24, 13)
    if not np.all(groups[..., 0] == np.arange(1, 47)[:, None]):
        raise ValueError(f"{path}: inconsistent physical chromosome IDs")
    if not np.all(groups[:, 0, 1] == partition[:, 2]) or np.any(groups[:, 1:, 1]):
        raise ValueError(f"{path}: unexpected chromosome type or domain ordering")
    ec, hc, lamin = partition[:, 5:8].T
    surface = ec_surface * ec
    lamina = lamin_surface * lamin
    core = hc + (1 - ec_surface) * ec + (1 - lamin_surface) * lamin
    fractions = np.column_stack((core, np.repeat((surface / 22)[:, None], 22, axis=1), lamina))
    expected_masses = fractions * partition[:, 1, None]
    np.testing.assert_allclose(groups[..., 9], expected_masses, atol=1e-6, rtol=0, err_msg=str(path))
    np.testing.assert_allclose(groups[..., 8], (expected_masses / mass_scale)**0.3333,
                               atol=1e-6, rtol=0, err_msg=str(path))
    return describe(path)


def verify_mesh(fixed, cycle, *, support_points=2500, cycle_points=1000):
    support = np.loadtxt(fixed, ndmin=2)
    triangles = np.loadtxt(cycle, ndmin=2)
    for path, table, shape in ((fixed, support, (support_points, 5)), (cycle, triangles, (cycle_points, 8))):
        if (table.shape != shape or not np.isfinite(table).all() or np.any(table[:, 1] <= 0)
                or not np.array_equal(table[:, 0], np.arange(len(table)))):
            raise ValueError(f"{path}: invalid prepared mesh shape, IDs, radii or coordinates")
    vertices = triangles[:, 5:]
    limit = (len(support) + np.arange(len(triangles)))[:, None]
    if np.any(vertices != vertices.astype(int)) or np.any(vertices < 0) or np.any(vertices >= limit):
        raise ValueError(f"{cycle}: invalid support vertex index")


def processed(config, project):
    paths = config["paths"]
    keys = ("hic_experiment_matrix", "ipd_hic_basic", "iad_rnaseq_hicmask", "chrom_props", "expected_mat")
    files = {key: resolve_path(project, expand_config_path(config["files"][key], paths)) for key in keys}
    checks = [
        verify_matrix(files["hic_experiment_matrix"], AUTOSOMAL_PAIRS, 1),
        verify_matrix(files["ipd_hic_basic"], CHROMOSOME_PAIRS),
        verify_matrix(files["iad_rnaseq_hicmask"], AUTOSOMAL_PAIRS),
    ]
    partitions(files["chrom_props"])
    with files["expected_mat"].open() as stream:
        reference = {}
        for line in stream:
            row = line.split()
            if row:
                marker = float(row[0])
                if marker in reference:
                    raise ValueError(f"{files['expected_mat']}: duplicate reference marker")
                reference[marker] = np.asarray(row[1:], dtype=float)
    if set(reference) != {1.1, 1.2} or any(
        not 299 <= len(row) <= 301 or not np.isfinite(row).all() for row in reference.values()
    ) or not np.isin(reference[1.2][:299], (0, 1)).all():
        raise ValueError(f"{files['expected_mat']}: expected 299 targets and flags")
    checks.extend(describe(files[key]) for key in keys[3:])
    return files, {files[key].name: check for key, check in zip(keys, checks)}


def bundles(root, iad, partition, *, geometry, mass_scale=4, ec_surface=1.0,
            lamin_surface=1.0, epsij_rescale=1.0, refine_rounds=5,
            support_points=2500, cycle_points=1000, mesh_directory="prepSurf_perturb"):
    directories = sorted(root.glob(f"Set_*_in*_{geometry}*"))
    if not directories:
        raise ValueError(f"{root}: no input bundles")
    report = {}
    for directory in directories:
        start, = directory.glob("*-SimStart_*.dat")
        interactions, = directory.glob("*-IntMat_*.dat")
        fixed, = (directory / mesh_directory).glob(f"Conf-finalfixedSurfFile_*_{refine_rounds}.dat")
        cycle, = (directory / mesh_directory).glob(f"Conf-SurfCyc_*_{refine_rounds}.dat")
        report[str(start.relative_to(root))] = verify_start(
            start, partition, mass_scale=mass_scale, ec_surface=ec_surface, lamin_surface=lamin_surface,
        )
        if interactions.read_text() != intmat_text(start, iad, epsij_rescale=epsij_rescale):
            raise ValueError(f"{interactions}: differs from projected, normalized IAD")
        verify_mesh(fixed, cycle, support_points=support_points, cycle_points=cycle_points)
        for file in (interactions, fixed, cycle):
            metadata = describe(file)
            if not metadata["bytes"]:
                raise ValueError(f"{file}: empty input file")
            report[str(file.relative_to(root))] = metadata
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", type=Path, required=True)
    parser.add_argument("--geometry", choices=("ell", "sph"))
    parser.add_argument("--expected", type=Path, help="Compare file hashes with a previous verification report")
    args = parser.parse_args()
    config, root = load_pipeline_config(args.config)
    files, report = processed(config, root)
    if args.geometry:
        directory = resolve_configured_path(config, root, "surface_meshes_dir")
        params = load_stage_params(config, root, f"init_positions_{args.geometry}")
        mesh = load_stage_params(config, root, f"prep_surf_meshes_{args.geometry}")
        report.update(bundles(
            directory, files["iad_rnaseq_hicmask"], partitions(files["chrom_props"]),
            geometry=args.geometry,
            mass_scale=float(params.get("mscalefact", 4)),
            ec_surface=float(params.get("ec_surface_fraction", 1.0)),
            lamin_surface=float(params.get("lamin_surface_fraction", 1.0)),
            epsij_rescale=float(params.get("epsij_rescale", 1.0)),
            refine_rounds=int(mesh.get("refine_rounds", 5)),
            support_points=int(mesh.get("n_surf_basic_points", 2500)),
            cycle_points=int(mesh.get("n_surf_cyc_points", 1000)),
            mesh_directory=str(mesh.get("out_dir", "prepSurf_perturb")),
        ))
    report_dir = resolve_configured_path(config, root, "manifests_dir")
    report_dir.mkdir(exist_ok=True, parents=True)
    output = report_dir / f"verified_{args.geometry or 'processed'}.json"
    if args.expected:
        expected = json.loads(args.expected.read_text())
        different = sorted(key for key in expected.keys() | report.keys() if expected.get(key) != report.get(key))
        if different:
            raise SystemExit(f"Input hashes differ from {args.expected}: {', '.join(different)}")
    output.write_text(json.dumps(report, indent=2) + "\n")
    print(f"Verified {len(report)} files. See {output}.")


if __name__ == "__main__":
    main()
