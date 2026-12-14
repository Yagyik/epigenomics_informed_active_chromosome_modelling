"""Readers for analysis dumps and sparse interaction matrices."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np

from chromosome_analysis.models import Configuration


def _tokens(lines: list[str], one_based_line: int, minimum: int) -> list[str]:
    try:
        values = lines[one_based_line - 1].split()
    except IndexError as exc:
        raise ValueError(f"configuration is truncated before line {one_based_line}") from exc
    if len(values) < minimum:
        raise ValueError(
            f"configuration line {one_based_line} has {len(values)} fields; "
            f"expected at least {minimum}"
        )
    return values


def read_configuration(
    path: str | Path,
    timestep: int,
    nsurf: int,
    nchrom: int,
    npatch: int,
) -> Configuration:
    """Read one ``Conf-Anadump_<t>.dat`` snapshot.

    Parameters match the historical reader because the dump itself does not
    encode ``nsurf``, ``nchrom`` and ``npatch`` separately. Chromosome IDs and
    domain IDs remain zero-based in the returned objects.
    """

    if min(nsurf, nchrom, npatch) < 0 or nchrom == 0 or nchrom % 2:
        raise ValueError(
            "nsurf and npatch must be non-negative; nchrom must be positive and even"
        )

    snapshot_path = Path(path).expanduser()
    lines = snapshot_path.read_text(encoding="utf-8").splitlines()
    expected_atoms = nsurf + nchrom + nchrom * 2 * npatch

    atom_count_fields = _tokens(lines, 4, 1)
    file_atom_count = int(atom_count_fields[0])
    if file_atom_count != expected_atoms:
        raise ValueError(
            f"{snapshot_path}: dump contains {file_atom_count} atoms, "
            f"but nsurf={nsurf}, nchrom={nchrom}, npatch={npatch} imply "
            f"{expected_atoms}"
        )

    ella = float(_tokens(lines, 6, 2)[1])
    ellb = float(_tokens(lines, 7, 2)[1])
    ellc = float(_tokens(lines, 8, 2)[1])

    surfx = np.zeros(nsurf, dtype=np.float64)
    surfy = np.zeros(nsurf, dtype=np.float64)
    surfz = np.zeros(nsurf, dtype=np.float64)
    surfid = np.zeros(nsurf, dtype=np.int64)
    surfrad = 0.0

    array_shape = (nchrom, npatch + 1)
    chrcentx = np.zeros(nchrom, dtype=np.float64)
    chrcenty = np.zeros(nchrom, dtype=np.float64)
    chrcentz = np.zeros(nchrom, dtype=np.float64)
    chrrad = np.zeros(nchrom, dtype=np.float64)
    patchlist = np.zeros(array_shape, dtype=np.int64)
    patchfundx = np.zeros(array_shape, dtype=np.float64)
    patchfundy = np.zeros(array_shape, dtype=np.float64)
    patchfundz = np.zeros(array_shape, dtype=np.float64)
    patchfundrad = np.zeros(array_shape, dtype=np.float64)
    patchx = np.zeros(array_shape, dtype=np.float64)
    patchy = np.zeros(array_shape, dtype=np.float64)
    patchz = np.zeros(array_shape, dtype=np.float64)
    patchvx = np.zeros(array_shape, dtype=np.float64)
    patchvy = np.zeros(array_shape, dtype=np.float64)
    patchvz = np.zeros(array_shape, dtype=np.float64)
    patchrad = np.zeros(array_shape, dtype=np.float64)
    patchpointer = np.zeros(array_shape, dtype=np.int64)

    first_atom_line = 10
    final_atom_line = first_atom_line + expected_atoms - 1
    if len(lines) < final_atom_line:
        raise ValueError(
            f"{snapshot_path}: expected atom data through line {final_atom_line}, "
            f"but file has only {len(lines)} lines"
        )

    for surface_index in range(nsurf):
        fields = _tokens(lines, first_atom_line + surface_index, 7)
        surface_id = int(fields[0])
        if not 0 <= surface_id < nsurf:
            raise ValueError(f"surface id {surface_id} is outside [0, {nsurf})")
        surfid[surface_id] = surface_id
        surfrad = float(fields[2])
        surfx[surface_id] = float(fields[4])
        surfy[surface_id] = float(fields[5])
        surfz[surface_id] = float(fields[6])

    chromosome_start = first_atom_line + nsurf
    for one_based_line in range(chromosome_start, final_atom_line + 1):
        fields = _tokens(lines, one_based_line, 11)
        chromosome_id = int(fields[1]) - 1
        chromosome_type = int(fields[3]) - 1
        if not 0 <= chromosome_id < nchrom:
            raise ValueError(
                f"line {one_based_line}: chromosome id {chromosome_id + 1} "
                f"is outside [1, {nchrom}]"
            )
        expected_type = chromosome_id % (nchrom // 2)

        if expected_type == chromosome_type:
            chrcentx[chromosome_id] = float(fields[5])
            chrcenty[chromosome_id] = float(fields[6])
            chrcentz[chromosome_id] = float(fields[7])
            chrrad[chromosome_id] = float(fields[4])
            patchlist[chromosome_id, 0] = int(fields[2])
            continue

        patch_id = int(fields[2])
        if not 1 <= patch_id <= npatch:
            raise ValueError(
                f"line {one_based_line}: patch id {patch_id} is outside [1, {npatch}]"
            )
        patchlist[chromosome_id, patch_id] = int(fields[0])
        velocity = np.asarray(fields[8:11], dtype=np.float64)
        if np.dot(velocity, velocity) == 0.0:
            patchfundx[chromosome_id, patch_id] = float(fields[5])
            patchfundy[chromosome_id, patch_id] = float(fields[6])
            patchfundz[chromosome_id, patch_id] = float(fields[7])
            patchfundrad[chromosome_id, patch_id] = float(fields[4])
        else:
            patchx[chromosome_id, patch_id] = float(fields[5])
            patchy[chromosome_id, patch_id] = float(fields[6])
            patchz[chromosome_id, patch_id] = float(fields[7])
            patchvx[chromosome_id, patch_id] = velocity[0]
            patchvy[chromosome_id, patch_id] = velocity[1]
            patchvz[chromosome_id, patch_id] = velocity[2]
            patchrad[chromosome_id, patch_id] = float(fields[4])
            patchpointer[chromosome_id, patch_id] = chromosome_type + 1

    return Configuration(
        timestep=timestep,
        nsurf=nsurf,
        nchrom=nchrom,
        npatch=npatch,
        surfrad=surfrad,
        ella=ella,
        ellb=ellb,
        ellc=ellc,
        surfx=surfx,
        surfy=surfy,
        surfz=surfz,
        surfid=surfid,
        chrcentx=chrcentx,
        chrcenty=chrcenty,
        chrcentz=chrcentz,
        chrrad=chrrad,
        patchlist=patchlist,
        patchfundx=patchfundx,
        patchfundy=patchfundy,
        patchfundz=patchfundz,
        patchfundrad=patchfundrad,
        patchx=patchx,
        patchy=patchy,
        patchz=patchz,
        patchvx=patchvx,
        patchvy=patchvy,
        patchvz=patchvz,
        patchrad=patchrad,
        patchpointer=patchpointer,
    )


def read_interaction_matrix(
    path: str | Path,
    configuration: Configuration,
) -> np.ndarray:
    """Read the seven-column sparse matrix used by the analysis pipeline."""

    matrix_size = configuration.nchrom * (configuration.npatch + 1)
    matrix = np.zeros((matrix_size, matrix_size), dtype=np.float64)
    matrix_path = Path(path).expanduser()
    with matrix_path.open("r", encoding="utf-8") as stream:
        for line_number, line in enumerate(stream, start=1):
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            fields = line.split()
            if len(fields) < 7:
                raise ValueError(
                    f"{matrix_path}:{line_number}: expected at least 7 columns"
                )
            first, second = int(fields[0]), int(fields[1])
            if not (0 <= first < matrix_size and 0 <= second < matrix_size):
                raise ValueError(
                    f"{matrix_path}:{line_number}: matrix index ({first}, {second}) "
                    f"is outside a {matrix_size}x{matrix_size} matrix"
                )
            matrix[first, second] = float(fields[6])
    return matrix


def read_config(
    conffile: str | Path,
    time: int,
    nsurf: int,
    nchrom: int,
    npatch: int,
) -> Configuration:
    """Compatibility alias for the historical ``read_config`` function."""

    return read_configuration(conffile, time, nsurf, nchrom, npatch)


def read_int_mat(path: str | Path, configuration: Configuration) -> np.ndarray:
    """Compatibility alias using a PEP-8 spelling."""

    return read_interaction_matrix(path, configuration)


def parse_file(path: str | Path) -> dict[str, Any]:
    """Load a JSON configuration file (legacy convenience API)."""

    import json

    with Path(path).open("r", encoding="utf-8") as stream:
        document = json.load(stream)
    if not isinstance(document, dict):
        raise TypeError(f"expected a JSON object in {path}")
    return document
