"""Lazy access to a directory of analysis-dump snapshots."""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from pathlib import Path
import re

from chromosome_analysis.io.configuration import read_configuration
from chromosome_analysis.models import Configuration


def discover_timesteps(
    directory: str | Path,
    *,
    prefix: str = "Conf-Anadump_",
    suffix: str = ".dat",
) -> list[int]:
    """Return sorted timesteps whose filenames exactly match prefix/time/suffix."""

    root = Path(directory).expanduser()
    pattern = re.compile(rf"^{re.escape(prefix)}([0-9]+){re.escape(suffix)}$")
    timesteps: list[int] = []
    for path in root.iterdir():
        match = pattern.match(path.name)
        if path.is_file() and match:
            timesteps.append(int(match.group(1)))
    return sorted(timesteps)


def iter_configurations(
    directory: str | Path,
    timesteps: Iterable[int],
    *,
    nsurf: int,
    nchrom: int,
    npatch: int,
    prefix: str = "Conf-Anadump_",
    suffix: str = ".dat",
) -> Iterator[Configuration]:
    """Yield requested snapshots without loading a full trajectory into memory."""

    root = Path(directory).expanduser()
    for timestep in timesteps:
        timestep = int(timestep)
        yield read_configuration(
            root / f"{prefix}{timestep}{suffix}",
            timestep,
            nsurf,
            nchrom,
            npatch,
        )


def read_trajectory(
    directory: str | Path,
    timesteps: Iterable[int],
    *,
    nsurf: int,
    nchrom: int,
    npatch: int,
    prefix: str = "Conf-Anadump_",
    suffix: str = ".dat",
) -> list[Configuration]:
    """Materialize selected snapshots; prefer ``iter_configurations`` when large."""

    return list(
        iter_configurations(
            directory,
            timesteps,
            nsurf=nsurf,
            nchrom=nchrom,
            npatch=npatch,
            prefix=prefix,
            suffix=suffix,
        )
    )

