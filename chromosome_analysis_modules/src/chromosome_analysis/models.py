"""Chromosome configuration and geometry records."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import NDArray


FloatArray = NDArray[np.float64]
IntArray = NDArray[np.int64]


@dataclass(slots=True)
class Chromosome:
    """One chromosome and its domain/patch coordinates in a snapshot."""

    timestep: int
    chrid: int
    nchrom: int
    npatch: int
    chrcentx: float
    chrcenty: float
    chrcentz: float
    chrrad: float
    patchlist: IntArray
    patchfundx: FloatArray
    patchfundy: FloatArray
    patchfundz: FloatArray
    patchfundrad: FloatArray
    patchx: FloatArray
    patchy: FloatArray
    patchz: FloatArray
    patchvx: FloatArray
    patchvy: FloatArray
    patchvz: FloatArray
    patchrad: FloatArray
    patchpointer: IntArray
    basecount: int = 0
    chrtype: int = field(init=False)
    gcount: IntArray = field(init=False)

    def __post_init__(self) -> None:
        if self.nchrom <= 0 or self.nchrom % 2:
            raise ValueError("nchrom must be a positive even number")
        self.chrtype = self.chrid % (self.nchrom // 2)
        self.gcount = np.arange(
            self.basecount,
            self.basecount + self.patchpointer.shape[0],
            dtype=np.int64,
        )

    @property
    def active_patch_count(self) -> int:
        """Number of active domains recorded in ``patchlist[0]``."""

        return int(self.patchlist[0])


@dataclass(slots=True)
class Configuration:
    """A membrane and all chromosomes at one simulation timestep."""

    timestep: int
    nsurf: int
    nchrom: int
    npatch: int
    surfrad: float
    ella: float
    ellb: float
    ellc: float
    surfx: FloatArray
    surfy: FloatArray
    surfz: FloatArray
    surfid: IntArray
    chrcentx: FloatArray
    chrcenty: FloatArray
    chrcentz: FloatArray
    chrrad: FloatArray
    patchlist: IntArray
    patchfundx: FloatArray
    patchfundy: FloatArray
    patchfundz: FloatArray
    patchfundrad: FloatArray
    patchx: FloatArray
    patchy: FloatArray
    patchz: FloatArray
    patchvx: FloatArray
    patchvy: FloatArray
    patchvz: FloatArray
    patchrad: FloatArray
    patchpointer: IntArray
    chromarr: NDArray[np.object_] = field(init=False)

    def __post_init__(self) -> None:
        chromosomes: list[Chromosome] = []
        basecount = 0
        for chromosome_id in range(self.nchrom):
            chromosome = Chromosome(
                timestep=self.timestep,
                chrid=chromosome_id,
                nchrom=self.nchrom,
                npatch=self.npatch,
                chrcentx=float(self.chrcentx[chromosome_id]),
                chrcenty=float(self.chrcenty[chromosome_id]),
                chrcentz=float(self.chrcentz[chromosome_id]),
                chrrad=float(self.chrrad[chromosome_id]),
                patchlist=self.patchlist[chromosome_id],
                patchfundx=self.patchfundx[chromosome_id],
                patchfundy=self.patchfundy[chromosome_id],
                patchfundz=self.patchfundz[chromosome_id],
                patchfundrad=self.patchfundrad[chromosome_id],
                patchx=self.patchx[chromosome_id],
                patchy=self.patchy[chromosome_id],
                patchz=self.patchz[chromosome_id],
                patchvx=self.patchvx[chromosome_id],
                patchvy=self.patchvy[chromosome_id],
                patchvz=self.patchvz[chromosome_id],
                patchrad=self.patchrad[chromosome_id],
                patchpointer=self.patchpointer[chromosome_id],
                basecount=basecount,
            )
            chromosomes.append(chromosome)
            # Preserve the indexing convention in legacy Structures.py.
            basecount += self.patchpointer[chromosome_id].shape[0]
        self.chromarr = np.asarray(chromosomes, dtype=object)

    @property
    def chromosomes(self) -> NDArray[np.object_]:
        """Descriptive alias for the legacy ``chromarr`` attribute."""

        return self.chromarr

    @property
    def axes(self) -> tuple[float, float, float]:
        return self.ella, self.ellb, self.ellc


@dataclass(frozen=True, slots=True)
class ReferenceQuantities:

    lengthlist: tuple[float, ...] = (
        24.8, 24.3, 19.8, 19.1, 18.1, 17.1, 15.9, 14.6, 14.1, 13.6,
        13.5, 13.4, 11.5, 10.7, 10.3, 9.0, 8.1, 7.8, 5.9, 6.3, 4.8,
        5.1, 15.5, 24.8, 24.3, 19.8, 19.1, 18.1, 17.1, 15.9, 14.6,
        14.1, 13.6, 13.5, 13.4, 11.5, 10.7, 10.3, 9.0, 8.1, 7.8, 5.9,
        6.3, 4.8, 5.1, 15.5,
    )
    ecfraclist: tuple[float, ...] = (
        0.60, 0.52, 0.63, 0.63, 0.59, 0.64, 0.51, 0.66, 0.62, 0.596,
        0.65, 0.44, 0.49, 0.62, 0.72, 0.67, 0.73, 0.67, 0.61, 0.54,
        0.646, 0.42, 0.5, 0.60, 0.52, 0.63, 0.63, 0.59, 0.64, 0.51,
        0.66, 0.62, 0.596, 0.65, 0.44, 0.49, 0.62, 0.72, 0.67, 0.73,
        0.67, 0.61, 0.54, 0.646, 0.42, 0.5,
    )
    explengthlist: tuple[float, ...] = (24.3, 19.1, 14.6, 11.5, 10.7, 6.3)
    expecfraclist: tuple[float, ...] = (0.52, 0.63, 0.66, 0.49, 0.62, 0.54)
    expidlist: tuple[int, ...] = (2, 4, 8, 13, 14, 20)
    expRglist: tuple[float, ...] = (
        3.10793471445247, 2.82976842052184, 2.8714241285949,
        2.35809288836717, 2.43914060391052, 2.78441863921879,
    )
    expkappasqlist: tuple[float, ...] = (
        0.331649822034014, 0.244570725050393, 0.19792293250514,
        0.238979172798409, 0.227756935517807, 0.224796702887166,
    )
    expr1list: tuple[float, ...] = (2.61, 2.29, 2.26, 1.90, 1.96, 2.23)
    expr2list: tuple[float, ...] = (1.47, 1.34, 1.43, 1.16, 1.18, 1.33)
    expr3list: tuple[float, ...] = (0.82, 0.97, 1.03, 0.78, 0.85, 0.99)


@dataclass(slots=True)
class Constraints:
    constraint_arr: FloatArray

