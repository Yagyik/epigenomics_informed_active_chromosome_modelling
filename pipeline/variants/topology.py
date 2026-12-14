"""Mass and radius transformations for SimStart files."""

from __future__ import annotations

import copy
import math
import random
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


RADIUS_FIELD = 8
MASS_FIELD = 9
LAMIN_FIELD = 12
SIMSTART_FIELDS = 13


@dataclass
class Particle:
    fields: list[str]

    @property
    def chromosome(self) -> int:
        return int(self.fields[0])

    @property
    def particle_type(self) -> int:
        return int(self.fields[1])

    @property
    def radius(self) -> float:
        return float(self.fields[RADIUS_FIELD])

    @radius.setter
    def radius(self, value: float) -> None:
        self.fields[RADIUS_FIELD] = format_float(value)

    @property
    def mass(self) -> float:
        return float(self.fields[MASS_FIELD])

    @mass.setter
    def mass(self, value: float) -> None:
        self.fields[MASS_FIELD] = format_float(value)

    @property
    def lamin(self) -> float:
        return float(self.fields[LAMIN_FIELD])

    @property
    def is_core(self) -> bool:
        return self.particle_type > 0

    @property
    def is_lamin_patch(self) -> bool:
        return self.particle_type == 0 and self.lamin > 0.0

    @property
    def is_active_patch(self) -> bool:
        return self.particle_type == 0 and self.lamin == 0.0


@dataclass
class SimStart:
    box_line: str
    particles: list[Particle]


def format_float(value: float) -> str:
    if not math.isfinite(value):
        raise ValueError(f"Cannot write non-finite topology value {value!r}")
    return format(value, ".17g")


def read_simstart(path: Path) -> SimStart:
    with path.open("r", encoding="utf-8") as handle:
        raw_lines = handle.read().splitlines()
    if not raw_lines:
        raise ValueError(f"{path}: empty SimStart file")
    try:
        box_size = float(raw_lines[0].strip())
    except ValueError as exc:
        raise ValueError(f"{path}: first line must contain the box size") from exc
    if not math.isfinite(box_size) or box_size <= 0.0:
        raise ValueError(f"{path}: box size must be finite and positive")

    particles: list[Particle] = []
    for line_number, raw_line in enumerate(raw_lines[1:], start=2):
        if not raw_line.strip():
            continue
        fields = raw_line.split()
        if len(fields) != SIMSTART_FIELDS:
            raise ValueError(
                f"{path}:{line_number}: expected {SIMSTART_FIELDS} fields, "
                f"found {len(fields)}"
            )
        try:
            int(fields[0])
            int(fields[1])
            numeric = [float(value) for value in fields[2:]]
        except ValueError as exc:
            raise ValueError(f"{path}:{line_number}: invalid SimStart row") from exc
        if not all(math.isfinite(value) for value in numeric):
            raise ValueError(f"{path}:{line_number}: non-finite SimStart value")
        particle = Particle(fields)
        if particle.radius <= 0.0 or particle.mass <= 0.0:
            raise ValueError(f"{path}:{line_number}: radius and mass must be positive")
        particles.append(particle)
    if not particles:
        raise ValueError(f"{path}: no particle rows found")
    return SimStart(box_line=raw_lines[0].strip(), particles=particles)


def write_simstart(path: Path, topology: SimStart) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [topology.box_line]
    lines.extend(" ".join(particle.fields) for particle in topology.particles)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def group_particles_by_chromosome(topology: SimStart) -> dict[int, list[Particle]]:
    groups: dict[int, list[Particle]] = {}
    for particle in topology.particles:
        groups.setdefault(particle.chromosome, []).append(particle)
    return dict(sorted(groups.items()))


def core_particle(particles: Iterable[Particle]) -> Particle:
    cores = [particle for particle in particles if particle.is_core]
    if len(cores) != 1:
        raise ValueError(f"Expected one chromosome core, found {len(cores)}")
    return cores[0]


def validate_layout(
    groups: dict[int, list[Particle]], expected_active_patches: int
) -> dict[int, list[int]]:
    expected_ids = list(range(1, len(groups) + 1))
    if list(groups) != expected_ids:
        raise ValueError(
            "Chromosome indices must be contiguous and one-based; found "
            f"{list(groups)}"
        )

    type_to_chromosomes: dict[int, list[int]] = {}
    for chromosome, particles in groups.items():
        core = core_particle(particles)
        active = [particle for particle in particles if particle.is_active_patch]
        lamin = [particle for particle in particles if particle.is_lamin_patch]
        if len(active) != expected_active_patches:
            raise ValueError(
                f"Chromosome {chromosome} has {len(active)} active patches; "
                f"expected {expected_active_patches}"
            )
        if len(lamin) != 1:
            raise ValueError(
                f"Chromosome {chromosome} has {len(lamin)} lamin patches; expected 1"
            )
        type_to_chromosomes.setdefault(core.particle_type, []).append(chromosome)

    for chromosome_type, chromosomes in type_to_chromosomes.items():
        if len(chromosomes) != 2:
            raise ValueError(
                f"Chromosome type {chromosome_type} has {len(chromosomes)} "
                "homologues; expected 2"
            )
    return type_to_chromosomes


def scale_particle(particle: Particle, volume_factor: float) -> None:
    particle.mass *= volume_factor
    particle.radius *= volume_factor ** (1.0 / 3.0)


def apply_domain_volume_perturbation(
    topology: SimStart,
    *,
    rng: random.Random,
    fraction: float,
    expected_active_patches: int = 22,
) -> SimStart:
    """Perturb active-domain volumes and conserve active mass per chromosome."""
    if not 0.0 < fraction < 1.0:
        raise ValueError("volume fraction must be between 0 and 1")
    transformed = copy.deepcopy(topology)
    groups = group_particles_by_chromosome(transformed)
    validate_layout(groups, expected_active_patches)

    for chromosome, particles in groups.items():
        active = [particle for particle in particles if particle.is_active_patch]
        source_masses = [particle.mass for particle in active]
        source_radii = [particle.radius for particle in active]
        if not all(
            math.isclose(value, source_masses[0], rel_tol=1e-12)
            for value in source_masses
        ):
            raise ValueError(
                f"Chromosome {chromosome} active masses are not equal; the specified "
                "mean-normalized perturbation would not conserve active mass"
            )
        if not all(
            math.isclose(value, source_radii[0], rel_tol=1e-12)
            for value in source_radii
        ):
            raise ValueError(
                f"Chromosome {chromosome} active radii are not equal; the specified "
                "volume perturbation assumes equal baseline domains"
            )

        raw_factors = [rng.uniform(1.0 - fraction, 1.0 + fraction) for _ in active]
        mean_factor = sum(raw_factors) / len(raw_factors)
        for particle, factor in zip(active, raw_factors):
            scale_particle(particle, factor / mean_factor)
    return transformed


def _validate_homologue_pair(
    chromosome_type: int, first: list[Particle], second: list[Particle]
) -> None:
    if len(first) != len(second):
        raise ValueError(
            f"Chromosome type {chromosome_type} homologues have different particle counts"
        )
    for offset, (particle_a, particle_b) in enumerate(zip(first, second)):
        if (
            particle_a.particle_type != particle_b.particle_type
            or particle_a.is_lamin_patch != particle_b.is_lamin_patch
        ):
            raise ValueError(
                f"Chromosome type {chromosome_type} particle {offset} types differ"
            )
        for label, value_a, value_b in (
            ("mass", particle_a.mass, particle_b.mass),
            ("radius", particle_a.radius, particle_b.radius),
        ):
            if not math.isclose(value_a, value_b, rel_tol=1e-12, abs_tol=1e-12):
                raise ValueError(
                    f"Chromosome type {chromosome_type} particle {offset} has "
                    f"non-symmetric baseline {label} values {value_a} and {value_b}"
                )


def apply_homologue_volume_perturbation(
    topology: SimStart,
    *,
    rng: random.Random,
    fraction: float,
    expected_active_patches: int = 22,
) -> SimStart:
    """Scale whole homologues by complementary factors, conserving pair means."""
    if not 0.0 < fraction < 1.0:
        raise ValueError("volume fraction must be between 0 and 1")
    transformed = copy.deepcopy(topology)
    groups = group_particles_by_chromosome(transformed)
    by_type = validate_layout(groups, expected_active_patches)

    for chromosome_type, (chromosome_a, chromosome_b) in sorted(by_type.items()):
        particles_a = groups[chromosome_a]
        particles_b = groups[chromosome_b]
        _validate_homologue_pair(chromosome_type, particles_a, particles_b)
        delta = rng.uniform(-fraction, fraction)
        for particle in particles_a:
            scale_particle(particle, 1.0 + delta)
        for particle in particles_b:
            scale_particle(particle, 1.0 - delta)
    return transformed

