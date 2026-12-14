"""Portable manifests and logical data-root resolution."""

from __future__ import annotations

from dataclasses import dataclass
import json
from pathlib import Path
from typing import Any, Mapping

import yaml


def load_manifest(path: str | Path) -> dict[str, Any]:
    """Load a JSON, YAML, or TOML manifest and require a mapping at its root."""

    manifest_path = Path(path).expanduser()
    suffix = manifest_path.suffix.lower()
    with manifest_path.open("rb") as stream:
        if suffix == ".json":
            document = json.load(stream)
        elif suffix in {".yaml", ".yml"}:
            document = yaml.safe_load(stream)
        elif suffix == ".toml":
            try:
                import tomllib
            except ModuleNotFoundError:  # pragma: no cover - Python 3.10 only
                import tomli as tomllib  # type: ignore[no-redef]
            document = tomllib.load(stream)
        else:
            raise ValueError(
                f"unsupported manifest extension {suffix!r}; use JSON, YAML, or TOML"
            )
    if not isinstance(document, dict):
        raise TypeError(f"manifest root must be a mapping: {manifest_path}")
    return document


@dataclass(frozen=True, slots=True)
class DataRootRegistry:
    """Map portable logical root names to host-specific directories."""

    roots: Mapping[str, Path]

    @classmethod
    def from_mapping(cls, roots: Mapping[str, str | Path]) -> "DataRootRegistry":
        if not roots:
            raise ValueError("at least one data root is required")
        normalized: dict[str, Path] = {}
        for name, value in roots.items():
            if not name or not isinstance(name, str):
                raise ValueError("data-root names must be non-empty strings")
            normalized[name] = Path(value).expanduser().resolve(strict=False)
        return cls(normalized)

    def resolve(
        self,
        root_name: str,
        relative_path: str | Path = ".",
        *,
        must_exist: bool = False,
    ) -> Path:
        """Resolve a manifest path without allowing escape from its data root."""

        try:
            root = self.roots[root_name]
        except KeyError as exc:
            available = ", ".join(sorted(self.roots))
            raise KeyError(f"unknown data root {root_name!r}; available: {available}") from exc

        relative = Path(relative_path)
        if relative.is_absolute():
            raise ValueError("manifest paths must be relative to a logical data root")
        resolved = (root / relative).resolve(strict=False)
        try:
            resolved.relative_to(root)
        except ValueError as exc:
            raise ValueError(
                f"path {relative_path!s} escapes logical data root {root_name!r}"
            ) from exc
        if must_exist and not resolved.exists():
            raise FileNotFoundError(resolved)
        return resolved

