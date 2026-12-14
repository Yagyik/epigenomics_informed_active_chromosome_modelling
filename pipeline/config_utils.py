#!/usr/bin/env python3
from __future__ import annotations

import copy
import json
import os
import re
import string
from pathlib import Path


_ENV_REFERENCE = re.compile(r"\$(?:\{[A-Za-z_][A-Za-z0-9_]*\}|[A-Za-z_][A-Za-z0-9_]*)")


def filtered_contact_path(directory: Path, first: int, second: int) -> Path:
    path = directory / f"chr{first}_chr{second}.zscore.txt"
    return path if path.is_file() else Path(f"{path}.gz")


def load_config(path: Path) -> dict:
    with path.open("r", encoding="utf-8") as handle:
        if path.suffix.lower() in {".yaml", ".yml"}:
            import yaml

            config = yaml.safe_load(handle)
        else:
            config = json.load(handle)
    if not isinstance(config, dict):
        raise ValueError(f"{path}: expected a configuration mapping")
    return config


def deep_update(base: dict, update: dict) -> dict:
    for key, value in update.items():
        if isinstance(value, dict) and isinstance(base.get(key), dict):
            deep_update(base[key], value)
        else:
            base[key] = value
    return base


def _expand_environment(value: str) -> str:
    expanded = os.path.expandvars(os.path.expanduser(value))
    unresolved = _ENV_REFERENCE.search(expanded)
    if unresolved:
        raise ValueError(
            f"Environment variable {unresolved.group(0)!r} is not set. "
            "Set it or replace the reference in the selected config."
        )
    return expanded


def expand_config_path(path_str: str, paths_cfg: dict) -> str:
    """Expand environment variables and nested ``paths`` references.

    Unknown format fields are intentionally preserved.  This keeps naming
    templates such as ``Set_{set}`` usable while resolving known path fields
    such as ``{data_root}/processed``.
    """

    formatter = string.Formatter()

    def expand_value(value: str, stack: tuple[str, ...]) -> str:
        value = _expand_environment(value)
        pieces: list[str] = []
        for literal, field_name, format_spec, conversion in formatter.parse(value):
            pieces.append(literal)
            if field_name is None:
                continue
            if field_name not in paths_cfg:
                placeholder = "{" + field_name
                if conversion:
                    placeholder += f"!{conversion}"
                if format_spec:
                    placeholder += f":{format_spec}"
                pieces.append(placeholder + "}")
                continue
            if field_name in stack:
                chain = " -> ".join((*stack, field_name))
                raise ValueError(f"Circular path reference in config: {chain}")
            replacement = expand_value(
                str(paths_cfg[field_name]),
                (*stack, field_name),
            )
            if conversion or format_spec:
                replacement = format(replacement, format_spec)
            pieces.append(replacement)
        return "".join(pieces)

    return expand_value(str(path_str), ())


def resolve_path(project_root: Path, path_str: str) -> Path:
    path = Path(path_str)
    if path.is_absolute():
        return path
    return (project_root / path).resolve()


def resolve_configured_path(
    config: dict,
    project_root: Path,
    key: str,
    *,
    default: str | None = None,
) -> Path:
    """Resolve one entry from ``config.paths`` against the repository root."""

    paths_cfg = config.get("paths", {})
    raw_value = paths_cfg.get(key, default)
    if raw_value is None:
        raise KeyError(f"Missing required config path: paths.{key}")
    return resolve_path(
        project_root,
        expand_config_path(str(raw_value), paths_cfg),
    )


def _load_config_chain(config_path: Path, stack: tuple[Path, ...] = ()) -> dict:
    config_path = config_path.resolve()
    if config_path in stack:
        chain = " -> ".join(str(path) for path in (*stack, config_path))
        raise ValueError(f"Circular core_config reference: {chain}")

    user_cfg = load_config(config_path)
    core_ref = user_cfg.get("core_config")
    core_cfg: dict = {}
    if core_ref:
        core_path = Path(_expand_environment(str(core_ref)))
        if not core_path.is_absolute():
            core_path = (config_path.parent / core_path).resolve()
        core_cfg = _load_config_chain(core_path, (*stack, config_path))

    merged = copy.deepcopy(core_cfg)
    return deep_update(merged, user_cfg)


def load_pipeline_config(config_path: Path) -> tuple[dict, Path]:
    config_path = config_path.resolve()
    merged = _load_config_chain(config_path)

    paths_cfg = merged.get("paths", {})
    project_root = Path(
        expand_config_path(str(paths_cfg.get("project_root", ".")), paths_cfg)
    )
    if not project_root.is_absolute():
        project_root = (config_path.parent / project_root).resolve()
    return merged, project_root


def load_stage_params(config: dict, project_root: Path, stage_name: str) -> dict:
    stage_cfg = config.get("stages", {}).get(stage_name, {})
    overrides = stage_cfg.get("params", {})
    params_map = config.get("stage_params_files", {})
    params_ref = params_map.get(stage_name)
    if not params_ref:
        return copy.deepcopy(overrides)

    params_path = resolve_path(
        project_root,
        expand_config_path(str(params_ref), config.get("paths", {})),
    )
    return deep_update(load_config(params_path), copy.deepcopy(overrides))
