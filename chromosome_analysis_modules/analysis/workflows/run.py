#!/usr/bin/env python3
"""Run one manifest-defined chromosome-analysis workflow.

The package must be installed (``python -m pip install -e ...``).  This file is
kept deliberately thin: numerical definitions live in ``chromosome_analysis``
and all input/output locations come from the workflow and host-root manifests.
"""

from __future__ import annotations

import argparse
from collections.abc import Mapping, Sequence
import os
from pathlib import Path
from string import Template
from typing import Any

import numpy as np
import pandas as pd

from chromosome_analysis.dynamics import (
    MSD_COLUMNS,
    average_time_series,
    concatenate_replicate_tables,
    log_bin_replicates,
    msd_table,
)
from chromosome_analysis.geometry import chromosome_pair_hull_tables, geometry_table
from chromosome_analysis.density.max_z import masked_intensity_profile, mean_maximum_z_projection
from chromosome_analysis.dynamics.minimum import bootstrap_activity_minimum
from chromosome_analysis.dynamics.hierarchy import pair_stability_scores
from chromosome_analysis.intermingling import (
    aggregate_chromosome_pairs,
    aggregate_decompaction,
    aggregate_homolog_intermingling,
    average_replicate_tables,
    build_pair_matrix,
    compare_upset_memberships,
    contact_table,
    decompaction_table,
    discretize_columns,
    discretize_interaction_strength,
    expected_return_times,
    global_value_range,
    intermingling_tensor,
    pair_signature_similarity,
    rescale_columns_to_reference_range,
    upset_membership_table,
    upset_population_counts,
    weighted_intermingling_index,
)
from chromosome_analysis.io import (
    DataRootRegistry,
    discover_timesteps,
    iter_configurations,
    load_manifest,
    read_configuration,
    read_interaction_matrix,
    read_thermo,
)
from chromosome_analysis.ipd import (
    average_metric_tables,
    constraint_vector_to_matrix,
    ipd_metrics,
    pairwise_ipd_pcc,
    read_constraint_series,
    scale_ipd_pcc,
)
from chromosome_analysis.phase import combine_phase_cells, phase_table


def _registry(path: Path) -> DataRootRegistry:
    document = load_manifest(path)
    roots = document.get("roots")
    if not isinstance(roots, Mapping):
        raise TypeError("host-root manifest must contain a 'roots' mapping")
    try:
        expanded = {name: Template(value).substitute(os.environ) for name, value in roots.items()}
    except KeyError as exc:
        raise ValueError(f"{path}: data-root environment variable {exc.args[0]} is not set") from exc
    return DataRootRegistry.from_mapping(expanded)


def _resolve(
    spec: Mapping[str, Any],
    roots: DataRootRegistry,
    *,
    must_exist: bool,
) -> Path:
    try:
        root = str(spec["root"])
        relative_path = str(spec["relative_path"])
    except KeyError as exc:
        raise KeyError("path records require 'root' and 'relative_path'") from exc
    return roots.resolve(root, relative_path, must_exist=must_exist)


def _output(spec: Mapping[str, Any], roots: DataRootRegistry) -> Path:
    path = _resolve(spec, roots, must_exist=False)
    path.parent.mkdir(parents=True, exist_ok=True)
    return path


def _simulation(manifest: Mapping[str, Any]) -> dict[str, int]:
    simulation = manifest.get("simulation")
    if not isinstance(simulation, Mapping):
        raise TypeError("workflow requires a 'simulation' mapping")
    return {
        "nsurf": int(simulation["nsurf"]),
        "nchrom": int(simulation["nchrom"]),
        "npatch": int(simulation["npatch"]),
    }


def _times(input_spec: Mapping[str, Any], directory: Path) -> list[int]:
    prefix = str(input_spec.get("prefix", "Conf-Anadump_"))
    suffix = str(input_spec.get("suffix", ".dat"))
    if "timesteps" in input_spec:
        return [int(value) for value in input_spec["timesteps"]]
    available = discover_timesteps(directory, prefix=prefix, suffix=suffix)
    start = input_spec.get("start")
    stop = input_spec.get("stop")
    step = input_spec.get("step")
    selected = [
        value
        for value in available
        if (start is None or value >= int(start)) and (stop is None or value <= int(stop))
    ]
    if step is not None and selected:
        origin = int(start) if start is not None else selected[0]
        selected = [value for value in selected if (value - origin) % int(step) == 0]
    return selected


def _configurations(
    input_spec: Mapping[str, Any],
    roots: DataRootRegistry,
    simulation: Mapping[str, int],
) -> list[Any]:
    directory = _resolve(input_spec, roots, must_exist=True)
    times = _times(input_spec, directory)
    if not times:
        raise ValueError(f"no snapshots selected in {directory}")
    return list(
        iter_configurations(
            directory,
            times,
            nsurf=simulation["nsurf"],
            nchrom=simulation["nchrom"],
            npatch=simulation["npatch"],
            prefix=str(input_spec.get("prefix", "Conf-Anadump_")),
            suffix=str(input_spec.get("suffix", ".dat")),
        )
    )


def run_geometry(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    configurations = _configurations(manifest["input"], roots, _simulation(manifest))
    table = geometry_table(
        configurations, from_hull=bool(manifest.get("from_hull", False))
    )
    table.to_csv(_output(manifest["output"], roots), index=False)


def run_pair_hulls(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    simulation = _simulation(manifest)
    input_spec = manifest["input"]
    directory = _resolve(input_spec, roots, must_exist=True)
    timestep = int(manifest["timestep"])
    configuration = read_configuration(
        directory
        / f"{input_spec.get('prefix', 'Conf-Anadump_')}{timestep}{input_spec.get('suffix', '.dat')}",
        timestep,
        **simulation,
    )
    points, faces, surface = chromosome_pair_hull_tables(
        configuration,
        manifest["concrete_chromosome_ids"],
        include_surface=bool(manifest.get("include_surface", True)),
        real_surface=manifest.get("real_surface"),
    )
    outputs = manifest["outputs"]
    points.to_csv(_output(outputs["points"], roots), index=False)
    faces.to_csv(_output(outputs["faces"], roots), index=False)
    if "surface" in outputs:
        surface.to_csv(_output(outputs["surface"], roots), index=False)


def run_spatial(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    configurations = _configurations(manifest["input"], roots, _simulation(manifest))
    options = manifest.get("options", {})
    outputs = manifest["outputs"]
    decompaction_table(configurations).to_csv(
        _output(outputs["decompaction"], roots), index=False
    )
    contact_table(
        configurations,
        separation_cutoff=float(options["separation_cutoff"]),
        decay=float(options["decay"]),
        manuscript_compatible=bool(options.get("manuscript_compatible", True)),
    ).to_csv(_output(outputs["contacts"], roots), index=False)

    if "interaction_matrix" in manifest:
        interaction_path = _resolve(
            manifest["interaction_matrix"], roots, must_exist=True
        )
        interaction_matrix = read_interaction_matrix(interaction_path, configurations[0])
        output_directory = _resolve(
            outputs["intermingling_arrays"], roots, must_exist=False
        )
        output_directory.mkdir(parents=True, exist_ok=True)
        for configuration in configurations:
            tensor = intermingling_tensor(
                configuration,
                interaction_matrix,
                float(options["separation_scale"]),
                float(options.get("interaction_threshold", 0.0)),
                manuscript_compatible=bool(options.get("manuscript_compatible", True)),
            )
            np.save(output_directory / f"intermingling_{configuration.timestep}.npy", tensor)


def _load_array(path_spec: Mapping[str, Any], roots: DataRootRegistry) -> np.ndarray:
    return np.load(_resolve(path_spec, roots, must_exist=True), allow_pickle=False)


def run_domain_aggregation(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    simulation = _simulation(manifest)
    reference_spec = manifest["reference_configuration"]
    reference_path = _resolve(reference_spec, roots, must_exist=True)
    reference = read_configuration(
        reference_path,
        int(reference_spec.get("timestep", 0)),
        **simulation,
    )
    intermingling_arrays = [_load_array(spec, roots) for spec in manifest["intermingling_arrays"]]
    if len(intermingling_arrays) == 1 and intermingling_arrays[0].ndim == 7:
        intermingling_data = intermingling_arrays[0]
    else:
        intermingling_data = np.stack(intermingling_arrays)
    decompaction_arrays = [_load_array(spec, roots) for spec in manifest["decompaction_arrays"]]
    if len(decompaction_arrays) == 1 and decompaction_arrays[0].ndim == 4:
        decompaction_data = decompaction_arrays[0]
    else:
        decompaction_data = np.stack(decompaction_arrays)
    options = manifest.get("options", {})
    time_range = options.get("time_range")
    time_range = tuple(int(value) for value in time_range) if time_range is not None else None
    im_table = aggregate_homolog_intermingling(
        intermingling_data,
        reference,
        time_range=time_range,
        mode=str(options.get("mode", "sum")),
        floor=float(options.get("floor", 1e-6)),
    )
    return_table = expected_return_times(
        intermingling_data, reference, time_range=time_range
    )
    decomp_table = aggregate_decompaction(
        decompaction_data, reference, time_range=time_range
    )
    outputs = manifest["outputs"]
    im_table.to_csv(_output(outputs["intermingling"], roots), index=False)
    return_table.to_csv(_output(outputs["return_times"], roots), index=False)
    decomp_table.to_csv(_output(outputs["decompaction"], roots), index=False)
    merge_keys = [
        "Chrom1-id",
        "Chrom2-id",
        "Domain1",
        "Domain1-points-to",
        "Domain2",
        "Domain2-points-to",
    ]
    combined = im_table.merge(return_table, on=merge_keys, validate="one_to_one")
    if "combined" in outputs:
        combined.to_csv(_output(outputs["combined"], roots), index=False)
    if "chromosome_pairs" in outputs:
        prefix = str(options.get("condition_prefix", "condition"))
        pair_input = combined.rename(
            columns={
                "MaxIntermingling": f"{prefix}_MaxIntermingling",
                "ReturnTime": f"{prefix}_ReturnTime",
            }
        )
        aggregate_chromosome_pairs(pair_input, [prefix]).to_csv(
            _output(outputs["chromosome_pairs"], roots), index=False
        )


def run_energy_timeseries(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    tables: list[pd.DataFrame] = []
    replicate_ids: list[str] = []
    for record in manifest["replicates"]:
        tables.append(
            read_thermo(
                _resolve(record, roots, must_exist=True),
                step_multiple=manifest.get("step_multiple"),
            )
        )
        replicate_ids.append(str(record["id"]))
    raw = concatenate_replicate_tables(tables, replicate_ids=replicate_ids)
    average = average_time_series(
        raw,
        time_column="timestep",
        value_columns=["intermingling_energy"],
    )
    binning = manifest["log_binning"]
    binned = log_bin_replicates(
        tables,
        n_bins=int(binning["n_bins"]),
        log_base=float(binning.get("log_base", 4.0)),
        sampling_step=int(binning["sampling_step"]),
    )
    outputs = manifest["outputs"]
    raw.to_csv(_output(outputs["raw"], roots), index=False)
    average.to_csv(_output(outputs["average"], roots), index=False)
    binned.to_csv(_output(outputs["log_binned"], roots), index=False)


def run_ipd(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    n_constraints = int(manifest["n_constraints"])
    selection = manifest.get("selection", {})
    reader_options = {
        "start": float(selection.get("start", 0)),
        "stop": selection.get("stop"),
        "step": selection.get("step"),
        "time_offset": float(selection.get("time_offset", 1)),
        "drop_final_data_row": bool(selection.get("drop_final_data_row", True)),
        "extra_field_policy": selection.get("extra_field_policy", "legacy"),
    }
    reference_series = read_constraint_series(
        _resolve(manifest["reference"], roots, must_exist=True),
        n_constraints,
        **{**reader_options, "drop_final_data_row": False},
    )
    if reference_series.reference is None or reference_series.flags is None:
        raise ValueError("reference constraint file must contain 1.1 and 1.2 metadata rows")
    tables: list[pd.DataFrame] = []
    raw_parts: list[pd.DataFrame] = []
    value_parts: list[np.ndarray] = []
    index_parts: list[pd.DataFrame] = []
    final_vectors: list[tuple[str, np.ndarray]] = []
    for record in manifest["replicates"]:
        series = read_constraint_series(
            _resolve(record, roots, must_exist=True),
            n_constraints,
            **reader_options,
        )
        table = ipd_metrics(
            series.values,
            series.timesteps,
            reference_series.reference,
            reference_series.flags,
            tolerance=float(manifest.get("tolerance", 0.1)),
        )
        tables.append(table)
        value_parts.append(series.values)
        if len(series.values):
            final_vectors.append((str(record["id"]), series.values[-1]))
        piece = table.copy()
        piece.insert(0, "replicate", str(record["id"]))
        raw_parts.append(piece)
        index_parts.append(piece[["replicate", "timestep"]])
    raw = pd.concat(raw_parts, ignore_index=True)
    average = average_metric_tables(tables)
    if "display_reference" in manifest:
        reference = float(manifest["display_reference"])
        raw["scaled_pcc"] = scale_ipd_pcc(raw["pcc"], reference=reference)
        raw["ipd_decorrelation"] = 1 - raw["scaled_pcc"]
        average["scaled_pcc"] = scale_ipd_pcc(average["pcc_mean"], reference=reference)
        average["ipd_decorrelation"] = 1 - average["scaled_pcc"]
    outputs = manifest["outputs"]
    raw.to_csv(_output(outputs["raw"], roots), index=False)
    average.to_csv(_output(outputs["average"], roots), index=False)
    if "pairwise_pcc" in outputs:
        pairwise = pairwise_ipd_pcc(
            np.vstack(value_parts),
            reference_series.reference,
            reference_series.flags,
            tolerance=float(manifest.get("tolerance", 0.1)),
        )
        pd.DataFrame(pairwise).to_csv(
            _output(outputs["pairwise_pcc"], roots), index=False, header=False
        )
        if "pairwise_index" not in outputs:
            raise KeyError("pairwise_pcc output requires a pairwise_index output")
        index_table = pd.concat(index_parts, ignore_index=True)
        index_table.insert(0, "sequence_id", np.arange(len(index_table)))
        index_table.to_csv(_output(outputs["pairwise_index"], roots), index=False)
    if "reference_matrix" in outputs:
        ntypes = int(manifest.get("n_chromosome_types", 23))
        pd.DataFrame(
            constraint_vector_to_matrix(reference_series.reference, ntypes)
        ).to_csv(_output(outputs["reference_matrix"], roots), index=False, header=False)
    if "flag_matrix" in outputs:
        ntypes = int(manifest.get("n_chromosome_types", 23))
        pd.DataFrame(
            constraint_vector_to_matrix(reference_series.flags, ntypes)
        ).to_csv(_output(outputs["flag_matrix"], roots), index=False, header=False)
    if "final_matrices" in outputs:
        ntypes = int(manifest.get("n_chromosome_types", 23))
        directory = _resolve(outputs["final_matrices"], roots, must_exist=False)
        directory.mkdir(parents=True, exist_ok=True)
        for replicate_id, vector in final_vectors:
            safe_id = "".join(
                character if character.isalnum() or character in "-_" else "_"
                for character in replicate_id
            )
            pd.DataFrame(constraint_vector_to_matrix(vector, ntypes)).to_csv(
                directory / f"{safe_id}.csv", index=False, header=False
            )


def run_categories(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    tables = [pd.read_csv(_resolve(spec, roots, must_exist=True)) for spec in manifest["inputs"]]
    table = average_replicate_tables(tables)
    options = manifest.get("options", {})
    targets = [str(value) for value in manifest["target_columns"]]
    if options.get("rescale_to_interaction_range", False):
        target_range = global_value_range(table, ["InteractionStrength"])
        table = rescale_columns_to_reference_range(table, targets, target_range)
    table = discretize_interaction_strength(
        table, bounds=options.get("interaction_bounds", (-14.0, -8.0, -1.0, 3.0))
    )
    for target in targets:
        table = discretize_columns(
            table,
            target,
            4,
            bin_edges=options.get("intermingling_bounds", (-15.0, -9.0, -3.0, 4.0)),
        )
    outputs = manifest["outputs"]
    table.to_csv(_output(outputs["table"], roots), index=False)
    matrix_directory = _resolve(outputs["matrices"], roots, must_exist=False)
    matrix_directory.mkdir(parents=True, exist_ok=True)
    chromosome_ids = options.get("chromosome_ids", tuple(range(22)))
    for target in targets:
        matrix, records = build_pair_matrix(
            table, f"{target}_discretized", chromosome_ids=chromosome_ids
        )
        safe_name = "".join(character if character.isalnum() else "_" for character in target)
        pd.DataFrame(matrix, index=chromosome_ids, columns=chromosome_ids).to_csv(
            matrix_directory / f"{safe_name}_matrix.csv"
        )
        records.to_csv(matrix_directory / f"{safe_name}_categories.csv", index=False)


def run_intermingling(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    directory = _resolve(manifest["input"], roots, must_exist=True)
    timesteps = _times(manifest["input"], directory)
    if not timesteps:
        raise ValueError(f"No snapshots selected in {directory}")
    options = manifest.get("options", {})
    prefix = str(manifest.get("prefix", "condition"))
    tensors = []
    interactions = None
    for configuration in _configurations(manifest["input"], roots, _simulation(manifest)):
        if interactions is None:
            interactions = read_interaction_matrix(
                _resolve(manifest["interaction_matrix"], roots, must_exist=True), configuration,
            )
        tensors.append(intermingling_tensor(
            configuration, interactions,
            separation_scale=float(options.get("separation_scale", 0.5)),
            interaction_threshold=float(options.get("interaction_threshold", 0.5)),
            manuscript_compatible=bool(options.get("manuscript_compatible", True)),
        ))
    domains = aggregate_homolog_intermingling(
        np.stack(tensors)[np.newaxis, ...], configuration, mode="sum",
    ).rename(columns={"MaxIntermingling": f"{prefix}_MaxIntermingling"})
    domains[f"{prefix}_ReturnTime"] = np.nan
    pairs = aggregate_chromosome_pairs(domains, [prefix])
    pairs.to_csv(_output(manifest["output"], roots), index=False)


def run_upset(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    options = manifest.get("options", {})
    memberships = {}
    counts = []
    for group in manifest["groups"]:
        label = str(group["id"])
        if label in memberships:
            raise ValueError(f"Duplicate UpSet group ID: {label}")
        table = average_replicate_tables([
            pd.read_csv(_resolve(spec, roots, must_exist=True)) for spec in group["inputs"]
        ])
        target = str(group["target"])
        if options.get("rescale_to_interaction_range", False):
            table = rescale_columns_to_reference_range(table, [target], global_value_range(table, ["InteractionStrength"]))
        classified = upset_membership_table(
            table, target,
            intermingling_bounds=options.get("intermingling_bounds", (-15, -9, -3, 4)),
            interaction_bounds=options.get("interaction_bounds", (-14, -8, -1, 3)),
        )
        memberships[label] = classified
        classified.to_csv(_output(group["membership"], roots), index=False)
        counts.append(upset_population_counts(classified).reset_index().assign(group=label))
    pd.concat(counts, ignore_index=True).to_csv(_output(manifest["counts"], roots), index=False)
    if "comparisons" in manifest:
        rows = []
        for comparison in manifest["comparisons"]:
            reference, candidate = str(comparison["reference"]), str(comparison["candidate"])
            rows.append(dict(reference=reference, candidate=candidate, **compare_upset_memberships(
                memberships[reference], memberships[candidate],
            )))
        pd.DataFrame(rows).to_csv(_output(manifest["comparison_output"], roots), index=False)


def run_similarity(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    ids = manifest.get("chromosome_ids", tuple(range(23)))
    rows = []
    for group in manifest["groups"]:
        tables = [pd.read_csv(_resolve(spec, roots, must_exist=True)) for spec in group["inputs"]]
        metric, target = str(group["metric"]), str(group["target"])
        intervals = {}
        if metric == "weighted_intermingling_index":
            score = weighted_intermingling_index(tables, target, snapshots=int(group["snapshots"]), chromosome_ids=ids)
            samples = int(group.get("bootstrap_samples", 0))
            if samples:
                rng = np.random.default_rng(int(group.get("seed", 20261130)))
                draws = rng.integers(len(tables), size=(samples, len(tables)))
                values = weighted_intermingling_index(
                    tables, target, snapshots=int(group["snapshots"]), chromosome_ids=ids, bootstrap_draws=draws,
                )
                intervals["lo"], intervals["hi"] = np.quantile(values, [0.025, 0.975])
        elif metric == "ternary_cosine":
            table = average_replicate_tables(tables)
            score = pair_signature_similarity(
                table, table, reference_column="InteractionStrength", candidate_column=target,
                chromosome_ids=ids,
            )
        else:
            raise ValueError(f"Unknown intermingling score: {metric}")
        rows.append(dict(group=group["id"], metric=metric, score=score, replicates=len(tables), **intervals))
    pd.DataFrame(rows).to_csv(_output(manifest["output"], roots), index=False)


def run_energy_endpoints(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    rows = []
    for record in manifest["inputs"]:
        trace = read_thermo(_resolve(record, roots, must_exist=True))
        window = record.get("window", manifest.get("window"))
        start, stop, stride = (int(window[key]) for key in ("start", "stop", "stride"))
        if stop <= start or stride <= 0:
            raise ValueError(f"{record['id']}: invalid endpoint window")
        series = trace.loc[trace.timestep.ge(start) & trace.timestep.lt(stop),
                           ["timestep", "intermingling_energy"]]
        if (not np.array_equal(series.timestep, np.arange(start, stop, stride))
                or not np.isfinite(series.intermingling_energy).all()):
            raise ValueError(f"{record['id']}: incomplete or nonfinite endpoint window")
        rows.append(dict(record["parameters"], replicate=str(record["id"]),
                         start=start, stop=stop, stride=stride, E_IM=series.intermingling_energy.mean()))
    per_run = pd.DataFrame(rows)
    keys = list(manifest["group_by"])
    if per_run.duplicated([*keys, "replicate"]).any():
        raise ValueError("A replicate occurs more than once in an energy endpoint group")
    summary = per_run.groupby(keys, as_index=False).E_IM.agg(mean="mean", sd="std", n="size")
    outputs = manifest["outputs"]
    per_run.to_csv(_output(outputs["replicates"], roots), index=False)
    summary.to_csv(_output(outputs["summary"], roots), index=False)


def run_density(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    axes = tuple(map(float, manifest["axes"]))
    configurations = _configurations(manifest["input"], roots, _simulation(manifest))
    projection = mean_maximum_z_projection(configurations, axes, spacing=float(manifest["spacing"]))
    outputs = manifest["outputs"]
    projection.to_csv(_output(outputs["projection"], roots), index=False)
    if "profile" in outputs:
        profile = masked_intensity_profile(projection, axes[0], axes[1])
        pd.DataFrame(dict(bin_left=profile.bin_edges[:-1], bin_right=profile.bin_edges[1:],
                          count=profile.weighted_counts)).to_csv(_output(outputs["profile"], roots), index=False)


def run_activity_minimum(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    data = pd.read_csv(_resolve(manifest["input"], roots, must_exist=True))
    keys = manifest.get("group_by", [])
    groups = data.groupby(keys) if keys else [((), data)]
    rows = []
    for values, group in groups:
        values = values if isinstance(values, tuple) else (values,)
        summary, _ = bootstrap_activity_minimum(group, **manifest.get("options", {}))
        rows.append(dict(zip(keys, values)) | summary)
    pd.DataFrame(rows).to_csv(_output(manifest["output"], roots), index=False)


def run_hierarchy(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    weights = np.loadtxt(_resolve(manifest["weights"], roots, must_exist=True), delimiter=",")
    nodes = pd.read_csv(_resolve(manifest["nodes"], roots, must_exist=True))
    scores = pair_stability_scores(weights, nodes.radius, drag=nodes.get("drag"), **manifest.get("options", {}))
    if "observed" in manifest:
        observed = pd.read_csv(_resolve(manifest["observed"], roots, must_exist=True))
        scores = scores.merge(observed, on=["node_i", "node_j"], how="left", validate="one_to_one")
        observed_column = manifest.get("observed_column", "retention")
        coefficients = scores[["weight", "isolated", "collective", observed_column]].corr(method="spearman")
        coefficients[observed_column].rename("spearman_r").drop(observed_column).to_csv(
            _output(manifest["correlations"], roots),
        )
    scores.to_csv(_output(manifest["output"], roots), index=False)


def run_envelope(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    series = []
    summary = []
    for spec in manifest["replicates"]:
        trace = read_thermo(_resolve(spec, roots, must_exist=True))
        if "start" in manifest:
            trace = trace.loc[trace.timestep.ge(int(manifest["start"]))]
        if "stop" in manifest:
            trace = trace.loc[trace.timestep.lt(int(manifest["stop"]))]
        area = np.pi * trace.ella.to_numpy() * trace.ellb.to_numpy()
        if not len(area) or not np.isfinite(area).all() or np.any(area <= 0):
            raise ValueError(f"{spec['id']}: invalid measured projected area")
        mean = area.mean()
        series.append(trace[["timestep", "ella", "ellb", "ellc"]].assign(replicate=spec["id"], area=area))
        summary.append(dict(replicate=spec["id"], mean_area=mean, area_rms_fraction=np.std(area) / mean,
                            n_steps=len(area)))
    pd.concat(series, ignore_index=True).to_csv(_output(manifest["outputs"]["series"], roots), index=False)
    pd.DataFrame(summary).to_csv(_output(manifest["outputs"]["summary"], roots), index=False)


def run_plot(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    from plotting import render

    tables = {name: pd.read_csv(_resolve(spec, roots, must_exist=True))
              for name, spec in manifest["inputs"].items()}
    render(manifest["kind"], tables, manifest.get("options", {}), _output(manifest["output"], roots))


def run_msd(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    simulation = _simulation(manifest)
    tables: list[pd.DataFrame] = []
    ids: list[str] = []
    for record in manifest["replicates"]:
        tables.append(
            msd_table(
                _configurations(record, roots, simulation),
                time_scale=float(manifest.get("time_scale", 1.0)),
            )
        )
        ids.append(str(record["id"]))
    raw = concatenate_replicate_tables(tables, replicate_ids=ids)
    average = average_time_series(
        raw, time_column="time", value_columns=MSD_COLUMNS
    )
    outputs = manifest["outputs"]
    raw.to_csv(_output(outputs["raw"], roots), index=False)
    average.to_csv(_output(outputs["average"], roots), index=False)
    if "log_binned" in outputs:
        binning = manifest["log_binning"]
        merged: pd.DataFrame | None = None
        for column in MSD_COLUMNS:
            binned = log_bin_replicates(
                tables,
                value_column=column,
                time_column="timestep",
                n_bins=int(binning["n_bins"]),
                log_base=float(binning.get("log_base", 4.0)),
                sampling_step=int(binning["sampling_step"]),
            ).rename(
                columns={
                    "mean": f"{column}_mean",
                    "std": f"{column}_std",
                    "n_replicates": f"{column}_n_replicates",
                }
            )
            binned["time"] *= float(manifest.get("time_scale", 1.0))
            merged = binned if merged is None else merged.merge(binned, on="time", how="outer")
        assert merged is not None
        merged.sort_values("time").to_csv(
            _output(outputs["log_binned"], roots), index=False
        )


def run_phase(manifest: Mapping[str, Any], roots: DataRootRegistry) -> None:
    traces: list[pd.DataFrame] = []
    parameters: list[Mapping[str, object]] = []
    observable = str(manifest["observable"])
    for record in manifest["inputs"]:
        path = _resolve(record, roots, must_exist=True)
        if str(record.get("format", "csv")) == "thermo":
            trace = read_thermo(path)
        else:
            trace = pd.read_csv(path)
        trace = trace.copy()
        trace["replicate"] = str(record["replicate"])
        traces.append(trace)
        parameters.append(record["parameters"])
    cells = phase_table(
        traces,
        parameters,
        observable=observable,
        tail_rows=int(manifest["tail_rows"]),
        transform=str(manifest.get("transform", "identity")),
    )
    group_columns = [*parameters[0].keys(), "observable"]
    cells = combine_phase_cells(cells, group_columns=group_columns)
    cells["display_mean"] = (
        1.0 - cells["mean"]
        if manifest.get("transform", "identity") == "one_minus"
        else cells["mean"]
    )
    if "threshold" in manifest:
        cells["regime"] = np.where(
            cells[str(manifest.get("threshold_value", "mean"))]
            < float(manifest["threshold"]),
            0,
            1,
        )
    cells.to_csv(_output(manifest["output"], roots), index=False)


RUNNERS = {
    "geometry": run_geometry,
    "pair_hulls": run_pair_hulls,
    "spatial": run_spatial,
    "domain_aggregation": run_domain_aggregation,
    "energy_timeseries": run_energy_timeseries,
    "energy_endpoints": run_energy_endpoints,
    "activity_minimum": run_activity_minimum,
    "hierarchy": run_hierarchy,
    "envelope": run_envelope,
    "ipd": run_ipd,
    "categories": run_categories,
    "intermingling": run_intermingling,
    "upset": run_upset,
    "similarity": run_similarity,
    "msd": run_msd,
    "phase": run_phase,
    "density": run_density,
    "plot": run_plot,
}


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--roots", type=Path, required=True)
    args = parser.parse_args(argv)
    manifest = load_manifest(args.manifest)
    roots = _registry(args.roots)
    workflows = manifest.get("workflows", [manifest])
    if not isinstance(workflows, list) or not workflows:
        raise ValueError("workflows must be a nonempty list")
    for entry in workflows:
        workflow = str(entry.get("workflow", ""))
        if workflow not in RUNNERS:
            raise ValueError(f"workflow must be one of {', '.join(sorted(RUNNERS))}")
        RUNNERS[workflow](entry, roots)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
