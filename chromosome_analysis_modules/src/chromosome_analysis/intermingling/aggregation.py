"""Aggregate domain tensors into the tables consumed by figure notebooks."""

from __future__ import annotations

from collections.abc import Iterator, Sequence
from typing import Literal

import numpy as np
import pandas as pd
from scipy.stats import lognorm, norm

from chromosome_analysis.models import Configuration


DomainPair = tuple[int, int, int, int, int, int, int, int]
HomologueGroup = tuple[DomainPair, DomainPair, DomainPair, DomainPair]


def _validate_intermingling_tensor(
    intermingling_data: np.ndarray,
    configuration: Configuration,
) -> None:
    if intermingling_data.ndim != 7 or intermingling_data.shape[-1] != 2:
        raise ValueError(
            "intermingling_data must have shape "
            "(sets, time, nchrom, nchrom, domains, domains, 2)"
        )
    if intermingling_data.shape[2:4] != (
        configuration.nchrom,
        configuration.nchrom,
    ):
        raise ValueError("intermingling tensor chromosome axes do not match configuration")
    expected_domains = configuration.npatch + 1
    if intermingling_data.shape[4:6] != (expected_domains, expected_domains):
        raise ValueError("intermingling tensor domain axes do not match configuration")


def _homologue_groups(configuration: Configuration) -> Iterator[HomologueGroup]:
    """Yield the four concrete homologue realizations for each domain pair."""

    ntypes = configuration.nchrom // 2
    # The original domainProps implementation uses range(1, npatch_axis - 1),
    # omitting domain zero and the final (lamina) domain.
    domains = range(1, configuration.npatch)
    for chromosome_type_a in range(ntypes):
        concrete_a1 = chromosome_type_a
        concrete_a2 = ntypes + chromosome_type_a
        for domain_a in domains:
            pointer_a1 = int(configuration.chromarr[concrete_a1].patchpointer[domain_a])
            global_a1 = int(configuration.chromarr[concrete_a1].patchlist[domain_a])
            pointer_a2 = int(configuration.chromarr[concrete_a2].patchpointer[domain_a])
            global_a2 = int(configuration.chromarr[concrete_a2].patchlist[domain_a])

            for chromosome_type_b in range(chromosome_type_a + 1, ntypes):
                concrete_b1 = chromosome_type_b
                concrete_b2 = ntypes + chromosome_type_b
                for domain_b in domains:
                    pointer_b1 = int(
                        configuration.chromarr[concrete_b1].patchpointer[domain_b]
                    )
                    global_b1 = int(
                        configuration.chromarr[concrete_b1].patchlist[domain_b]
                    )
                    pointer_b2 = int(
                        configuration.chromarr[concrete_b2].patchpointer[domain_b]
                    )
                    global_b2 = int(
                        configuration.chromarr[concrete_b2].patchlist[domain_b]
                    )
                    yield (
                        (
                            concrete_a1,
                            domain_a,
                            pointer_a1,
                            global_a1,
                            concrete_b1,
                            domain_b,
                            pointer_b1,
                            global_b1,
                        ),
                        (
                            concrete_a1,
                            domain_a,
                            pointer_a1,
                            global_a1,
                            concrete_b2,
                            domain_b,
                            pointer_b2,
                            global_b2,
                        ),
                        (
                            concrete_a2,
                            domain_a,
                            pointer_a2,
                            global_a2,
                            concrete_b1,
                            domain_b,
                            pointer_b1,
                            global_b1,
                        ),
                        (
                            concrete_a2,
                            domain_a,
                            pointer_a2,
                            global_a2,
                            concrete_b2,
                            domain_b,
                            pointer_b2,
                            global_b2,
                        ),
                    )


def _time_slice(time_range: tuple[int, int] | None) -> slice:
    # ``end=-1`` is a canonical legacy choice: default aggregation excludes the
    return slice(0, -1) if time_range is None else slice(*time_range)


def _reduce(values: np.ndarray, mode: str) -> float:
    reducers = {
        "avg": np.mean,
        "max": np.max,
        "median": np.median,
        "sum": np.sum,
    }
    try:
        reducer = reducers[mode]
    except KeyError as exc:
        raise ValueError(f"unknown aggregation mode {mode!r}") from exc
    return float(reducer(values))


def aggregate_homolog_intermingling(
    intermingling_data: np.ndarray,
    configuration: Configuration,
    *,
    time_range: tuple[int, int] | None = None,
    mode: Literal["avg", "max", "median", "sum"] = "sum",
    floor: float = 1e-6,
) -> pd.DataFrame:
    """Make the per-domain-pair IM table used by ``IM_general_make_df.py``."""

    _validate_intermingling_tensor(intermingling_data, configuration)
    if floor <= 0:
        raise ValueError("floor must be positive")
    selected_time = _time_slice(time_range)
    rows: list[list[float | int]] = []

    for group in _homologue_groups(configuration):
        pair_intermingling: list[float] = []
        last_strength = np.nan
        for (
            chromosome_a,
            domain_a,
            _pointer_a,
            _global_a,
            chromosome_b,
            domain_b,
            _pointer_b,
            _global_b,
        ) in group:
            selected = intermingling_data[
                :, selected_time, chromosome_a, chromosome_b, domain_a, domain_b, :
            ]
            pair_intermingling.append(_reduce(selected[..., 1], mode))
            # The canonical source overwrites this for each homologue pair and
            # retains the fourth value rather than reducing across all four.
            last_strength = _reduce(selected[..., 0], mode)

        first = group[0]
        last = group[-1]
        rows.append(
            [
                first[0],
                first[4],
                first[1],
                last[2],
                first[5],
                last[6],
                np.log(floor + max(pair_intermingling)),
                np.log(floor + last_strength),
            ]
        )

    return pd.DataFrame(
        rows,
        columns=[
            "Chrom1-id",
            "Chrom2-id",
            "Domain1",
            "Domain1-points-to",
            "Domain2",
            "Domain2-points-to",
            "MaxIntermingling",
            "InteractionStrength",
        ],
    )


def aggregate_decompaction(
    decompaction_data: np.ndarray,
    configuration: Configuration,
    *,
    time_range: tuple[int, int] | None = None,
) -> pd.DataFrame:

    expected = (
        configuration.nchrom,
        configuration.npatch + 1,
    )
    if decompaction_data.ndim != 4 or decompaction_data.shape[2:] != expected:
        raise ValueError(
            "decompaction_data must have shape "
            f"(sets, time, {expected[0]}, {expected[1]})"
        )
    selected_time = _time_slice(time_range)
    ntypes = configuration.nchrom // 2
    rows: list[list[float | int]] = []
    for chromosome_type in range(ntypes):
        concrete_a, concrete_b = chromosome_type, ntypes + chromosome_type
        for domain_id in range(1, configuration.npatch):
            pointer = int(configuration.chromarr[concrete_a].patchpointer[domain_id])
            mean_value = 0.5 * (
                np.mean(decompaction_data[:, selected_time, concrete_a, domain_id])
                + np.mean(decompaction_data[:, selected_time, concrete_b, domain_id])
            )
            # Preserve the source's two independent ``if`` statements. Pointer
            # 1107 therefore generates both a non-specific and regular row.
            if pointer == 1107:
                rows.append([concrete_a, domain_id, pointer, 0, mean_value])
            if pointer == 1108:
                rows.append([concrete_a, domain_id, pointer, 2, mean_value])
            else:
                rows.append([concrete_a, domain_id, pointer, 1, mean_value])
    return pd.DataFrame(
        rows,
        columns=["Chrom1-id", "Domain1", "Domain1-points-to", "Specific", "Decomp"],
    )


def expected_return_times(
    intermingling_data: np.ndarray,
    configuration: Configuration,
    *,
    time_range: tuple[int, int] | None = None,
) -> pd.DataFrame:
    """Compute the legacy domain-pair return-time statistic."""

    _validate_intermingling_tensor(intermingling_data, configuration)
    selected_time = _time_slice(time_range)
    rows: list[list[float | int]] = []

    for group in _homologue_groups(configuration):
        return_times: list[float] = []
        for (
            chromosome_a,
            domain_a,
            _pointer_a,
            _global_a,
            chromosome_b,
            domain_b,
            _pointer_b,
            _global_b,
        ) in group:
            for set_index in range(intermingling_data.shape[0]):
                trajectory = intermingling_data[
                    set_index,
                    selected_time,
                    chromosome_a,
                    chromosome_b,
                    domain_a,
                    domain_b,
                    1,
                ].reshape(-1)
                changes = np.diff(trajectory)
                change_points = np.where(
                    np.sign(changes[:-1]) != np.sign(changes[1:])
                )[0]
                persistence = np.diff(change_points) if len(change_points) > 1 else []
                distances = 1.0 - trajectory[change_points] if len(change_points) else []
                if len(persistence) > 1 and len(distances) > 1:
                    if np.std(persistence) > np.mean(persistence):
                        rate_estimate = lognorm.fit(persistence)[0]
                    else:
                        rate_estimate = norm.fit(persistence)[0]
                    with np.errstate(divide="ignore", invalid="ignore"):
                        weighted_rate = np.mean(rate_estimate / distances)
                    return_time = 1.0 / weighted_rate if weighted_rate > 0 else np.nan
                else:
                    return_time = np.nan
                return_times.append(float(return_time))

        first = group[0]
        rows.append(
            [
                first[0],
                first[4],
                first[1],
                first[2],
                first[5],
                first[6],
                min(return_times),
            ]
        )

    return pd.DataFrame(
        rows,
        columns=[
            "Chrom1-id",
            "Chrom2-id",
            "Domain1",
            "Domain1-points-to",
            "Domain2",
            "Domain2-points-to",
            "ReturnTime",
        ],
    )


def aggregate_chromosome_pairs(
    combined_table: pd.DataFrame,
    condition_prefixes: Sequence[str],
) -> pd.DataFrame:
    """Collapse domain rows to the pair-level tables loaded by figure notebooks."""

    required = {
        "Chrom1-id",
        "Chrom2-id",
        "Domain1-points-to",
        "Domain2-points-to",
        "InteractionStrength",
    }
    missing = required.difference(combined_table.columns)
    if missing:
        raise KeyError(f"missing required columns: {sorted(missing)}")

    rows: list[dict[str, float | int]] = []
    unique_pairs = combined_table[["Chrom1-id", "Chrom2-id"]].drop_duplicates()
    for chromosome_a, chromosome_b in unique_pairs.itertuples(index=False, name=None):
        subset = combined_table.loc[
            (combined_table["Chrom1-id"] == chromosome_a)
            & (combined_table["Chrom2-id"] == chromosome_b)
        ]
        specific_rows = subset.loc[
            (subset["Domain1-points-to"] == chromosome_b + 1)
            & (subset["Domain2-points-to"] == chromosome_a + 1)
        ]
        if specific_rows.empty:
            interaction_strength = float(subset["InteractionStrength"].mean())
            specific = 0
        else:
            interaction_strength = float(specific_rows["InteractionStrength"].max())
            specific = 1
        row: dict[str, float | int] = {
            "Chrom1-id": int(chromosome_a),
            "Chrom2-id": int(chromosome_b),
            "InteractionStrength": interaction_strength,
            "Specific": specific,
        }

        for prefix in condition_prefixes:
            im_columns = [
                column
                for column in subset.columns
                if column.startswith(prefix)
                and "MaxIntermingling" in column
                and "discretized" not in column
            ]
            return_columns = [
                column
                for column in subset.columns
                if column.startswith(prefix) and "ReturnTime" in column
            ]
            if len(im_columns) != 1 or len(return_columns) != 1:
                raise ValueError(
                    f"condition {prefix!r} must select one MaxIntermingling and "
                    "one ReturnTime column"
                )
            im_column, return_column = im_columns[0], return_columns[0]
            target = (
                float(specific_rows.iloc[0][im_column])
                if not specific_rows.empty
                else float(subset[im_column].mean())
            )
            row.update(
                {
                    f"{prefix}_MeanIntermingling": float(subset[im_column].mean()),
                    f"{prefix}_minReturnTime": float(subset[return_column].min()),
                    f"{prefix}_MaxIntermingling": float(subset[im_column].max()),
                    f"{prefix}_targetIntermingling": target,
                }
            )
        rows.append(row)
    return pd.DataFrame(rows)

