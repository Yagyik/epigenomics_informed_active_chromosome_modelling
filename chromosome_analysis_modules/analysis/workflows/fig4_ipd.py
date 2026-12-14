"""Generate scaled IPD phase and time-course panels from raw PCC tables."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, MaxNLocator
import numpy as np
import pandas as pd

from chromosome_analysis.ipd import scale_ipd_pcc
from chromosome_analysis.phase import pivot_phase_table

TIME_PER_STEP = .00035
FIGURE_REFERENCE = .4304
COLORS = ("black", "#e00000", "#008f00", "#3434ff", "#d900a0", "#f07800",
          "#36a89b", "#7d851d", "#a242d2", "#a33b2c", "#00bfd5")


def save(fig, directory, name):
    for extension in ("svg", "eps", "png"):
        fig.savefig(directory / f"{name}.{extension}", dpi=300, facecolor="white")
    plt.close(fig)


def edges(values):
    midpoints = (values[:-1] + values[1:]) / 2
    return np.r_[2*values[0]-midpoints[0], midpoints, 2*values[-1]-midpoints[-1]]


def scaled_phase_table(raw, nsets, reference=FIGURE_REFERENCE):
    keys = ["epa", "va"]
    if raw.duplicated([*keys, "set"]).any():
        raise ValueError("expected one terminal-window mean per run")
    finite = raw[np.isfinite(raw.raw_pcc)]
    cells = finite.groupby(keys).raw_pcc.agg(raw_pcc="mean", nsets="count")
    grid = pd.MultiIndex.from_product([sorted(raw[key].unique()) for key in keys], names=keys)
    phase = cells.reindex(grid)
    phase["nsets"] = phase["nsets"].fillna(0).astype(int)
    complete = phase.nsets.eq(nsets)
    phase.loc[~complete, "raw_pcc"] = np.nan
    phase = phase.reset_index()
    phase["epsilon_s"] = phase.epa / 8
    phase["scaled_pcc"] = scale_ipd_pcc(phase.raw_pcc, reference=reference)
    phase["decorrelation"] = 1 - phase.scaled_pcc
    return phase


def phase_panel(raw, phase, directory):
    activities = np.sort(raw.va.unique())
    scales = np.sort(raw.epa.unique()) / 8
    matrix = pivot_phase_table(phase, x="va", y="epsilon_s", value="decorrelation")
    matrix = matrix.reindex(index=scales, columns=activities)
    fig, ax = plt.subplots(figsize=(7.1, 2.45))
    x, y = edges(activities), edges(scales)
    ax.set_facecolor("#e8e8e8")
    grid = ax.pcolormesh(x, y, matrix, cmap="coolwarm", vmin=0, vmax=1, shading="flat")
    cbar = fig.colorbar(grid, ax=ax, pad=.022, fraction=.043, ticks=[0,.25,.5,.75,1])
    cbar.set_label(r"$1-C^{\rm IPD}$", fontsize=12)
    ax.set_xticks(np.arange(0,1.01,.2))
    ax.set_yticks(scales)
    ax.set_xlabel(r"$v_a$", labelpad=1)
    ax.set_ylabel(r"$\epsilon_{ij}^{s}$", labelpad=1)
    ax.tick_params(direction="in")
    ax.text(.06,.9,r"$\Delta\sigma_a=0.001$",transform=ax.transAxes,fontsize=11,va="top")
    fig.subplots_adjust(left=.12,right=.91,bottom=.22,top=.975)
    save(fig, directory, "fig4f_scaled_ipd")


def trace_panel(raw, directory, geometry, stress, nsets, reference=FIGURE_REFERENCE):
    trace = raw[raw["count"].eq(nsets)].copy()
    trace = trace.assign(geometry=geometry, stress=stress, epsilon_s=.75)
    trace["scaled_pcc"] = scale_ipd_pcc(trace["mean"], reference=reference)
    # The affine transformation rescales the SD by the same factor as a PCC difference.
    trace["scaled_sd"] = trace["std"] / (1 - reference)
    trace["seconds"] = trace.step * TIME_PER_STEP
    fig, ax = plt.subplots(figsize=(4.1,3.25))
    for (activity, group), color in zip(trace.groupby("va"), COLORS):
        group = group.loc[group.seconds.le(500)]
        if len(group) < 2:
            raise ValueError(f"{geometry} {activity} has too few complete time points")
        ax.plot(group.seconds, group.scaled_pcc, lw=.9, color=color, label=f"{activity:g}")
    ax.axhline(0, color=".7", lw=.65, zorder=-1)
    ax.text(.075,.52,geometry.upper()+"\n"+rf"$\Delta\sigma_a={stress:g}$"+"\n"+
            r"$\epsilon_{ij}^{s}=0.75$"+"\n"+r"$\epsilon_{\rm lmn}=0.1$",
            transform=ax.transAxes,fontsize=11,linespacing=1.03)
    ax.set_xscale("log")
    ax.set_ylim(-.19,1.025)
    ax.set_xlim(.04, 1e4)
    ax.xaxis.set_major_locator(LogLocator(base=10,numticks=5))
    ax.yaxis.set_major_locator(MaxNLocator(6))
    ax.set_xlabel(r"$t$ [s]", labelpad=1)
    ax.set_ylabel(r"$C^{\rm IPD}(t)$", labelpad=0)
    ax.legend(loc="center right", framealpha=1, fontsize=9.7,
              title=r"$v_a$", title_fontsize=10, borderpad=.24, labelspacing=.12,
              handlelength=1, handletextpad=.27)
    ax.tick_params(direction="in", top=True, right=True)
    fig.subplots_adjust(left=.19,right=.95,bottom=.17,top=.97)
    save(fig, directory, f"fig4{'g' if geometry == 'ell' else 'h'}_scaled_ipd")
    return trace[["va", "step", "mean", "std", "count", "seconds", "geometry", "stress",
                  "epsilon_s", "scaled_pcc", "scaled_sd"]]



def traces_from_snapshot(snapshot, sph_stress):
    """Average replicate raw-PCC traces from the retained constraint snapshots."""
    traces = {}
    conditions = [("ell", .001), ("sph", sph_stress)]
    for geometry, stress in conditions:
        cohort = snapshot[snapshot.kind.eq("ipd") & snapshot.geometry.eq(geometry)
                          & snapshot.epa.eq(6) & snapshot.stress.eq(stress)]
        if cohort.empty:
            raise ValueError(f"No IPD records for {geometry}, stress {stress:g}, epa 6")
        if cohort.duplicated(["va", "step", "set"]).any():
            raise ValueError(f"Duplicate IPD frames in {geometry}")
        traces[geometry] = (cohort.groupby(["va", "step"]).value
                             .agg(["mean", "std", "count"]).reset_index())
    return traces

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--phase", type=Path, required=True, help="per-run phase-window PCC means")
    parser.add_argument("--reference", type=float, default=FIGURE_REFERENCE, help="raw PCC mapped to zero")
    parser.add_argument("--snapshot", type=Path, help="per-set PCC extraction table")
    parser.add_argument("--ell", type=Path, help="raw ellipsoidal PCC means and SDs")
    parser.add_argument("--sph", type=Path, help="raw spheroidal PCC means and SDs")
    parser.add_argument("--sph-stress", type=float, required=True)
    parser.add_argument("--figure-dir", type=Path, required=True)
    parser.add_argument("--table-dir", type=Path, required=True)
    parser.add_argument("--sets", type=int, default=8)
    args = parser.parse_args()
    if args.snapshot:
        if args.ell or args.sph:
            parser.error("provide either --snapshot or the two averaged trace CSVs")
        traces = traces_from_snapshot(pd.read_csv(args.snapshot), args.sph_stress)
    else:
        if not (args.ell and args.sph):
            parser.error("provide --snapshot or both --ell and --sph")
        traces = {"ell": pd.read_csv(args.ell), "sph": pd.read_csv(args.sph)}
    args.figure_dir.mkdir(parents=True, exist_ok=True)
    args.table_dir.mkdir(parents=True, exist_ok=True)
    plt.rcParams.update({"font.family":"serif","font.size":11,"axes.labelsize":13})
    raw = pd.read_csv(args.phase)
    phase = scaled_phase_table(raw, args.sets, args.reference)
    phase.to_csv(args.table_dir / "fig4f_scaled_ipd.csv", index=False)
    phase_panel(raw, phase, args.figure_dir)
    for geometry, stress, label in [("ell",.001,"g"), ("sph",args.sph_stress,"h")]:
        trace = trace_panel(traces[geometry], args.figure_dir, geometry, stress, args.sets, args.reference)
        trace.to_csv(args.table_dir / f"fig4{label}_scaled_ipd.csv.gz", index=False)


if __name__ == "__main__":
    main()
