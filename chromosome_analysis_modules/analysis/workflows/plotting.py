"""Render portable analysis tables selected by a workflow config."""

import numpy as np
import pandas as pd


def render(kind, tables, options, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig = plt.figure(figsize=options.get("size", (5, 3.5)), layout="constrained")
    if kind == "upset":
        _upset(fig, tables["data"], options)
        fig.savefig(output, dpi=options.get("dpi", 220))
        plt.close(fig)
        return
    ax = fig.add_subplot(projection="3d" if kind == "hulls" else None)
    if kind == "line":
        _line(ax, tables["data"], options)
    elif kind == "heatmap":
        matrix = tables["data"].pivot(index=options["y"], columns=options["x"], values=options["value"])
        image = ax.imshow(matrix.to_numpy(), origin="lower", aspect="auto",
                          cmap=options.get("cmap", "Blues"), vmin=options.get("vmin"), vmax=options.get("vmax"))
        ax.set_xticks(np.arange(len(matrix.columns)), matrix.columns)
        ax.set_yticks(np.arange(len(matrix.index)), matrix.index)
        fig.colorbar(image, ax=ax, label=options.get("value_label", options["value"]))
    elif kind == "hulls":
        _hulls(ax, tables, options)
    else:
        raise ValueError(f"Unknown plot kind: {kind}")
    if kind in ("line", "heatmap"):
        ax.set(xlabel=options.get("xlabel", options["x"]), ylabel=options.get("ylabel", options["y"]),
               xscale=options.get("xscale", "linear"), yscale=options.get("yscale", "linear"))
    fig.savefig(output, dpi=options.get("dpi", 220))
    plt.close(fig)


def _upset(fig, table, options):
    if "group" in options:
        table = table.loc[table.group.eq(options["group"])]
    labels = ["IM0", "IM1", "IM2", "IS0", "IS1", "IS2"]
    memberships = [cell.split("/") for cell in table.cell]
    if table.empty or table.cell.duplicated().any() or any(
        len(pair) != 2 or pair[0] not in labels[:3] or pair[1] not in labels[3:] for pair in memberships
    ):
        raise ValueError("Select exactly one UpSet population vector with IM and IS categories")
    positions = np.arange(len(table))
    bars, matrix = fig.subplots(2, 1, sharex=True, gridspec_kw={"height_ratios": [2, 1]})
    bars.bar(positions, table.pair_count, color="0.25")
    bars.set_ylabel("Chromosome pairs")
    for column, pair in zip(positions, memberships):
        marked = [labels.index(label) for label in pair]
        matrix.scatter(np.full(len(labels), column), np.arange(len(labels)), s=12, color="0.85")
        matrix.plot([column, column], marked, "o-", color="0.2", ms=4)
    matrix.set_yticks(range(len(labels)), [
        "Low IM", "Intermediate IM", "High IM", "Low strength", "Intermediate strength", "High strength",
    ])
    matrix.invert_yaxis()
    matrix.set_xticks([])
    for ax in (bars, matrix):
        ax.spines[["top", "right", "bottom"]].set_visible(False)


def _line(ax, table, options):
    series = table.groupby(options["series"], sort=False) if "series" in options else [(None, table)]
    for label, curve in series:
        curve = curve.sort_values(options["x"])
        spread = curve[options["error"]] if "error" in options else None
        ax.errorbar(curve[options["x"]], curve[options["y"]], yerr=spread,
                    fmt=options.get("format", "o-"), label=None if label is None else str(label))
    if "series" in options:
        ax.legend(frameon=False)


def _hulls(ax, tables, options):
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection

    colors = options.get("colors", {})
    points, faces = tables["points"], tables["faces"]
    for chromosome, vertices in points.groupby("chromosome_id"):
        indices = faces.loc[faces.chromosome_id.eq(chromosome), ["point_i", "point_j", "point_k"]]
        xyz = vertices.set_index("point_id").loc[indices.to_numpy().ravel(), ["x", "y", "z"]].to_numpy()
        ax.add_collection3d(Poly3DCollection(xyz.reshape(-1, 3, 3), alpha=0.5,
                                             facecolor=colors.get(str(chromosome), f"C{chromosome % 10}")))
    bounds = points[["x", "y", "z"]].to_numpy()
    if "surface" in tables:
        surface = tables["surface"][["x", "y", "z"]].to_numpy()
        ax.scatter(*surface.T, s=1, color="grey", alpha=0.1)
        bounds = np.vstack((bounds, surface))
    ax.auto_scale_xyz(*bounds.T)
    ax.set_box_aspect(np.maximum(np.ptp(bounds, axis=0), np.finfo(float).eps))
    ax.view_init(elev=options.get("elevation", 90), azim=options.get("azimuth", -90))
    ax.set_axis_off()
