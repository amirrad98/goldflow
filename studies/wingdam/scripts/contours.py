"""Compare discontinuous and continuous stress using real trajectories on the same flow mesh."""

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from crest_figure import INK, MUTE, OUT, PAPER, ROOT, TEAL
from face_audit import TOL_M, closest_edge
from matplotlib.collections import PolyCollection
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.tri import Triangulation

from goldflow.hydrology.streamlines import Triangles

COLORS = ["#e4eed9", "#b5daca", "#72bcb4", "#2b828a", "#184c69"]
BREAKS = [0, 1, 5, 15, 30, 10000]
COPPER = "#ad4927"
DOT = "#ef9b27"


def membership(folder, mesh, centre, origin, network):
    with np.load(folder / "trajectories.npz") as t:
        eligible = (t["distance_m"][1] > 0) & np.isin(t["states"][1], [3, 4])
        survived = eligible & (t["remobilizations"][1] == t["remobilizations"][-1])
        ids = np.flatnonzero(survived)
        xy = t["xy"][1, ids]
        cell = t["cell"][1, ids]
        s = network.station_start_m.to_numpy()[t["reach"][1, ids]] + t["offset_m"][1, ids]
        zone = 1 + np.minimum(19, (20 * s / network.station_end_m.iloc[-1]).astype(int))
        np.testing.assert_array_equal(
            np.bincount(zone, minlength=21)[1:], pd.read_csv(folder / "zones.csv").same_d105_n
        )
        gap, _, _ = closest_edge(mesh, cell, xy - origin)
        return pd.DataFrame(
            {
                "id": ids,
                "zone": zone,
                "x_m": xy[:, 0],
                "y_m": xy[:, 1],
                "east_m": xy[:, 0] - centre[0],
                "north_m": xy[:, 1] - centre[1],
                "cell": cell,
                "diameter_mm": t["diameter_m"][ids] * 1000,
                "edge_distance_m": gap,
                "on_face": gap <= TOL_M,
            }
        )


def summary(root, grid="main"):
    """The mean and rank use 16 releases. The edge count refers to seed 42026."""
    main = grid == "main"
    net = pd.read_csv(ROOT / "derived/network.csv")
    centre = net[["x0", "y0"]].iloc[41].to_numpy()
    with np.load(root / "flow" / ("cells.npz" if main else f"{grid}_cells.npz")) as m:
        origin = m["origin"]
        xy = m["xy"]
        mesh = Triangles(xy, m["cells"], m["s"] < 0, m["s"] >= m["length"])
        i = np.flatnonzero(m["q"] == 11.0).item()
        wet = mesh.route_mask(m["active"][i])
        t = m["tau"][i].astype(float)
    sub = root / "paths"
    tables = []
    samples = []
    for j, folder in enumerate(
        [sub if main else sub / grid, sub / ("linear" if main else "linear_" + grid)]
    ):
        name = ("cell", "linear")[j]
        x = membership(folder, mesh, centre, origin, net)
        trials = pd.read_csv(folder / "zone_trials.csv")
        y = trials.groupby("zone").same_d105_n.agg(["mean", "min", "max", "size"])
        if len(y) != 20 or not (y["size"] == 16).all():
            raise ValueError("Expected 16 realizations in each zone")
        y["rank"] = y["mean"].rank(method="min", ascending=False).where(y["mean"] > 0)
        q = x.groupby("zone").on_face.agg(["size", "sum"]).reindex(y.index, fill_value=0)
        tables.append(
            y.rename(columns={"size": "seeds"})
            .assign(case=grid, stress=name, stayed_42026=q["size"], on_face_42026=q["sum"])
            .reset_index()
        )
        samples.append(x.assign(case=grid, stress=name))
    return (
        pd.concat(tables),
        pd.concat(samples),
        (mesh, xy + origin - centre, wet, t, net[["x0", "y0"]].to_numpy() - centre),
    )


def plot(root):
    data, pts, (mesh, xy, wet, tau, route) = summary(root)
    fields = mesh.vertex_stress(tau, wet)
    v = np.zeros(len(xy))
    v[mesh.cells[wet].ravel()] = fields[wet].ravel()
    tri = Triangulation(xy[:, 0], xy[:, 1], mesh.cells[wet])
    fig = plt.figure(figsize=(12, 8.35), facecolor=PAPER)

    def text(x, y, s, pt=10, color=INK, bold=False, align="left", family="DejaVu Sans"):
        fig.text(
            x,
            y,
            s,
            fontsize=pt,
            color=color,
            ha=align,
            weight="bold" if bold else "normal",
            family=family,
        )

    text(0.046, 0.947, "GOLDFLOW    /    LIGHTNING CREEK AT WINGDAM", 10, TEAL, True)
    text(0.955, 0.947, "28 APRIL 1939    /    11.0 m³/s", 9, MUTE, True, "right")
    text(
        0.044, 0.885, "Can cell edges create a concentration?", 23, INK, True, family="DejaVu Serif"
    )
    text(
        0.046,
        0.84,
        "Both maps show the same bend and day 2 water solution. Dots mark grains in Zone 05 that stayed through day 105.",
        11,
        MUTE,
    )
    text(0.046, 0.786, "Bed shear (Pa)", 10, INK, True)
    for i, label in enumerate(("0–1", "1–5", "5–15", "15–30", "30+")):
        x = 0.181 + 0.093 * i
        fig.add_artist(
            plt.Rectangle((x, 0.78), 0.021, 0.019, color=COLORS[i], transform=fig.transFigure)
        )
        text(x + 0.029, 0.782, label, 9.4)
    text(0.74, 0.782, "●", 14, COPPER)
    text(0.765, 0.782, "Staying parcels  /  seed 42026", 9.4)
    for j, name in enumerate(("cell", "linear")):
        x = 0.046 + j * 0.47
        a = fig.add_axes([x, 0.423, 0.438, 0.302], facecolor="#e6e8e2")
        if j:
            a.tricontourf(tri, v, levels=BREAKS, colors=COLORS)
        else:
            a.add_collection(
                PolyCollection(
                    xy[mesh.cells[wet]],
                    array=tau[wet],
                    cmap=ListedColormap(COLORS),
                    norm=BoundaryNorm(BREAKS, 5),
                    antialiased=False,
                )
            )
        a.add_collection(
            PolyCollection(
                xy[mesh.cells[wet]], facecolors="none", edgecolors="#ffffff73", linewidths=0.33
            )
        )
        a.plot(*route.T, color="#ffffff", lw=2.0)
        a.plot(*route.T, color=INK, lw=0.9, ls="--")
        for idx in (40, 41, 42):
            a.annotate(
                "",
                xy=route[idx + 1],
                xytext=0.31 * route[idx] + 0.69 * route[idx + 1],
                arrowprops={"color": INK, "arrowstyle": "-|>", "lw": 1.2, "mutation_scale": 12},
            )
        residents = pts[(pts.stress == name) & (pts.zone == 5)]
        a.scatter(
            residents.east_m,
            residents.north_m,
            s=12,
            facecolors=DOT,
            edgecolors="#4b2607",
            linewidths=0.5,
            zorder=5,
        )
        left, bottom = -39, -24
        right = 22
        top = bottom + (right - left) * (0.302 * 8.35) / (0.438 * 12)
        a.set(xlim=(left, right), ylim=(bottom, top), xticks=[], yticks=[])
        a.spines[:].set_visible(False)
        a.set_title(
            ("Constant stress in each cell", "Continuous stress across edges")[j],
            loc="left",
            pad=6,
            color=INK,
            fontsize=11,
            weight="bold",
        )
        a.plot([left + 2, left + 12], [top - 3] * 2, color=INK, lw=1.8)
        a.text(left + 7, top - 2.4, "10 m", ha="center", fontsize=8, color=INK)
        a.text(right - 1.5, top - 2.5, "N ↑", fontsize=9, ha="right", color=INK, weight="bold")
        text(
            x,
            0.392,
            f"Zone 05    /    {int(residents.on_face.sum())} of {len(residents)} on edges",
            10.6,
            INK,
            True,
        )
    text(
        0.046,
        0.359,
        "Arrows indicate downstream along the centreline. Dots can overlap. Counts include the whole zone, beyond this crop.",
        9.3,
        MUTE,
    )
    text(0.046, 0.307, "Average staying by zone, day 2 to day 105", 12, INK, True)
    text(0.643, 0.307, "■  Constant", 10, COPPER, True)
    text(0.79, 0.307, "■  Continuous", 10, TEAL, True)
    ax = fig.add_axes([0.081, 0.117, 0.871, 0.158], facecolor=PAPER)
    ax.set_axisbelow(True)
    for side in ax.spines.values():
        side.set_visible(False)
    for i, name in enumerate(("cell", "linear")):
        g = data[data.stress == name]
        ax.bar(g.zone + (i - 0.5) * 0.38, g["mean"], width=0.36, color=(COPPER, TEAL)[i])
    ax.set(
        xlim=(0.45, 20.55),
        ylim=(0, 135),
        xticks=np.arange(1, 21),
        xticklabels=[f"{i:02}" for i in range(1, 21)],
        yticks=[0, 40, 80, 120],
    )
    ax.grid(axis="y", color="#d7e0db", lw=0.7)
    ax.tick_params(length=0, pad=5, labelcolor=MUTE, labelsize=9)
    text(
        0.046,
        0.043,
        "All sizes, 16 releases per treatment. Continuous shear moves some stops inside cells. Both treatments rely on the same unmeasured gravel access.",
        9.3,
        MUTE,
    )
    fig.savefig(root / "Contours.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    plot(OUT)
    tables = []
    points = []
    for grid in ("main", "coarse", "cut", "fine"):
        table, detail, _ = summary(OUT, grid)
        tables.append(table)
        points.append(detail)
    pd.concat(tables).to_csv(OUT / "contour_zones.csv", index=False)
    pd.concat(points).to_csv(OUT / "contour_locations.csv", index=False)
