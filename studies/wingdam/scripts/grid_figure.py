"""Show how changing triangle size affects local flow paths and longer-term storage."""

from decimal import ROUND_HALF_UP, Decimal

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from crest_figure import INK, MUTE, OUT, PAPER, ROOT, TEAL
from matplotlib.collections import PolyCollection
from matplotlib.patches import Rectangle

CASES = ("coarse", "main", "fine", "cut")
LABELS = ("Coarser grid", "Main grid", "Finer grid", "Lowered bed")
BLUE = "#246488"
RUST = "#d57739"
PLUM = "#7e2150"


def compare(root):
    net = pd.read_csv(ROOT / "derived/network.csv")
    bend = net.iloc[41]
    # Hold the view fixed on the same point in projected metres, with north up.
    centre = bend[["x0", "y0"]].to_numpy(float)
    station = bend.station_start_m
    method = "2D paths"
    three = pd.read_csv(root / "flow/first_crest_summary.csv")
    three = three[three.routing == method].set_index("case")
    grid = pd.read_csv(root / "flow/mesh_comparison.csv")
    grid = grid[grid.q_m3_s == 21.3].set_index("case")
    ranks = pd.read_csv(root / "stability.csv")
    ranks = ranks[(ranks.day == 105)]
    counts = ranks.pivot(index="scenario", columns="zone", values="mean_n")
    fig = plt.figure(figsize=(12, 8.35), facecolor=PAPER)

    def txt(x, y, words, size=10, col=INK, bold=False, align="left", family="DejaVu Sans"):
        fig.text(
            x,
            y,
            words,
            fontsize=size,
            fontweight="bold" if bold else "normal",
            ha=align,
            color=col,
            family=family,
        )

    txt(0.046, 0.949, "GOLDFLOW    /    LIGHTNING CREEK AT WINGDAM", 10, TEAL, True)
    txt(0.954, 0.949, "29 APRIL 1939    /    21.3 m³/s", 9, MUTE, True, "right")
    txt(0.044, 0.882, "Which paths stayed open at the bend?", 23, INK, True, family="DejaVu Serif")
    txt(
        0.046,
        0.835,
        f"Local shear at the first crest near station {station:.0f} m. The mobility threshold for 3 mm gold is 29.44 Pa.",
        11,
        MUTE,
    )
    for x, color, words in (
        (0.046, BLUE, "At or below threshold"),
        (0.283, RUST, "Above threshold"),
        (0.492, PLUM, "Model centreline"),
        (0.692, "#dfe5db", "Dry or disconnected"),
    ):
        fig.add_artist(
            Rectangle((x, 0.789), 0.014, 0.018, transform=fig.transFigure, fc=color, ec="none")
        )
        txt(x + 0.022, 0.790, words, 9.4, MUTE)
    for j, name in enumerate(CASES[:3]):
        left = 0.046 + 0.31 * j
        top = 0.748
        txt(left, top, LABELS[j], 11.7, INK, True)
        txt(
            left + 0.288,
            top,
            f"{int(grid.loc[name, 'triangles']):,} cells",
            9,
            MUTE,
            False,
            "right",
        )
        axes = fig.add_axes([left, 0.353, 0.288, 0.379])
        with np.load(root / "flow" / ("cells.npz" if name == "main" else name + "_cells.npz")) as s:
            vertices = (s["xy"] + s["origin"] - centre)[s["cells"]]
            k = np.flatnonzero(s["q"] == 21.3).item()
            local = np.all(abs(vertices.mean(axis=1)) < 50, axis=1)
            ok = local & s["active"][k]
            tau = s["tau"][k, ok]
        axes.set_facecolor("#dfe5db")
        colours = np.where(
            tau > float(pd.read_csv(root / "flow/main_audit.csv").iloc[0].critical_3mm_pa),
            RUST,
            BLUE,
        )
        axes.add_collection(
            PolyCollection(
                vertices[ok], facecolors=colours, edgecolors="#ffffff68", linewidths=0.39
            )
        )
        line = net[["x0", "y0"]].to_numpy() - centre
        axes.plot(*line.T, color="white", linewidth=2.9)
        axes.plot(*line.T, color=PLUM, linewidth=1.4)
        for start, end in ((40, 41), (42, 43)):
            axes.annotate(
                "",
                xy=line[end],
                xytext=line[start],
                arrowprops={"arrowstyle": "-|>", "color": PLUM, "lw": 1.3, "mutation_scale": 10},
            )
        axes.scatter([0], [0], s=24, facecolor=PAPER, edgecolor=PLUM, lw=1.4, zorder=4)
        axes.set(xlim=(-33, 30), ylim=(-29, 28))
        axes.set_aspect("equal", adjustable="box")
        axes.tick_params(left=False, labelleft=False, bottom=False, labelbottom=False)
        axes.spines[:].set_visible(False)
        axes.plot([15, 25], [-24, -24], lw=1.6, c=INK)
        axes.text(20, -22, "10 m", fontsize=8.5, color=INK, ha="center", weight="bold")
        axes.add_patch(Rectangle((-31.7, 15.3), 5.5, 11, fc=PAPER, ec="none", alpha=0.93))
        axes.text(-29, 23, "N", ha="center", fontsize=8.5, color=INK, weight="bold")
        axes.annotate(
            "",
            xy=(-29, 22.5),
            xytext=(-29, 16),
            arrowprops={"arrowstyle": "-|>", "color": INK, "lw": 1.2},
        )
        a = grid.loc[name]
        label = "Connected" if a.r41_connected else "No connection"
        txt(left, 0.326, label, 10.7, TEAL if a.r41_connected else PLUM, True)
        txt(left + 0.288, 0.326, f"Mean {a.r41_pa:.2f} Pa", 9, MUTE, False, "right")
    txt(
        0.046,
        0.284,
        "Connection requires a continuous above-threshold route through reaches 40–42. The circle marks the start of reach 41.",
        9.35,
        MUTE,
    )
    fig.add_artist(Rectangle((0.046, 0.221), 0.908, 0.041, transform=fig.transFigure, fc=INK))
    for x, words in (
        (0.058, "Direct 2D routes"),
        (0.334, "3 mm beyond reach 41"),
        (0.57, "Zone 05"),
        (0.719, "Zone 08"),
        (0.868, "Zone 18"),
    ):
        txt(x, 0.234, words, 9.15, "#ffffff", True, "left" if x < 0.1 else "center")
    for j, name in enumerate(CASES):
        y = 0.193 - j * 0.032
        if j % 2 == 0:
            fig.add_artist(
                Rectangle((0.046, y - 0.009), 0.908, 0.032, transform=fig.transFigure, fc="#e7f2ed")
            )
        key = "paths" if name == "main" else "paths_" + name
        txt(0.058, y, LABELS[j], 9.6, INK, j == 1)
        a = three.loc[name]
        txt(
            0.334,
            y,
            f"{a.past_r41_mean:.1f}   ({a.past_r41_min:.0f}–{a.past_r41_max:.0f})",
            9.5,
            MUTE,
            False,
            "center",
        )
        for x, z in zip((0.57, 0.719, 0.868), (5, 8, 18)):
            label = str(
                Decimal(str(counts.loc[key, z])).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)
            )
            txt(x, y, label, 9.65, TEAL if z == 8 else INK, True, "center")
    txt(
        0.046,
        0.051,
        "Column 2 gives day 3 positions per 1,000 coarse parcels, mean and range over 16 seeds. Zone columns count all sizes that stayed",
        9.25,
        MUTE,
    )
    txt(
        0.046,
        0.028,
        "from day 2 to day 105, averaged across the same seeds. Bed lowering is a sensitivity test on the main grid, up to 0.30 m.",
        9.25,
        MUTE,
    )
    fig.savefig(root / "Grids.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    compare(OUT)
