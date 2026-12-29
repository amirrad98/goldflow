"""Draw the local wall intervention and longitudinal changes in crest shear."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from audit import CONTACT, wall_vertices
from matplotlib.collections import PolyCollection
from matplotlib.colors import LightSource
from matplotlib.lines import Line2D
from matplotlib.ticker import MaxNLocator
from trial import EXPORT, HERE, STUDY, Q, baseline, extension

PAPER = "#f9faf6"
INK = "#12343a"
TEAL = "#087568"
RUST = "#ae451c"
QUIET = "#425f63"
RULE = "#c5d7d1"


def local_map(fig):
    ax = fig.add_axes([0.043, 0.165, 0.405, 0.6075])
    x0, y0, size = 569300, 5877700, 285
    extent = (0, size, 0, size)
    with rasterio.open(STUDY / "derived/elevation.tif") as src:
        window = src.window(x0, y0, x0 + size, y0 + size)
        dem = src.read(1, window=window)
    relief = LightSource(azdeg=315, altdeg=35).hillshade(dem, vert_exag=1.5)
    base_rgb = np.array([236, 233, 220]) / 255
    terrain = base_rgb + (relief[..., None] - 0.56) * 0.31
    ax.imshow(terrain.clip(0, 1), extent=extent)
    _, base = baseline()
    wide = extension(base)
    xy = wide["xy"] + wide["origin"] - [x0, y0]
    vertices = xy[wide["cells"]]
    with np.load(EXPORT / "cells.npz") as archive:
        active = archive["active"][np.flatnonzero(archive["q"] == Q).item()]
    old = vertices[: len(active)]
    local = np.all((old.mean(axis=1) > -20) & (old.mean(axis=1) < size + 20), axis=1)
    ax.add_collection(
        PolyCollection(old[active & local], facecolor="#7bbdb6", edgecolor="#7bbdb6", lw=0.3)
    )
    ax.add_collection(
        PolyCollection(
            vertices[len(active) :], facecolor="#d8eee41a", edgecolor="#48736870", lw=0.24
        )
    )
    changed = pd.read_csv(HERE / "changed_cells.csv")
    lost = changed.query("case == 'wide' and control_connected and not test_connected").cell
    ax.add_collection(
        PolyCollection(old[lost], facecolor="#edaf59", edgecolor=PAPER, lw=0.55, zorder=3)
    )
    ax.add_collection(
        PolyCollection(old[CONTACT], facecolor=RUST, edgecolor=PAPER, lw=0.55, zorder=3)
    )
    for mesh, color, style in [(base, RUST, "--"), (wide, INK, "-")]:
        line = xy[wall_vertices(mesh)]
        ax.plot(*line.T, color=color, linestyle=style, lw=1.7)
    ax.annotate(
        "4 of 8 at the wall",
        xy=(150, 132),
        xytext=(210, 148),
        va="center",
        color=RUST,
        fontsize=10,
        weight="bold",
        ha="center",
        bbox={"fc": PAPER, "ec": "none", "pad": 3},
        arrowprops={"arrowstyle": "-", "lw": 1.4, "color": RUST, "shrinkB": 5},
    )
    ax.annotate(
        f"{len(lost)} disconnected\nafter widening",
        xy=(156, 152),
        xytext=(210, 188),
        va="center",
        color=INK,
        fontsize=9.5,
        weight="bold",
        ha="center",
        bbox={"fc": PAPER, "ec": "none", "pad": 3},
        arrowprops={"arrowstyle": "-", "lw": 1.1, "color": INK, "shrinkB": 5},
    )
    ax.text(
        176,
        66,
        "440 added cells\n1.14 ha",
        ha="center",
        va="center",
        fontsize=9,
        color=INK,
        weight="bold",
        bbox={"fc": PAPER, "ec": "none", "pad": 3},
    )
    ax.annotate(
        "N",
        xy=(17, 266),
        xytext=(17, 241),
        ha="center",
        color=INK,
        weight="bold",
        arrowprops={"arrowstyle": "-|>", "color": INK, "lw": 1.4},
    )
    ax.plot([15, 65], [16, 16], lw=2.5, color=INK)
    ax.text(40, 20, "50 m", color=INK, fontsize=9, ha="center", va="bottom", weight="bold")
    ax.set(xlim=(0, size), ylim=(0, size))
    ax.set_axis_off()


def draw(out):
    runs = pd.read_csv(HERE / "runs.csv").set_index("case")
    reach = pd.read_csv(HERE / "reaches.csv")
    zone = pd.read_csv(HERE / "zones.csv").query("metric=='shear_pa'").set_index(["case", "zone"])
    length = reach.to_m.max() / 1000
    fig = plt.figure(figsize=(12.6, 8.4), facecolor=PAPER)

    def text(x, y, label, sz=10, c=INK, bold=False, ha="left", font="DejaVu Sans"):
        fig.text(
            x,
            y,
            label,
            fontsize=sz,
            color=c,
            weight="bold" if bold else "normal",
            ha=ha,
            va="center",
            family=font,
        )

    def line(x, y, x2, c=RULE, lw=0.9, style="-"):
        fig.add_artist(Line2D([x, x2], [y, y], color=c, lw=lw, ls=style, transform=fig.transFigure))

    text(0.043, 0.952, "GOLDFLOW     /     LIGHTNING CREEK AT WINGDAM", 10, TEAL, True)
    text(0.957, 0.952, "BOUNDARY TEST     /     49.3 m³/s", 9, QUIET, True, "right")
    text(
        0.041,
        0.888,
        "Moving the model wall at the Zone 13 bend",
        22,
        INK,
        True,
        font="DejaVu Serif",
    )
    text(
        0.043,
        0.837,
        "In Zones 08 and 18, widening the domain changed mean bed shear by less than 0.0011% with either starting condition.",
        11.2,
        QUIET,
    )
    local_map(fig)
    text(0.043, 0.795, "Inlet connection  ·  normal-depth start", 11.5, INK, True)
    line(0.046, 0.14, 0.071, "#7bbdb6", 6)
    text(0.078, 0.14, "Original water", 9.3)
    line(0.203, 0.14, 0.231, RUST, 1.8, "--")
    text(0.237, 0.14, "Old wall", 9.3)
    line(0.333, 0.14, 0.358, INK, 1.8)
    text(0.364, 0.14, "New wall", 9.3)
    text(0.494, 0.795, "Change in reach shear stress  ·  Pa", 11.5, INK, True)
    line(0.498, 0.755, 0.527, TEAL, 2.3)
    text(0.535, 0.755, "Normal depth on added cells", 9.2)
    line(0.804, 0.755, 0.833, RUST, 1.7, "--")
    text(0.841, 0.755, "Dry start", 9.2)
    ax = fig.add_axes([0.54, 0.507, 0.417, 0.188], facecolor=PAPER)
    for i in (8, 13, 18):
        left, right = length * (i - 1) / 20, length * i / 20
        color = TEAL if i != 13 else RUST
        ax.axvspan(left, right, color=color, alpha=0.09, zorder=0, lw=0)
        ax.text(
            (left + right) / 2,
            1.025,
            f"{i:02}",
            ha="center",
            color=color,
            fontsize=9.3,
            weight="bold",
            transform=ax.get_xaxis_transform(),
        )
    for case, c, ls in (("wide", TEAL, "-"), ("dry", RUST, "--")):
        tab = reach[reach.case == case]
        x = (tab.from_m + tab.to_m) / 2000
        ax.plot(x, tab.change_shear_pa, ls=ls, color=c, lw=1.4, zorder=3)
    ax.axhline(0, color=QUIET, lw=0.8)
    ax.set_xlim(0, length)
    ax.yaxis.set_major_locator(MaxNLocator(nbins=4))
    ax.grid(axis="y", color=RULE, lw=0.65)
    ax.tick_params(axis="both", colors=QUIET, labelsize=8.5, length=0, pad=4)
    ax.spines[:].set_visible(False)
    text(0.749, 0.451, "Kilometres downstream", 9.5, QUIET, ha="center")
    text(0.494, 0.399, "Mean shear change by zone  ·  Pa", 11.5, INK, True)
    for x, head in ((0.495, "Zone"), (0.695, "Original"), (0.83, "Δ normal"), (0.953, "Δ dry")):
        text(x, 0.359, head, 9.4, QUIET, True, ha="left" if x < 0.55 else "right")
    for i, area in enumerate(("08", "13", "18", "all")):
        y = 0.318 - i * 0.049
        line(0.494, y + 0.023, 0.957)
        text(0.495, y, "Channel" if area == "all" else area, 10, INK, True)
        text(0.695, y, f"{zone.loc['wide', area].control_mean:.2f}", 10, INK, ha="right")
        for x, case, c in [(0.83, "wide", TEAL), (0.953, "dry", RUST)]:
            change = zone.loc[case, area].mean_change
            label = f"{change:+.4f}" if abs(change) >= 0.00005 else "<0.0001"
            text(x, y, label, 10, c, True, ha="right")
    line(0.043, 0.104, 0.957)
    text(
        0.043,
        0.074,
        "The new wall was dry in both runs at 2,160 s. Small changes in discharge-weighted shear show numerical sensitivity.",
        9.65,
        INK,
    )
    text(
        0.043,
        0.043,
        "ANUGA  •  GeoBC 1 m terrain  •  16 May 1939 gauge discharge  •  Widened minus original  •  2 cm connectivity cutoff",
        9.2,
        QUIET,
    )
    if runs.loc[["wide", "dry"], "patch_wall_max_h_m"].max() > 1e-8:
        raise ValueError("Revisit the wall caption")
    fig.savefig(out, dpi=150, facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=HERE / "Boundary.png")
    draw(p.parse_args().output)
