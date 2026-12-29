"""Print-scale map of spatial agreement, with a consistent radius and colour scale."""

import argparse
from base64 import b64decode
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from brief import relief
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.patches import Rectangle
from neighbourhoods import OUT, bands, route
from PIL import Image
from zones_figure import COPPER, INK, PAPER, QUIET, TEAL, anchors


def draw(folder):
    s = pd.read_csv(folder / "nearby_zones.csv").query("radius_m == 25").set_index(["day", "zone"])
    line = route()
    box, picture = relief()
    rel = np.asarray(Image.open(BytesIO(b64decode(picture))))
    labels = anchors(line, box, [])
    left, bottom, right, top = box
    extent = (left, right, bottom, top)
    fig = plt.figure(figsize=(12.6, 8.75), facecolor=PAPER)

    def txt(x, y, text, n=10, c=INK, bold=False, ha="left", family="DejaVu Sans"):
        fig.text(
            x,
            y,
            text,
            fontsize=n,
            color=c,
            weight="bold" if bold else "normal",
            ha=ha,
            family=family,
            va="center",
        )

    txt(0.042, 0.954, "GOLDFLOW     /     LIGHTNING CREEK AT WINGDAM", 10, TEAL, True)
    txt(0.96, 0.954, "8 ROUTING CASES    /    16 RELEASES PER CASE", 9, QUIET, True, "right")
    txt(0.04, 0.895, "Where do the 2D models agree?", 24, INK, True, family="DejaVu Serif")
    txt(
        0.042,
        0.844,
        "At each map point, count the parcels that stayed within 25 m without restarting since day 2. Show the smallest of eight means.",
        10.8,
        QUIET,
    )
    cmap = LinearSegmentedColormap.from_list(
        "nearby", ["#c8e5ce", "#5bc3b6", "#07787e", "#163f76", "#4a285a"]
    )
    norm = Normalize(vmin=0, vmax=30, clip=True)
    with rasterio.open(folder / "Nearby.tif") as f:
        np.testing.assert_allclose(box, f.bounds)
        for i, day in enumerate([35, 105]):
            x = 0.04 + i * 0.298
            txt(
                x + 0.002,
                0.786,
                ("After the recorded flows", "After two repeats")[i],
                12,
                INK,
                True,
            )
            txt(
                x + 0.002,
                0.755,
                ("Day 35  ·  31 May 1939", "Day 105  ·  same release")[i],
                9.5,
                QUIET,
            )
            ax = fig.add_axes([x, 0.222, 0.282, 0.511])
            ax.imshow(rel, extent=extent, alpha=0.84)
            values = f.read(f.descriptions.index(bands(day, 25) + "minimum") + 1, masked=True)
            ax.imshow(values, extent=extent, cmap=cmap, norm=norm, interpolation="nearest")
            for zone in (1, 5, 8, 13, 18):
                p, r = labels[zone - 1]
                ax.plot([p[0], r[0]], [p[1], r[1]], color="white", lw=2)
                ax.plot([p[0], r[0]], [p[1], r[1]], color=INK, lw=0.75)
                ax.text(
                    *r,
                    f"{zone:02d}",
                    color="white",
                    fontsize=9,
                    weight="bold",
                    ha="center",
                    va="center",
                    bbox={
                        "facecolor": TEAL if zone == 8 else COPPER if zone == 5 else INK,
                        "edgecolor": PAPER,
                        "lw": 0.6,
                        "boxstyle": "round,pad=.22",
                    },
                )
            ax.annotate(
                "",
                (left + 100, top - 160),
                (left + 100, top - 320),
                arrowprops={"arrowstyle": "-|>", "lw": 1.4, "color": INK},
            )
            ax.text(left + 100, top - 144, "N", ha="center", color=INK, fontsize=9, weight="bold")
            y = line.bounds[1] - 120
            ax.plot([right - 345, right - 95], [y, y], color=INK, lw=1.6)
            ax.text(
                right - 220, y + 37, "250 m", color=INK, fontsize=8.4, ha="center", weight="bold"
            )
            ax.set(ylim=(line.bounds[1] - 190, top - 60), xlim=(left, right))
            ax.axis("off")
    txt(0.042, 0.188, "Minimum mean", 9, INK, True)
    key = fig.add_axes([0.172, 0.181, 0.275, 0.016])
    key.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap)
    key.axis("off")
    for i in range(4):
        txt(0.172 + i * 0.275 / 3, 0.164, ("0", "10", "20", "30+")[i], 8.4, QUIET, False, "center")
    txt(0.466, 0.188, "parcels per circle", 9, QUIET)
    txt(0.637, 0.786, "Along the channel centreline", 12, INK, True)
    txt(0.637, 0.755, "Average over 29 circle centres in each zone", 9.5, QUIET)
    txt(0.64, 0.708, "Zone", 8.3, INK, True)
    for x, word in ((0.736, "Day 35"), (0.811, "Day 105")):
        txt(x, 0.708, word, 8.6, INK, True, "right")
    txt(0.949, 0.708, "Day 105 range", 8.6, QUIET, True, "right")
    m = max(s.loc[105].mean_maximum.max(), 1)
    for j, row in s.loc[105].iterrows():
        y = 0.679 - (j - 1) * 0.0259
        v = row.mean_minimum
        z = row.mean_maximum
        accent = TEAL if j == 8 else COPPER if j == 5 else INK
        bg = "#dcf0e8" if j == 8 else "#f6e7da" if j == 5 else "#edf2ec" if j % 2 else PAPER
        fig.add_artist(
            Rectangle(
                (0.635, y - 0.0127),
                0.324,
                0.0254,
                fc=bg,
                ec="none",
                transform=fig.transFigure,
                zorder=0,
            )
        )
        txt(0.647, y, f"{j:02d}", 9, accent, True)
        txt(0.736, y, f"{s.loc[(35, j), 'mean_minimum']:.1f}", 9.2, accent, j in [5, 8], "right")
        txt(0.811, y, f"{v:.1f}", 9.2, accent, True, "right")
        a = 0.836 + 0.107 * v / m
        b = 0.836 + 0.107 * z / m
        fig.add_artist(
            plt.Line2D([a, b], [y, y], lw=2.5, color="#90aaa7", transform=fig.transFigure)
        )
        for u, c in [(a, TEAL), (b, COPPER)]:
            fig.add_artist(
                plt.Line2D([u], [y], marker="o", ms=4.1, color=c, transform=fig.transFigure)
            )
    txt(0.836, 0.158, "0", 8, QUIET, False, "center")
    txt(0.943, 0.158, f"{m:.1f}", 8, QUIET, False, "center")
    txt(
        0.042,
        0.117,
        "The dots span the average local minimum and maximum on day 105. A wide gap means the result depends on the routing choice.",
        10,
        INK,
        True,
    )
    txt(
        0.042,
        0.082,
        "Each release has 5,000 parcels. All eight cases use the same upstream source and open gravel. Circles overlap, so counts cannot be added.",
        9.3,
        QUIET,
    )
    txt(
        0.042,
        0.047,
        "2024 GeoBC LiDAR    /    Water Survey of Canada 08KE004    /    Uncalibrated experiments    /    No measured gold inventory",
        8.5,
        TEAL,
    )
    fig.savefig(folder / "Nearby.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=OUT)
    draw(p.parse_args().output)
