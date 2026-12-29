"""Direct comparison of cell shear at the three recorded crests."""

import argparse
from base64 import b64decode
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from brief import relief
from matplotlib.collections import PolyCollection
from matplotlib.colors import LinearSegmentedColormap, Normalize
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs/wingdam_cycles"
INK = "#102f38"
TEAL = "#116f68"
MUTE = "#425e61"
PAPER = "#fafaf6"
CMAP = LinearSegmentedColormap.from_list(
    "shear", ["#123451", "#157a8b", "#39b8ac", "#f5dc71", "#f08d44", "#b43228", "#671638"]
)


def draw(archive, dest):
    m = np.load(archive / "cells.npz")
    x, y = (m["xy"] + m["origin"]).T
    cells = m["cells"]
    stats = pd.read_csv(archive / "main_audit.csv")
    bounds, jpg = relief()
    img = np.array(Image.open(BytesIO(b64decode(jpg))))
    fig = plt.figure(figsize=(13.6, 8.35), dpi=160, facecolor=PAPER)

    def label(x, y, t, sz, weight="normal", c=INK, ha="left"):
        fig.text(x, y, t, ha=ha, va="baseline", fontsize=sz, fontweight=weight, color=c)

    label(0.043, 0.945, "GOLDFLOW    /    LIGHTNING CREEK     •     WINGDAM, BC", 10, "bold", TEAL)
    label(0.957, 0.945, "1939 DAILY FLOW    ×    2024 TERRAIN", 9, "bold", MUTE, "right")
    label(0.042, 0.878, "Bed shear at three spring crests", 26, "bold")
    label(
        0.043,
        0.836,
        "The same bend at three daily discharges. Colour shows modelled bed shear stress, the force per unit area exerted by flowing water.",
        11,
        c=MUTE,
    )
    sites = pd.read_csv(ROOT / "bed_evidence/channel_samples.csv")
    for j, (q, day) in enumerate([(21.3, "29 April"), (49.3, "16 May"), (22.4, "25 May")]):
        k = int(np.flatnonzero(m["q"] == q)[0])
        left = 0.043 + j * 0.311
        label(left, 0.771, day, 14, "bold")
        label(left + 0.29, 0.771, f"{q:.1f} m³/s", 14, "bold", TEAL, "right")
        ax = fig.add_axes([left, 0.21, 0.291, 0.54])
        ax.imshow(
            img,
            extent=[bounds[0], bounds[2], bounds[1], bounds[3]],
            origin="upper",
            interpolation="bicubic",
            alpha=0.73,
        )
        use = m["active"][k] & (m["s"] >= 0) & (m["s"] < m["length"])
        tris = np.stack((x[cells[use]], y[cells[use]]), axis=-1)
        poly = PolyCollection(
            tris,
            array=m["tau"][k, use],
            cmap=CMAP,
            norm=Normalize(0, 200),
            antialiaseds=False,
            edgecolors="face",
            lw=0.4,
        )
        ax.add_collection(poly)
        ax.set_xlim(569568, 569963)
        ax.set_ylim(5877890, 5878340)
        for row in sites.itertuples():
            if 5877890 < row.y < 5878340:
                ax.scatter(row.x, row.y, s=40, color=INK, edgecolors="white", lw=1.7, zorder=5)
                if j == 0:
                    ax.annotate(
                        f"{row.sample_id}",
                        (row.x, row.y),
                        xytext=(14, 3),
                        textcoords="offset points",
                        fontsize=8,
                        fontweight="bold",
                        color=INK,
                        bbox={"fc": PAPER, "ec": "none", "pad": 2.5, "alpha": 0.95},
                    )
        ax.text(569595, 5878305, "N", color=INK, fontsize=9, ha="center", fontweight="bold")
        ax.annotate(
            "", (569595, 5878300), (569595, 5878270), arrowprops={"arrowstyle": "-|>", "color": INK}
        )
        ax.plot([569836, 569936], [5877909, 5877909], lw=2.1, c=INK)
        ax.text(569886, 5877917, "100 m", color=INK, fontsize=8, ha="center", fontweight="bold")
        ax.set_axis_off()
        med = stats.loc[stats.q_m3_s == q, "shear_median_pa"].iloc[0]
        label(left, 0.175, f"Median across all 193 reaches    {med:.1f} Pa", 9.8, "bold")
    cb = fig.add_axes([0.044, 0.111, 0.41, 0.019])
    fig.colorbar(poly, cax=cb, orientation="horizontal", ticks=[0, 50, 100, 150, 200], extend="max")
    cb.tick_params(labelsize=9, color=INK, labelcolor=INK, length=3, pad=3)
    cb.set_xticklabels(["0", "50", "100", "150", "200+ Pa"])
    cb.spines["outline"].set_visible(False)
    label(
        0.50,
        0.121,
        "●    2021 stream survey sites     /     Neither recorded exposed bedrock.",
        9.5,
        "bold",
    )
    label(0.50, 0.087, "ANUGA 2D  ·  1 m LiDAR terrain  ·  No submerged-bed survey", 9, c=MUTE)
    label(
        0.043,
        0.032,
        "Measured daily means from Water Survey of Canada 08KE004    /    GeoBC LiDAR    /    BC ARIS 40787    /    Simulated hydraulics only",
        8.7,
        c=MUTE,
    )
    fig.savefig(dest)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--input", type=Path, default=OUT / "flow")
    p.add_argument("--output", type=Path, default=OUT / "Crests.png")
    a = p.parse_args()
    draw(a.input, a.output)
