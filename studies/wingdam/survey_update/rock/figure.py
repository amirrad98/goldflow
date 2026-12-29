"""Render a field-evidence map using the same LiDAR hillshade as the flood study."""

import sys
from base64 import b64decode
from io import BytesIO

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle
from PIL import Image
from shapely import Point

if __package__:
    from .screen import HERE, STUDY, geometry
else:
    from screen import HERE, STUDY, geometry

sys.path.insert(0, str(STUDY / "scripts"))
from brief import relief
from zones_figure import COPPER, INK, PAPER, QUIET, TEAL


def draw():
    route, parts, fault, _ = geometry()
    reads = pd.read_csv(HERE / "structure_readings.csv")
    summary = pd.read_csv(HERE / "zone_evidence.csv").set_index("zone")
    pair = reads.loc[reads.id.eq(summary.loc[8, "nearest_orientation"])]
    if len(pair) != 2 or pair.id.iloc[0] != summary.loc[18, "nearest_orientation"]:
        raise ValueError("The closest observations changed. Check map labels.")
    pt = Point(pair.x_m.iloc[0], pair.y_m.iloc[0])
    holes = pd.read_csv(HERE / "drill_casing.csv").set_index("id")
    sites = pd.read_csv(HERE / "site_checks.csv")
    bars = sites[sites.kind.eq("No exposed bedrock reported")].set_index("id")
    fig = plt.figure(figsize=(12.6, 8.75), facecolor=PAPER)

    def text(x, y, msg, n=10.5, c=INK, b=False, ha="left", serif=False):
        fig.text(
            x,
            y,
            msg,
            fontsize=n,
            color=c,
            weight="bold" if b else "normal",
            family="DejaVu Serif" if serif else "DejaVu Sans",
            ha=ha,
            va="center",
        )

    def rule(y):
        fig.add_artist(Line2D([0.45, 0.96], [y, y], color="#bccfc5", lw=0.8))

    text(0.042, 0.957, "GOLDFLOW    /    LIGHTNING CREEK AT WINGDAM", 10, TEAL, True)
    text(0.957, 0.957, "GEOLOGICAL RECORDS     /     ZONES 08 AND 18", 9, QUIET, True, "right")
    text(0.04, 0.902, "Where were the fractures measured?", 24, INK, True, serif=True)
    text(
        0.042,
        0.854,
        "The nearest recorded fracture orientations lie hundreds of metres from both zones. No survey here identifies open slots on the creek bed.",
        10.7,
        QUIET,
    )
    ax = fig.add_axes([0.04, 0.128, 0.38, 0.688])
    (x0, y0, x1, y1), picture = relief()
    hill = np.asarray(Image.open(BytesIO(b64decode(picture))))
    ax.imshow(hill, extent=(x0, x1, y0, y1), alpha=0.79)
    ax.set(xlim=(x0, x1), ylim=(5877120, 5879120))
    ax.set_axis_off()

    def label(x, y, msg, bg=PAPER, fg=INK, fs=9):
        ax.text(
            x,
            y,
            msg,
            color=fg,
            va="center",
            ha="center",
            weight="bold",
            fontsize=fs,
            bbox={
                "boxstyle": "round,pad=0.25",
                "facecolor": bg,
                "edgecolor": PAPER,
                "lw": 0.7,
                "alpha": 0.98,
            },
            zorder=16,
        )

    ax.plot(*fault.xy, color="#986c4b", ls=(0, (5, 3)), lw=1.55, zorder=2)
    ax.plot(*route.xy, color=PAPER, lw=5, zorder=3)
    ax.plot(*route.xy, color="#1a6c77", lw=2.9, zorder=4)
    for k, seg in parts.items():
        other = seg.interpolate(seg.project(pt))
        x, y = [pt.x, other.x], [pt.y, other.y]
        ax.plot(x, y, color=PAPER, lw=2.4, zorder=5)
        ax.plot(x, y, color=COPPER, lw=1.35, ls=(0, (2, 2)), zorder=6)
        label(np.mean(x), np.mean(y), f"{seg.distance(pt):.0f} m", PAPER, COPPER)
        ax.plot(*seg.xy, color=TEAL, lw=8, solid_capstyle="round", zorder=9)
    ax.scatter(bars.x_m, bars.y_m, s=36, c=INK, marker="o", edgecolor=PAPER, lw=1.2, zorder=10)
    for name in ["WD20-04", "WD21-20"]:
        h = holes.loc[name]
        ax.scatter(
            [h.x_m], [h.y_m], s=56, c="#624974", marker="s", edgecolor=PAPER, lw=1.2, zorder=11
        )
    ax.scatter([pt.x], [pt.y], s=92, c=COPPER, marker="D", edgecolor=PAPER, lw=1.3, zorder=11)
    label(pt.x, pt.y + 94, pair.id.iloc[0], COPPER, PAPER, 9.5)
    label(569944, 5878310, "Zone 08", TEAL, PAPER, 10)
    label(568978, 5877407, "Zone 18", TEAL, PAPER, 10)
    label(569496, 5878055, "WD20-04", PAPER, "#624974", 8.6)
    label(569302, 5877703, "WD21-20, 21", PAPER, "#624974", 8.6)
    label(569741, 5877296, "Regional thrust", PAPER, "#805433", 8.6)
    ax.text(568850, 5878995, "N", ha="center", fontsize=10, color=INK, weight="bold")
    ax.arrow(
        568850,
        5878860,
        0,
        95,
        width=5,
        head_width=24,
        head_length=26,
        length_includes_head=True,
        color=INK,
    )
    ax.plot([568948, 569198], [5878975] * 2, lw=4.3, color=PAPER)
    ax.plot([568948, 569198], [5878975] * 2, lw=2.2, color=INK)
    ax.text(569073, 5879017, "250 m", color=INK, fontsize=9, ha="center", weight="bold")

    text(0.45, 0.79, "Two readings at one station", 14, INK, True)
    text(
        0.45,
        0.75,
        f"{pair.id.iloc[0]}    /    2021 rock sampling    /    recorded strike and dip",
        10,
        QUIET,
    )
    for row, col, color in zip(pair.itertuples(), [0.45, 0.707], [COPPER, TEAL], strict=True):
        dial = fig.add_axes([col, 0.584, 0.1, 0.144])
        dial.set(xlim=(-1.2, 1.2), ylim=(-1.2, 1.2), aspect="equal")
        dial.set_axis_off()
        dial.add_patch(Circle((0, 0), 0.86, fc="#f0f2e8", ec="#cbd6ca"))
        dial.plot([0, 0], [-0.86, 0.86], color="#acbdb2", lw=0.7)
        dial.plot([-0.86, 0.86], [0, 0], color="#acbdb2", lw=0.7)
        dial.text(0, 1.04, "N", color=QUIET, fontsize=8.5, ha="center", va="center")
        a = np.deg2rad(row.angle_deg)
        direction = np.array([np.sin(a), np.cos(a)]) * 0.86
        dial.plot(*np.column_stack((-direction, direction)), lw=2.5, color=color)
        dial.scatter(*direction, s=30, c=color, zorder=5)
        text(col + 0.105, 0.674, f"{row.angle_deg:.0f}° / {row.dip_deg:.0f}°", 14, color, True)
        text(col + 0.105, 0.633, f"Sheet row {row.row}", 9.5, QUIET)
    text(
        0.45,
        0.561,
        "Lines show the reported strike. Neither angle measures an opening.",
        10.2,
        QUIET,
    )
    rule(0.527)
    text(0.45, 0.494, "Evidence nearest each zone", 13.3, INK, True)
    text(0.45, 0.45, "Plan distance to the zone line", 9.6, QUIET, True)
    for col, k in [(0.784, 8), (0.948, 18)]:
        text(col, 0.45, f"Zone {k:02d}", 10, TEAL, True, "right")
    for j, (name, key) in enumerate(
        [
            ("Fracture station", "orientation_distance_m"),
            ("Drill collar", "collar_distance_m"),
            ("Stream site, no exposed rock", "stream_site_distance_m"),
        ]
    ):
        y = 0.407 - j * 0.046
        if j % 2 == 0:
            fig.add_artist(
                Rectangle((0.445, y - 0.023), 0.515, 0.046, fc="#e9f0e9", ec="none", zorder=-1)
            )
        text(0.452, y, name, 10.4)
        for col, k in [(0.784, 8), (0.948, 18)]:
            text(col, y, f"{summary.loc[k, key]:.1f} m", 10.7, INK, True, "right")
    text(
        0.45, 0.264, "The nearest stream site in Zone 08 is on a gravel bar. The site", 10.1, QUIET
    )
    text(0.45, 0.237, "nearest Zone 18 lies downstream, outside its boundary.", 10.1, QUIET)
    rule(0.204)
    casing = holes.casing_md_m
    text(
        0.45,
        0.169,
        f"Casing runs {casing['WD20-04']:.2f} m down WD20-04, {casing['WD21-20']:.2f} m down WD21-20 and",
        10.0,
        INK,
    )
    text(
        0.45,
        0.141,
        f"{casing['WD21-21']:.2f} m down WD21-21. Rock cover under the creek is unknown.",
        10.0,
        INK,
    )
    for x, c, s, label_text in [
        (0.047, COPPER, "D", "Nearest fracture station"),
        (0.245, "#624974", "s", "Nearest collars"),
        (0.397, INK, "o", "Stream sites"),
    ]:
        fig.add_artist(Line2D([x], [0.088], marker=s, color=c, lw=0, markersize=7))
        text(x + 0.013, 0.088, label_text, 9.3, INK, True)
    text(
        0.96,
        0.088,
        "The mapped thrust cannot establish an exposed fracture.",
        9.3,
        COPPER,
        True,
        "right",
    )
    text(
        0.041,
        0.039,
        "BC ARIS 39999, 40787    /    BC Geological Survey    /    GeoBC LiDAR, 2024    /    NAD83(CSRS) UTM 10N    /    Map distances do not imply survey precision.",
        8.9,
        TEAL,
    )
    fig.savefig(HERE / "Rock.png", dpi=190)
    plt.close(fig)


if __name__ == "__main__":
    draw()
