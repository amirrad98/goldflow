"""Plot the observed sediment classes and spatial support independently of simulated transport."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle

PAPER = "#f9faf6"
INK = "#12343a"
TEAL = "#087568"
COPPER = "#ae451c"
QUIET = "#425f63"
RULE = "#c5d7d1"
PALETTE = [INK, "#0b766d", "#edc88f", "#a4cbbe", "#d6dcd7"]
HERE = Path(__file__).resolve().parent


def draw(dest):
    obs = pd.read_csv(HERE / "observations.csv")
    location = pd.read_csv(HERE / "placements.csv").query("site==5").set_index("placement")
    survey = pd.read_csv(HERE / "cards.csv").set_index("site").loc[5]
    limits = pd.read_csv(HERE / "proximity.csv").query("coordinate_choice=='UTM'")
    length = pd.read_csv(HERE.parents[1] / "derived/network.csv").length_m.sum()
    fig = plt.figure(figsize=(12.6, 8.4), facecolor=PAPER)

    def txt(x, y, s, size=10, c=INK, bold=False, ha="left", family="DejaVu Sans"):
        fig.text(
            x,
            y,
            s,
            fontsize=size,
            color=c,
            weight="bold" if bold else "normal",
            ha=ha,
            va="center",
            family=family,
        )

    def box(x, y, w, h, c):
        fig.add_artist(
            Rectangle(
                (x, y), w, h, facecolor=c, edgecolor="none", transform=fig.transFigure, zorder=0
            )
        )

    def line(x, y, x2, y2, c=RULE, width=0.9, dashes=None):
        fig.add_artist(
            Line2D(
                [x, x2],
                [y, y2],
                transform=fig.transFigure,
                color=c,
                lw=width,
                zorder=1,
                linestyle="-" if dashes is None else dashes,
            )
        )

    def symbol(x, y, marker="o", edge=TEAL, face=TEAL):
        fig.add_artist(
            Line2D(
                [x],
                [y],
                transform=fig.transFigure,
                marker=marker,
                markeredgecolor=edge,
                markerfacecolor=face,
                markeredgewidth=1.3,
                markersize=7,
                zorder=2,
            )
        )

    def bar(x, y, width, height, pct, palette, decimal=False):
        np.testing.assert_allclose(sum(pct), 100, atol=1e-6)
        for value, color in zip(pct, palette, strict=True):
            w = width * value / 100
            box(x, y - height / 2, w - 0.0012, height, color)
            txt(
                x + w / 2,
                y,
                f"{value:.0f}" + ("%" if decimal else ""),
                10.1,
                "white" if color in PALETTE[:2] else INK,
                True,
                "center",
            )
            x += w

    txt(0.043, 0.952, "GOLDFLOW     /     LIGHTNING CREEK AT WINGDAM", 10, TEAL, True)
    txt(0.957, 0.952, "FIELD OBSERVATIONS     /     1995 AND 2021", 9, QUIET, True, "right")
    txt(0.041, 0.888, "Where was the creek bed sampled?", 23.4, INK, True, family="DejaVu Serif")
    txt(
        0.043,
        0.837,
        "One bar sample falls in Zone 08. The two nearest samples bracket Zone 18 and agree on the size classes.",
        11.6,
        QUIET,
    )
    x0 = 0.177

    def axis(s):
        return x0 + (0.946 - x0) * s / length

    for zone in (8, 18):
        r = limits[limits.zone == zone].iloc[0]
        xa, xb = axis(r.from_m), axis(r.to_m)
        box(xa, 0.610, xb - xa, 0.150, "#daeee6")
        txt((xa + xb) / 2, 0.776, f"Zone {zone:02d}", 10.3, TEAL, True, "center")
    for label, y in [("2021 sites", 0.702), ("1995 site", 0.628)]:
        txt(0.043, y, label, 10.4, INK, True)
        line(x0, y, 0.946, y, "#93aca6", 1)
    for row in obs.itertuples():
        x = axis(row.station_m)
        symbol(x, 0.702, face=PAPER if row.site_type == "Vegetation_Trap" else TEAL)
        txt(x, 0.732, str(row.sample_id), 9.9, INK, True, "center")
    for kind, face, label in [("card", COPPER, "Card"), ("fiss", PAPER, "FISS")]:
        s = location.loc[kind, "station_m"]
        symbol(axis(s), 0.628, "D", COPPER, face)
        txt(axis(s), 0.658, f"{label}  {s:.0f} m", 9.3, COPPER, True, "center")
    line(
        axis(location.loc["card", "station_m"]),
        0.628,
        axis(location.loc["fiss", "station_m"]),
        0.628,
        COPPER,
        1.5,
        (0, (2, 2)),
    )
    for s in [0, 500, 1000, 1500, 2000, 2500, length]:
        x = axis(s)
        line(x, 0.603, x, 0.612)
        txt(
            x,
            0.584,
            f"{s / 1000:.3f}" if s == length else f"{s / 1000:.1f}",
            9.5,
            QUIET,
            False,
            "center",
        )
    txt(0.043, 0.584, "From inlet · km", 9.8, QUIET)
    txt(
        0.043,
        0.536,
        "The two diamonds refer to the same survey. A bridge in the field photograph supports the card location.",
        10.3,
        COPPER,
    )
    line(0.043, 0.505, 0.957, 0.505)
    txt(0.043, 0.463, "Six field descriptions, 2021", 13, INK, True)
    txt(0.043, 0.425, "Reported percentages include organic material.", 10.4, QUIET)
    for x, label, col in zip(
        [0.043, 0.141, 0.237, 0.306, 0.425],
        ["Cobbles", "Pebbles", "Sand", "Silt + clay", "Organics"],
        PALETTE,
        strict=True,
    ):
        box(x, 0.376, 0.013, 0.018, col)
        txt(x + 0.018, 0.385, label, 9.3, INK)
    txt(0.580, 0.385, "Boulders", 9.3, INK, True, "center")
    cols = ["cobble_pct", "pebble_pct", "sand_pct", "silt_clay_pct", "organics_pct"]
    for i, row in obs.iterrows():
        y = 0.343 - i * 0.041
        txt(0.043, y, str(row.sample_id), 9.9, TEAL if row.sample_id == 59503 else INK, True)
        bar(0.106, y, 0.415, 0.034, row[cols], PALETTE)
        txt(0.58, y, row.boulders_present, 9.8, QUIET, False, "center")
    txt(0.043, 0.094, "Five bars and one vegetation trap (59505, open circle).", 9.3, QUIET)
    line(0.644, 0.092, 0.644, 0.477)
    txt(0.666, 0.463, "Site 5, September 1995", 13, INK, True)
    txt(0.666, 0.425, "Visual estimates on a fisheries card.", 10.3, QUIET)
    bar(
        0.666,
        0.363,
        0.291,
        0.048,
        survey[["large_64_256_pct", "gravel_2_64_pct", "fines_below2_pct"]],
        [INK, PALETTE[1], PALETTE[2]],
        True,
    )
    for i, (name, unit) in enumerate(
        [("Large particles", "64–256 mm"), ("Gravel", "2–64 mm"), ("Fines", "<2 mm")]
    ):
        y = 0.306 - i * 0.037
        box(0.666, y - 0.009, 0.013, 0.018, PALETTE[i])
        txt(0.686, y, name, 10.1, INK)
        txt(0.955, y, unit, 10.1, QUIET, False, "right")
    txt(0.666, 0.177, "The 2021 forms give no cutoffs.", 9.8, INK, True)
    txt(0.666, 0.141, "The model tests pebble sizes starting", 9.8, QUIET)
    txt(0.666, 0.112, "at 2 or 4 mm. The bedrock box is blank", 9.8, QUIET)
    txt(0.666, 0.083, "on the 1995 card.", 9.8, QUIET)
    line(0.043, 0.061, 0.957, 0.061)
    txt(
        0.043,
        0.032,
        "BC ARIS 40787, 2021 stream workbook     /     BC EcoCat 7460, Appendix 5, pp. 19–21     /     BC Fisheries Information Summary System (FISS)",
        8.8,
        TEAL,
    )
    fig.savefig(dest, dpi=150, facecolor=PAPER)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, default=HERE / "Gravel.png")
    draw(p.parse_args().output)
