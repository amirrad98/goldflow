"""Paired model results and rank sensitivity on one map and a shared linear scale."""

from base64 import b64decode
from decimal import ROUND_HALF_UP, Decimal
from io import BytesIO
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from brief import relief
from matplotlib.colors import LinearSegmentedColormap
from PIL import Image
from shapely import LineString, Point
from shapely.ops import substring

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs/wingdam_cycles"
PAPER = "#f9faf6"
INK = "#12343a"
TEAL = "#087568"
COPPER = "#b95123"
QUIET = "#425f63"


def anchors(line, bounds, samples):
    """Choose legible label offsets while leaving actual channel and coordinates unchanged."""
    left, bottom, right, top = bounds
    used = []
    result = []
    for i in range(20):
        s = (i + 0.5) * line.length / 20
        p = np.array(line.interpolate(s).coords[0])
        direction = (
            np.array(line.interpolate(s + 45).coords[0]) - line.interpolate(s - 45).coords[0]
        )
        normal = direction[::-1] * [1.0, -1.0] * (1 if i % 2 else -1)
        theta = np.arctan2(normal[1], normal[0])
        options = []
        for radius in (105, 125, 150, 175):
            for turn in (0, 22, -22, 45, -45, 180, 158, -158, 135, -135, 70, -70):
                a = theta + np.radians(turn)
                r = p + radius * np.array([np.cos(a), np.sin(a)])
                if not (left + 65 < r[0] < right - 65 and bottom + 64 < r[1] < top - 106):
                    continue
                if any(abs(x - r[0]) < 118 and abs(y - r[1]) < 80 for x, y in used):
                    continue
                if any(abs(x - r[0]) < 86 and abs(y - r[1]) < 61 for x, y in samples):
                    continue
                clearance = line.distance(Point(r))
                penalty = max(0, 85 - clearance) * 3
                options.append(
                    (
                        penalty
                        + radius
                        + min(abs(turn), 180 - abs(turn)) * 0.35
                        + 16 * (abs(turn) > 90),
                        r,
                    )
                )
        r = min(options, key=lambda item: item[0])[1]
        result.append((p, r))
        used.append(r)
    return result


def draw(folder):
    net = pd.read_csv(ROOT / "derived/network.csv")
    line = LineString(np.vstack([net[["x0", "y0"]], net[["x1", "y1"]].iloc[-1]]))
    obs = pd.read_csv(ROOT / "bed_evidence/channel_samples.csv")[["x", "y"]].to_numpy()
    bounds, comp = relief()
    pic = np.asarray(Image.open(BytesIO(b64decode(comp))))
    frame = pd.read_csv(folder / "stability.csv").query("day == 105")
    scores = frame.pivot(index="zone", columns="scenario", values="mean_n")
    ranks = frame.pivot(index="zone", columns="scenario", values="rank_count")
    count = pd.read_csv(folder / "hydraulic_ranks.csv").query("day == 105").sort_values("zone")
    total = int(count.comparisons.iloc[0])
    labels = anchors(line, bounds, obs)
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "text.color": INK,
            "xtick.color": QUIET,
            "ytick.color": QUIET,
            "axes.labelcolor": QUIET,
        }
    )
    fig = plt.figure(figsize=(13.6, 9.6), facecolor=PAPER)

    def text(x, y, s, pt=10, c=INK, bold=False, right=False):
        fig.text(
            x,
            y,
            s,
            fontsize=pt,
            color=c,
            weight="bold" if bold else "normal",
            ha="right" if right else "left",
            va="baseline",
        )

    text(0.038, 0.951, "GOLDFLOW    /    WINGDAM, BRITISH COLUMBIA", 10, TEAL, True)
    text(0.962, 0.951, "105 SIMULATED DAYS     /     16 SEEDS PER CASE", 9.5, QUIET, True, True)
    fig.text(
        0.037,
        0.890,
        "Where did the same gold parcels stay?",
        fontsize=28,
        weight="bold",
        family="DejaVu Serif",
    )
    text(
        0.038,
        0.851,
        "The model applied 35 daily flows from 1939 three times to the 2024 terrain. Only the first block included a release.",
        12,
        QUIET,
    )
    text(0.038, 0.795, "Lightning Creek", 14, INK, True)
    text(0.038, 0.768, "Colour shows how often a zone ranked in the top three.", 9.4, QUIET)
    ax = fig.add_axes([0.036, 0.147, 0.305, 0.601])
    left, bottom, right, top = bounds
    ax.imshow(pic, extent=(left, right, bottom, top))
    ax.axis("off")
    ax.plot(*line.xy, color="white", lw=11)
    ax.plot(*line.xy, color=INK, lw=9)
    cmap = LinearSegmentedColormap.from_list(
        "sensitivity", ["#dee9de", "#74bda9", "#027765", "#003334"]
    )
    for j, row in enumerate(count.itertuples()):
        segment = substring(line, row.from_m, min(row.to_m, line.length))
        ax.plot(*segment.xy, c=cmap(float(row.cases_top_3 / total)), lw=7, solid_capstyle="butt")
    for i, (p, r) in enumerate(labels):
        emph = i + 1 in (5, 8)
        color = TEAL if i + 1 == 8 else COPPER if i + 1 == 5 else "#ffffff"
        ax.plot([p[0], r[0]], [p[1], r[1]], color=INK, lw=0.85)
        ax.text(
            *r,
            f"{i + 1:02d}",
            fontsize=8.5,
            weight="bold",
            ha="center",
            va="center",
            color="white" if emph else INK,
            bbox={"facecolor": color, "edgecolor": "none", "boxstyle": "round,pad=.23"},
        )
    ax.text(left + 70, top - 100, "N", ha="center", fontsize=9.5, weight="bold")
    ax.annotate(
        "",
        (left + 70, top - 115),
        (left + 70, top - 245),
        arrowprops={"arrowstyle": "-|>", "lw": 1.4, "color": INK},
    )
    ax.text(right - 53, top - 116, "INLET", ha="right", fontsize=8.5, weight="bold")
    ax.text(left + 44, line.coords[-1][1] - 100, "OUTLET", fontsize=8.5, weight="bold")
    ax.plot([right - 320, right - 70], [bottom + 70] * 2, color=INK, lw=2)
    ax.text(right - 195, bottom + 103, "250 m", fontsize=8.5, weight="bold", ha="center")
    ax.set_xlim(left, right)
    ax.set_ylim(bottom, top)
    l = fig.add_axes([0.049, 0.116, 0.190, 0.012])
    l.imshow(np.linspace(0, 1, 256)[None, :], aspect="auto", cmap=cmap)
    l.axis("off")
    text(0.037, 0.116, "0", 9, QUIET, True)
    text(0.244, 0.116, f"{total} of {total} tests", 9, QUIET, True)
    text(0.381, 0.795, "Mean number continuously at rest", 14, INK, True)
    text(
        0.381,
        0.768,
        "From day 2 through both repeats  ·  five grain sizes  ·  5,000 parcels per run",
        9.6,
        QUIET,
    )
    table = fig.add_axes([0.378, 0.149, 0.582, 0.594])
    table.set_xlim(0, 100)
    table.set_ylim(20.48, -0.64)
    table.axis("off")
    start = 24
    scale = 0.35
    for mark in (0, 50, 100):
        table.axvline(
            start + mark * scale, ymin=0.025, ymax=0.98, color="#d9e2dc", lw=0.7, zorder=1
        )
    for j, row in enumerate(count.itertuples()):
        i = j + 1
        a = scores.anuga.loc[i]
        b = scores.paths.loc[i]
        lab = TEAL if i == 8 else COPPER if i == 5 else INK
        if i in (5, 8):
            table.axhspan(j - 0.47, j + 0.47, color="#e3f1eb" if i == 8 else "#f8eae0", zorder=-1)
        elif j % 2 == 0:
            table.axhspan(j - 0.47, j + 0.47, color="#eff3ee", zorder=-1)
        table.text(1, j, f"{i:02}", va="center", fontsize=9, weight="bold", color=lab)
        table.text(
            6,
            j,
            f"{row.from_m / 1000:.3f}–{row.to_m / 1000:.3f}",
            va="center",
            fontsize=8.5,
            color=QUIET,
        )
        for val, off, c, pos in ((a, -0.144, TEAL, 77), (b, 0.144, COPPER, 87)):
            table.barh(j + off, val * scale, height=0.243, left=start, color=c)
            table.text(
                pos,
                j,
                str(Decimal(str(val)).quantize(Decimal("0.1"), rounding=ROUND_HALF_UP)),
                ha="right",
                va="center",
                fontsize=9.35,
                color=c,
                weight="bold",
            )
        table.text(
            97.7,
            j,
            f"{row.cases_top_3} / {total}",
            ha="right",
            va="center",
            fontsize=9.3,
            color=lab,
            weight="bold",
        )
    for x, name, c, align in (
        (1, "Zone", QUIET, "left"),
        (6, "km from inlet", QUIET, "left"),
        (24, "0", QUIET, "center"),
        (41.5, "50", QUIET, "center"),
        (59, "100", QUIET, "center"),
        (77, "Reach", TEAL, "right"),
        (87, "Paths", COPPER, "right"),
        (98, "Top 3", QUIET, "right"),
    ):
        table.text(x, -0.84, name, color=c, fontsize=8.4, weight="bold", ha=align)
    text(0.383, 0.14, "Reach", 9.4, TEAL, True)
    text(0.426, 0.14, "uses averaged flow.", 9.4, QUIET)
    text(0.537, 0.14, "Paths", 9.4, COPPER, True)
    text(0.576, 0.14, "follows each parcel across 2D mesh cells.", 9.4, QUIET)
    text(
        0.383,
        0.115,
        f"The {total} flow and routing tests share inputs. They carry no probability weights.",
        9.3,
        QUIET,
    )
    k = int(count.loc[count.cases_top_3.idxmax()].zone)
    text(
        0.038,
        0.065,
        f"Zone {k:02d} made the top three in {count.cases_top_3.max()} of {total} tests.",
        11.3,
        TEAL,
        True,
    )
    text(
        0.404,
        0.065,
        f"Its rank fell to {int(ranks.distributed.loc[k])} with distributed sources and {int(ranks.mineral.loc[k])} with mineral fines included.",
        10.5,
        INK,
    )
    text(
        0.038,
        0.029,
        "Water Survey of Canada 08KE004   /   GeoBC LiDAR   /   BC ARIS 40787      ·      Uncalibrated gravel storage experiment. No verified modern bedrock slots or grade estimate.",
        9,
        QUIET,
    )
    fig.savefig(folder / "Zones.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    draw(OUT)
