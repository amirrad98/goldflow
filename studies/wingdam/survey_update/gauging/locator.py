"""Draw a locator from the distributed tables, with optional Matplotlib."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from pyproj import Transformer
from shapely.geometry import LineString
from shapely.ops import substring

HERE = Path(__file__).resolve().parent


def main():
    n = pd.read_csv(HERE.parents[1] / "derived/network.csv")
    line = LineString([*zip(n.x0, n.y0, strict=True), (n.x1.iloc[-1], n.y1.iloc[-1])])
    atlas = pd.read_csv(HERE / "atlas.csv")
    positions = pd.read_csv(HERE / "positions.csv")
    field = pd.read_csv(HERE / "field.csv").groupby("site").first()
    tr = Transformer.from_crs(26910, 3157, always_xy=True)
    atlas["x"], atlas["y"] = tr.transform(atlas.east_26910_m, atlas.north_26910_m)
    ink, river, amber, blue = "#183846", "#90bcc5", "#c97715", "#126777"
    plt.rcParams.update({"text.color": ink, "font.size": 10, "figure.facecolor": "#fafbf8"})
    fig, ax = plt.subplots(figsize=(8, 7))
    ax.set(xlim=(567920, 570730), ylim=(5876530, 5879220), aspect="equal")
    ax.set_axis_off()
    fig.subplots_adjust(left=0, right=1, bottom=0.09, top=0.97)
    for _, cells in atlas[atlas.stream == "Lightning Creek"].groupby("id"):
        ax.plot(cells.x, cells.y, lw=3, color=river)
    ax.plot(*line.xy, color=blue, lw=3)
    for k in (8, 18):
        segment = substring(line, (k - 1) / 20, k / 20, normalized=True)
        ax.plot(*segment.xy, color=amber, lw=7, solid_capstyle="round")
        mid = segment.interpolate(0.5, normalized=True)
        ax.annotate(
            f"Zone {k:02}",
            mid.coords[0],
            (19, -12),
            textcoords="offset points",
            color="#934a00",
            weight="bold",
        )
    for row in atlas[
        atlas.stream.isin(["Everton Creek", "Ramos Creek", "Wingdam Creek"])
    ].itertuples():
        ax.scatter(row.x, row.y, s=22, marker="s", color=ink, zorder=4)
        ax.annotate(
            row.stream.split()[0] + " mouth",
            (row.x, row.y),
            (11, -20) if row.stream == "Ramos Creek" else (10, -3),
            textcoords="offset points",
            fontsize=8,
        )
    for site, anchor in [(2, (568100, 5878620)), (3, (568130, 5877940))]:
        obs = field.loc[site]
        loc = positions[positions.site == site]
        x, y = loc.map_east_3157_m, loc.map_north_3157_m
        ax.scatter(x, y, s=48, facecolors="white", edgecolors=ink, linewidth=1.25, zorder=5)
        ax.scatter(x.iloc[0], y.iloc[0], s=26, color=ink, zorder=6)
        ax.annotate(
            f"Site {site}     {obs.q_m3_s:.2f} m³/s  ·  {obs.temperature_c:.1f} °C",
            (x.iloc[0], y.iloc[0]),
            anchor,
            weight="bold",
            ha="left",
            va="bottom",
            arrowprops={"arrowstyle": "-", "color": ink, "shrinkB": 8, "lw": 0.8},
        )
    for name, point, offset in [
        ("Inlet", line.coords[0], (8, -11)),
        ("Outlet", line.coords[-1], (14, -4)),
    ]:
        ax.annotate(name, point, offset, textcoords="offset points", weight="bold", color=blue)
    ax.text(568020, 5879110, "Lightning Creek", weight="bold", fontsize=17)
    ax.text(568020, 5878980, "16 June 1987   /   Wingdam, BC", fontsize=11)
    ax.text(569540, 5877530, "Modeled reach", weight="bold", color=blue)
    ax.text(569540, 5877420, "Freshwater Atlas", weight="bold", color="#507a85")
    ax.text(569540, 5877310, "○  Alternate map fits", fontsize=9)
    ax.text(569540, 5877200, "●  Primary map fit", fontsize=9)
    ax.plot([569550, 570050], [5876770] * 2, color=ink, lw=2)
    ax.text(569800, 5876820, "500 m", ha="center", fontsize=9)
    ax.annotate(
        "N",
        (570370, 5876970),
        (570370, 5876680),
        ha="center",
        weight="bold",
        arrowprops={"arrowstyle": "-|>", "color": ink},
    )
    fig.text(
        0.5,
        0.058,
        "Approximate site positions from a sketch. The three fits show the same visit.",
        ha="center",
        fontsize=9,
    )
    fig.text(
        0.5,
        0.028,
        "Environment Canada, Godin (1988)  ·  BC Freshwater Atlas  ·  EPSG 3157",
        ha="center",
        fontsize=8,
        color="#526e72",
    )
    fig.savefig(HERE / "locator.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    main()
