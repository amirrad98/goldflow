"""Readable static figures from the public records and the verified simulations."""

import argparse

import matplotlib as mpl

mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib.ticker import FuncFormatter
from paired import HERE, OUT, STUDY, ZONES
from relief import profiles, shape_weight
from results import SUMMARY

BOOK = None
PAPER = "#fbfaf5"
INK = "#133b39"
TEXT = "#405e5b"
MUTED = "#657c75"
TEAL = "#066f65"
RUST = "#ad5029"
BLUE = "#286784"
PALE = "#e4eee8"
GOLD = "#ce8826"
LINE = "#d0dcd3"
COL = {8: TEAL, 18: RUST}
NAMES = {
    "combined": "1939  ·  LiDAR",
    "relief": "1939  ·  Profile test",
    "aligned1938": "1938  ·  LiDAR",
    "aligned1940": "1940  ·  LiDAR",
}
mpl.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 11,
        "text.color": INK,
        "axes.labelcolor": TEXT,
        "axes.edgecolor": LINE,
        "xtick.color": TEXT,
        "ytick.color": TEXT,
        "axes.facecolor": PAPER,
        "figure.facecolor": PAPER,
        "xtick.major.size": 0,
        "ytick.major.size": 0,
        "axes.labelpad": 7,
    }
)


def write(
    fig, x, y, s, size=11, color=TEXT, weight="normal", font="DejaVu Sans", align="left", **kwargs
):
    return fig.text(
        x,
        y,
        s,
        fontsize=size,
        weight=weight,
        color=color,
        fontfamily=font,
        ha=align,
        va="center",
        **kwargs,
    )


def chart(title, sub, tag):
    fig = plt.figure(figsize=(14.4, 9.5))
    write(
        fig,
        0.045,
        0.952,
        "GOLDFLOW    /    LIGHTNING CREEK     •     WINGDAM, BC",
        10,
        TEAL,
        "bold",
    )
    write(fig, 0.955, 0.952, tag.upper(), 10, TEAL, "bold", align="right")
    write(fig, 0.043, 0.889, title, 26.2, INK, "normal", "DejaVu Serif")
    write(fig, 0.045, 0.835, sub, 12)
    return fig


def footer(fig, lines):
    fig.add_artist(
        Line2D([0.045, 0.955], [0.09, 0.09], transform=fig.transFigure, color=LINE, lw=1.1)
    )
    for i, s in enumerate(lines):
        write(fig, 0.045, 0.062 - i * 0.027, s, 10.25)


def panel(fig, box):
    fig.add_artist(
        FancyBboxPatch(
            box[:2],
            *box[2:],
            boxstyle="round,pad=0.008,rounding_size=.009",
            transform=fig.transFigure,
            facecolor=PALE,
            edgecolor="none",
            zorder=-2,
        )
    )


def axes(fig, box, axis="y"):
    a = fig.add_axes(box)
    a.spines[["left", "top", "right"]].set_visible(False)
    a.set_axisbelow(True)
    if axis:
        a.grid(axis=axis, color=LINE, lw=0.75)
    a.tick_params(labelsize=10, pad=6)
    return a


def save(fig, name, preview=False):
    dest = (STUDY / "tmp/fielddata" if preview else OUT) / (name + ".png")
    fig.savefig(dest, dpi=158, facecolor=fig.get_facecolor())
    if BOOK is not None:
        BOOK.savefig(fig, dpi=190, facecolor=fig.get_facecolor())
    plt.close(fig)
    print(dest.name, dest.stat().st_size)


def crossing():
    son = pd.read_csv(HERE / "water/seismic_crossing.csv")
    c = son[son.feature == "route crossing"].iloc[0]
    drift = pd.read_csv(HERE / "water/drift1959.csv")
    son = son.assign(distance=son.sl15_5_m_nne - c.sl15_5_m_nne)
    edges = son[son.feature.str.startswith("mapped edge")].distance.to_numpy()
    fig = chart(
        "The rock horizon is well below the mapped creek",
        "Seismic profiles constrain the depth to buried rock. Neither survey measured water depth or open slots on the modern bed.",
        "01 B     /     Survey evidence",
    )
    write(fig, 0.045, 0.77, "Zone 18   /   2015 seismic line SL15-5", 15, INK, "bold")
    a = axes(fig, [0.087, 0.515, 0.414, 0.189])
    x = son.distance.to_numpy()
    top = c.drawn_surface_m - son.drawn_surface_m
    first = c.drawn_surface_m - son.first_refractor_m
    rock = c.drawn_surface_m - son.interpreted_rock_m
    a.axvspan(*edges, facecolor="#d9eaef", alpha=0.8)
    a.fill_between(x, top, rock, facecolor="#ecdfc9")
    a.fill_between(x, rock, 45, facecolor="#899d91")
    a.plot(x, rock, color="#3a544b", lw=1.8)
    a.plot(x, first, color="#9b7544", lw=1, ls="--")
    a.plot(x, top, color=INK, lw=2)
    phones = son.feature.str.startswith("geophone")
    a.scatter(x[phones], top[phones], s=23, c=INK, zorder=5)
    a.annotate(
        "",
        xy=(0, c.surface_to_rock_m),
        xytext=(0, 0),
        arrowprops={"arrowstyle": "<->", "lw": 1.6, "color": INK},
    )
    a.text(-0.7, 16, f"{c.surface_to_rock_m:.1f} m", color=INK, weight=700, ha="right", fontsize=14)
    a.text(-0.7, 22, "at route crossing", ha="right", fontsize=10, color=TEXT)
    a.text(-17, 34.5, "Interpreted rock", fontsize=10, color=INK)
    a.annotate(
        "Mapped creek edges",
        xy=(edges.mean(), -3),
        xytext=(edges.mean(), -5.75),
        va="center",
        ha="center",
        fontsize=10,
        color=BLUE,
        weight=700,
    )
    a.plot(edges, [-2.6, -2.6], lw=2.5, c=BLUE, marker="|", ms=8)
    a.set_ylim(42, -9)
    a.set_xlim(x.min(), x.max())
    a.set_yticks([0, 10, 20, 30, 40])
    a.set_ylabel("Below local reference (m)")
    a.set_xlabel("Metres along the seismic line, SSW to NNE")
    write(
        fig, 0.045, 0.407, "Zero is the drawn surface at station 2,586 m. Dots mark geophones.", 10
    )
    write(
        fig,
        0.045,
        0.378,
        "The first refractor (dashed) has no unique geological interpretation.",
        10,
    )
    panel(fig, (0.563, 0.405, 0.38, 0.355))
    write(fig, 0.578, 0.721, "Near Zone 08   /   1959 seismic", 14, INK, "bold")
    for i, k in enumerate(["V3", "V2"]):
        group = drift[drift.spread == k]
        y = 0.655 - i * 0.077
        write(fig, 0.578, y, k, 11, TEAL, "bold")
        write(fig, 0.619, y, f"≥ {group.minimum_drift_m.iloc[0]:.1f} m", 15, INK, "bold")
        write(fig, 0.749, y, "minimum drift estimate", 10.8, TEXT)
    write(fig, 0.578, 0.515, "The traverses were on nearby terraces. Both picks", 11)
    write(fig, 0.578, 0.486, "rely on uncertain arrivals. A shaft check misses by", 11)
    write(fig, 0.578, 0.457, "32 m, so neither depth is assigned to the creek.", 11)
    write(fig, 0.045, 0.32, "How the old sections enter the sensitivity test", 14, INK, "bold")
    sec, picks = profiles()
    u = np.linspace(-1, 1, 401)
    for k in ["G", "I"]:
        w = sec.loc[k, "across_stream_span_m"]
        y = 0.3 * shape_weight(np.abs(u), *picks[k])
        if k == "G":
            b = axes(fig, [0.087, 0.153, 0.414, 0.118])
        b.plot(
            u * w / 2,
            y,
            c=TEAL if k == "G" else RUST,
            lw=2.3,
            ls="-" if k == "G" else "--",
            label=f"{k}  ·  {w:.1f} m",
        )
    b.set_ylim(0.34, -0.02)
    b.set_yticks([0, 0.1, 0.2, 0.3])
    b.set_ylabel("Test cut (m)")
    b.set_xticks(np.arange(-6, 7, 2), [f"{v} m" if v else "Axis" for v in range(-6, 7, 2)])
    b.legend(
        loc="upper center", frameon=False, ncol=2, fontsize=10, handlelength=1.65, borderpad=0.18
    )
    write(fig, 0.565, 0.304, "A shape test, with no surveyed stage", 13, INK, "bold")
    write(fig, 0.565, 0.258, "1938 section G lies about 75 m above Zone 08.", 11)
    write(fig, 0.565, 0.224, "Section I crosses Zone 18. The test mirrors each", 11)
    write(fig, 0.565, 0.190, "shape and scales its maximum to the 0.30 m riffle", 11)
    write(fig, 0.565, 0.156, "estimate on an upstream 1995 fisheries card.", 11)
    footer(
        fig,
        [
            "Positions are approximate. The seismic and section diagrams use different local references. Their absolute elevations are never combined.",
            "Sources   ·   BC ARIS 36142, pp. 60 and 65   /   ARIS 00292, pp. 8 and 19   /   PF014812, pp. 88 and 95   /   CA964, p. 19",
        ],
    )
    save(fig, "Crossing")


def replay_curves(case, method):
    with np.load(OUT / "runs" / case / method / "residents.npz") as f:
        t = pd.DataFrame(dict(f))
    days = np.arange(2, 106)
    counts = {}
    for z in ZONES:
        sample = t[t.zone == z]
        first = np.bincount(sample.first_restart_day, minlength=106)
        counts[z] = (len(sample) - np.cumsum(first[2:])) / 16
        assert counts[z][-1] == sample.held_d105.sum() / 16
    return days, counts


def comparison(preview):
    days, counts = replay_curves("combined", "linear")
    fig = chart(
        "More grains stayed in Zone 08. A larger share stayed in 18.",
        "1939 gauge sequence plus two repeats   /   2D paths with continuous shear   /   Mean of 16 releases of 5,000 parcels each",
        "02 B     /     Persistence",
    )
    for i, (label, ymin, ymax, units) in enumerate(
        [
            ("How many stayed?", 30, 78, "parcels"),
            ("What share of the starting group?", 55, 105, "%"),
        ]
    ):
        x = 0.045 + i * 0.472
        write(fig, x, 0.766, label, 15, INK, "bold")
        a = axes(fig, [x + 0.032, 0.514, 0.384, 0.199])
        a.set_xlim(2, 111)
        a.set_ylim(ymin, ymax)
        a.axvspan(35.5, 70.5, color=PALE, zorder=-3)
        if i == 0:
            a.set_yticks(np.arange(30, 78, 10))
        else:
            a.set_yticks(np.arange(60, 101, 10))
            a.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f"{x:.0f}%"))
        for j in (20, 55, 90):
            a.axvline(j, color="#b3c6bd", ls=":", lw=1.35)
        for z in ZONES:
            vals = counts[z] * (100 / counts[z][0] if i else 1)
            a.step(days, vals, where="post", c=COL[z], lw=2.6)
            select = np.isin(days, [2, 35, 70, 105])
            a.scatter(
                days[select],
                vals[select],
                s=32,
                c=COL[z],
                edgecolors=PAPER,
                lw=0.9,
                zorder=5,
                clip_on=False,
            )
            a.text(
                107,
                vals[-1],
                f"{vals[-1] + 1e-9:.1f}" + ("%" if i else ""),
                ha="left",
                va="center",
                fontsize=12.8,
                weight=700,
                c=COL[z],
            )
        a.set_xticks([2, 20, 35, 55, 70, 90, 105], ["Day 2", "20", "35", "55", "70", "90", "105"])
    write(fig, 0.045, 0.44, "●   Zone 08", 11.5, TEAL, "bold")
    write(fig, 0.169, 0.44, "●   Zone 18", 11.5, RUST, "bold")
    write(
        fig,
        0.293,
        0.44,
        "Dotted lines mark the 49.3 m³/s peak. The shaded interval is the first replay.",
        11,
    )
    write(fig, 0.045, 0.379, "What changes the number still held on day 105?", 14.2, INK, "bold")
    options = [
        ("combined", "Survey update"),
        ("original", "Earlier model"),
        ("omit_59503", "Omit site 59503"),
        ("fines", "Fines block gaps"),
        ("mobile", "Fines affect scour too"),
        ("closed", "No open gaps"),
    ]
    for j, z in enumerate(ZONES):
        left = 0.208 + 0.231 * j
        write(fig, left, 0.331, f"ZONE {z:02d}     /    Mean count", 10.4, COL[z], "bold")
        a = axes(fig, [left, 0.129, 0.186, 0.182], None)
        a.set_axis_off()
        a.set_xlim(0, 76)
        a.set_ylim(-0.55, 5.55)
        for k, (name, label) in enumerate(options):
            df = pd.read_csv(OUT / "runs" / name / "linear/zones_by_seed.csv")
            n = df.loc[df.zone == z, "same_d105_n"].mean()
            a.barh(5 - k, 65, color="#e8ece4", height=0.52)
            a.barh(5 - k, n, color=COL[z], height=0.52, alpha=1 if k == 0 else 0.68)
            a.text(
                67.5,
                5 - k,
                f"{n + 1e-9:.1f}",
                va="center",
                color=COL[z],
                fontsize=11,
                weight="bold",
            )
            if not j:
                a.text(
                    -5,
                    5 - k,
                    label,
                    va="center",
                    ha="right",
                    fontsize=10.8,
                    color=INK,
                    weight="bold" if k == 0 else "normal",
                )
    panel(fig, (0.67, 0.133, 0.276, 0.238))
    write(fig, 0.682, 0.334, "What the count means", 12.5, INK, "bold")
    for k, line in enumerate(
        [
            "A parcel must move, stop by day 2",
            "and never restart. Later arrivals do",
            "not count. The percentage uses the",
            "original group stopped in that zone.",
            "No actual gold grade can be inferred.",
        ]
    ):
        write(fig, 0.682, 0.291 - 0.032 * k, line, 10.8)
    footer(
        fig,
        [
            "Without pore entry the continuous-shear run has no qualifying day-2 stops in either target. Zero is a count. The fraction is undefined.",
            "Data    ·    Water Survey of Canada 08KE004    /    GeoBC 2024    /    CA964 Site 5    /    BC ARIS 40787    /    No measured rock slots",
        ],
    )
    save(fig, "Comparison", preview)


def events():
    fig = chart(
        "Three recorded flow windows, each repeated twice",
        "Each column starts with a new release. The highest available daily mean of each year falls on day 20. Only the first block is historical.",
        "03 A     /     Flow sensitivity",
    )
    scenarios = ["aligned1938", "combined", "aligned1940"]
    largest = max(v.max() for case in scenarios for v in replay_curves(case, "linear")[1].values())
    limit = int(np.ceil((largest + 0.001) / 20) * 20)
    stats = pd.read_csv(SUMMARY / "comparisons.csv")
    scores = pd.read_csv(SUMMARY / "zones.csv")
    for j, case in enumerate(scenarios):
        x = 0.048 + j * 0.311
        daily = pd.read_csv(OUT / "runs" / case / "linear/daily.csv", keep_default_na=False)
        flow = daily.head(35)
        dates = pd.to_datetime(flow.forcing_date)
        write(fig, x, 0.757, dates.iloc[0].strftime("%Y"), 17, INK, "bold")
        write(
            fig,
            x + 0.065,
            0.755,
            dates.iloc[0].strftime("%d %b") + " – " + dates.iloc[-1].strftime("%d %b"),
            11,
            MUTED,
            "bold",
        )
        h = axes(fig, [x + 0.025, 0.579, 0.24, 0.126])
        h.set_xlim(1, 35)
        h.set_ylim(0, 58)
        h.fill_between(flow.day, 0, flow.q_m3_s, color="#c3dee1")
        h.plot(flow.day, flow.q_m3_s, color=BLUE, lw=1.65)
        h.scatter(20, flow.q_m3_s.iloc[19], s=30, color=BLUE)
        h.text(
            22,
            flow.q_m3_s.iloc[19] + 2,
            f"{flow.q_m3_s.iloc[19]:.1f} m³/s",
            color=BLUE,
            weight=700,
            fontsize=10,
        )
        h.set_yticks([0, 25, 50])
        h.set_xticks([1, 20, 35], ["Day 1", "20", "35"])
        approx = flow.flag != ""
        h.scatter(
            flow.day[approx], flow.q_m3_s[approx], s=21, edgecolor=BLUE, facecolor=PAPER, zorder=5
        )
        if j == 0:
            write(
                fig,
                0.045,
                0.50,
                "Mean number of day-2 residents that never restarted",
                14,
                INK,
                "bold",
            )
        if j == 2:
            write(fig, 0.734, 0.5, "Zone 08", 12, TEAL, "bold")
            write(fig, 0.84, 0.5, "Zone 18", 12, RUST, "bold")
        days, values = replay_curves(case, "linear")
        r = axes(fig, [x + 0.025, 0.312, 0.24, 0.14])
        r.axvspan(35.5, 70.5, color=PALE)
        r.set_xlim(2, 105)
        r.set_xticks([2, 35, 70, 105], ["Day 2", "35", "70", "105"])
        r.set_ylim(0, limit)
        r.set_yticks([0, limit // 2, limit])
        for z in ZONES:
            r.step(days, values[z], color=COL[z], lw=2.3, where="post")
        data = stats[
            (stats.case == case)
            & (stats.method == "linear")
            & (stats.cohort_day == 2)
            & (stats.endpoint_day == 105)
        ].iloc[0]
        for i, z in enumerate(ZONES):
            held = values[z][-1]
            np.testing.assert_allclose(held, data[f"zone{z:02d}_held"])
            start = values[z][0]
            score = scores.query("case==@case and method=='linear' and zone==@z").iloc[0]
            y = 0.228 - i * 0.048
            write(fig, x, y, f"{z:02d}", 12, COL[z], "bold")
            write(fig, x + 0.036, y, f"{held + 1e-9:.1f} / {start + 1e-9:.1f}", 11.5, INK, "bold")
            write(
                fig,
                x + 0.156,
                y,
                f"{100 * held / start:.1f}%" if start else "—",
                11.5,
                COL[z],
                "bold",
            )
            write(fig, x + 0.222, y, (f"#{score['rank']:.0f}" if held else "—"), 11, MUTED)
    write(
        fig,
        0.045,
        0.126,
        "Each line gives the mean held on day 105 / day 2, pooled fraction retained and final rank by count among 20 zones.",
        10.6,
    )
    footer(
        fig,
        [
            "Initial discharge affects which grains arrive before the first peak. Hollow circles mark estimated flow. Grey-green bands indicate the first repeat.",
            "Water Survey of Canada 08KE004    /    Partial years only    /    2024 surface    /    2D continuous shear    /    16 runs per year",
        ],
    )
    save(fig, "Events")


def map_summary(mode="1939"):
    """Plot daily residence together with the connected peak footprint and field evidence."""
    from matplotlib.collections import PolyCollection
    from stability import member_table
    from viewer import PARTS, hillshade, terrain_rect

    histories = mode == "histories"
    if mode == "1939":
        stops = member_table("combined", "linear")
        title = "What if the 1939 flow sequence repeats three times?"
        subtitle = "A separate release at the start of the 1939 window   /   The same 35 days repeated twice   /   No further supply"
        tag = "02 A     /     Repeated flow"
    else:
        stops = pd.read_csv(OUT / "sequence/identity.csv.gz")
        if histories:
            title = "Which grains stayed through five different tests?"
            subtitle = "The same grains start in 1938. The next two windows use 1939 then 1940, the opposite order, or two copies of any one year."
            tag = "03 B     /     Same grains"
        elif mode == "calendar":
            title = "Which grains stayed through three flood cycles?"
            subtitle = "1938 → 1939 → 1940   /   Three 35-day windows on 2024 terrain, gaps skipped   /   Modelled gold and coarse gravel"
            tag = "Survey review     •     Zones 08 and 18"
        else:
            raise ValueError(mode)
        stops["held_d105"] = stops.chronological
    with np.load(OUT / "flow/cells.npz") as f:
        k = np.argmax(f["q"])
        np.testing.assert_allclose(f["q"][k], 49.3)
        wet = f["active"][k]
        xy = (f["xy"] + f["origin"])[f["cells"][wet]]
    fig = chart(title, subtitle, tag)
    for j, z in enumerate(ZONES):
        x = 0.045 + j * 0.47
        residents = stops[stops.zone == z]
        kept = residents[residents.in_all_five if histories else residents.held_d105]
        n, b = len(kept), len(residents)
        bounds = terrain_rect(z)
        line = PARTS[z]
        left, bottom, right, top = bounds
        w, h = right - left, top - bottom
        panel_width = 0.44
        panel_height = panel_width * 14.4 / 9.5 * h / w
        write(fig, x, 0.771, f"Zone {z:02}", 17, COL[z], "bold")
        write(
            fig,
            x + 0.44,
            0.768,
            f"{(z - 1) * line.length:,.0f} – {z * line.length:,.0f} m downstream",
            10.7,
            TEXT,
            align="right",
        )
        ax = fig.add_axes([x, 0.733 - panel_height, panel_width, panel_height])
        ax.imshow(hillshade(bounds), extent=[0, w, 0, h], origin="upper", interpolation="bilinear")
        cells = xy - [left, bottom]
        mask = (
            (cells[:, :, 0].max(1) > 0)
            & (cells[:, :, 0].min(1) < w)
            & (cells[:, :, 1].max(1) > 0)
            & (cells[:, :, 1].min(1) < h)
        )
        ax.add_collection(
            PolyCollection(cells[mask], facecolors="#326883", edgecolors="face", lw=0.2)
        )
        path = np.array(line.coords) - [left, bottom]
        ax.plot(*path.T, color="#b3dbe0", lw=0.75, ls="--", alpha=0.8)
        for p in [0, -1]:
            end = path[p]
            vec = end - path[1 if p == 0 else -2]
            normal = vec[::-1] * [1, -1] / np.linalg.norm(vec)
            cut = end[None, :] + np.array([[-20], [20]]) * normal
            ax.plot(*cut.T, color=PAPER, lw=1.8)
            ax.plot(*cut.T, color=INK, lw=0.98, ls=(0, (2, 1.8)))
        ax.scatter(
            kept.x_m - left,
            kept.y_m - bottom,
            s=6.5,
            c="#ffca4b",
            edgecolors="#73420d",
            alpha=0.89,
            lw=0.28,
            zorder=4,
        )
        if histories:
            partial = residents[residents.chronological & ~residents.in_all_five]
            ax.scatter(
                partial.x_m - left,
                partial.y_m - bottom,
                s=9,
                c="#eea1ce",
                edgecolors="#632946",
                lw=0.4,
                zorder=4.5,
            )
        if z == 8:
            r = pd.read_csv(HERE / "gravel/observations.csv").query("sample_id==59503").iloc[0]
            p = np.array([r.x - left, r.y - bottom])
            location = (12, 37)
            text = "Bar sample 59503"
        else:
            d = pd.read_csv(HERE / "water/seismic_crossing.csv")
            q = d[["east_m", "north_m"]].to_numpy() - [left, bottom]
            ax.plot(*q.T, c=PAPER, lw=3.6, zorder=5)
            ax.plot(*q.T, c=INK, lw=1.4, zorder=5)
            p = q[d.feature == "route crossing"][0]
            location = (12, 120)
            text = "Seismic line SL15-5"
        ax.scatter(*p, marker="D", s=43, facecolor=INK, edgecolor=PAPER, lw=1.2, zorder=6)
        ax.annotate(
            text,
            xy=p,
            xytext=location,
            arrowprops={"arrowstyle": "-", "shrinkB": 4, "color": INK, "lw": 1.2},
            bbox={
                "boxstyle": "round,pad=.38",
                "facecolor": PAPER,
                "edgecolor": "none",
                "alpha": 0.96,
            },
            fontsize=10.3,
            weight=700,
            color=INK,
            zorder=8,
        )
        for xx, yy, sign in [(w - 16, h - 19, 1)]:
            ax.annotate(
                "",
                xy=(xx, yy),
                xytext=(xx, yy - 13 * sign),
                arrowprops={"arrowstyle": "-|>", "lw": 1.4, "color": INK},
            )
            ax.text(xx, yy + 1.4, "N", color=INK, ha="center", va="bottom", fontsize=10, weight=700)
        ax.plot([w - 62, w - 12], [12, 12], c=INK, lw=2, marker="|", ms=7)
        ax.text(w - 37, 17, "50 m", color=INK, ha="center", fontsize=9.7, weight=700)
        ax.axis("off")
        ax.set_xlim(0, w)
        ax.set_ylim(0, h)
        write(fig, x, 0.291, f"{n / 16 + 1e-9:.2f}", 24.2, COL[z], "bold")
        write(fig, x + 0.094, 0.29, f"of {b / 16 + 1e-9:.2f} held", 12.8, INK, "bold")
        write(fig, x + 0.44, 0.291, f"{n / b:.1%}", 22.5, COL[z], "bold", align="right")
        write(
            fig,
            x,
            0.24,
            f"{n:,} of {b:,} in all five tests"
            if histories
            else f"{n:,} of {b:,} across all 16 runs",
            10.8,
        )
        write(
            fig,
            x + 0.44,
            0.24,
            f"{residents.chronological.sum():,} in calendar order"
            if histories
            else "No restart after day 2",
            10.8,
            TEXT,
            align="right",
        )
    if histories:
        write(fig, 0.045, 0.18, "●   Held in all five", 11.1, "#996110", "bold")
        write(
            fig,
            0.235,
            0.18,
            "●   Held in calendar order, lost in at least one other test",
            11.1,
            "#863b68",
            "bold",
        )
        write(fig, 0.755, 0.18, "■   1939 peak water", 11.1, BLUE, "bold")
        a, b = (stops.loc[stops.zone == z, ["both_orders", "chronological"]].sum() for z in ZONES)
        write(
            fig,
            0.045,
            0.132,
            f"Switching the last two years kept {a.both_orders:,} of the same {a.chronological:,} parcels in Zone 08 and {b.both_orders:,} of {b.chronological:,} in Zone 18.",
            11.7,
            INK,
            "bold",
        )
        footer(
            fig,
            [
                "Numbers above are means per 5,000 parcels and pooled counts across 16 releases. Each 35-day window uses daily gauge means. Idle gaps are omitted.",
                "The model holds all state fixed in the gaps. Comparisons use identical release IDs and 2D continuous shear. Survey markers match the opening map.",
            ],
        )
        save(fig, "Histories")
        return
    write(fig, 0.045, 0.18, "●   Held positions", 11.4, "#996110", "bold")
    write(fig, 0.23, 0.18, "■   1939 peak water", 11.4, BLUE, "bold")
    write(fig, 0.405, 0.18, "◆   Field record", 11.4, INK, "bold")
    write(fig, 0.55, 0.18, "Dots can overlap. Crossbars mark the zone limits.", 11.1)
    write(
        fig,
        0.045,
        0.133,
        "Zone 08 held more grains across all six bed tests. Zone 18 kept a higher fraction here. Finer sediment can narrow that gap."
        if mode == "calendar"
        else "Zone 08 started with more stopped grains. Zone 18 kept a larger fraction. The simulations assume access to pores in the gravel.",
        11.6,
        INK,
        "bold",
    )
    footer(
        fig,
        [
            "Means per 5,000 parcels released upstream. Only grains that moved and stopped by day 2 qualify. No open bedrock slots were assigned.",
            "GeoBC   /   WSC 08KE004   /   ARIS 40787 and 36142   /   EPSG:3157   /   Simulated locations only. No inference of gold grade.",
        ],
    )
    save(fig, "Calendar" if mode == "calendar" else "Zones")


def grains():
    """Show the difference between potential access and simulated retention."""
    t = pd.read_csv(OUT / "observations/contact.csv")
    home = OUT / "runs/combined/linear"
    sizes = pd.read_csv(home / "sizes_by_zone.csv")
    first = pd.read_csv(OUT / "runs/original/linear/sizes_by_zone.csv")
    fig = chart(
        "Most grains that stayed were 0.5 or 1 mm across",
        "Equal numbers released in five size classes. A grain must reach the zone, stop by day 2 and stay put through day 105.",
        "05     /     Gravel contact",
    )
    for j, z in enumerate(ZONES):
        left = 0.045 + 0.47 * j
        use = sizes[sizes.zone == z]
        final = use.groupby("diameter_mm")[["eligible", "held"]].sum()
        old = first[first.zone == z].groupby("diameter_mm").held.sum()
        pct = final.loc[[0.5, 1.0], "held"].sum() / final.held.sum()
        write(fig, left, 0.769, f"Zone {z:02}", 15, COL[z], "bold")
        write(fig, left + 0.11, 0.769, f"{pct:.1%} in the 0.5 and 1 mm classes", 11, INK, "bold")
        a = axes(fig, [left + 0.038, 0.566, 0.366, 0.147])
        a.set_xlim(-0.52, 4.52)
        a.set_ylim(0, 550)
        if j == 0:
            a.set_ylabel("Parcels")
        a.set_yticks([0, 250, 500])
        a.set_xticks(range(5), [f"{v:g} mm" for v in final.index])
        for k, (_, r) in enumerate(final.iterrows()):
            a.bar(k, r.eligible, color=COL[z], width=0.58, alpha=0.18)
            a.bar(k, r.held, color=COL[z], width=0.58)
            if r.eligible:
                a.text(
                    k,
                    max(104, r.eligible + 14),
                    str(r.eligible),
                    fontsize=10.1,
                    color=INK,
                    ha="center",
                )
                a.text(
                    k,
                    max(51, r.held / 2),
                    str(r.held),
                    va="center",
                    ha="center",
                    fontsize=10.3,
                    weight=700,
                    color=PAPER if r.held > 90 else COL[z],
                    bbox={
                        "facecolor": COL[z] if r.held > 90 else PAPER,
                        "boxstyle": "round,pad=0.14",
                        "edgecolor": "none",
                    },
                )
            else:
                a.text(k, 23, "0", color=INK, ha="center", fontsize=10.7)
        a.scatter(np.arange(5) + 0.34, old, s=26, c=GOLD, marker="D", zorder=6, clip_on=False)
    write(fig, 0.045, 0.482, "Totals over 16 runs", 11.8, INK, "bold")
    write(fig, 0.225, 0.482, "Pale bar   /   At rest by day 2", 10.9)
    write(fig, 0.477, 0.482, "Solid bar   /   Never restarted", 10.9)
    write(fig, 0.717, 0.482, "◆   Held in the earlier model", 10.9, "#956411")
    write(fig, 0.045, 0.424, "Can a grain fit between the gravel?", 14, INK, "bold")
    pos = [0.048, 0.215, 0.376, 0.525]
    for x, l in zip(
        pos, ["Gold diameter", "Host minimum", "08   /   Entry", "18   /   Entry"], strict=True
    ):
        write(fig, x, 0.37, l, 10.5, INK, "bold")
    for k, (mm, row) in enumerate(t[t.case == "combined"].groupby("diameter_mm")):
        y = 0.318 - 0.042 * k
        if k % 2 == 0:
            panel(fig, (0.052, y - 0.009, 0.589, 0.018))
        write(fig, pos[0], y, f"{mm:g} mm", 11.1, INK, "bold")
        write(fig, pos[1], y, f"{row.min_host_mm.mean():.2f} mm", 11.1)
        for j, z in enumerate(ZONES):
            write(
                fig,
                pos[2 + j],
                y,
                f"{row.loc[row.zone == z, 'one_contact_pct'].item():.2f}%",
                11.3,
                COL[z],
                "bold",
            )
    write(fig, 0.685, 0.38, "One landing", 12.4, INK, "bold")
    for i, v in enumerate(
        [
            "Entry is the chance of passing an ideal",
            "opening on one bed contact. The table",
            "averages over channel length and the",
            "modelled range of host sizes. Actual",
            "arrivals vary by size. No 3 mm parcel",
            "qualified in either zone on day 2.",
        ]
    ):
        write(fig, 0.685, 0.336 - 0.0345 * i, v, 10.8)
    footer(
        fig,
        [
            "Simulated 1939 sequence with two repeats   /   Continuous shear   /   Upstream release   /   Geometric entry into an ideal single layer",
            "Source classes   ·   BC ARIS 40787 and CA964   /   No measured pore apertures, flow-sorted supply or recoverable gold quantities",
        ],
    )
    save(fig, "Grains")


def water():
    """Compare measured image traces with synthetic low-water states at the same lines."""
    t = pd.read_csv(OUT / "observations/transects.csv")
    d = t.loc[np.isclose(t.q_m3_s, 0.51)]
    card = pd.read_csv(HERE / "gravel/cards.csv").set_index("site").loc[5]
    field = pd.read_csv(OUT / "september/field_comparison.csv")
    field = field[
        (field.location == "card") & (field.half_window_m == 45) & np.isclose(field.q_m3_s, 0.51)
    ].set_index("sampling")
    fig = chart(
        "A narrower channel fits some observations better",
        "Six visible spans in the downstream half of each zone. The photographs have no matching water level or discharge.",
        "04 A     /     Low-flow checks",
    )
    write(fig, 0.045, 0.767, "●   Aerial image", 11.5, INK, "bold")
    write(fig, 0.222, 0.767, "━   2024 terrain", 11.5, BLUE, "bold")
    write(fig, 0.401, 0.767, "┄   Profile test", 11.5, RUST, "bold")
    write(fig, 0.581, 0.767, "│   Image range under different colour limits", 10.6, TEXT)
    for i, z in enumerate(ZONES):
        x = 0.045 + i * 0.472
        part = d[d.zone == z].sort_values("section")
        lines = part[part.surface == "area"]
        test = part[part.surface == "relief"]
        np.testing.assert_array_equal(lines.section, np.arange(7, 13))
        np.testing.assert_array_equal(test.section, lines.section)
        write(fig, x, 0.703, f"Zone {z:02}", 15, COL[z], "bold")
        write(fig, x + 0.103, 0.703, "Continuous span across the axis (m)", 11)
        a = axes(fig, [x + 0.029, 0.491, 0.382, 0.18])
        a.set_xlim(-0.3, 5.3)
        a.set_ylim(-0.3, 22)
        a.set_yticks([0, 5, 10, 15, 20])
        a.set_xticks(range(6), [f"{s:,.0f}" for s in lines.station_m])
        pos = np.arange(6)
        a.plot(pos, lines.continuous_width_m, lw=2.2, c=BLUE, marker="s", ms=4)
        a.plot(pos, test.continuous_width_m, lw=2.2, c=RUST, ls="--", marker="D", ms=4)
        a.vlines(pos, lines.strict_m, lines.loose_m, lw=2.3, color=INK, alpha=0.65)
        a.scatter(pos, lines.optical_span_m, s=39, color=INK, edgecolors=PAPER, lw=1, zorder=6)
        write(fig, x + 0.219, 0.428, "Station downstream of the inlet (m)", 10.6, align="center")
        width = [
            np.median(u)
            for u in (lines.optical_span_m, lines.continuous_width_m, test.continuous_width_m)
        ]
        write(fig, x, 0.382, "Medians", 11, INK, "bold")
        for j, (v, c) in enumerate(zip(width, [INK, BLUE, RUST], strict=True)):
            write(fig, x + 0.111 + j * 0.106, 0.382, f"{v + 1e-9:.1f} m", 12.8, c, "bold")
    panel(fig, (0.052, 0.127, 0.896, 0.199))
    write(fig, 0.061, 0.291, "The 1995 field card is upstream of both zones", 13.1, INK, "bold")
    for i, s in enumerate(
        [
            "Site 5 records visually estimated wetted width and average",
            "maximum riffle depth. We averaged model widths and depth",
            "maxima within 45 m of its position, including all connected",
            "water. The profile test uses this card to set its scale.",
        ]
    ):
        write(fig, 0.061, 0.246 - i * 0.0295, s, 10.7)
    for x, label in [(0.576, "Source"), (0.786, "Width"), (0.928, "Depth")]:
        write(fig, x, 0.29, label, 11, TEXT, "bold", align="left" if x < 0.6 else "right")
    for j, (label, c, w, h) in enumerate(
        [
            ("Site 5 card", INK, card.wet_width_m, card.avg_max_riffle_cm / 100),
            (
                "2024 terrain",
                BLUE,
                field.at["area", "wet_width_mean_m"],
                field.at["area", "max_depth_mean_m"],
            ),
            (
                "Profile test",
                RUST,
                field.at["relief", "wet_width_mean_m"],
                field.at["relief", "max_depth_mean_m"],
            ),
        ]
    ):
        y = 0.244 - j * 0.046
        write(fig, 0.576, y, label, 11, c, "bold")
        write(fig, 0.786, y, f"{w:.1f} m", 11.6, c, "bold", align="right")
        write(fig, 0.928, y, f"{h:.2f} m", 11.6, c, "bold", align="right")
    footer(
        fig,
        [
            "Model flow is 0.510 m³/s, the September 1938 median. The card and photos come from other years. The comparison cannot verify bed depth.",
            "Sources   ·   WSC 08KE004   /   BC ARIS 39999, p. 171 (photo date unknown)   /   ARIS 35196, p. 27 (2014)   /   CA964, p. 19",
        ],
    )
    save(fig, "Water")


def agreement():
    """Display normalised within-zone counts on the GIS grid, without smoothing."""
    import rasterio
    from matplotlib.patches import Rectangle
    from stability import member_table
    from viewer import PARTS, hillshade, terrain_rect

    stats = pd.read_csv(SUMMARY / "overlap.csv")
    stats = stats.query("seeds=='all' and grid_m==10 and method=='linear'").set_index(
        ["case", "zone"]
    )
    cases = ["combined", "relief", "aligned1938", "aligned1940"]
    members = {k: member_table(k, "linear") for k in cases}
    with rasterio.open(STUDY / "derived/elevation.tif") as f:
        origin = f.bounds.left, f.bounds.bottom
    fig = chart(
        "Did the model put the grains in the same places?",
        "Each square contains a share of the grains held in that zone on day 105. Percentages compare locations with the first column.",
        "06     /     Spatial agreement",
    )
    for i, case in enumerate(cases):
        p = 0.108 + 0.218 * i
        write(fig, p + 0.101, 0.76, NAMES[case], 12.4, INK, "bold", align="center")
    cuts = [0, 1, 2, 4, 8, np.inf]
    palette = ["#efc96d", "#df9138", "#be5c32", "#894236", "#512540"]
    for j, z in enumerate(ZONES):
        y = 0.489 - 0.296 * j
        left, bottom, right, top = terrain_rect(z)
        x0 = (left + right) // 2 - 103
        route = np.array(PARTS[z].coords)
        img = hillshade([x0, bottom, x0 + 206, top])
        write(fig, 0.045, y + 0.164, "Zone", 11.5, COL[z], "bold")
        write(fig, 0.045, y + 0.119, f"{z:02}", 21, COL[z], "bold")
        for i, case in enumerate(cases):
            stat = stats.loc[(case, z)]
            panelx = 0.108 + 0.218 * i
            a = fig.add_axes([panelx, y, 0.201, 0.201 * 14.4 / 9.5 * (top - bottom) / 206])
            a.imshow(
                img,
                extent=[x0, x0 + 206, bottom, top],
                origin="upper",
                alpha=0.71,
                interpolation="bilinear",
            )
            a.plot(*route.T, c=BLUE, lw=3, alpha=0.67)
            land = members[case]
            xy = land.loc[land.held_d105 & (land.zone == z), ["x_m", "y_m"]].to_numpy()
            assert len(xy) == stat.count_b
            idx, n = np.unique(np.floor((xy - origin) / 10), axis=0, return_counts=True)
            if len(xy):
                for (xv, yv), share in zip(idx * 10 + origin, n / len(xy) * 100, strict=True):
                    if not x0 < xv + 5 < x0 + 206 or not bottom < yv + 5 < top:
                        raise ValueError("Enlarge distribution map to include every cell")
                    color = palette[np.searchsorted(cuts, share, side="right") - 1]
                    a.add_patch(
                        Rectangle(
                            (xv, yv),
                            10,
                            10,
                            facecolor=color,
                            edgecolor="#fff6e9",
                            lw=0.35,
                            zorder=4,
                        )
                    )
            else:
                a.text(
                    x0 + 103,
                    bottom + 84,
                    "No qualifying grains",
                    ha="center",
                    va="center",
                    fontsize=11,
                    bbox={"facecolor": PAPER, "edgecolor": "none"},
                )
            a.set_xlim(x0, x0 + 206)
            a.set_ylim(bottom, top)
            a.set_axis_off()
            if i == 3:
                a.text(x0 + 191, top - 22, "N", color=INK, ha="center", fontsize=9, weight=700)
                a.annotate(
                    "",
                    xy=(x0 + 191, top - 24),
                    xytext=(x0 + 191, top - 44),
                    arrowprops={"arrowstyle": "-|>", "lw": 1.1, "color": INK},
                )
            a.plot(
                [x0 + 144, x0 + 194], [bottom + 11, bottom + 11], c=INK, marker="|", ms=6, lw=1.6
            )
            a.text(x0 + 169, bottom + 17, "50 m", ha="center", color=INK, fontsize=9.2)
            desc = (
                "Reference"
                if not i
                else f"{stat.overlap_pct:.0f}% overlap"
                if len(xy)
                else "Undefined"
            )
            write(fig, panelx, y - 0.023, desc, 10.2, COL[z], "bold")
            write(
                fig,
                panelx + 0.2,
                y - 0.023,
                f"{int(stat.count_b):,} held",
                10.1,
                TEXT,
                align="right",
            )
    write(fig, 0.045, 0.119, "Share per 10 m square", 10.8, INK, "bold")
    for i, (s, c) in enumerate(
        zip(["Below 1%", "1 to <2%", "2 to <4%", "4 to <8%", "8% or more"], palette, strict=True)
    ):
        x = 0.24 + 0.142 * i
        fig.add_artist(
            Rectangle(
                (x, 0.109), 0.013, 0.0197, transform=fig.transFigure, facecolor=c, edgecolor="none"
            )
        )
        write(fig, x + 0.019, 0.119, s, 10.5)
    footer(
        fig,
        [
            "Overlap adds the smaller share in each square. Map positions depend on the bed, grid and starting flows. The test compares distributions of different runs.",
            "Totals over 16 releases   /   Continuous shear   /   Grid north up   /   EPSG:3157   /   Blue line marks the model route   /   No grade inference",
        ],
    )
    save(fig, "Agreement")


def beds():
    """Do coarse and mixed beds put continuously held grains in similar places?"""
    from matplotlib.patches import Rectangle
    from viewer import PARTS, hillshade, terrain_rect

    folder = OUT / "crossed"
    data = pd.read_csv(folder / "summary.csv").set_index(["surface", "contact", "zone"])
    cells = pd.read_csv(folder / "cells.csv").query("cell_m == 10")
    shifts = pd.read_csv(folder / "shifts.csv").query("cell_m == 10")
    fig = chart(
        "How much depends on the gravel and channel shape?",
        "Each test runs the 1938, 1939 and 1940 windows in order. Changing the bed also changes which grains reach each zone before day 2 ends.",
        "03 C     /     Six bed tests",
    )
    write(fig, 0.045, 0.777, "Mean held on day 105   /   Percent of day-2 stops", 13.5, INK, "bold")
    write(fig, 0.666, 0.777, "Where all six models agree", 13.5, INK, "bold")
    labels = ["Coarse gravel", "Fines block entry", "Fines also affect scour"]
    for i, (surface, label) in enumerate([("terrain", "2024 LiDAR"), ("profile", "Profile test")]):
        y = 0.702 - 0.254 * i
        write(fig, 0.045, y, label, 12.5, INK, "bold")
        for z, x in [(8, 0.417), (18, 0.595)]:
            write(fig, x, y, f"Zone {z:02}", 12.3, COL[z], "bold", align="right")
        for j, (contact, desc) in enumerate(
            zip(["combined", "fines", "mobile"], labels, strict=True)
        ):
            yy = y - 0.059 * (j + 1)
            write(fig, 0.045, yy, desc, 11.8, INK)
            for z, x in [(8, 0.417), (18, 0.595)]:
                r = data.loc[(surface, contact, z)]
                write(
                    fig,
                    x,
                    yy,
                    f"{r.day105:.1f}    ·    {r.held_pct:.1f}%",
                    11.8,
                    COL[z],
                    "bold",
                    align="right",
                )
                for dx, color in [(0.151, LINE), (0.151 * r.held_pct / 100, COL[z])]:
                    fig.add_artist(
                        Rectangle(
                            (x - 0.151, yy - 0.024),
                            dx,
                            0.005,
                            transform=fig.transFigure,
                            facecolor=color,
                        )
                    )
    for j, z in enumerate(ZONES):
        y = 0.46 - 0.329 * j
        land = cells[cells.zone == z]
        left, bottom, right, top = terrain_rect(z)
        x0 = (left + right) // 2 - 110
        y0 = (bottom + top) // 2 - 84
        a = fig.add_axes([0.678, y, 0.246, 0.246 * (14.4 / 9.5) * 168 / 220])
        a.imshow(
            hillshade([x0, y0, x0 + 220, y0 + 168]),
            extent=[x0, x0 + 220, y0, y0 + 168],
            origin="upper",
            alpha=0.69,
            interpolation="bilinear",
        )
        a.plot(*np.asarray(PARTS[z].coords).T, c=BLUE, lw=2, alpha=0.9)
        for row in land.itertuples():
            x, yc = row.easting_sw_m, row.northing_sw_m
            if not (x0 <= x and x + 10 <= x0 + 220 and y0 <= yc and yc + 10 <= y0 + 168):
                raise ValueError("Shared cell outside map")
            c = "#dfd8cf" if row.represented < 6 else "#f4c660" if row.common_pct < 2 else "#ae4b26"
            a.add_patch(
                Rectangle((x, yc), 10, 10, edgecolor="white", linewidth=0.5, facecolor=c, zorder=3)
            )
        a.set_xlim(x0, x0 + 220)
        a.set_ylim(y0, y0 + 168)
        a.set_axis_off()
        a.text(
            x0 + 10,
            y0 + 152,
            f"Zone {z:02}",
            color=COL[z],
            fontsize=11,
            weight="bold",
            va="center",
            bbox={"facecolor": PAPER, "edgecolor": "none", "pad": 3},
        )
        a.text(x0 + 205, y0 + 148, "N", ha="center", fontsize=9, weight=700)
        a.annotate(
            "",
            xy=(x0 + 205, y0 + 144),
            xytext=(x0 + 205, y0 + 124),
            arrowprops={"arrowstyle": "-|>", "color": INK},
        )
        a.plot([x0 + 159, x0 + 209], [y0 + 12] * 2, c=INK, lw=1.6, marker="|", ms=5)
        a.text(x0 + 184, y0 + 18, "50 m", ha="center", fontsize=9, weight=700)
        shares = shifts[shifts.zone == z].shared_pct
        write(fig, 0.665, y - 0.024, f"{land.common_pct.sum():.0f}% shared", 11.6, COL[z], "bold")
        write(
            fig,
            0.935,
            y - 0.024,
            f"{shares.min():.0f}–{shares.max():.0f}% with grid shifts",
            10.6,
            TEXT,
            align="right",
        )
    panel(fig, (0.052, 0.121, 0.543, 0.090))
    write(
        fig,
        0.061,
        0.181,
        "Each 10 m square uses its lowest share of a zone’s holds.",
        11.1,
        INK,
        "bold",
    )
    for j, (c, s) in enumerate(
        [
            ("#dfd8cf", "Some tests only"),
            ("#f4c660", "All six, below 2%"),
            ("#ae4b26", "All six, 2% or more"),
        ]
    ):
        x = 0.061 + j * 0.175
        fig.add_artist(Rectangle((x, 0.133), 0.012, 0.018, transform=fig.transFigure, facecolor=c))
        write(fig, x + 0.019, 0.142, s, 10.2)
    footer(
        fig,
        [
            "Shared percentages sum the lowest shares across squares. They compare locations. Different grains can stop in the same square.",
            "16 releases per test   /   2D continuous shear   /   1938–40 gauge windows with gaps skipped   /   BC ARIS 40787 and CA964   /   No grade estimate",
        ],
    )
    save(fig, "Beds")


def quarters():
    """Compare equal distances along the channel instead of individual pixels."""
    from matplotlib.patches import Rectangle
    from sequence import CROSSED

    t = pd.read_csv(OUT / "crossed/quarters.csv")
    mid = pd.read_csv(OUT / "crossed/halves.csv")
    fig = chart(
        "Which parts of each zone held the most grains?",
        "Each row divides the surviving grains among four equal lengths, about 36 m each. Percentages refer to day 105 of the ordered three-year replay.",
        "03 D     /     Along the channel",
    )
    write(fig, 0.045, 0.756, "Channel and gravel", 12.1, INK, "bold")
    for j, z in enumerate(ZONES):
        x = 0.247 + 0.368 * j
        d = t[(t.zone == z) & (t.treatment == "terrain_combined")].sort_values("part")
        write(
            fig,
            x,
            0.756,
            f"Zone {z:02}    /    {d.from_m.min():,.0f} to {d.to_m.max():,.0f} m",
            12.7,
            COL[z],
            "bold",
        )
        for k, label in enumerate(["1 – 3", "4 – 6", "7 – 9", "10 – 12"]):
            write(fig, x + 0.040 + 0.082 * k, 0.706, label, 10.9, TEXT, "bold", align="center")
    write(fig, 0.045, 0.706, "Section numbers", 10.7, TEXT)
    labels = {"combined": "Coarse", "fines": "Block entry", "mobile": "Also scour"}
    for i, (case, (surface, contact)) in enumerate(CROSSED.items()):
        y = 0.649 - 0.064 * i - 0.025 * (i >= 3)
        color = INK if i % 3 == 0 else TEXT
        write(fig, 0.045, y, "LiDAR" if surface == "terrain" else "Profile", 10.9, color, "bold")
        write(fig, 0.115, y, labels[contact], 10.9, color)
        for j, z in enumerate(ZONES):
            x = 0.247 + 0.368 * j
            a = t[(t.zone == z) & (t.treatment == case)].sort_values("part")
            assert len(a) == 4
            for k, share in enumerate(a.share_pct):
                strength = min(1, share / 40)
                f = np.array(mpl.colors.to_rgb(COL[z])) * strength + np.array(
                    mpl.colors.to_rgb(PAPER)
                ) * (1 - strength)
                fig.add_artist(
                    Rectangle(
                        (x + 0.082 * k, y - 0.030),
                        0.079,
                        0.060,
                        facecolor=f,
                        edgecolor="none",
                        transform=fig.transFigure,
                    )
                )
                write(
                    fig,
                    x + 0.0395 + 0.082 * k,
                    y,
                    f"{share:.1f}%",
                    11.3,
                    ("white" if strength >= 0.68 else "#0d2222"),
                    "bold",
                    align="center",
                )
    panel(fig, (0.053, 0.133, 0.895, 0.102))
    for j, z in enumerate(ZONES):
        d = mid[mid.zone == z]
        col = "upstream_pct" if z == 8 else "downstream_pct"
        direction = "upstream" if z == 8 else "downstream"
        nominal = d[d.shift_m == 0][col]
        shifted = d[d.shift_m.abs() == 5][col]
        write(
            fig,
            0.067 + 0.45 * j,
            0.202,
            f"Zone {z:02}    /    {nominal.min():.0f}–{nominal.max():.0f}% in the {direction} half",
            12.1,
            COL[z],
            "bold",
        )
        write(
            fig,
            0.067 + 0.45 * j,
            0.161,
            f"Moving the divider 5 m either way gives {shifted.min():.0f}–{shifted.max():.0f}% across tests.",
            10.7,
            TEXT,
        )
    footer(
        fig,
        [
            "Read from upstream to downstream. In the last two rows for each surface, finer sediment blocks pore entry or also affects scour. Rounding can shift row totals.",
            "These are shares of retained parcels. They depend on delivery as well as survival. Distances start at the model inlet. No surveyed gold positions are available.",
        ],
    )
    save(fig, "Quarters")


def cover():
    """Separate later scour assumptions from the initial supply and delivery."""
    from sequence_physics import stay_covered

    df = pd.read_csv(OUT / "observations/conditional_cover.csv")
    fig = chart(
        "How much cover keeps a grain in place?",
        "Hold fixed the grains that stayed through the 1938 window, their positions and their depths. Change only how the gravel responds in 1939 and 1940.",
        "03 E     /     Cover and scour",
    )
    write(fig, 0.045, 0.765, "━   Coarse framework", 11.8, TEAL, "bold")
    write(fig, 0.295, 0.765, "━   Fines included in scour", 11.8, RUST, "bold")
    write(fig, 0.602, 0.765, "Shading spans the occupied reaches in each zone", 10.8, TEXT)
    depth = np.linspace(0.001, 250, 550)
    for j, z in enumerate(ZONES):
        start = 0.045 + j * 0.48
        group = df[df.zone == z]
        n = int(group[group.interpretation == "combined"].n.sum())
        write(fig, start, 0.704, f"Zone {z:02}    /    {n:,} held on day 35", 13.3, INK, "bold")
        a = axes(fig, [start + 0.045, 0.405, 0.382, 0.253])
        a.axhline(90, c=MUTED, lw=1.1, ls=":")
        a.set(
            xlim=(0, 250),
            ylim=(0, 103),
            xlabel="Assumed cover at day 35 (mm)",
            ylabel="Kept covered (%)",
        )
        a.set_yticks([0, 25, 50, 75, 100])
        panel(fig, (start + 0.009, 0.132, 0.414, 0.161))
        for x, label in [
            (start + 0.018, "Scour model"),
            (start + 0.270, "Expected holds"),
            (start + 0.414, "90% cover"),
        ]:
            write(
                fig,
                x,
                0.257,
                label,
                10.6,
                TEXT,
                "bold",
                align="left" if x < start + 0.1 else "right",
            )
        for i, (k, label, col) in enumerate(
            [("combined", "Coarse", TEAL), ("mobile", "With fines", RUST)]
        ):
            group2 = group[group.interpretation == k]

            def curve(values, frame=group2):
                scales = frame[["scale_1939_mm", "scale_1940_mm"]].to_numpy()
                v, sc = np.broadcast_arrays(values[:, None, None], scales[None, :, :])
                return 100 * stay_covered(v, sc).prod(axis=2)

            curves = curve(depth)
            mean = np.average(curves, weights=group2.n, axis=1)
            assert (np.diff(curves, axis=0) >= 0).all()
            np.testing.assert_allclose(
                np.diagonal(curve(group2.cover90_mm.to_numpy())), 90, atol=1e-6
            )
            a.fill_between(
                depth, curves.min(axis=1), curves.max(axis=1), color=col, alpha=0.16, lw=0
            )
            a.plot(depth, mean, c=col, lw=2.6)
            y = 0.212 - 0.048 * i
            write(fig, start + 0.018, y, label, 11.6, col, "bold")
            p = group2.expected_1940_n.sum()
            write(
                fig,
                start + 0.270,
                y,
                f"{p:,.0f}   ·   {100 * p / n:.1f}%",
                11.4,
                col,
                "bold",
                align="right",
            )
            write(
                fig,
                start + 0.414,
                y,
                f"{group2.cover90_mm.min():.0f}–{group2.cover90_mm.max():.0f} mm",
                11.1,
                INK,
                align="right",
            )
    footer(
        fig,
        [
            "Lines average the cover law over occupied reaches. Expected holds use the simulated cover for each grain. The final column gives depths for 90% survival.",
            "Every occupied reach meets the model’s scour cap in the 1939 window when fines affect scour. These are conditional calculations. No cover was measured.",
        ],
    )
    save(fig, "Cover")


def banks():
    """Width and placement are distinct tests with different observational supports."""
    from bank_residence import compare
    from section_view import inputs, intervals, metrics, stations

    bank = OUT / "observations/bank_sections.csv"
    if bank.exists():
        t = pd.read_csv(bank)
    else:
        # Support a draft while the 1938 and 1940 flow solutions are being rebuilt.
        frame, lines = stations()
        with np.load(OUT / "flow/cells.npz") as f:
            grid = {k: f[k] for k in ("xy", "cells", "origin", "s", "length", "feed", "edge_i")}
        saved, _ = inputs(grid, False)
        t = metrics(frame, intervals(grid, lines), saved)
    rows = pd.DataFrame(compare([])).query("cohort=='chronological'").set_index("zone")
    fig = chart(
        "Where were the banks in 1996?",
        "Twelve sections in each zone, from upstream to downstream. The mapped high-water marks have no recorded discharge or channel depth.",
        "04 B     /     Historical banks",
    )
    purple = "#805582"
    for x, c, label in [
        (0.045, purple, "●   1996 bank span"),
        (0.264, INK, "◆   Visible water in other images"),
        (0.582, BLUE, "━   7.99 m³/s"),
        (0.754, RUST, "━   49.3 m³/s"),
    ]:
        write(fig, x, 0.763, label, 11.3, c, "bold")
    q1, q2 = 7.99, 49.3
    part = t[(t.surface == "area") & t.q_m3_s.isin([q1, q2])]
    max_y = np.ceil(part.continuous_width_m.max() / 10) * 10 + 5
    for j, z in enumerate(ZONES):
        base = 0.045 + 0.483 * j
        subset = part[part.zone == z]
        lines = subset[subset.q_m3_s.eq(q1)].sort_values("section")
        assert len(lines) == 12
        write(fig, base, 0.704, f"Zone {z:02}", 13, COL[z], "bold")
        write(
            fig,
            base + 0.431,
            0.704,
            f"Bank span   /   median {lines.bank_span_m.median() + 1e-9:.1f} m",
            11.8,
            INK,
            align="right",
        )
        ax = axes(fig, [base + 0.034, 0.418, 0.39, 0.24])
        for discharge, c in [(q2, RUST), (q1, BLUE)]:
            test = subset[subset.q_m3_s.eq(discharge)].sort_values("section")
            ax.plot(test.section, test.continuous_width_m, color=c, lw=1.9)
        ax.scatter(lines.section, lines.optical_span_m, s=24, c=INK, marker="D", zorder=5)
        ax.plot(lines.section, lines.bank_span_m, color=purple, ls=":", lw=1.1)
        ax.scatter(
            lines.section, lines.bank_span_m, c=purple, zorder=6, s=34, edgecolors=PAPER, lw=0.8
        )
        ax.set_xticks(np.arange(1, 13))
        ax.set_ylim(0, max_y)
        ax.set_xlabel("Section number")
        ax.set_ylabel("Span (m)")
    panel(fig, (0.052, 0.125, 0.895, 0.185))
    write(fig, 0.066, 0.278, "Where the model held grains in calendar order", 12.5, INK, "bold")
    for i, s in enumerate(
        [
            "Compare final positions with the historical spans.",
            "Shifting the map by 5 m in eight directions shows",
            "how sensitive this comparison is to alignment.",
        ]
    ):
        write(fig, 0.066, 0.231 - 0.0345 * i, s, 11.0)
    for j, (x, s) in enumerate([(0.549, "Zone"), (0.771, "Between banks"), (0.925, "5 m shifts")]):
        write(fig, x, 0.277, s, 11.2, TEXT, "bold", align="right" if j else "left")
    for j, z in enumerate(ZONES):
        r = rows.loc[z]
        y = 0.224 - 0.055 * j
        write(fig, 0.549, y, f"{z:02}", 12.5, COL[z], "bold")
        write(
            fig,
            0.771,
            y,
            f"{int(r.inside_n):,} / {int(r.pooled_n):,}    ·    {r.inside_pct:.1f}%",
            11.7,
            COL[z],
            "bold",
            align="right",
        )
        write(
            fig,
            0.925,
            y,
            f"{r.low_5m_pct:.0f}–{r.high_5m_pct:.0f}%",
            11.7,
            INK,
            "bold",
            align="right",
        )
    footer(
        fig,
        [
            "Curves show continuous wet width through the model axis at the first and highest 1939 flows on the 2024 surface. Neither flow is assigned to the 1996 banks.",
            "Derived widths   /   Province of BC, TRIM Water Lines, source 13 July 1996   /   ARIS 39999 and 35196 images   /   16 releases, continuous shear and coarse gravel",
        ],
    )
    save(fig, "Banks")


def scales():
    """Sensitivity to plotting scale for the scenarios with nonzero pore access."""
    from matplotlib.patches import Rectangle
    from viewer import PARTS, hillshade, terrain_rect

    cells = pd.read_csv(OUT / "access/cells.csv")
    halves = pd.read_csv(OUT / "access/halves.csv").query("shift_m==0")
    shifts = pd.read_csv(OUT / "access/shifts.csv")
    fig = chart(
        "Where do the twelve tests agree?",
        "All tests allow some pore entry and use the three windows in date order. With entry closed, neither zone retained a parcel through day 105.",
        "03 G     /     Location sensitivity",
    )
    write(fig, 0.045, 0.768, "Share of held parcels", 12.3, INK, "bold")
    write(fig, 0.254, 0.768, "10 m squares", 13.6, INK, "bold")
    write(fig, 0.615, 0.768, "5 m squares", 13.6, INK, "bold")
    for j, z in enumerate(ZONES):
        y = 0.449 - 0.313 * j
        a = halves[halves.zone == z]
        fraction = a.upstream_pct if z == 8 else a.downstream_pct
        assert len(fraction) == 12
        write(fig, 0.045, y + 0.236, f"Zone {z:02}", 16, COL[z], "bold")
        write(fig, 0.045, y + 0.172, f"{fraction.min():.1f}–{fraction.max():.1f}%", 17, INK, "bold")
        write(
            fig,
            0.045,
            y + 0.128,
            "in the upstream half" if z == 8 else "in the downstream half",
            11,
            TEXT,
        )
        left, bottom, right, top = terrain_rect(z)
        w, h = right - left, top - bottom
        base = hillshade([left, bottom, right, top])
        for k, dx in enumerate([10, 5]):
            x = 0.254 + 0.361 * k
            frame = cells[(cells.zone == z) & (cells.cell_m == dx)]
            runs = shifts[(shifts.zone == z) & (shifts.cell_m == dx)]
            assert len(runs) == 4
            common = frame.common_pct.sum()
            np.testing.assert_allclose(runs.iloc[0].shared_pct, common, rtol=1e-7)
            ax = fig.add_axes([x, y, 0.339, 0.339 * 14.4 / 9.5 * h / w])
            ax.imshow(base, extent=[0, w, 0, h], alpha=0.82)
            ax.plot(*(np.asarray(PARTS[z].coords) - [left, bottom]).T, c=BLUE, lw=2.2, alpha=0.9)
            for r in frame.itertuples():
                u, v = r.easting_sw_m - left, r.northing_sw_m - bottom
                assert 0 <= u <= w - dx and 0 <= v <= h - dx
                col = "#a74627" if r.represented == 12 else "#b8bbad"
                ax.add_patch(
                    Rectangle((u, v), dx, dx, facecolor=col, edgecolor="#fffdf5", lw=0.4, zorder=4)
                )
            # Show downstream and the approximate division used in the along-route counts.
            reach = PARTS[z]
            mid = reach.length / 2
            centre = np.array(reach.interpolate(mid).coords[0]) - [left, bottom]
            vec = (
                np.array(reach.interpolate(mid + 4).coords[0])
                - reach.interpolate(mid - 4).coords[0]
            )
            cross = centre + np.array([[-23], [23]]) * vec[::-1] * [1, -1] / np.linalg.norm(vec)
            ax.plot(*cross.T, c=PAPER, lw=2.3, zorder=5)
            ax.plot(*cross.T, c=INK, lw=1.0, ls=(0, (3, 2)), zorder=6)
            direction = np.array(reach.coords[-1]) - reach.coords[0]
            step = 27 * direction / np.linalg.norm(direction)
            anchor = np.array([181, 60]) if z == 8 else np.array([140, 39])
            ax.annotate(
                "",
                xy=anchor + step,
                xytext=anchor - step,
                arrowprops={"arrowstyle": "-|>", "color": INK, "lw": 1.7},
            )
            ax.text(
                *(anchor + [23, -6] if z == 8 else anchor + [0, -16]),
                "Flow",
                ha="center",
                fontsize=9.5,
                weight=700,
            )
            ax.text(
                9,
                h - 17,
                f"{common:.1f}% shared",
                fontsize=10.6,
                color=INK,
                weight=700,
                va="center",
                bbox={"facecolor": PAPER, "edgecolor": "none", "pad": 3},
            )
            ax.text(w - 18, h - 20, "N", ha="center", fontsize=9, weight=700)
            ax.annotate(
                "",
                xy=(w - 18, h - 24),
                xytext=(w - 18, h - 45),
                arrowprops={"arrowstyle": "-|>", "color": INK},
            )
            ax.plot([w - 63, w - 13], [13, 13], c=INK, lw=1.5, marker="|", ms=6)
            ax.text(w - 38, 19, "50 m", ha="center", fontsize=9, weight=700)
            ax.set_xlim(0, w)
            ax.set_ylim(0, h)
            ax.axis("off")
    write(fig, 0.045, 0.488, "■   All 12 tests", 10.8, RUST, "bold")
    write(fig, 0.045, 0.447, "■   Some tests only", 10.8, "#59665d", "bold")
    footer(
        fig,
        [
            "The dashed line marks the midpoint. Shared percentage sums the lowest share in each square across all 12 tests. These are model positions.",
            "16 releases per case   /   6 channel and sediment combinations plus 6 restricted-access tests   /   2024 GeoBC terrain   /   No measured gold locations",
        ],
    )
    save(fig, "Scales")


def access():
    """At fixed gravel sizes, how does less access to pore space alter delivery?"""
    source = OUT / "access"
    df = pd.read_csv(source / "summary.csv")
    delta = pd.read_csv(source / "differences.csv").query("endpoint_day == 105")
    fig = chart(
        "What if silt makes gravel pores harder to enter?",
        "Access multiplies the modelled chance of entry at each landing. An early account of low seepage offers no estimate of this multiplier.",
        "03 F     /     Access to gravel",
    )
    write(fig, 0.045, 0.764, "Mean parcels held through day 105", 13, INK, "bold")
    write(fig, 0.59, 0.764, "●   Zone 08", 12, TEAL, "bold")
    write(fig, 0.758, 0.764, "◆   Zone 18", 12, RUST, "bold")
    levels = np.arange(0, 101, 25)
    for index, surface in enumerate(["terrain", "profile"]):
        x = 0.075 + 0.465 * index
        a = axes(fig, [x, 0.385, 0.385, 0.285])
        marker = {8: "o", 18: "D"}
        for z in ZONES:
            t = df[(df.surface == surface) & (df.zone == z)].sort_values("access_pct")
            np.testing.assert_array_equal(t.access_pct, levels)
            a.plot(levels, t.day105, color=COL[z], lw=2.2, marker=marker[z], ms=6.0)
            for l, y in zip(levels, t.day105, strict=True):
                if l == 0:
                    assert y == 0
                    continue
                a.text(
                    l,
                    y + (6 if z == 8 else -7),
                    f"{y + 1e-9:.1f}",
                    fontsize=10.2,
                    color=COL[z],
                    ha="center",
                    va="center",
                    weight="bold",
                )
        a.set_ylim(-1, 82)
        a.set_xlim(-5, 105)
        a.set_xticks(levels, ["Closed", "25%", "50%", "75%", "Full"])
        a.set_yticks(range(0, 81, 20))
        a.tick_params(axis="both", pad=8)
        label = "2024 LiDAR" if surface == "terrain" else "Profile test"
        write(fig, x - 0.024, 0.705, label, 12, INK, "bold")
        r = delta[(delta.surface == surface) & (delta.access_pct == 25)].iloc[0]
        panel(fig, (x - 0.022, 0.158, 0.421, 0.126))
        write(fig, x - 0.009, 0.25, "25% access    /    Zone 08 minus Zone 18", 11.5, INK, "bold")
        write(
            fig,
            x - 0.009,
            0.198,
            f"{r.held_delta_08_minus_18:+.3f} parcels    ·    95% interval   {r.held_mc025:+.2f} to {r.held_mc975:+.2f}",
            11.8,
            INK,
        )
    write(
        fig,
        0.045,
        0.114,
        "Intervals reflect 20,000 resamples of 16 release pairs. They describe simulation noise under the chosen assumptions.",
        10.6,
        TEXT,
    )
    footer(
        fig,
        [
            "Nixon, 1941   /   BC Property File 014812, p. 7. The same account appears in 860540, pp. 17–18. Seepage and particle entry are different processes.",
            "1938–40 windows in order   /   Coarse gravel   /   Scour and water unchanged within each surface   /   No measured access, gold supply or grade",
        ],
    )
    save(fig, "Access")


def starting_flow():
    t = pd.read_csv(OUT / "june1987/arrival.csv").set_index(["surface", "start", "zone"])
    fig = chart(
        "Starting conditions shape the group that can stay",
        "Each test releases grains for 48 hours, then runs all three 1939 cycles. The two field readings come from the same June 1987 visit.",
        "07     /     Release conditions",
    )
    ax = fig.add_axes([0.038, 0.266, 0.386, 0.50])
    ax.imshow(plt.imread(HERE / "gauging/locator.png"))
    ax.set_axis_off()
    items = [
        ("control", "7.99 then 11.00"),
        ("site2", "3.95 at 9.5 °C"),
        ("site3", "4.70 at 11 °C"),
    ]
    for i, surf in enumerate(["area", "relief"]):
        y = 0.755 - 0.305 * i
        write(fig, 0.443, y, "2024 terrain" if not i else "Profile test", 14, INK, "bold")
        write(fig, 0.443, y - 0.05, "Flow (m³/s)", 10, TEXT, "bold")
        write(fig, 0.635, y - 0.05, "Zone 08", 11, TEAL, "bold")
        write(fig, 0.812, y - 0.05, "Zone 18", 11, RUST, "bold")
        for j, (k, label) in enumerate(items):
            h = y - 0.104 - 0.061 * j
            if j == 0:
                panel(fig, (0.447, h - 0.016, 0.498, 0.032))
            write(fig, 0.443, h, label, 10.8, INK, "bold")
            for x, z in zip([0.603, 0.782], ZONES, strict=True):
                r = t.loc[(surf, k, z)]
                write(fig, x, h, f"{r.d107 + 1e-9:.1f} / {r.d2 + 1e-9:.1f}", 10.8, INK, "bold")
                write(
                    fig,
                    x + 0.16,
                    h,
                    f"{r.survival_pct:.1f}%" if r.d2 else "—",
                    10.8,
                    COL[z],
                    "bold",
                    align="right",
                )
    write(fig, 0.045, 0.208, "The control starts with the first two 1939 daily flows.", 10.8)
    write(fig, 0.045, 0.172, "The other starts hold one observed pair constant.", 10.8)
    write(fig, 0.045, 0.136, "The 48-hour duration is an assumption in every test.", 10.8)
    write(
        fig, 0.443, 0.165, "Mean held after three cycles / eligible at release end", 11, INK, "bold"
    )
    write(fig, 0.443, 0.131, "Percentages show the share that never restarted.", 10.8)
    footer(
        fig,
        [
            "Map fits put Station 3 below the outlet. The 0.75 m³/s difference cannot establish a constant groundwater contribution or flood inflow.",
            "Environment Canada, Godin (1988), table 2   /   WSC 08KE004   /   16 runs per row, 107 model days   /   The sequence is hypothetical",
        ],
    )
    save(fig, "Release")


if __name__ == "__main__":
    tasks = {
        "crossing": crossing,
        "comparison": lambda: comparison(False),
        "events": events,
        "water": water,
        "grains": grains,
        "zones": map_summary,
        "calendar": lambda: map_summary("calendar"),
        "histories": lambda: map_summary("histories"),
        "agreement": agreement,
        "release": starting_flow,
    }
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("figures", nargs="*", choices=list(tasks) + ["all"], default=["all"])
    options = cli.parse_args()
    for name in tasks if options.figures == ["all"] else options.figures:
        tasks[name]()
