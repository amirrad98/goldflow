"""Compare two measured 28-day spring windows with separate releases and no gap bridging."""

import argparse
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, Normalize

from goldflow.cycles import hydraulics, load_experiment, replay

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT.parents[1] / "outputs/wingdam_cycles"
sys.path.insert(0, str(ROOT))
from hydro2d.routes import save_reference, trajectories
from scripts.floods import by_size, by_zone

DAYS = (2, 6, 28)
COLUMNS = ["seed", "zone", "anchor_n", "same_d28_n"]


def run_spring(root):
    config = ROOT / "control1938.yaml"
    e = load_experiment(config)
    if len(e.days) != 28 or e.days.flag.ne("").any() or e.config.blocks != 1:
        raise ValueError("Expected unflagged 1938 daily means only, without repeats")
    target = root / "control1938"
    target.mkdir(exist_ok=True, parents=True)
    fields = hydraulics(e)
    rows = []
    for j, (seed, planar, direct) in enumerate(
        trajectories(e, root / "flow/control1938_cells.npz", target / "paths", 16)
    ):
        simple = replay(e, seed=seed, flows=fields)
        if not np.array_equal(simple.trace.release_s, direct.trace.release_s):
            raise ArithmeticError("Different release schedules")
        if j == 0:
            simple.write(target)
            by_zone(simple, DAYS).to_csv(target / "zones.csv", index=False)
            by_size(simple, DAYS).to_csv(target / "sizes.csv", index=False)
            save_reference(target / "paths", planar, direct, DAYS)
        for mode, r in (("reach", simple), ("paths", direct)):
            d = r.daily()
            z = by_zone(r, DAYS)
            if d.persistent_n.iloc[-1] != z.same_d28_n.sum():
                raise ArithmeticError("Seasonal persistence differs by reporting scale")
            rows.append(
                z.assign(seed=seed, routing=mode, max_mass_error_kg=d.mass_error_kg.abs().max())
            )
        print(
            seed,
            "1938 continuous through day 28",
            simple.trace.persisted(1, 27).sum(),
            direct.trace.persisted(1, 27).sum(),
            flush=True,
        )
    pd.concat(rows).to_csv(target / "zone_trials.csv", index=False)


def compare(root):
    early = pd.read_csv(root / "control1938/zone_trials.csv")
    data = pd.read_csv(root / "zone_trials.csv")
    later = data.loc[data.scenario == "anuga", COLUMNS].assign(routing="reach")
    tracked = pd.read_csv(root / "paths/zone_trials.csv")[COLUMNS].assign(routing="paths")
    tab = pd.concat(
        [
            early[[*COLUMNS, "routing"]].assign(year=1938),
            later.assign(year=1939),
            tracked.assign(year=1939),
        ],
        ignore_index=True,
    )
    cols = ["year", "routing", "seed", "zone"]
    if (
        tab.duplicated(cols).any()
        or len(tab) != 4 * 16 * 20
        or (tab.same_d28_n > tab.anchor_n).any()
    ):
        raise ArithmeticError("Check matched event tables")
    tab.sort_values(cols).to_csv(root / "spring_trials.csv", index=False)
    group = tab.groupby(["year", "routing", "zone"], as_index=False)
    summary = group.agg(
        mean_available=("anchor_n", "mean"),
        mean_stayed=("same_d28_n", "mean"),
        min_stayed=("same_d28_n", "min"),
        max_stayed=("same_d28_n", "max"),
    )
    summary["survival"] = summary.mean_stayed / summary.mean_available.replace(0, np.nan)
    summary["rank"] = (
        summary.groupby(["year", "routing"])
        .mean_stayed.rank(ascending=False, method="min")
        .where(summary.mean_stayed > 0)
    )
    summary.to_csv(root / "spring_summary.csv", index=False)
    return summary


def plot(root, summary):
    """Common count scale, retaining exact numbers and distance labels."""
    color = ["#096960", "#a24b24"]
    ink = "#12343a"
    quiet = "#496469"
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 10,
            "text.color": ink,
            "xtick.color": quiet,
            "ytick.color": quiet,
            "axes.labelcolor": quiet,
        }
    )
    fig = plt.figure(figsize=(12, 8.35), facecolor="#f9faf6")
    fig.text(
        0.05, 0.949, "GOLDFLOW    /    LIGHTNING CREEK AT WINGDAM", color=color[0], weight="bold"
    )
    fig.text(
        0.05,
        0.885,
        "Did the same zones hold parcels in two springs?",
        fontsize=23,
        weight="bold",
        family="DejaVu Serif",
    )
    fig.text(
        0.05,
        0.836,
        "Each release is independent. Counts track parcels that travelled, stopped by day 2 and never restarted through day 28.",
        color=quiet,
    )
    x = fig.add_axes([0.097, 0.512, 0.851, 0.238], facecolor="#f9faf6")
    for i, (file, period) in enumerate(
        [("control1938/daily.csv", "18 May – 14 Jun 1938"), ("daily.csv", "27 Apr – 24 May 1939")]
    ):
        f = pd.read_csv(root / file, keep_default_na=False).iloc[:28]
        x.plot(f.day, f.q_m3_s, color=color[i], lw=2.4, label=period)
        estimated = f.flag.ne("")
        x.scatter(
            f.day[estimated],
            f.q_m3_s[estimated],
            facecolor="white",
            edgecolor=color[i],
            lw=1.4,
            s=29,
            zorder=3,
        )
        peak = f.iloc[f.q_m3_s.argmax()]
        x.annotate(
            f"{peak.q_m3_s:.1f}",
            (peak.day, peak.q_m3_s),
            xytext=(1, 6),
            textcoords="offset points",
            ha="center",
            color=color[i],
            weight="bold",
        )
    x.axvspan(1, 2, alpha=0.10, color=ink)
    x.set(
        xlim=(1, 28),
        ylim=(0, 57),
        xticks=[1, 2, 4, 6, 8, 10, 12, 14, 16, 18, 20, 22, 24, 26, 28],
        ylabel="Daily mean (m³/s)",
    )
    x.legend(loc="upper left", ncol=2, frameon=False)
    x.text(
        1,
        1.049,
        "Open circles show agency estimates",
        color=quiet,
        ha="right",
        transform=x.transAxes,
        fontsize=9,
    )
    x.grid(axis="y", c="#dae4dd", lw=0.65)
    x.spines[:].set_visible(False)
    x.tick_params(length=0, pad=6)
    fig.text(0.947, 0.452, "Days since release began", ha="right", color=quiet, fontsize=9)
    fig.text(0.05, 0.420, "Mean continuously resting parcels by zone", fontsize=13, weight="bold")
    fig.text(
        0.948,
        0.420,
        "16 seeds per row   /   5,000 parcels per run",
        ha="right",
        color=quiet,
        fontsize=10,
    )
    a = fig.add_axes([0.181, 0.173, 0.766, 0.193])
    labels = []
    values = []
    for method, label in (("reach", "Reach mean"), ("paths", "2D paths")):
        for yr in (1938, 1939):
            part = summary[(summary.routing == method) & (summary.year == yr)].sort_values("zone")
            values.append(part.mean_stayed.to_numpy())
            labels.append(f"{yr}   {label}")
    names = [f"{j:02}" for j in range(1, 21)]
    matrix = np.array(values)
    cmap = LinearSegmentedColormap.from_list("stored", ["#edf2ea", "#8fc8b4", "#117366", "#003c3d"])
    norm = Normalize(0, matrix.max())
    a.imshow(matrix, aspect="auto", norm=norm, cmap=cmap)
    for (i, j), v in np.ndenumerate(matrix):
        # Use black or white according to the filled cell's WCAG relative luminance.
        rgb = np.array(cmap(norm(v))[:3])
        linear = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
        light = linear @ [0.2126, 0.7152, 0.0722]
        a.text(
            j,
            i,
            f"{v:.0f}",
            ha="center",
            va="center",
            color="white" if light < 0.179 else "#030b0b",
            fontsize=9.5,
            weight="bold",
        )
    for j in range(1, 20):
        a.axvline(j - 0.5, color="#f9faf6", lw=1.2)
    for j in (1, 2, 3):
        a.axhline(j - 0.5, color="#f9faf6", lw=3.8 if j == 2 else 1.2)
    a.set(xticks=np.arange(20), xticklabels=names, yticks=np.arange(4), yticklabels=labels)
    a.tick_params(length=0, pad=7)
    a.xaxis.tick_top()
    a.spines[:].set_visible(False)
    fig.text(0.182, 0.14, "Inlet    →    144 m zones downstream", color=quiet, fontsize=9)
    fig.text(0.947, 0.14, "Outlet   /   2.881 km", ha="right", color=quiet, fontsize=9)
    fig.text(
        0.05,
        0.08,
        "Both windows use the same modern terrain and assumed open-gravel bed. GoldFlow also models a further seven recorded days in 1939.",
        fontsize=9.5,
        color=quiet,
    )
    fig.text(
        0.05,
        0.051,
        "Darker cells indicate higher mean counts on a common scale. The values are rounded. They cannot establish grade or bedrock exposure.",
        fontsize=9.5,
        color=quiet,
    )
    fig.savefig(root / "Springs.png", dpi=165)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--summarize-only", action="store_true")
    args = p.parse_args()
    if not args.summarize_only:
        run_spring(OUT)
    plot(OUT, compare(OUT))
