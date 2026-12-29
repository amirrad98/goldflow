"""Follow every member of the largest day-2 size class in Zone 08 until first pickup."""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Rectangle
from zones_figure import INK, OUT, PAPER, QUIET, ROOT, TEAL


def history(root):
    folder = root / "paths"
    t = pd.read_csv(folder / "daily.csv", keep_default_na=False)
    net = pd.read_csv(ROOT / "derived/network.csv")
    with np.load(folder / "trajectories.npz") as f:
        a = dict(f)
    np.testing.assert_array_equal(t.day, np.arange(1, 106))
    station = net.station_start_m.values[a["reach"][1]] + a["offset_m"][1]
    zones = 1 + np.minimum(19, np.floor(20 * station / net.station_end_m.iloc[-1]).astype(int))
    eligible = (a["distance_m"][1] > 0) & np.isin(a["states"][1], [3, 4]) & (zones == 8)
    classes, n = np.unique(a["diameter_m"][eligible], return_counts=True)
    chosen = classes[np.argmax(n)]
    ids = np.flatnonzero(eligible & (a["diameter_m"] == chosen))
    if chosen != 0.0005 or len(ids) != 48 or a["rock"][:, ids].any():
        raise ValueError("Check the direct reference and the selected gravel cohort")
    # After the first pickup, even a same-day return to the original coordinates is excluded.
    held = a["remobilizations"][1:, ids] == a["remobilizations"][1, ids]
    np.testing.assert_array_equal(held.sum(axis=1), np.minimum.accumulate(held.sum(axis=1)))
    expected = np.broadcast_to(a["xy"][1, ids], (*held.shape, 2))
    np.testing.assert_array_equal(expected[held], a["xy"][1:, ids][held])
    ends = np.where(held[-1], 106, 2 + np.argmax(~held, axis=0))
    order = np.lexsort((ids, ends))
    ids, ends, held = ids[order], ends[order], held[:, order]
    day = np.arange(2, 106)
    pickup = day[:, None] == ends
    np.testing.assert_array_equal(held, day[:, None] < ends)
    np.testing.assert_array_equal(pickup.sum(axis=0), ~held[-1])
    if np.any(a["states"][-1, ids[~held[-1]]] != 5):
        raise ValueError("Check the final disposition of remobilized parcels")
    z = np.where(held, 1000 * a["cover_m"][1:, ids], np.nan)
    np.testing.assert_allclose(z[held], np.clip(z[held], 0, 70))
    tab = pd.DataFrame(
        {
            "day": np.repeat(day, len(ids)),
            "block": np.repeat(t.block.values[1:], len(ids)),
            "row": np.tile(np.arange(1, 1 + len(ids)), len(day)),
            "id": np.tile(ids, len(day)),
            "anchor_station_m": np.tile(station[ids], len(day)),
            "diameter_mm": chosen * 1000,
            "held": held.ravel(),
            "first_pickup": pickup.ravel(),
            "cover_at_original_stop_mm": z.ravel(),
            "exited_by_day105": np.tile(~held[-1], len(day)),
        }
    )
    tab.to_csv(root / "burial_history.csv", index=False)
    return t, z.T, ends, held.sum(axis=1)


def plot(folder):
    t, z, ends, count = history(folder)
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
    txt(
        0.96,
        0.954,
        "ZONE 08    /    INDIVIDUAL 2D PATHS    /    SEED 42026",
        9,
        QUIET,
        True,
        "right",
    )
    txt(0.04, 0.895, "Which grains stayed under cover?", 24, INK, True, family="DejaVu Serif")
    txt(
        0.042,
        0.843,
        "All 48 half-millimetre parcels that moved and then rested here by day 2. Each row follows one parcel until its next pickup.",
        11,
        QUIET,
    )
    x0, w = 0.128, 0.828

    def base(y, h):
        ax = fig.add_axes([x0, y, w, h])
        ax.spines[:].set_visible(False)
        ax.tick_params(axis="both", length=0, pad=6, colors=QUIET, labelsize=9)
        ax.set_xlim(0.5, 105.5)
        ax.set_facecolor(PAPER)
        return ax

    ax = base(0.636, 0.122)
    for i, label in enumerate(["27 April – 31 May 1939", "Repeat 1", "Repeat 2"]):
        ax.axvspan(0.5 + i * 35, 35.5 + i * 35, facecolor=("#e0eee9" if i == 0 else "#ebeee9"))
        txt(x0 + w * (i + 0.5) / 3, 0.786, label, 10.4, TEAL if i == 0 else QUIET, True, "center")
    ax.step(t.day, t.q_m3_s, where="mid", lw=1.5, color=TEAL)
    est = (t.flag != "") & (t.day <= 35)
    ax.scatter(t.day[est], t.q_m3_s[est], s=19, fc=PAPER, ec=TEAL, zorder=4)
    ax.set_xticks([])
    ax.set_ylim(0, 56)
    ax.set_yticks([0, 25, 50])
    txt(0.041, 0.712, "Flow", 9, INK, True)
    txt(0.041, 0.687, "m³/s", 9, QUIET)
    b = base(0.248, 0.354)
    pal = LinearSegmentedColormap.from_list(
        "burial", ["#f9edbd", "#8ecac0", "#2e9796", "#165776", "#0d2d4a"]
    )
    pal.set_bad("#e2e6de")
    b.imshow(
        z,
        aspect="auto",
        origin="upper",
        interpolation="nearest",
        extent=(1.5, 105.5, 48.5, 0.5),
        cmap=pal,
        vmin=0,
        vmax=70,
    )
    b.set_xlim(0.5, 105.5)
    b.set_xticks([2, 10, 20, 30, 35, 45, 55, 65, 70, 80, 90, 100, 105])
    b.set_yticks([1, 8, 16, 24, 32, 40, 48])
    for i, until in enumerate(ends):
        if until < 106:
            b.add_patch(
                Rectangle(
                    (until - 0.5, i + 0.5), 1, 1, facecolor="#e75816", edgecolor=PAPER, lw=0.25
                )
            )
    for v in (35.5, 70.5):
        for axes in (ax, b):
            axes.axvline(v, lw=1.5, c="white")
    for k in (8.5, 12.5, 16.5):
        b.axhline(k, c="white", lw=0.73)
    txt(0.041, 0.431, "Parcel", 9, INK, True)
    txt(0.041, 0.405, "row", 9, QUIET)
    txt(0.041, 0.229, "Day", 9, INK, True)
    txt(0.042, 0.18, "Cover", 9.6, INK, True)
    leg = fig.add_axes([x0, 0.172, 0.196, 0.017])
    leg.imshow(np.linspace(0, 1, 128)[None], aspect="auto", cmap=pal)
    leg.axis("off")
    for x, label in [(x0, "0"), (x0 + 0.098, "35"), (x0 + 0.196, "70 mm")]:
        txt(x, 0.155, label, 8.5, QUIET, False, "center")
    for x, color, label in [
        (0.393, "#e75816", "First pickup after day 2"),
        (0.655, "#e2e6de", "No longer in the original group"),
    ]:
        fig.add_artist(
            Rectangle((x, 0.17), 0.013, 0.019, fc=color, ec="none", transform=fig.transFigure)
        )
        txt(x + 0.02, 0.179, label, 9.4, QUIET)
    txt(
        0.042,
        0.111,
        f"{count[33]} stayed through day 35, {count[68]} through day 70 and {count[-1]} through day 105. All {len(z) - count[-1]} that restarted had left the model by day 105.",
        11,
        TEAL,
        True,
    )
    txt(
        0.042,
        0.077,
        "Colours show simulated gravel cover at day end. A pickup can follow exposure within the same day. These are modelled depths.",
        9.4,
        QUIET,
    )
    txt(
        0.042,
        0.045,
        "Open circles mark the six agency estimates. The same 35 daily means repeat twice. No new parcels enter after day 2.",
        9.4,
        QUIET,
    )
    fig.savefig(folder / "Burial.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--output", type=Path, default=OUT)
    plot(p.parse_args().output)
