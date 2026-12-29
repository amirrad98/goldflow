"""Read back the paired release tests without invoking the flow or transport solvers."""

import numpy as np
import pandas as pd
import shapely as shp
from arrival import TIMES, WINDOWS
from numpy.testing import assert_allclose as close
from numpy.testing import assert_array_equal as equal
from paired import HERE, SEEDS, STUDY
from visit import SURFACES, TARGET


def inspect(surface, start):
    folder = TARGET / surface / start
    schedule = pd.read_csv(folder / "schedule.csv")
    ledger = pd.read_csv(folder / "ledger.csv")
    zones = pd.read_csv(folder / "zones.csv")
    flux = pd.read_csv(folder / "flux.csv")
    equal(schedule.start, start)
    equal(schedule.experiment_day, np.arange(1, 108))
    equal(schedule.experiment_day[schedule.renew], [39, 74])
    equal(schedule.stage, ["release"] * 2 + [f"cycle {k}" for k in (1, 2, 3) for _ in range(35)])
    history = pd.read_csv(STUDY / "derived/daily.csv")
    rows = history[history.date.between("1939-04-27", "1939-05-31")]
    for col in ("station", "date", "q_m3_s", "flag"):
        prop = "source_date" if col == "date" else col
        equal(schedule[prop].fillna("").values[2:], np.tile(rows[col].fillna(""), 3))
    equal(schedule.nu_m2_s[2:], 1e-6)
    if start == "control":
        equal(schedule.q_m3_s[:2], [7.99, 11])
        equal(schedule.nu_m2_s[:2], 1e-6)
    else:
        visit = pd.read_csv(HERE / "temperature/june1987.csv").set_index("site").loc[int(start[-1])]
        equal(schedule.source_date[:2], "1987-06-16")
        equal(schedule.q_m3_s[:2], visit.q_m3_s)
        close(schedule.nu_m2_s[:2], visit.mu_Pa_s / visit.rho_kg_m3, rtol=1e-12, atol=0)
    equal(flux.q_m3_s, np.unique(schedule.q_m3_s))
    close(flux.inflow_m3_s, flux.q_m3_s, atol=1e-9, rtol=0)
    close(flux.outflow_m3_s, flux.q_m3_s, atol=1e-9, rtol=0)
    assert np.isfinite(flux).all().all() and flux.max_cell_residual_m3_s.max() < 1e-8
    equal(ledger.seed, np.repeat(42026 + np.arange(SEEDS), 107))
    equal(ledger.day, np.tile(np.arange(1, 108), SEEDS))
    for col in schedule.columns[2:]:
        equal(ledger[col].fillna(""), np.tile(schedule[col].fillna(""), SEEDS))
    state_names = ["unreleased", "never_moved", "moving", "surface", "buried", "rock", "exited"]
    counts = ledger[[k + "_n" for k in state_names]].to_numpy()
    masses = ledger[[k + "_kg" for k in state_names]].to_numpy()
    assert counts.min() >= 0
    equal(counts.sum(axis=1), 5000)
    close(masses, counts / 5000, rtol=0, atol=1e-12)
    close(masses.sum(axis=1), 1, rtol=0, atol=1e-12)
    for col in ("rock_n", "captures", "escapes"):
        equal(ledger[col], 0)
    for entered, left, stock in [
        ("depositions", "remobilizations", "rest_n"),
        ("burials", "exposures", "buried_n"),
        ("initial_placements", "first_pickups", "never_moved_n"),
    ]:
        net = ledger[entered] - ledger[left]
        equal(net.groupby(ledger.seed).cumsum(), ledger[stock])
    assert ledger.groupby("seed").exited_n.diff().dropna().min() >= 0
    equal(ledger.rest_n, ledger.buried_n + ledger.surface_n)
    assert ledger.persistent_n[ledger.day > 1].le(ledger.rest_n[ledger.day > 1]).all()
    close(ledger.persistent_kg, ledger.persistent_n / 5000, rtol=0, atol=1e-12)
    with np.load(folder / "sample.npz") as f:
        t = dict(f)
    state, dist, xy, restarts = [t[k] for k in ("states", "distance_m", "xy", "remobilizations")]
    equal(state.shape, (107, 5000))
    equal(t["mass_kg"], 0.0002)
    sizes, totals = np.unique(t["diameter_m"], return_counts=True)
    close(sizes * 1000, [0.05, 0.1, 0.5, 1, 3])
    equal(totals, 1000)
    equal(state == 0, np.arange(1, 108)[:, None] * 86400 <= t["release_s"])
    equal(state == 5, np.maximum.accumulate(state == 5, axis=0))
    equal(state == 4, t["cover_m"] > 0)
    assert np.isfinite(t["cover_m"]).all() and t["cover_m"].min() >= 0
    assert np.isnan(xy[state == 0]).all() and np.isfinite(xy[state != 0]).all()
    assert (np.diff(dist, axis=0) >= 0).all() and (np.diff(restarts, axis=0) >= 0).all()
    delta = np.linalg.norm(np.diff(xy, axis=0), axis=2)
    assert ((delta <= np.diff(dist, axis=0) + 1e-6) | (state[:-1] == 0)).all()
    placed = (state == 3) & (dist == 0)
    masks = [
        state == 0,
        placed,
        np.isin(state, [1, 2]),
        (state == 3) & (dist > 0),
        state == 4,
        np.zeros_like(placed),
        state == 5,
    ]
    equal(np.stack([m.sum(axis=1) for m in masks], axis=1), counts[:107])
    equal(
        np.diff(restarts.sum(axis=1), prepend=0),
        (ledger.remobilizations + ledger.first_pickups)[:107],
    )
    eligible = np.isin(state, [3, 4]) & (dist > 0)
    kept = np.logical_and.accumulate(
        (eligible & (dist == dist[1]) & (restarts == restarts[1]))[1:], axis=0
    )
    equal(kept.sum(axis=1), ledger.persistent_n[1:107])
    net = pd.read_csv(STUDY / "derived/network.csv")
    channel = shp.LineString(np.vstack([net[["x0", "y0"]], net[["x1", "y1"]].iloc[-1]]))
    position = shp.line_locate_point(channel, shp.points(xy[1]), normalized=True)
    labels = np.minimum(19, np.floor(position * 20).astype(int))
    for day in TIMES:
        mask = kept[day - 2]
        equal(xy[1, mask], xy[day - 1, mask])
        equal(np.bincount(labels[mask], minlength=20), zones[f"d{day}"][:20])
    return {
        "surface": surface,
        "start": start,
        "releases": SEEDS,
        "days": 107,
        "max_mass_error_kg": abs(masses.sum(axis=1) - 1).max(),
        "max_flux_error_m3_s": flux.max_cell_residual_m3_s.max(),
        "sample_days_checked": len(state),
        "sample_parcels": len(state[0]),
    }


if __name__ == "__main__":
    rows = pd.DataFrame(inspect(s, w) for s in SURFACES for w in WINDOWS)
    rows.to_csv(TARGET / "verified.csv", index=False)
    print(rows.to_string(index=False))
