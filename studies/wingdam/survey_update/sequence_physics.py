"""Check the calendar-order linear run against the model's exponential scour law."""

import numpy as np
import pandas as pd
import shapely as sh
from numpy.testing import assert_allclose as close
from numpy.testing import assert_array_equal as equal
from paired import OUT, ZONES, scenario
from scipy.optimize import brentq
from sequence import FOLDER, ORDERS, directory, source
from sequence_check import combined_mesh, residents

from goldflow.cycles import DAY, window_stress
from goldflow.hydrology.streamlines import Triangles
from goldflow.particles.mesh import prepare_step
from goldflow.particles.physics import critical_shear, restart_rate
from goldflow.particles.storage import scour_scale_m, shields


def cohort(path):
    """Identify the day-35 survivors from the original day-2 cohort, keyed by seed and ID."""
    pop = residents(path)
    ids = pd.read_csv(FOLDER / "identity.csv.gz").set_index(["seed", "id"])
    pd.testing.assert_index_equal(ids.index, pop.index)
    equal(ids.zone, pop.zone)
    equal(ids.chronological, pop.first_restart_day == 0)
    equal(ids.in_all_five & ~ids.chronological, False)
    equal((pop.first_restart_day == 0) | pop.first_restart_day.between(3, 105), True)
    pop["in_all_five"] = ids.in_all_five
    for day in (35, 70, 105):
        kept = (pop.first_restart_day == 0) | (pop.first_restart_day > day)
        equal(kept, pop[f"held_d{day}"])
        equal(kept, pop[f"cover_d{day}_m"].notna())
    selected = pop[pop.zone.isin(ZONES)]
    return selected[selected.held_d35], selected.zone.value_counts()


def stay_covered(depth, scale):
    """Probability of strictly positive remaining cover for a fresh unit exponential."""
    x = np.divide(depth, scale, out=np.full_like(scale, np.inf), where=scale > 0)
    return -np.expm1(-x)


def conditional(pop, reach, tau, days, connected, destination):
    """Keep the reference day-35 inventory, positions and datums fixed through both later peaks."""
    rows = []
    for case in ["combined", "mobile"]:
        exp, _ = scenario(case)
        scale = scour_scale_m(tau, exp.bed.host_d50_m)
        # Day 71 still shares the rank from the first renewal. It must not
        # increase the maximum or a different day could control exposure.
        peak = np.array(
            [days.q_m3_s.iloc[start:end].idxmax() for start, end in [(35, 71), (71, 105)]]
        )
        equal(peak, [54, 89])
        for j, (a, b) in enumerate([(35, 71), (71, 105)]):
            equal(scale[peak[j], reach], scale[a:b, reach].max(axis=0))
            equal(connected[peak[j]], True)
        for zone in ZONES:
            local = pop.zone.eq(zone).to_numpy()
            for r in np.unique(reach[local]):
                selected = local & (reach == r)
                datum = pop.cover_d35_m.to_numpy()[selected]
                values = scale[peak, r]
                first = stay_covered(datum, np.full_like(datum, values[0]))
                both = first * stay_covered(datum, np.full_like(datum, values[1]))

                def required(target, scales=values):
                    if scales.max() == 0:
                        return 0.0
                    return brentq(
                        lambda d: stay_covered(d, scales).prod() - target, 0, 20 * scales.max()
                    )

                rows.append(
                    {
                        "zone": zone,
                        "interpretation": case,
                        "reach": r,
                        "host_mm": 1000 * exp.bed.host_d50_m[r],
                        "n": selected.sum(),
                        "median_d35_mm": 1000 * np.median(datum),
                        "scale_1939_mm": 1000 * values[0],
                        "scale_1940_mm": 1000 * values[1],
                        "at_cap_1939": shields(tau[peak[0], r], exp.bed.host_d50_m[r]) >= 0.10,
                        "at_cap_1940": shields(tau[peak[1], r], exp.bed.host_d50_m[r]) >= 0.10,
                        "cover50_mm": 1000 * required(0.5),
                        "cover90_mm": 1000 * required(0.9),
                        "expected_1939_n": first.sum(),
                        "expected_1940_n": both.sum(),
                        "conditional_variance": np.sum(both * (1 - both)),
                    }
                )
    by = pd.DataFrame(rows)
    checked = by.groupby(["zone", "interpretation"]).n.sum().unstack()
    equal(checked.combined, checked.mobile)
    by.to_csv(destination, index=False, float_format="%.12g")


def check(extra=None):
    years = ORDERS["chronological"]
    path = directory("chronological", "linear")
    exp, _ = source(years[0])
    grains = exp.base.particles
    days = pd.read_csv(path / "schedule.csv")
    equal(days.source_year, np.repeat(years, 35))
    equal(np.flatnonzero(days.renew) + 1, [36, 72])
    pop, anchors = cohort(path)
    m = combined_mesh(years)
    mesh = Triangles(m["xy"], m["cells"], m["s"] < 0, m["s"] >= m["length"])
    xy = pop[["x_m", "y_m"]].to_numpy() - m["origin"]
    tree = sh.STRtree(sh.polygons(mesh.v))
    i, c = tree.query(sh.points(xy), predicate="dwithin", distance=1e-6)
    equal(np.sort(i), np.arange(len(pop)), err_msg="Expected a unique triangle per stop")
    cell = c[np.argsort(i)]
    reach = m["r"][cell]  # Scour follows the reach assigned to each triangle centroid.
    q = np.searchsorted(m["q"], days.q_m3_s)
    equal(m["q"][q], days.q_m3_s)
    equal(exp.bed.pockets, ())
    connected = np.stack([mesh.route_mask(a)[cell] for a in m["active"]])[q]

    h = pd.read_csv(path / "hydraulics.csv")
    equal(h.forcing_date, np.repeat(days.date.to_numpy(), len(exp.network.start)))
    equal(h.reach, np.tile(np.arange(len(exp.network.start)), len(days)))
    tau = window_stress(
        exp.network, h.shear_pa.to_numpy().reshape(len(days), -1), exp.config.scour_span_m
    )
    theta = shields(tau, exp.bed.host_d50_m)
    scale = scour_scale_m(tau, exp.bed.host_d50_m)
    close(h.theta, theta.ravel(), atol=1e-12)
    close(h.scour_scale_m, scale.ravel(), atol=1e-12)
    scale = scale[:, reach]
    # On day 35 the positive stored cover is the absolute datum for both later windows.
    equal(connected[34], True)
    equal(scale[34], 0)
    equal(scale[70], 0)  # Day 71 precedes the second renewal.
    datum = pop.cover_d35_m.to_numpy()
    equal(datum > 0, True)
    probability = np.ones(len(pop))
    limit = critical_shear(
        pop.diameter_mm.to_numpy() * 0.001, grains.density_kg_m3, nu=grains.kinematic_viscosity_m2_s
    )
    for year in years:
        window = days.source_year.eq(year).to_numpy()
        observed = window & (days.index.to_numpy() >= 1)
        end = np.flatnonzero(window)[-1] + 1
        peak = days.q_m3_s[window].idxmax()
        k = q[peak]
        step = prepare_step(
            mesh,
            *[m[key][k] for key in ("active", "h", "hu", "hv", "tau")],
            m["q"][k],
            grains,
            linear_stress=True,
        )
        flow = step.direction
        mobile = flow.active[cell] & (flow.flux[cell].max(axis=1) > 1e-11)
        mobile &= step.linear.speed[cell] > 0
        ratio = step.linear.stress_at(xy, cell) / limit
        # At these stops peak discharge also maximises scour in each window.
        s = scale[peak]
        equal(s, scale[window].max(axis=0))
        equal(mobile, True)
        equal(restart_rate(ratio) * DAY > 50, True)
        if year != years[0]:
            # P(positive cover at peak) for one fresh unit exponential rank.
            probability *= stay_covered(datum, s)
        for zone in ZONES:
            initial = pop.zone.eq(zone).to_numpy()
            held = initial & pop.held_d105.to_numpy()
            p = probability[initial]
            yield {
                "zone": zone,
                "year": year,
                "end_day": end,
                "peak_q_m3_s": m["q"][k],
                "day2_n": anchors[zone],
                "day35_n": initial.sum(),
                "held_at_end_n": pop.loc[initial, f"held_d{end}"].sum(),
                "conditional_expected_n": p.sum(),
                "conditional_sd_n": np.sqrt((p * (1 - p)).sum()),
                "final_n": held.sum(),
                "final_covered_at_end_n": pop.loc[held, f"cover_d{end}_m"].gt(0).sum(),
                "final_ever_inactive_n": (~connected[observed][:, held]).any(axis=0).sum(),
                "final_peak_no_flow_n": (~mobile[held]).sum(),
                "final_peak_min_shear_ratio": ratio[held].min(),
                "final_max_gravel_shields": theta[window][:, reach[held]].max(),
                "final_peak_median_scour_scale_mm": 1000 * np.median(s[held]),
                "final_zero_scour_scale_n": (s[held] == 0).sum(),
                "all_five_n": pop.loc[held, "in_all_five"].sum(),
            }

    if extra is not None:
        conditional(pop, reach, tau, days, connected, extra)


if __name__ == "__main__":
    additional = OUT / "observations/conditional_cover.csv"
    additional.parent.mkdir(parents=True, exist_ok=True)
    result = pd.DataFrame(check(additional))
    table = pd.read_csv(additional)
    ref = table[table.interpretation == "combined"].groupby("zone").expected_1940_n.sum()
    close(ref, result[result.year == 1940].conditional_expected_n, atol=1e-7)
    print(
        table.groupby(["zone", "interpretation"])[["n", "expected_1939_n", "expected_1940_n"]]
        .sum()
        .round(2)
    )
    dest = OUT / "observations/sequence_physics.csv"
    dest.parent.mkdir(exist_ok=True, parents=True)
    result.to_csv(dest, index=False, float_format="%.12g")
    print(result.round(3).to_string(index=False))
