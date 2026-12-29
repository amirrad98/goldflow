"""Independent hydraulic checks at the two 1987 measured main-stem flow/temperature pairs.

These are spot discharges, not a time series. Never add them to a daily flood record.
"""

import argparse

import numpy as np
import pandas as pd
from water_fields import CACHE, HERE, OUT, collect, key, run

from goldflow.cycles import load_experiment

TARGET = OUT / "june1987"


# June 16, 1987. B. Godin (1988), Table 2, p. 7 of the federal scan.
# Station 1 is on Everton Creek and 4 has no discharge. Neither is a main-stem pair.
def stations():
    table = pd.read_csv(HERE / "gauging/field.csv")
    selected = table[(table.watercourse == "Lightning Creek") & table.q_m3_s.notna()]
    assert selected.date.eq("1987-06-16").all() and selected.position.eq("center").all()
    np.testing.assert_array_equal(selected.site, [2, 3])
    pairs = {r.site: (r.q_m3_s, r.temperature_c) for r in selected.itertuples()}
    if pairs != {2: (3.95, 9.5), 3: (4.70, 11.0)}:
        raise ValueError("Check cited table against model inputs")
    return pairs


PAIRS = stations()
SURFACES = ("area", "relief")


def temperatures():
    from iapws import IAPWS95

    rows = []
    for site, (q, c) in PAIRS.items():
        water = IAPWS95(T=273.15 + c, P=0.1)
        assert water.phase == "Liquid"
        np.testing.assert_allclose(water.nu, water.mu / water.rho, rtol=1e-12)
        rows.append(
            {
                "site": site,
                "date": "1987-06-16",
                "q_m3_s": q,
                "temperature_c": c,
                "pressure_MPa": 0.1,
                "rho_kg_m3": water.rho,
                "mu_Pa_s": water.mu,
                "nu_m2_s": water.nu,
            }
        )
    pd.DataFrame(rows).to_csv(HERE / "temperature/june1987.csv", index=False)


def solve(only, threads):
    exp = load_experiment(HERE / "replay.yaml")
    for surface in [only] if only else SURFACES:
        d = CACHE / "visit" / surface
        d.mkdir(parents=True, exist_ok=True)
        with np.load((CACHE if surface == "area" else CACHE / "relief") / "mesh.npz") as src:
            mesh = dict(src)
        file = d / "mesh.npz"
        if file.exists():
            with np.load(file) as f:
                for k, v in mesh.items():
                    np.testing.assert_array_equal(f[k], v)
        else:
            np.savez_compressed(file, **mesh)
        for station, (q, t) in PAIRS.items():
            path = d / key(q)
            if path.with_suffix(".npz").exists() and path.with_suffix(".csv").exists():
                with np.load(path.with_suffix(".npz")) as f:
                    np.testing.assert_allclose(f["z"], mesh["z"], rtol=0, atol=1e-9)
                    assert f["q"] == q
                continue
            print("Starting", surface, station, q, t, flush=True)
            run(mesh, exp, q, 0, "DE1", threads, 10800, 120, path, check=True)


def export():
    exp = load_experiment(HERE / "replay.yaml")
    for surface in SURFACES:
        d = CACHE / "visit" / surface
        with np.load(d / "mesh.npz") as f:
            for q, _ in PAIRS.values():
                with np.load(d / (key(q) + ".npz")) as source:
                    np.testing.assert_allclose(source["z"], f["z"], rtol=0, atol=1e-9)
        table, audit = collect(d, exp, [q for q, t in PAIRS.values()], TARGET, surface)
        table.to_csv(
            TARGET / f"{surface}.csv", index=False, float_format="%.12g", lineterminator="\n"
        )
        print(surface, audit[["q_m3_s", "peak_abs_error_m3", "max_q_error_pct"]])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["solve", "export", "temperatures"])
    p.add_argument("--surface", choices=SURFACES)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    if args.mode == "solve":
        solve(args.surface, args.threads)
    elif args.mode == "temperatures":
        temperatures()
    else:
        export()
