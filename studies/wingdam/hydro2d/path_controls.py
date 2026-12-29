"""Repeat bed and hydraulic tests on the triangles, retaining ID-level grid examples."""

import argparse
import hashlib
import json
from dataclasses import replace
from pathlib import Path

import pandas as pd

if __package__:
    from .routes import (
        OUT,
        ROOT,
        by_zone,
        load_experiment,
        residents,
        save_reference,
        save_residents,
        summarize,
        trajectories,
    )
else:
    from routes import (
        OUT,
        ROOT,
        by_zone,
        load_experiment,
        residents,
        save_reference,
        save_residents,
        summarize,
        trajectories,
    )


def run(root: Path = OUT, *, resume=False, grid=None, linear=False):
    base = load_experiment(ROOT / "cycles.yaml")
    host = pd.read_csv(base.config.host_profile)
    cases = {
        "paths_closed": replace(base, bed=base.bed.model_copy(update={"open_fraction": 0.0})),
        "paths_quarter": replace(base, bed=base.bed.model_copy(update={"open_fraction": 0.25})),
        "paths_mineral": replace(
            base, bed=base.bed.model_copy(update={"host_d50_m": tuple(host.mineral_m)})
        ),
        "paths_fixed": replace(
            base, config=base.config.model_copy(update={"refresh_between_blocks": False})
        ),
        "paths_filter": base,
    }
    archive = root / "flow/cells.npz"
    out = root / "paths" / (grid or "controls")
    if grid:
        archive = root / "flow" / (grid + "_cells.npz")
        cfg = base.config.model_copy(update={"hydraulic_file": ROOT / "hydro2d" / (grid + ".csv")})
        base = replace(base, config=cfg)
        cases = {"paths_" + grid: base}
    if linear:
        variant = "linear" if not grid else "linear_" + grid
        cases = {"paths_" + variant: base}
        out = root / "paths" / variant
    out.mkdir(parents=True, exist_ok=True)
    token = hashlib.sha256()
    for file in (
        archive,
        ROOT / "cycles.yaml",
        base.config.base_config,
        base.config.hydraulic_file,
        base.config.daily_file,
        base.config.host_profile,
        ROOT / "derived/network.csv",
        Path(__file__),
        ROOT / "hydro2d/routes.py",
        ROOT / "scripts/floods.py",
        *sorted((ROOT.parents[1] / "src/goldflow").rglob("*.py")),
    ):
        token.update(file.read_bytes())
    checkpoints = ROOT / "tmp" / "path_checks" / token.hexdigest()
    checkpoints.mkdir(exist_ok=True, parents=True)
    summaries = []
    zones = []
    for key, trial in cases.items():
        subset = []
        parts = []
        inventory = []
        # Only resume a grid where the example trajectory still exists.
        logs = (
            "trajectories.npz",
            "by_reach.csv",
            "daily.csv",
            "sizes.csv",
            "zones.csv",
            "segments.csv",
        )
        if resume and (not (grid or linear) or all((out / k).is_file() for k in logs)):
            for j in range(16):
                path = checkpoints / f"{key}_{j}.json"
                if not path.is_file():
                    break
                record = json.loads(path.read_text())
                subset.append(record["summary"])
                parts.append(pd.DataFrame(record["zones"]))
                if grid or linear:
                    inventory.append(pd.DataFrame(record["residents"]))
        for seed, planar, run in trajectories(
            trial,
            archive,
            out,
            16,
            start_at=len(subset),
            smooth_stress=key == "paths_filter",
            linear_stress=linear,
        ):
            if not subset and (grid or linear):
                save_reference(out, planar, run)
            result = summarize(run, seed)
            result["scenario"] = key
            z = by_zone(run).assign(seed=seed, scenario=key)
            for day in (28, 35, 105):
                if result[f"persistent_d{day}_n"] != z[f"same_d{day}_n"].sum():
                    raise ArithmeticError("Zone aggregation mismatch")
            print(key, seed, result["persistent_d35_n"], result["persistent_d105_n"], flush=True)
            path = checkpoints / f"{key}_{len(subset)}.json"
            cache = path.with_suffix(".tmp")
            record = {"summary": result, "zones": z.to_dict("list")}
            if grid or linear:
                inventory.append(residents(seed, planar, run))
                record["residents"] = inventory[-1].to_dict("list")
            cache.write_text(json.dumps(record, default=lambda v: v.item()))
            cache.replace(path)
            subset.append(result)
            parts.append(z)
        summary = pd.DataFrame(subset)
        panel = pd.concat(parts)
        summaries.append(summary)
        zones.append(panel)
        if grid or linear:
            save_residents(out, inventory)
    pd.concat(summaries).to_csv(out / "trials.csv", index=False)
    pd.concat(zones).to_csv(out / "zone_trials.csv", index=False)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--grid", choices=("cut", "coarse", "fine"))
    p.add_argument(
        "--resume", action="store_true", help="Reuse matching partial results from this computation"
    )
    p.add_argument(
        "--linear",
        action="store_true",
        help="Reconstruct continuous wet-cell stresses and stop at the threshold contour",
    )
    args = p.parse_args()
    run(resume=args.resume, grid=args.grid, linear=args.linear)
