"""Portable results, with no pickle or server dependency."""

import json
import platform
from dataclasses import asdict, fields
from importlib.metadata import version
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from rasterio.transform import from_origin

from goldflow import geology, terrain
from goldflow.core.models import State
from goldflow.pipeline import Experiment


def write_grid(file: Path, grid, values):
    r = grid.resolution_m
    with rasterio.open(
        file,
        "w",
        driver="GTiff",
        width=len(grid.x),
        height=len(grid.y),
        count=1,
        dtype="float32",
        compress="deflate",
        nodata=np.nan,
        transform=from_origin(grid.x[0] - r / 2, grid.y[0] + r / 2, r, r),
        crs=None if grid.crs == "LOCAL" else grid.crs,
    ) as dst:
        dst.write(values.astype("float32"), 1)
        dst.update_tags(units="m", frame=grid.crs)


def output_folder(folder: str | Path) -> Path:
    """Reserve a non-conflicting result directory for a CLI run."""
    root = Path(folder)
    # Never mix optional exports from different experiments.
    if root.is_dir() and any(root.iterdir()):
        index = 2
        while root.with_name(f"{root.name}-{index}").exists():
            index += 1
        root = root.with_name(f"{root.name}-{index}")
    root.mkdir(parents=True, exist_ok=True)
    return root


def export(exp: Experiment, folder: str | Path) -> Path:
    root = output_folder(folder)
    cfg = exp.config
    g = exp.terrain
    n = exp.network

    def save_json(path, payload):
        path.write_text(
            json.dumps(payload, indent=2, allow_nan=False, default=lambda a: a.tolist()) + "\n"
        )

    save_json(root / "config.json", cfg.model_dump(mode="json"))
    save_json(
        root / "catalogue.json",
        {
            "mode": cfg.project.mode,
            "crs": g.crs,
            "datasets": {k: asdict(v) for k, v in exp.metadata.items()},
            "states": {s.name: s.value for s in State},
            "software": {
                "python": platform.python_version(),
                **{
                    k: version(k)
                    for k in (
                        "goldflow",
                        "numpy",
                        "pandas",
                        "scipy",
                        "rasterio",
                        "pyproj",
                        "shapely",
                    )
                },
            },
        },
    )
    write_grid(root / "terrain.tif", g, g.elevation)
    np.savez_compressed(root / "derivatives.npz", x=g.x, y=g.y, **terrain.derivatives(g))
    network = pd.DataFrame(
        {
            "reach": np.arange(len(n.start)),
            "x0": n.start[:, 0],
            "y0": n.start[:, 1],
            "x1": n.end[:, 0],
            "y1": n.end[:, 1],
            "length_m": n.length_m,
            "downstream": n.downstream,
            "slope": n.slope,
            "width_m": n.width_m,
            "manning_n": n.manning_n,
            "discharge_fraction": n.discharge_fraction,
            "trap": n.trap,
        }
    )
    network.to_csv(root / "network.csv", index=False)
    for i in n.sources:
        pd.DataFrame(terrain.profile(g, n, int(i))).to_csv(root / f"profile_{i}.csv", index=False)
    if exp.geology.holes:
        geology.intervals_frame(exp.geology.holes).to_csv(root / "intervals.csv", index=False)
    if exp.geology.bedrock_m is not None:
        write_grid(root / "bedrock.tif", g, exp.geology.bedrock_m)
    if exp.geology.boundaries:
        save_json(root / "formations.json", {"crs": g.crs, "features": exp.geology.boundaries})
    if exp.survey is not None:
        exp.survey.points.to_csv(root / "survey.csv", index=False)
    exp.summary.to_csv(root / "summary.csv", index=False)
    exp.sorting.to_csv(root / "sorting.csv", index=False)
    if exp.samples is not None:
        exp.samples.to_csv(root / "ensemble.csv", index=False)
        exp.samples.groupby("scenario")[["resting_kg", "mean_distance_m", "exited_kg"]].quantile(
            [0.05, 0.5, 0.95]
        ).rename_axis(["scenario", "quantile"]).to_csv(root / "quantiles.csv")
    for name, case in exp.runs.items():
        out = root / "scenarios" / name
        out.mkdir(parents=True, exist_ok=True)
        f, r = case.field, case.result
        case.accumulation.reaches.to_csv(out / "accumulation.csv", index=False)
        network.assign(
            depth_m=f.depth_m,
            velocity_m_s=f.velocity_m_s,
            discharge_m3_s=f.discharge_m3_s,
            shear_pa=f.shear_pa,
            radius_m=f.radius_m,
            dx=f.direction[:, 0],
            dy=f.direction[:, 1],
        ).to_csv(out / "hydraulics.csv", index=False)
        pd.DataFrame({a.name: getattr(r.particles, a.name) for a in fields(r.particles)}).assign(
            x=r.xy[-1, :, 0], y=r.xy[-1, :, 1]
        ).to_csv(out / "particles.csv", index_label="id")
        np.savez_compressed(out / "trajectories.npz", times_s=r.times_s, xy=r.xy, states=r.states)
        save_json(out / "diagnostics.json", r.diagnostics)
    if cfg.visualization.enabled:
        from goldflow.visualization import render

        (root / "viewer.html").write_text(render(exp))
        if exp.geology.holes or exp.survey is not None:
            geology.cross_section(g, n, exp.geology, exp.survey).write_html(
                root / "section.html", include_plotlyjs=True, auto_open=False
            )
    return root
