"""Self-contained HTML view shared by the CLI and Streamlit."""

import base64
import json
from io import BytesIO
from pathlib import Path

import numpy as np
from PIL import Image

from goldflow.pipeline import Experiment


def _relief(grid):
    z = grid.elevation
    stride = max(1, int(np.ceil(max(z.shape) / 1500)))
    low, high = np.nanmin(z), np.nanmax(z)
    z = z[::stride, ::stride]
    t = np.nan_to_num((z - low) / max(high - low, 1e-9))
    y, x = np.gradient(t) if min(t.shape) > 1 else (np.zeros_like(t), np.zeros_like(t))
    light = np.clip((x + y) * max(t.shape) * 0.08, -0.26, 0.26)
    palette = np.array(
        [[45, 90, 82], [93, 134, 112], [162, 177, 132], [213, 200, 157], [234, 220, 186]]
    )
    rgb = np.stack([np.interp(t, [0, 0.2, 0.5, 0.8, 1], channel) for channel in palette.T], axis=-1)
    # Contours are for orientation. The original raster is exported separately.
    contour = np.exp(-(((np.mod(t * 17 + 0.5, 1) - 0.5) / 0.072) ** 2))
    rgb *= (1 + light - 0.13 * contour)[:, :, None]
    rgb[~np.isfinite(z)] = [235, 238, 233]
    buf = BytesIO()
    Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8)).save(buf, format="PNG")
    return base64.b64encode(buf.getvalue()).decode(), [float(low), float(high)]


def render(exp: Experiment, embedded: bool = False) -> str:
    net, g = exp.network, exp.terrain
    image, limits = _relief(g)
    cfg = exp.config
    cases = []
    for idx, (name, case) in enumerate(exp.runs.items()):
        r, f = case.result, case.field
        # Stable subsample across scenarios. All aggregates use every parcel.
        count = min(cfg.particles.count, 500)
        ids = np.sort(np.random.default_rng(0).choice(cfg.particles.count, count, replace=False))
        xy = r.xy[:, ids, :].round(4)
        cases.append(
            {
                "name": name,
                "summary": exp.summary.iloc[idx].to_dict(),
                "sorting": exp.sorting.query("scenario == @name").to_dict(orient="records"),
                "mass": case.accumulation.reaches.mass_kg.to_numpy(),
                "shear": f.shear_pa,
                "velocity": f.velocity_m_s,
                "depth": f.depth_m,
                "times": r.times_s,
                "xy": xy,
                "states": r.states[:, ids],
                "ids": ids,
                "sizes": r.particles.diameter_m[ids] * 1e3,
            }
        )
    points = []
    units = ""
    if exp.survey is not None:
        survey = exp.survey
        points = survey.points[["x", "y", "value"]].dropna().to_numpy()
        points = points[:: max(1, int(np.ceil(len(points) / 2000)))]
        units = survey.kind + " (" + survey.units + ")"
    data = {
        "image": image,
        "z": limits,
        "box": [g.x[0], g.y[0], g.x[-1], g.y[-1]],
        "start": net.start,
        "end": net.end,
        "width": net.width_m,
        "crs": g.crs,
        "holes": [[h.x, h.y, h.id] for h in exp.geology.holes],
        "boundaries": [f["geometry"] for f in exp.geology.boundaries],
        "points": points,
        "units": units,
        "cases": cases,
        "mode": cfg.project.mode,
        "animated": cfg.visualization.animate_particles,
        "embedded": embedded,
        "project": cfg.project.name,
    }
    safe = json.dumps(
        data, allow_nan=False, default=lambda a: a.tolist(), separators=(",", ":")
    ).replace("<", r"\u003c")
    return Path(__file__).with_name("viewer.html").read_text().replace("__PAYLOAD__", safe)
