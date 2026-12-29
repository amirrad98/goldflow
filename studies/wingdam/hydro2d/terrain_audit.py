"""Read-only, geometric DEM checks for the Wingdam 2-D mesh. No flow calculations."""

from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
import shapely as shp
from rasterio.features import geometry_mask
from scipy.ndimage import binary_erosion, label, map_coordinates

DATA = Path(__file__).resolve().parents[1] / "derived"


def screen(mask, station, residual, length, core):
    """Test raster connectivity below a longitudinally varying terrain threshold."""
    edges = (~binary_erosion(mask))[mask] & (station > 2) & (station < length - 2)
    inlet = core[mask] & (station < 2)
    outlet = core[mask] & (station > length - 2)
    passed = np.zeros_like(mask)

    def connected(h):
        passed[mask] = residual <= h
        component = label(passed)[0][mask]
        through = np.intersect1d(component[inlet], component[outlet])
        return np.isin(component, through[through > 0])

    # The relative threshold changes the path only when it reaches another cell.
    order = np.argsort(residual)
    lo, hi = -1, len(order) - 1
    if not connected(residual[order[hi]]).any():
        raise ValueError("No through path even with every cell active")
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if connected(residual[order[mid]]).any():
            hi = mid
        else:
            lo = mid
    i = order[hi]
    print(f"First through path at +{residual[i]:.4f} m near station {station[i]:.1f} m")
    for h in (0.25, 0.50, 0.75, 1.0, 1.5):
        contact = connected(h) & edges
        bins = np.unique(np.floor(station[contact] / 100).astype(int))
        print(f"+{h:.2f} m: {contact.sum()} of {edges.sum()} lateral cells, 100 m bins {bins}")


def audit():
    df = pd.read_csv(DATA / "network.csv")
    xy = np.vstack((df[["x0", "y0"]].to_numpy(), df[["x1", "y1"]].iloc[-1].to_numpy()))
    route = shp.LineString(xy)
    m = np.r_[0.0, df.station_end_m]
    z0 = np.r_[df.smoothed_z0_m, df.smoothed_z1_m.iloc[-1]]
    if not route.is_simple or not np.allclose(
        np.diff(m), np.linalg.norm(np.diff(xy, axis=0), axis=1)
    ):
        raise ValueError("Check stationing")
    with rasterio.open(DATA / "elevation.tif") as src:
        transform, shape = src.transform, src.shape
        bounds = shp.box(*src.bounds)
        if src.crs.to_epsg() != 3157 or src.res != (1.0, 1.0):
            raise ValueError("Expected 1 m Wingdam grid")
        z = src.read(1, masked=True).astype(float).filled(np.nan)
    grids = {"elevation": z}
    for key in ("ground_returns", "total_returns"):
        with rasterio.open(DATA / f"{key}.tif") as src:
            if src.transform != transform or src.shape != shape or src.crs.to_epsg() != 3157:
                raise ValueError("Mismatched return-count grid")
            grids[key] = src.read(1, masked=True).astype(float).filled(np.nan)

    def sample(points):
        col, row = (~transform) * (points[:, 0], points[:, 1])
        return map_coordinates(z, [row - 0.5, col - 0.5], order=1, cval=np.nan)

    print(f"Length {route.length:.3f} m, smoothed fall {z0[0] - z0[-1]:.3f} m")
    st = np.linspace(0, route.length, round(route.length) + 1)
    centre = sample(shp.get_coordinates(shp.line_interpolate_point(route, st)))
    rise = centre - np.minimum.accumulate(centre)
    print(f"Maximum centre rebound {rise.max():.3f} m near {st[rise.argmax()]:.1f} m")
    # Compare original route ends with a 25 m inlet extension and a 16 m outlet extension.
    tangent = np.diff(xy, axis=0) / df.length_m.to_numpy()[:, None]
    start, end = xy[0] - 25 * tangent[0], xy[-1] + 16 * tangent[-1]
    corridor = shp.LineString(np.vstack((start, xy, end))).buffer(60, cap_style="flat")
    window = shp.box(*np.add(bounds.bounds, [1, 1, -1, -1]))
    clipped = corridor.intersection(window).simplify(2.0)
    inside = geometry_mask([clipped], shape, transform, invert=True)
    print(
        f"Extended footprint: clip removes {corridor.difference(window).area:.1f} m² before simplification"
    )
    print(f"Extended footprint: missing elevations {(~np.isfinite(z[inside])).sum()}")
    for i, pad in [(0, 0), (-1, 0), (0, -25), (-1, 16)]:
        v = tangent[i]
        normal = np.array([-v[1], v[0]])
        offsets = np.linspace(-60, 60, 481)
        pts = xy[i] + pad * v + offsets[:, None] * normal
        elev = sample(pts)
        if pad:
            elev[~shp.dwithin(clipped, shp.points(pts), 1e-5)] = np.nan
        reference = z0[i] - pad * df.slope.iloc[i]
        print(f"Station {m[i] + pad:.1f} m. Reference {reference:.3f} m")
        print(f"Minimum {np.nanmin(elev):.3f} m at offset {offsets[np.nanargmin(elev)]:.2f} m")
        for h in (0.25, 0.35, 1.0, 1.5):
            active = offsets[elev <= reference + h]
            print(
                f"Offsets at +{h} m",
                [
                    (float(p[0]), float(p[-1]))
                    for p in np.split(active, np.where(np.diff(active) > 0.25)[0] + 1)
                    if len(p)
                ],
            )

    masks = {}
    for radius in (3, 30, 60):
        polygon = route.buffer(radius, cap_style="flat", quad_segs=8)
        masks[radius] = geometry_mask([polygon], shape, transform, invert=True)
        print(
            f"±{radius} m, {masks[radius].sum()} cells, DEM edge clearance {polygon.distance(bounds.boundary):.3f} m"
        )
        for key, a in grids.items():
            values = a[masks[radius]]
            print(
                key,
                "missing",
                np.isnan(values).sum(),
                "zeros",
                (values == 0).sum(),
                "median",
                np.nanmedian(values),
            )
        if not bounds.covers(polygon) or not np.isfinite(z[masks[radius]]).all():
            raise ValueError("Incomplete DEM coverage")
    band = masks[30] & ~masks[3]
    print("Outer band median returns", np.median(grids["total_returns"][band]))
    row, col = np.where(masks[60])
    x, y = transform * (col + 0.5, row + 0.5)
    station = shp.line_locate_point(route, shp.points(x, y))
    residual = z[row, col] - np.interp(station, m, z0)
    for radius in (30, 60):
        print(f"±{radius} m connectivity")
        mask = masks[radius]
        take = mask[row, col]
        screen(mask, station[take], residual[take], route.length, masks[3])


if __name__ == "__main__":
    audit()
