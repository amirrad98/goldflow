"""Area-conserving projection of aligned raster cell values onto triangles."""

import numpy as np
import shapely


def triangle_means(triangles, transform, rasters, *, batch=1024):
    """Integrate piecewise-constant pixels over triangles in the raster's CRS.

    Each input layer must use the same transform and have shape (rows, columns).
    Missing values are errors on any positive overlap. Raster values are intensive
    (e.g. elevation, or a 0/1 presence mask giving the area fraction supported).
    """
    vertices = np.asarray(triangles, dtype=float)
    if (
        vertices.ndim != 3
        or vertices.shape[1:] != (3, 2)
        or not len(vertices)
        or not np.isfinite(vertices).all()
        or batch <= 0
    ):
        raise ValueError("Expected finite vertices for nonempty triangles")
    fields = [np.ma.asarray(a, dtype=float).filled(np.nan) for a in rasters]
    if not fields or fields[0].ndim != 2 or any(a.shape != fields[0].shape for a in fields):
        raise ValueError("Supply aligned two-dimensional rasters")
    height, width = fields[0].shape
    inv = ~transform
    x, y = vertices[:, :, 0], vertices[:, :, 1]
    uv = np.stack((inv.a * x + inv.b * y + inv.c, inv.d * x + inv.e * y + inv.f), axis=-1)
    # Roundoff in translated or rotated map coordinates can place an exact
    # grid edge a few billionths of a pixel outside the grid in UTM.
    magnitude = np.stack(
        (
            abs(inv.a * x) + abs(inv.b * y) + abs(inv.c),
            abs(inv.d * x) + abs(inv.e * y) + abs(inv.f),
        ),
        axis=-1,
    )
    edge = np.rint(uv)
    uv = np.where(np.abs(uv - edge) <= 4 * np.spacing(np.maximum(1, magnitude)), edge, uv)
    if np.any(uv < 0) or np.any(uv > (width, height)):
        raise ValueError("A triangle extends outside raster support")
    means = np.empty((len(uv), len(fields)))
    for first in range(0, len(uv), batch):
        tri = uv[first : first + batch]
        polys = shapely.polygons(tri)
        areas = shapely.area(polys)
        if (areas <= 0).any():
            raise ValueError("Degenerate triangle")
        lo = np.floor(tri.min(axis=1)).astype(int)
        size = np.ceil(tri.max(axis=1)).astype(int) - lo
        count = np.prod(size, axis=1)
        idx = np.repeat(np.arange(len(tri)), count)
        offset = np.arange(len(idx)) - (count.cumsum() - count)[idx]
        y, x = np.divmod(offset, size[idx, 0])
        x += lo[idx, 0]
        y += lo[idx, 1]
        pixels = shapely.box(x, y, x + 1, y + 1)
        overlap = shapely.area(shapely.intersection(polys[idx], pixels))
        hit = overlap > 0
        i, w = idx[hit], overlap[hit]
        np.testing.assert_allclose(
            np.bincount(i, w, minlength=len(tri)), areas, rtol=1e-9, atol=1e-10
        )
        for k, layer in enumerate(fields):
            values = layer[y[hit], x[hit]]
            if not np.isfinite(values).all():
                raise ValueError("Missing raster data under a triangle")
            means[first : first + len(tri), k] = (
                np.bincount(i, w * values, minlength=len(tri)) / areas
            )
    return means
