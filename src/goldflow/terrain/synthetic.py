"""Designed creek. All distances and heights are synthetic metres."""

import numpy as np
from scipy.ndimage import gaussian_filter
from scipy.spatial import cKDTree

from goldflow.core.models import DrainageNetwork, TerrainModel


def synthetic() -> tuple[TerrainModel, DrainageNetwork]:
    """Generate a surveyed-style reach network and a matching synthetic valley DEM."""
    a = np.arange(51) * 10.0
    main = np.column_stack([a, 122 + 40 * np.sin(a * np.pi / 115) + 8 * np.sin(a * np.pi / 57.5)])
    junction = 23
    b = np.linspace(178, 0, 19)
    tributary = np.column_stack([230 - 0.42 * b + 10 * np.sin(b * np.pi / 85), 122 + b])
    tributary[-1] = main[junction]
    start = np.vstack([main[:-1], tributary[:-1]])
    end = np.vstack([main[1:], tributary[1:]])
    k = np.arange(len(start))
    downstream = k + 1
    downstream[49] = -1
    downstream[-1] = junction
    # Shorter, wider pool segments alternate with steep, coarse riffles.
    slope = 0.007 + 0.0059 * np.cos(k * 0.49) + 0.0004 * np.sin(k * 0.7)
    width = 9 + 2.7 * np.sin(k * 0.61 - 1.5) + np.where(k < junction, 0, 2.0)
    width[50:] *= 0.66
    trap = np.clip((0.008 - slope) / 0.008, 0, 1) * 0.75 + 0.1
    roughness = 0.032 + 0.006 * np.cos(k * 0.83) + 0.011 * trap
    q = np.select([k < junction, k >= 50], [0.75, 0.25], default=1.0)
    network = DrainageNetwork(start, end, downstream, slope, width, roughness, q, trap)

    # Integrate the prescribed energy gradients upstream from a common base level.
    drop = slope * network.length_m
    z_start = np.empty_like(drop)
    z_start[:50] = 100 + np.cumsum(drop[:50][::-1])[::-1]
    z_start[50:] = z_start[junction] + np.cumsum(drop[50:][::-1])[::-1]
    # Densify to subpixel stationing before projecting DEM cells onto the channel.
    offset = np.arange(80) / 80
    line = start[:, None, :] + offset[None, :, None] * (end - start)[:, None, :]
    line = np.vstack([line.reshape(-1, 2), main[-1]])
    x = np.arange(501, dtype=float)
    y = np.arange(300, -1, -1, dtype=float)
    xx, yy = np.meshgrid(x, y)
    dist, index = cKDTree(line).query(np.stack([xx, yy], axis=-1))
    edge = np.where(index == len(line) - 1, 49, index // 80)
    fraction = np.where(index == len(line) - 1, 1, (index % 80) / 80)
    z = z_start[edge] - fraction * drop[edge]
    radius = 2 * dist / width[edge]
    # Trough, banks, sloping valley sides and offset gravel lenses.
    z += 0.85 * np.minimum(radius, 1) ** 2 + 0.16 * np.maximum(dist - width[edge] / 2, 0)
    bars = np.exp(-(((radius - 0.67) / 0.24) ** 2)) * np.cos((edge + fraction) * 0.42) ** 8
    z += 0.38 * bars * (yy > line[index, 1])
    # Smooth the nearest-reach seams away from the channel, retaining bars and banks.
    # Broad deterministic undulations give the floodplain some transverse relief.
    transition = np.clip((dist - 7) / 18, 0, 1)
    hills = gaussian_filter(z, sigma=9) + 0.85 * np.sin(xx / 29 + yy / 30) * np.cos(yy / 27)
    z += transition * (hills - z)
    return TerrainModel(x, y, z, "LOCAL", 1.0), network
