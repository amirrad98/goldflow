"""Conservative directions for a fixed-bed, no-lateral-dispersion sensitivity test.

Input momentum samples are cell centroids, not the hydrodynamic solver's face fluxes.
Reconstruct the nearest locally conservative face fluxes and report the corrections.
"""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve


@dataclass
class DirectionField:
    active: np.ndarray
    unit: np.ndarray
    flux: np.ndarray
    inlet: np.ndarray
    diagnostics: dict


class Triangles:
    """CCW triangles, with cell edge j from vertex j to j+1. All coordinates in metres."""

    def __init__(self, xy, cells, upstream, downstream):
        xy, cells = np.asarray(xy, float), np.asarray(cells)
        n = len(cells)
        if (
            cells.shape != (n, 3)
            or n == 0
            or cells.dtype.kind not in "iu"
            or xy.ndim != 2
            or xy.shape[1] != 2
            or not np.isfinite(xy).all()
            or cells.min() < 0
            or cells.max() >= len(xy)
        ):
            raise ValueError("Invalid triangle mesh")
        self.cells = cells
        self.v = xy[cells]
        self.centres = self.v.mean(axis=1)
        delta = np.roll(self.v, -1, axis=1) - self.v
        self.normal = delta[:, :, ::-1] * [1.0, -1.0]
        det = np.linalg.det(self.normal[:, :2])
        if (det <= 0).any():
            raise ValueError("Orient nondegenerate triangles counter-clockwise")
        self.area = 0.5 * det
        self.inverse = np.linalg.inv(self.normal[:, :2])
        self.up, self.down = np.asarray(upstream, bool), np.asarray(downstream, bool)
        if self.up.shape != (n,) or self.down.shape != (n,) or (self.up & self.down).any():
            raise ValueError("Require disjoint upstream and downstream cell masks")
        self.inside = ~(self.up | self.down)
        a, b = cells.ravel(), np.roll(cells, -1, axis=1).ravel()
        keys = np.minimum(a, b).astype("int64") * len(xy) + np.maximum(a, b)
        order = np.argsort(keys)
        pairs = np.flatnonzero(np.diff(keys[order]) == 0)
        i, j = order[pairs], order[pairs + 1]
        if np.any(np.diff(pairs) == 1) or np.any(a[i] != b[j]):
            raise ValueError("Non-manifold or inconsistently oriented faces")
        self.left, self.right = i, j
        adjacency = np.full(n * 3, -1, dtype=np.int32)
        adjacency[i], adjacency[j] = j // 3, i // 3
        self.next = adjacency.reshape(n, 3)

    def share_stress(self, stress, active):
        """One bounded smoothing pass for testing dependence on cell-centred shear.

        Split each cell into three equal-area shares. Replace both shares on
        each interior wet edge by their area-weighted mean. Boundaries keep
        their own values. The integral of the stress magnitude is preserved.
        """
        tau, wet = np.asarray(stress, float), np.asarray(active, bool)
        if (
            wet.shape != self.area.shape
            or tau.shape != wet.shape
            or not np.all(np.isfinite(tau[wet]) & (tau[wet] >= 0))
        ):
            raise ValueError("Require one finite nonnegative stress per wet cell")
        x = np.repeat(np.where(wet, tau, 0), 3)
        a, b = self.left // 3, self.right // 3
        ok = wet[a] & wet[b]
        a, b = a[ok], b[ok]
        mean = (self.area[a] * tau[a] + self.area[b] * tau[b]) / (self.area[a] + self.area[b])
        x[self.left[ok]] = x[self.right[ok]] = mean
        return x.reshape(-1, 3).mean(axis=1)

    def vertex_stress(self, stress, active):
        """Mass-lumped projection of wet cell means onto continuous linear triangles.

        A node receives A/3 of each incident wet cell's area and stress integral.
        Dry cells supply neither weight nor stress. The returned array holds the
        three nodal stresses per triangle in vertex order, with zero on dry cells.
        """
        tau, wet = np.asarray(stress, float), np.asarray(active, bool)
        if (
            wet.shape != self.area.shape
            or tau.shape != wet.shape
            or not np.all(np.isfinite(tau[wet]) & (tau[wet] >= 0))
        ):
            raise ValueError("Require one finite nonnegative stress per wet cell")
        nodes = self.cells[wet].ravel()
        area = self.area[wet] / 3
        denominator = np.bincount(nodes, np.repeat(area, 3))
        total = np.bincount(nodes, np.repeat(area * tau[wet], 3))
        values = np.zeros_like(denominator, dtype=float)
        np.divide(total, denominator, where=denominator > 0, out=values)
        result = np.zeros_like(self.normal[:, :, 0])
        result[wet] = values[self.cells[wet]]
        return result

    def _corridor(self, wet):
        """Wet interior component and the faces that meet each end cut."""
        n = len(self.v)
        if wet.shape != (n,):
            raise ValueError("Require one wet flag per triangle")
        valid = wet & self.inside
        # Exclude dead-end components separated from the main channel by the end cuts.
        a, b = self.left // 3, self.right // 3
        pair = valid[a] & valid[b]
        adj = coo_matrix((np.ones(pair.sum(), np.int8), (a[pair], b[pair])), shape=(n, n))
        _, labels = connected_components(adj, directed=False)
        outside = self.next
        at_cut = (outside >= 0) & wet[outside]
        up = at_cut & self.up[outside]
        down = at_cut & self.down[outside]
        through = np.intersect1d(labels[valid & up.any(axis=1)], labels[valid & down.any(axis=1)])
        if len(through) != 1:
            raise ValueError("Require one connected corridor joining the two cuts")
        keep = valid & (labels == through[0])
        return keep, up, down

    def route_mask(self, active):
        """Cells reachable within the two model cuts, also used for exposure checks."""
        return self._corridor(np.asarray(active, bool))[0]

    def project(self, active, h, hu, hv, q):
        """Balance the prescribed streamflow across wet-cell faces by weighted least squares."""
        n = len(self.v)
        wet = np.asarray(active, bool)
        h = np.asarray(h, float)
        m = np.column_stack([hu, hv]).astype(float)
        if (
            wet.shape != (n,)
            or m.shape != (n, 2)
            or h.shape != (n,)
            or not np.isfinite(h).all()
            or not np.isfinite(m).all()
            or np.any(h[wet] <= 0)
            or not np.isfinite(q)
            or q <= 0
        ):
            raise ValueError("Check wet mask, depths, discharge and momentum")
        keep, up, down = self._corridor(wet)
        a, b = self.left // 3, self.right // 3
        outside = self.next
        i, j = self.left[keep[a] & keep[b]], self.right[keep[a] & keep[b]]
        a, b = i // 3, j // 3
        normal = self.normal.reshape((-1, 2))[i]
        flux = np.zeros((n, 3))
        for end, sign in ((up, -1), (down, 1)):
            c, e = np.nonzero(keep[:, None] & end)
            y = (m[c] + m[outside[c, e]]) / 2
            f = np.maximum(sign * (self.normal[c, e] * y).sum(axis=1), 0.0)
            if f.sum() <= 0:
                raise ValueError("No forward discharge across cut")
            flux[c, e] = sign * q * f / f.sum()
        inlet = np.flatnonzero(flux.ravel() < 0)
        # B maps one signed flux per interior edge to net cell outflow.
        number = np.cumsum(keep) - 1
        indices = np.arange(len(a))
        B = coo_matrix(
            (np.repeat([1.0, -1.0], len(a)), (number[np.r_[a, b]], np.tile(indices, 2))),
            shape=(keep.sum(), len(a)),
        ).tocsr()
        f0 = (normal * (m[a] + m[b]) / 2).sum(axis=1)
        conductance = (
            (2 * h[a] * h[b] / (h[a] + h[b]))
            * np.linalg.norm(normal, axis=1)
            / np.linalg.norm(self.centres[a] - self.centres[b], axis=1)
        )
        residual = B @ f0 + flux[keep].sum(axis=1)
        lap = (B @ diags(conductance) @ B.T).tocsc()
        phi = np.zeros(len(residual))
        phi[1:] = spsolve(lap[1:, 1:], residual[1:])
        f = f0 - conductance * (B.T @ phi)
        flux.ravel()[i], flux.ravel()[j] = f, -f
        imbalance = np.max(np.abs(flux.sum(axis=1)))
        if not np.isfinite(flux).all() or imbalance > q * 1e-8:
            raise ArithmeticError("Local discharge projection failed")
        # On a triangle, three balanced face discharges imply a constant vector.
        vector = np.einsum("ijk,ik->ij", self.inverse, flux[:, :2])
        speed = np.linalg.norm(vector, axis=1)
        unit = np.divide(
            vector, speed[:, None], out=np.zeros_like(vector), where=speed[:, None] > 0
        )
        norm = np.linalg.norm(m[keep])
        if not norm:
            raise ValueError("Empty streamflow")
        stats = {
            "q_m3_s": q,
            "interior_wet_cells": int((wet & self.inside).sum()),
            "connected": int(keep.sum()),
            "inflow_m3_s": -flux[up].sum(),
            "outflow_m3_s": flux[down].sum(),
            "max_cell_residual_m3_s": imbalance,
            "face_relative_l2": np.linalg.norm(f - f0) / np.linalg.norm(f0)
            if np.any(f0)
            else np.nan,
            "vector_relative_l2": np.linalg.norm((vector - m)[keep]) / norm,
            "reversed_fraction": float(((vector[keep] * m[keep]).sum(axis=1) < 0).mean()),
        }
        return DirectionField(keep, unit, flux, inlet, stats)
