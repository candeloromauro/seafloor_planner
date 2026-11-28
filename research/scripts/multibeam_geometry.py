"""Straight-ray, bilinear-terrain geometry for an exploratory multibeam screen.

This is a geometric beam model, not acoustic propagation, bottom detection or
product uncertainty. Beam widths are full angular -3 dB widths. Missing terrain
terminates a ray as unknown before any farther intersection can earn credit.
"""

import numpy as np
import shapely


HIT, UNKNOWN, NO_HIT, BELOW = 1, 0, -1, -2


class RayTerrain:
    def __init__(self, terrain):
        self.z, self.a = terrain.z, terrain.affine
        self.valid = terrain.valid[:-1, :-1] & terrain.valid[1:, :-1] & terrain.valid[:-1, 1:] & terrain.valid[1:, 1:]
        # All four valid samples alone are insufficient at a concave boundary.
        # Require the entire interpolation cell to belong to the support AOI.
        x, y = terrain.x[:-1, :-1], terrain.y[:-1, :-1]
        boxes = shapely.box(x, y+self.a.e, x+self.a.a, y)
        self.valid &= shapely.covers(terrain.area, boxes)

    def cells(self, xy):
        u = (xy[:, 0]-self.a.c)/self.a.a-.5
        v = (xy[:, 1]-self.a.f)/self.a.e-.5
        j, i = np.floor(u).astype(int), np.floor(v).astype(int)
        in_grid = (i >= 0) & (j >= 0) & (i < self.valid.shape[0]) & (j < self.valid.shape[1])
        safe_i, safe_j = np.clip(i, 0, self.valid.shape[0]-1), np.clip(j, 0, self.valid.shape[1]-1)
        ok = in_grid & self.valid[safe_i, safe_j]
        return safe_i, safe_j, u-j, v-i, ok

    def values(self, xy):
        i, j, u, v, ok = self.cells(np.asarray(xy))
        a, b, c, d = self.z[i, j], self.z[i, j+1], self.z[i+1, j], self.z[i+1, j+1]
        z = a*(1-u)*(1-v)+b*u*(1-v)+c*(1-u)*v+d*u*v
        gx, gy = ((b-a)*(1-v)+(d-c)*v)/self.a.a, ((c-a)*(1-u)+(d-b)*u)/self.a.e
        normal = np.column_stack((-gx, -gy, np.ones(len(i))))
        normal /= np.linalg.norm(normal, axis=1)[:, None]
        z[~ok], normal[~ok] = np.nan, np.nan
        return z, normal, ok

    def trace(self, origins, directions, maximum):
        """First root in each crossed cell, with exact quadratic interpolation.

        The cell traversal is vectorized, but the underlying ray/surface test
        matches Terrain.first_hit. Unlike that scalar gate resolver, this stops
        at the first hit: unsupported terrain beyond a hit is irrelevant.
        """
        p, d = np.asarray(origins, float), np.asarray(directions, float)
        if not np.isfinite(p).all() or not np.isfinite(d).all() or not np.allclose(np.linalg.norm(d, axis=1), 1):
            raise ValueError("Ray origins must be finite and directions normalized")
        n = len(p)
        status, ranges = np.full(n, UNKNOWN), np.full(n, np.nan)
        t = np.zeros(n)
        alive = np.ones(n, bool)
        velocity = d[:, :2]/np.array([self.a.a, self.a.e])
        limit = int(np.ceil(maximum*np.max(np.sum(np.abs(velocity), axis=1))))+5
        for _ in range(limit):
            ids = np.flatnonzero(alive)
            if not len(ids):
                break
            xy = p[ids, :2]+t[ids, None]*d[ids, :2]
            i, j, u, v, ok = self.cells(xy)
            alive[ids[~ok]] = False
            ids, i, j, u, v = ids[ok], i[ok], j[ok], u[ok], v[ok]
            if not len(ids):
                continue
            vel = velocity[ids]
            local = np.column_stack((u, v))
            distances = np.where(vel > 0, 1-local, -local)
            dt = np.full_like(vel, np.inf)
            np.divide(distances, vel, out=dt, where=np.abs(vel) > 1e-14)
            right = np.minimum(t[ids]+np.min(dt, axis=1), maximum)
            width = np.maximum(0, right-t[ids])
            za, zb, zc, zd = self.z[i, j], self.z[i, j+1], self.z[i+1, j], self.z[i+1, j+1]
            def clearance(delta):
                uu, vv = u+vel[:, 0]*delta, v+vel[:, 1]*delta
                height = za*(1-uu)*(1-vv)+zb*uu*(1-vv)+zc*(1-uu)*vv+zd*uu*vv
                return p[ids, 2]+(t[ids]+delta)*d[ids, 2]-height
            c0, cm, c1 = clearance(0), clearance(width/2), clearance(width)
            below = (t[ids] == 0) & (c0 <= 0)
            status[ids[below]], alive[ids[below]] = BELOW, False
            aa, bb = 2*(c1+c0-2*cm), c1-c0-2*(c1+c0-2*cm)
            roots = np.full((len(ids), 2), np.inf)
            linear = np.abs(aa) < 1e-11
            np.divide(-c0, bb, out=roots[:, 0], where=linear & (np.abs(bb) > 1e-12))
            disc = bb*bb-4*aa*c0
            quadratic = ~linear & (disc >= 0)
            # Stable quadratic formula avoids losing a small near-cell-edge root.
            q = -.5*(bb+np.copysign(np.sqrt(np.maximum(0, disc)), bb))
            np.divide(q, aa, out=roots[:, 0], where=quadratic)
            np.divide(c0, q, out=roots[:, 1], where=quadratic & (np.abs(q) > 1e-20))
            roots[(roots < -1e-8) | (roots > 1+1e-8)] = np.inf
            first = roots.min(axis=1)
            found = np.isfinite(first) & ~below
            ranges[ids[found]] = t[ids[found]]+np.clip(first[found], 0, 1)*width[found]
            status[ids[found]], alive[ids[found]] = HIT, False
            exhausted = ~found & ~below & (right >= maximum-1e-10)
            status[ids[exhausted]], alive[ids[exhausted]] = NO_HIT, False
            t[ids] = right+1e-8
        hits = p+np.nan_to_num(ranges)[:, None]*d
        _, normals, _ = self.values(hits[:, :2])
        hits[status != HIT], normals[status != HIT] = np.nan, np.nan
        return ranges, hits, normals, status


def surface_projection(vectors, rays, normals):
    """Derivative of the ray-plane intersection, retaining grazing expansion."""
    dot = np.einsum("ij,ij->i", normals, rays)
    safe = np.where(np.abs(dot) > 1e-10, dot, np.nan)
    return vectors-rays*(np.einsum("ij,ij->i", normals, vectors)/safe)[:, None]


def footprint_axes(ranges, rays, normals, along_axes, across_axes, widths_rad):
    first = ranges[:, None]*surface_projection(along_axes, rays, normals)*widths_rad[0]
    second = ranges[:, None]*surface_projection(across_axes, rays, normals)*widths_rad[1]
    a, c, b = np.sum(first*first, axis=1), np.sum(second*second, axis=1), np.sum(first*second, axis=1)
    root = np.sqrt(np.maximum(0, (a-c)**2+4*b*b))
    return np.sqrt(np.maximum(0, (a+c+root)/2)), np.sqrt(np.maximum(0, (a+c-root)/2))


def fan_basis(headings, tilts, angles):
    f = np.column_stack((np.cos(headings), np.sin(headings), np.zeros(len(headings))))
    right = np.column_stack((np.sin(headings), -np.cos(headings), np.zeros(len(headings))))
    down = np.array([0., 0., -1.])
    bore = np.sin(tilts)[:, None]*f+np.cos(tilts)[:, None]*down
    along = np.cos(tilts)[:, None]*f-np.sin(tilts)[:, None]*down
    rays = np.sin(angles)[None, :, None]*right[:, None]+np.cos(angles)[None, :, None]*bore[:, None]
    across = np.cos(angles)[None, :, None]*right[:, None]-np.sin(angles)[None, :, None]*bore[:, None]
    return f, right, bore, along, rays, across
