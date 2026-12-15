"""
The obstacle across a line, by the attacker's cheapest route
============================================================

`line_obstacle.py` measures the obstacle at a point of the line along seven
straight approaches from 200 m in front. In broken ground that model fails
in two ways (the author, 2 Nov): an oblique approach may start on top of a
crest the attacker never climbed, and a convex slope that is gentle near the
line and steep further down falls partly outside the window.

Here the attacker starts anywhere at least 450 m in front of the line and
may take any route over the ground in front, but may not cross the line. The
obstacle at a point is the least steep height the attacker must gain on the
way there: steepness is the ground's own slope, nothing below 12 degrees, in
full from 22, in proportion between; descent counts at half, as in the
straight measure. Ground in front is the right-hand side of the line walked
in pin order, within 500 m of it. The line is laid on the 10 m DEM as a
4-connected chain, extended past the corridor at both ends so that the two
sides stay apart.

The climb behind the line, up to the highest point in the defenders' zone,
is added as in `line_obstacle.py`, and the best point within 20 m to either
side of the traced line counts. A point is wall when the obstacle is at
least 12 m. Every result returns in the same form as `line_obstacle.measure`.

Beside the wall, the least climb to the line: the smallest total ascent, at
any steepness, on any route from 450 m in front. It describes a long
approach uphill, which the wall does not count (the author, 2 Nov). Where it
is under 12 m the attacker reaches the line almost on the level or downhill.
"""

import os
import sys

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import line_obstacle as lo
import serre_chains as sc

R_SRC_M = 450.0
R_DOM_M = 500.0
EXT_M = R_DOM_M + 200.0
EPS = 1e-6                                  # keeps free steps as graph edges
NBRS = [(-1, -1), (-1, 0), (-1, 1), (0, -1), (0, 1), (1, -1), (1, 0), (1, 1)]


def cells(dem, p):
    r = np.floor((dem.y0 - p[:, 1]) / dem.res).astype(int)
    c = np.floor((p[:, 0] - dem.x0) / dem.res).astype(int)
    return r, c


def chain(dem, p):
    """The line as a 4-connected chain of cells, in walking order."""
    r, c = cells(dem, lo.densify(p, dem.res / 4))
    out = [(r[0], c[0])]
    for rr, cc in zip(r[1:], c[1:]):
        r0, c0 = out[-1]
        if (rr, cc) == (r0, c0):
            continue
        if rr != r0 and cc != c0:
            out.append((rr, c0))
        out.append((rr, cc))
    return np.array(out)


def extended(p, ext=EXT_M):
    t0 = p[0] - p[min(5, len(p) - 1)]
    t1 = p[-1] - p[max(-6, -len(p))]
    t0 /= np.hypot(*t0)
    t1 /= np.hypot(*t1)
    return np.vstack([p[0] + ext * t0, p, p[-1] + ext * t1])


def steep(za, zb, sa, sb):
    """Steep height gained from a to b: ascent in full, descent at half."""
    dz = zb - za
    return (lo.ramp(0.5 * (sa + sb)) * np.abs(dz)
            * np.where(dz > 0, 1.0, sc.DESCENT_WEIGHT))


def climb(za, zb, sa, sb):
    """Height gained from a to b at any steepness."""
    return np.clip(zb - za, 0, None)


def edges(idx, rr, cc):
    """Directed 8-neighbour edges between the indexed cells."""
    H, W = idx.shape
    rows, cols = [], []
    for dr, dc in NBRS:
        r2, c2 = rr + dr, cc + dc
        ok = (r2 >= 0) & (r2 < H) & (c2 >= 0) & (c2 < W)
        a = np.nonzero(ok)[0]
        b = idx[r2[ok], c2[ok]]
        good = b >= 0
        rows.append(a[good])
        cols.append(b[good])
    return np.concatenate(rows), np.concatenate(cols)


def graph(dem, cost, rr, cc, a, b):
    z, s = dem.z, dem.slope
    wts = cost(z[rr[a], cc[a]], z[rr[b], cc[b]], s[rr[a], cc[a]], s[rr[b], cc[b]])
    return sparse.csr_matrix((wts + EPS, (a, b)), shape=(len(rr), len(rr)))


def mark(dem, mask, pts):
    ch = chain(dem, pts)
    H, W = mask.shape
    ok = (ch[:, 0] >= 0) & (ch[:, 0] < H) & (ch[:, 1] >= 0) & (ch[:, 1] < W)
    mask[ch[ok, 0], ch[ok, 1]] = True


def sides(dem, p, r_dom=R_DOM_M):
    """The line's cells, its barrier, distance to it, and the ground in front
    and behind within the corridor."""
    H, W = dem.z.shape
    line = np.zeros((H, W), bool)
    mark(dem, line, p)
    barrier = line.copy()
    mark(dem, barrier, extended(p, r_dom + 200.0))
    dist = ndimage.distance_transform_edt(~line) * dem.res
    dom = (dist <= r_dom) & ~barrier & np.isfinite(dem.z)
    lab, _ = ndimage.label(dom)                 # 4-connected: the chain divides
    q = lo.densify(p)
    t = lo.tangents(q)
    nrm = np.c_[t[:, 1], -t[:, 0]]

    def side(sign):
        rf, cf = cells(dem, q + sign * 30.0 * nrm)
        keep = (rf >= 0) & (rf < H) & (cf >= 0) & (cf < W)
        votes = lab[rf[keep], cf[keep]]
        votes = votes[votes > 0]
        return lab == np.bincount(votes).argmax()

    return line, barrier, dist, side(1.0), side(-1.0)


def front_costs(dem, p):
    """Cheapest steep climb, and least climb, from 450 m in front to each
    cell of the line."""
    H, W = dem.z.shape
    line, barrier, dist, front, _ = sides(dem, p)
    idx = -np.ones((H, W), int)
    rr, cc = np.nonzero(front)
    idx[rr, cc] = np.arange(len(rr))
    z, s = dem.z, dem.slope
    a, b = edges(idx, rr, cc)
    src = np.nonzero(dist[rr, cc] >= R_SRC_M)[0]
    lr, lc = np.nonzero(line)
    outs = []
    for cost in (steep, climb):
        g = graph(dem, cost, rr, cc, a, b)
        d = csgraph.dijkstra(g, indices=src, min_only=True)
        # Step onto each line cell from its cheapest neighbour in front.
        best = np.full(len(lr), np.inf)
        for dr, dc in NBRS:
            r2, c2 = lr + dr, lc + dc
            ok = (r2 >= 0) & (r2 < H) & (c2 >= 0) & (c2 < W)
            j = np.full(len(lr), -1)
            j[ok] = idx[r2[ok], c2[ok]]
            has = j >= 0
            jj = j[has]
            step = cost(z[rr[jj], cc[jj]], z[lr[has], lc[has]],
                        s[rr[jj], cc[jj]], s[lr[has], lc[has]])
            best[has] = np.fmin(best[has], d[jj] + step)
        out = np.full((H, W), np.inf)
        out[lr, lc] = best
        # A corner cell of the chain may touch no ground in front: it takes
        # the cheapest of the line cells around it.
        hole = line & ~np.isfinite(out)
        if hole.any():
            near = ndimage.minimum_filter(np.where(line, out, np.inf), size=3)
            out[hole] = near[hole]
        outs.append(out)
    return outs


def back_term(dem, base, nrm):
    """Climb behind, up to the highest point in each zone, easiest direction."""
    angles = np.radians(np.linspace(-lo.FRONT_DEG, lo.FRONT_DEG, lo.N_DIRS))
    nb = int(max(lo.R_BACK_M) / lo.STEP_M)
    d = np.arange(0, nb + 1) * lo.STEP_M
    vmin = {rb: np.full(len(base), np.inf) for rb in lo.R_BACK_M}
    for a in angles:
        u = np.c_[nrm[:, 0] * np.cos(a) - nrm[:, 1] * np.sin(a),
                  nrm[:, 0] * np.sin(a) + nrm[:, 1] * np.cos(a)]
        x = base[:, :1] - d[None, :] * u[:, :1]
        y = base[:, 1:] - d[None, :] * u[:, 1:]
        z = dem.sample(dem.z, x, y)
        s = dem.sample(dem.slope, x, y)
        dz = np.diff(z, axis=1)
        wt = lo.ramp(0.5 * (s[:, 1:] + s[:, :-1]))
        back = np.c_[np.zeros(len(base)),
                     np.cumsum(wt * np.clip(dz, 0, None), axis=1)]
        zb = np.where(np.isnan(z), -np.inf, z)
        for rb in lo.R_BACK_M:
            k = int(rb / lo.STEP_M)
            top = np.argmax(zb[:, :k + 1], axis=1)
            vmin[rb] = np.fmin(vmin[rb],
                               np.take_along_axis(back, top[:, None], 1)[:, 0])
    return vmin


def measure(ll, dem, to_utm):
    """Route obstacle in front plus the climb behind, at each 10 m point."""
    en = np.array([to_utm.transform(*c) for c in ll])
    p = lo.densify(en)
    t = lo.tangents(p)
    nrm = np.c_[t[:, 1], -t[:, 0]]
    base = lo.measure(ll, dem, to_utm)         # defensibility and weights
    best = {rb: np.full(len(p), -np.inf) for rb in lo.R_BACK_M}
    least = np.full(len(p), -np.inf)
    for o in lo.LATERAL_M:
        ps = p + o * nrm
        fc, fl = front_costs(dem, ps)
        r, c = cells(dem, ps)
        route = np.where(np.isfinite(fc[r, c]), fc[r, c], 0.0)
        least = np.fmax(least, np.where(np.isfinite(fl[r, c]), fl[r, c], 0.0))
        back = back_term(dem, ps, nrm)
        for rb in lo.R_BACK_M:
            best[rb] = np.fmax(best[rb], route + back[rb])
    return {"p": p, "w": base["w"], "v": best, "dom": base["dom"],
            "climb": least}
