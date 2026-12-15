"""
DEM-derived hydrology.
======================

Modern vector hydrography is deliberately not used. The lower Amato and the
other Calabrian coastal rivers have been canalised, embanked and drained; their
mapped modern courses are engineering artefacts and would enter the model as
though they were ancient. Everything here is derived from elevation instead.

Products (regional grid only, see below):

    filled        m       depression-filled surface
    receiver      int32   D8 steepest-descent receiver, flat index
    catchment     km2     upstream contributing area
    channel       bool    catchment above the channel threshold
    discharge     0-1     channel strength, scaled between the two thresholds

Why the regional grid only
--------------------------
Contributing area is a regional quantity: computing it inside the isthmus
window would clip upstream basins and understate discharge on exactly the
rivers that matter. It is therefore computed once on the 50 m regional grid,
which contains every basin draining through the isthmus, and sampled into the
10 m grid where needed. Slope, ruggedness and incision — the quantities where
fine detail actually changes the answer — are computed natively at 10 m.

Depression filling uses priority-flood with an epsilon gradient (Barnes,
Lehman & Mulla 2014), run over land cells only, seeded from the coast and the
AOI edge. Sea needs no filling and is excluded, which is what makes the pure
Python implementation tractable at this size.
"""

import heapq
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed

EPS = 1e-3  # metres of enforced gradient across filled flats


def priority_flood(elev, land, outlets):
    """Depression-fill ``elev`` over ``land``, draining to ``outlets``.

    Returns the filled surface. Cells outside ``land`` are left untouched.
    """
    h, w = elev.shape
    filled = elev.astype(np.float64).copy()
    done = ~land          # non-land counts as already resolved
    heap = []

    seed = outlets & land
    for idx in np.flatnonzero(seed.ravel()):
        r, c = divmod(int(idx), w)
        heapq.heappush(heap, (float(filled[r, c]), r, c))
        done[r, c] = True

    push = heapq.heappush
    pop = heapq.heappop
    offsets = ((-1, -1), (-1, 0), (-1, 1), (0, -1),
               (0, 1), (1, -1), (1, 0), (1, 1))

    while heap:
        e, r, c = pop(heap)
        for dr, dc in offsets:
            rr = r + dr
            cc = c + dc
            if rr < 0 or rr >= h or cc < 0 or cc >= w or done[rr, cc]:
                continue
            done[rr, cc] = True
            ne = filled[rr, cc]
            if ne <= e:
                ne = e + EPS
                filled[rr, cc] = ne
            push(heap, (ne, rr, cc))

    return filled.astype(np.float32)


def d8_receiver(filled, land, res):
    """Steepest-descent receiver for every land cell, as a flat index.

    Cells with no lower neighbour — outlets and cells on the sea margin — point
    at themselves and act as roots of the drainage forest.
    """
    h, w = filled.shape
    n = h * w
    idx = np.arange(n, dtype=np.int64).reshape(h, w)

    surface = np.where(land, filled, np.inf).astype(np.float64)
    best_drop = np.zeros((h, w))
    receiver = idx.copy()

    offsets = ((-1, -1), (-1, 0), (-1, 1), (0, -1),
               (0, 1), (1, -1), (1, 0), (1, 1))
    for dr, dc in offsets:
        dist = res * np.hypot(dr, dc)
        shifted = np.full((h, w), np.inf)
        sidx = np.zeros((h, w), dtype=np.int64)

        r0, r1 = max(0, -dr), h - max(0, dr)
        c0, c1 = max(0, -dc), w - max(0, dc)
        tr0, tr1 = max(0, dr), h - max(0, -dr)
        tc0, tc1 = max(0, dc), w - max(0, -dc)
        shifted[r0:r1, c0:c1] = surface[tr0:tr1, tc0:tc1]
        sidx[r0:r1, c0:c1] = idx[tr0:tr1, tc0:tc1]

        # inf - inf over sea; the isfinite test below discards those cells.
        with np.errstate(invalid="ignore"):
            drop = (surface - shifted) / dist
        better = np.isfinite(drop) & (drop > best_drop)
        best_drop = np.where(better, drop, best_drop)
        receiver = np.where(better, sidx, receiver)

    receiver = np.where(land, receiver, idx)
    return receiver.ravel().astype(np.int64)


def accumulate(receiver, land):
    """Upstream cell count for every cell, by draining the receiver forest.

    Depth to the drainage root is found by pointer doubling, then contributions
    are summed level by level from the deepest cells inward. Both steps are
    vectorised; nothing iterates over cells in Python.
    """
    n = receiver.size
    self_idx = np.arange(n, dtype=np.int64)

    ptr = receiver.copy()
    dist = (receiver != self_idx).astype(np.int64)
    for _ in range(64):
        new_ptr = ptr[ptr]
        new_dist = dist + dist[ptr]
        if np.array_equal(new_ptr, ptr):
            break
        ptr, dist = new_ptr, new_dist

    acc = land.ravel().astype(np.float64)
    order = np.argsort(dist, kind="stable")
    sorted_d = dist[order]
    max_d = int(sorted_d[-1])
    bounds = np.searchsorted(sorted_d, np.arange(max_d + 2))

    for d in range(max_d, 0, -1):
        sl = order[bounds[d]:bounds[d + 1]]
        if sl.size:
            np.add.at(acc, receiver[sl], acc[sl])

    return acc.reshape(land.shape), max_d


def derive(terrain_npz, out_npz):
    """Compute and cache hydrology for the regional grid."""
    assert_sealed("hydrology derivation")

    if os.path.exists(out_npz):
        print(f"  {os.path.basename(out_npz)} exists, skipping")
        return out_npz

    t = np.load(terrain_npz, allow_pickle=False)
    elev = t["elev"]
    land = t["land"]
    sea = t["sea"]
    res = float(t["res"])

    # Outlets: land on the coast, plus land on the AOI edge, so that basins
    # draining out of the window are not treated as closed depressions.
    outlets = ndimage.binary_dilation(sea, structure=np.ones((3, 3), bool)) & land
    outlets[0, :] |= land[0, :]
    outlets[-1, :] |= land[-1, :]
    outlets[:, 0] |= land[:, 0]
    outlets[:, -1] |= land[:, -1]
    print(f"  land {land.sum():,} cells, outlets {outlets.sum():,}")

    work = np.where(land, np.nan_to_num(elev, nan=0.0), 0.0).astype(np.float64)
    print("  priority-flood ...")
    filled = priority_flood(work, land, outlets)
    raised = (filled - work)[land]
    print(f"  filled: mean raise {raised.mean():.3f} m, "
          f"max {raised.max():.1f} m, cells raised {(raised > 0.01).sum():,}")

    print("  D8 receivers ...")
    receiver = d8_receiver(filled, land, res)

    print("  accumulation ...")
    acc, max_depth = accumulate(receiver, land)
    cell_km2 = (res * res) / 1e6
    catchment = (acc * cell_km2).astype(np.float32)
    print(f"  longest flow path {max_depth} cells "
          f"({max_depth * res / 1000:.0f} km), "
          f"max catchment {catchment.max():.0f} km2")

    channel = land & (catchment >= cfg.CHANNEL_MIN_CATCHMENT_KM2)
    lo = np.log10(cfg.CHANNEL_MIN_CATCHMENT_KM2)
    hi = np.log10(cfg.CHANNEL_SAT_CATCHMENT_KM2)
    with np.errstate(divide="ignore", invalid="ignore"):
        logc = np.log10(np.maximum(catchment, 1e-6))
    discharge = np.clip((logc - lo) / (hi - lo), 0.0, 1.0).astype(np.float32)
    discharge[~channel] = 0.0
    print(f"  channel cells {channel.sum():,} "
          f"({channel.sum() / max(land.sum(), 1) * 100:.2f}% of land)")

    np.savez_compressed(
        out_npz,
        res=np.float32(res),
        filled=filled.astype(np.float32),
        receiver=receiver.astype(np.int64),
        catchment=catchment,
        channel=channel,
        discharge=discharge,
    )
    print(f"  wrote {out_npz}")
    return out_npz


def main():
    assert_sealed("hydrology derivation")
    derive(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"),
           os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"))


if __name__ == "__main__":
    main()
