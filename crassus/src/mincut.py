"""
Minimum cut by planar duality.
==============================

A barrier that stops all south-to-north movement is a *cut* of the land
surface. Solved directly, that is a minimum s-t cut on a grid graph of 10^7 to
10^8 nodes.

In a planar graph the minimum s-t cut equals the shortest path in the dual.
With the south as source and the north as sink, the dual path is a connected
curve running from the Tyrrhenian coast to the Ionian coast, and its cost is the
integral of the defender cost surface along it. So:

    minimum cut  ==  least-cost path, west sea to east sea, on surface B

This is exact, not an approximation, and it reduces the problem to one Dijkstra
run. It also means the coastal termini are *outputs*: the solver finds where the
cheapest cut meets each sea, rather than being told where to start and stop.

Sea cells carry infinite defender cost — a rampart cannot be built in water —
which keeps the curve on land. Eligible terminals are restricted to coastline
north of the containment anchor, for the reason given in PREREGISTRATION.md
§4.5, and the separation is verified by flood fill after solving.
"""

import os
import sys

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed

# Neighbour offsets. Only four are enumerated; the graph is undirected, so the
# opposite four are implied and enumerating them would double every edge.
_OFFSETS_8 = ((0, 1), (1, 0), (1, 1), (1, -1))
_OFFSETS_4 = ((0, 1), (1, 0))


def build_graph(b, allowed, res, connectivity=8):
    """Assemble the sparse adjacency matrix of the dual graph.

    Edge weight is the mean defender cost of the two endpoint cells times the
    step length, so that accumulated cost is a line integral along the barrier
    and is directly comparable between diagonal and orthogonal steps.
    """
    h, w = b.shape
    node = np.full((h, w), -1, dtype=np.int64)
    idx = np.flatnonzero(allowed.ravel())
    node.ravel()[idx] = np.arange(idx.size, dtype=np.int64)
    n = idx.size

    offsets = _OFFSETS_8 if connectivity == 8 else _OFFSETS_4
    rows, cols, data = [], [], []

    for dr, dc in offsets:
        step = res * float(np.hypot(dr, dc))

        r0, r1 = max(0, -dr), h - max(0, dr)
        c0, c1 = max(0, -dc), w - max(0, dc)
        src = node[r0:r1, c0:c1]
        dst = node[r0 + dr:r1 + dr, c0 + dc:c1 + dc]
        bs = b[r0:r1, c0:c1]
        bd = b[r0 + dr:r1 + dr, c0 + dc:c1 + dc]

        ok = (src >= 0) & (dst >= 0) & np.isfinite(bs) & np.isfinite(bd)
        if not ok.any():
            continue
        rows.append(src[ok])
        cols.append(dst[ok])
        data.append(0.5 * (bs[ok].astype(np.float64) + bd[ok].astype(np.float64))
                    * step)

    rows = np.concatenate(rows).astype(np.int32)
    cols = np.concatenate(cols).astype(np.int32)
    data = np.concatenate(data)
    return rows, cols, data, node, idx, n


def solve_cut(b, allowed, west, east, res, connectivity=8):
    """Least-cost dual path from the west coast to the east coast.

    Returns a dict with the path as (row, col) arrays, its cost, and the node
    bookkeeping needed to measure and to reuse the graph.
    """
    rows, cols, data, node, idx, n = build_graph(b, allowed, res, connectivity)

    src_nodes = node[west & allowed]
    dst_nodes = node[east & allowed]
    src_nodes = src_nodes[src_nodes >= 0].astype(np.int32)
    dst_nodes = dst_nodes[dst_nodes >= 0].astype(np.int64)
    if src_nodes.size == 0 or dst_nodes.size == 0:
        raise RuntimeError("no eligible coastal terminal on one of the seas")

    # A super-source joined to every western terminal at zero cost turns the
    # multi-source problem into a single-source one, so one Dijkstra run
    # suffices and the western terminus is chosen by the solver rather than
    # assumed. The extra edges are appended to the triplet arrays instead of
    # stacking matrices, which avoids a full copy of a graph this size.
    #
    # Zero-weight edges are stored as a tiny positive value: scipy's sparse
    # representation drops explicit zeros, which would silently disconnect the
    # super-source from every terminal.
    tiny = np.float64(1e-12)
    rows = np.concatenate([rows, np.full(src_nodes.size, n, dtype=np.int32)])
    cols = np.concatenate([cols, src_nodes])
    data = np.concatenate([data, np.full(src_nodes.size, tiny)])

    graph_ext = sparse.coo_matrix((data, (rows, cols)),
                                  shape=(n + 1, n + 1)).tocsr()
    del rows, cols, data

    dist, pred = csgraph.dijkstra(graph_ext, directed=False, indices=n,
                                  return_predecessors=True)

    finite = np.isfinite(dist[dst_nodes])
    if not finite.any():
        raise RuntimeError("no admissible barrier connects the two coasts")
    end = int(dst_nodes[finite][np.argmin(dist[dst_nodes][finite])])
    cost = float(dist[end])

    chain = []
    cur = end
    while cur != n and cur >= 0:
        chain.append(cur)
        cur = int(pred[cur])
    chain.reverse()
    path_nodes = np.array(chain, dtype=np.int64)

    flat = idx[path_nodes]
    rr, cc = np.divmod(flat, b.shape[1])

    return {
        "rows": rr, "cols": cc, "cost": cost,
        "path_nodes": path_nodes, "node": node, "idx": idx,
        "connectivity": connectivity, "res": res,
    }


# ── Verification and measurement ─────────────────────────────────

def separates(rows, cols, land, anchor_rc, shape, connectivity=8):
    """Confirm the cut actually separates the anchor from the northern edge.

    The barrier cells are removed from the land mask and the remainder is
    labelled. The cut is valid only if the anchor's component does not reach
    the northern edge of the AOI.

    The labelling must use the *attacker's* connectivity, which is the dual of
    the barrier's (PREREGISTRATION.md §4.2): an 8-connected barrier blocks
    4-connected movement, and a 4-connected barrier blocks 8-connected
    movement. Labelling an 8-connected barrier with an 8-connected structure
    leaks diagonally through every diagonal step of the line and reports a
    valid cut as invalid.
    """
    attacker_conn = 4 if connectivity == 8 else 8
    structure = (np.ones((3, 3), bool) if attacker_conn == 8
                 else ndimage.generate_binary_structure(2, 1))
    blocked = land.copy()
    blocked[rows, cols] = False
    lab, n = ndimage.label(blocked, structure=structure)
    if n == 0:
        return True, 0
    ar, ac = anchor_rc
    anchor_lab = int(lab[ar, ac])
    if anchor_lab == 0:
        return True, 0
    north_labels = set(np.unique(lab[0, :]).tolist()) - {0}
    return anchor_lab not in north_labels, anchor_lab


def raw_length(rows, cols, res):
    """Length of the barrier as the solver walked it, including the staircase
    of diagonal steps. Reported as an upper bound on L1."""
    dr = np.diff(rows.astype(np.float64))
    dc = np.diff(cols.astype(np.float64))
    return float(np.sum(np.hypot(dr, dc)) * res)


def smooth_path(rows, cols, passes=40):
    """Chaikin-style smoothing of the polyline, endpoints fixed.

    The solver walks a grid, so its output carries a staircase artefact that
    inflates length. Smoothing removes it. Both the smoothed and the raw length
    are reported, so the smoothing step cannot be used to move L1 toward any
    target value.
    """
    y = rows.astype(np.float64).copy()
    x = cols.astype(np.float64).copy()
    for _ in range(passes):
        y[1:-1] = 0.25 * y[:-2] + 0.5 * y[1:-1] + 0.25 * y[2:]
        x[1:-1] = 0.25 * x[:-2] + 0.5 * x[1:-1] + 0.25 * x[2:]
    return y, x


def smoothed_length(rows, cols, res, passes=40):
    y, x = smooth_path(rows, cols, passes)
    return float(np.sum(np.hypot(np.diff(y), np.diff(x))) * res), (y, x)


def measure(result, surfaces, passes=40):
    """Compute L1, L2 and L3 for a solved cut.

    L1  functional defence line, coast to coast, on the smoothed centreline
    L2  artificial construction only: the part where terrain does not already
        provide the barrier, weighted by how much construction is still needed
    L3  continuous operational barrier including natural segments
    """
    rows, cols = result["rows"], result["cols"]
    res = result["res"]

    l1, smooth = smoothed_length(rows, cols, res, passes)
    l1_raw = raw_length(rows, cols, res)

    suff = surfaces["sufficiency"][rows, cols]
    # Per-step length, attributed to the step's two endpoint cells.
    dr = np.diff(rows.astype(np.float64))
    dc = np.diff(cols.astype(np.float64))
    seg = np.hypot(dr, dc) * res
    seg_suff = 0.5 * (suff[:-1] + suff[1:])
    scale = l1 / max(l1_raw, 1e-9)   # rescale steps onto the smoothed length

    l2 = float(np.sum(seg * (1.0 - seg_suff)) * scale)
    l2_hard = float(np.sum(seg[seg_suff < 0.5]) * scale)
    l3 = l1

    return {
        "L1_km": l1 / 1000.0,
        "L1_raw_km": l1_raw / 1000.0,
        "L2_km": l2 / 1000.0,
        "L2_hard_km": l2_hard / 1000.0,
        "L3_km": l3 / 1000.0,
        "cost": result["cost"],
        "n_cells": int(rows.size),
        "mean_sufficiency": float(np.mean(suff)),
        "frac_free": float(np.mean(suff >= 0.99)),
        "smoothed": smooth,
    }


def anchor_cell(terrain, res, transform_origin, northing=None):
    """Grid cell of the containment anchor, snapped to the nearest land.

    ``northing`` overrides the anchor's northing. That is how the *conditional*
    analyses are run: raising the anchor asserts a larger containment area and
    forces the cut north of it, which is what turns the unconstrained model into
    a test of a stated regional prior.
    """
    east0, north0 = transform_origin
    ae, an = cfg.CONTAINMENT_ANCHOR
    if northing is not None:
        an = float(northing)
    col = int(round((ae - east0) / res))
    row = int(round((north0 - an) / res))
    land = terrain["land"]
    h, w = land.shape
    row = int(np.clip(row, 0, h - 1))
    col = int(np.clip(col, 0, w - 1))
    if land[row, col]:
        return row, col
    # Snap along the anchor's own row. Snapping in two dimensions would move
    # the row, and the row is the whole point: it is what bounds the eligible
    # terminals and therefore how far south a cut may lie.
    candidates = np.flatnonzero(land[row])
    if candidates.size == 0:
        raise RuntimeError(f"no land on the anchor row {row}")
    return row, int(candidates[np.argmin(np.abs(candidates - col))])
