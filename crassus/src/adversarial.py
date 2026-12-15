"""
Model 3: adversarial iteration.
===============================

Models 1 and 2 ask where the cheapest barrier is. Model 3 asks a sharper
question: where would Spartacus actually try to cross, and what does it cost to
stop him *there*?

The loop:

  1. Solve the cut on the current defender surface.
  2. Compute the attacker's cheapest south-to-north routes on surface A, with
     the barrier in place as an added crossing cost.
  3. Find where those routes load the barrier.
  4. Raise the required strength on loaded segments and relax it on segments no
     route touches.
  5. Re-solve. Repeat until the line stops moving.

Raising the cost of loaded segments pushes the optimiser toward lines whose
*attacked* points are cheap to hold, rather than lines that are merely cheap to
build. Relaxing unloaded segments is what produces the differentiated output:
strongpoints where routes concentrate, observation only where they do not.

The result is a barrier with a strength classification per segment, which is
what an archaeological prediction actually needs — a continuous ditch is not
the expected signature.
"""

import os
import sys

import numpy as np
from scipy import ndimage, sparse
from scipy.sparse import csgraph

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import mincut
from guard import assert_sealed

# Strength classes, in ascending order of construction effort.
STRENGTH_CLASSES = (
    "natural",       # terrain alone; no works
    "observation",   # watch post only
    "palisade",      # palisade on existing scarp
    "rampart",       # ditch, upcast rampart and palisade
    "strongpoint",   # reinforced work at a loaded crossing
)


def attacker_routes(a, land, south_mask, north_mask, res, barrier_cost=None,
                    n_routes=None, diversify_radius_m=1500.0):
    """The attacker's ``n`` cheapest and mutually distinct south-to-north routes.

    Routes are made distinct by penalising a corridor around each route already
    found and re-solving, which is the standard construction for diverse
    shortest paths and is much cheaper than true k-shortest-paths on a graph
    this size.
    """
    n_routes = cfg.ADVERSARIAL_N_ROUTES if n_routes is None else n_routes
    surface = np.where(np.isfinite(a), a, np.inf).astype(np.float64)
    if barrier_cost is not None:
        surface = surface + np.nan_to_num(barrier_cost, nan=0.0, posinf=0.0)

    penalty = np.zeros_like(surface)
    radius = max(1, int(round(diversify_radius_m / res)))
    routes = []

    for _ in range(n_routes):
        rows, cols, cost = _cheapest_route(surface + penalty, land, south_mask,
                                           north_mask, res)
        if rows is None:
            break
        routes.append({"rows": rows, "cols": cols, "cost": cost})
        mask = np.zeros(land.shape, dtype=bool)
        mask[rows, cols] = True
        corridor = ndimage.binary_dilation(
            mask, structure=np.ones((3, 3), bool), iterations=radius)
        # Additive rather than multiplicative, so a route through genuinely
        # exceptional ground is not driven to infinity by one prior route.
        penalty = penalty + corridor * float(np.nanmedian(surface[land])) * 2.0

    return routes


def _cheapest_route(surface, land, south_mask, north_mask, res):
    """Single least-cost attacker route, 4-connected per §4.2."""
    rows_, cols_, data_, node, idx, n = mincut.build_graph(
        surface.astype(np.float32), land, res,
        connectivity=cfg.ATTACKER_CONNECTIVITY)

    src = node[south_mask & land]
    dst = node[north_mask & land]
    src = src[src >= 0].astype(np.int32)
    dst = dst[dst >= 0].astype(np.int64)
    if src.size == 0 or dst.size == 0:
        return None, None, np.inf

    tiny = np.float64(1e-12)
    rows_ = np.concatenate([rows_, np.full(src.size, n, dtype=np.int32)])
    cols_ = np.concatenate([cols_, src])
    data_ = np.concatenate([data_, np.full(src.size, tiny)])
    graph = sparse.coo_matrix((data_, (rows_, cols_)),
                              shape=(n + 1, n + 1)).tocsr()

    dist, pred = csgraph.dijkstra(graph, directed=False, indices=n,
                                  return_predecessors=True)
    finite = np.isfinite(dist[dst])
    if not finite.any():
        return None, None, np.inf
    end = int(dst[finite][np.argmin(dist[dst][finite])])

    chain = []
    cur = end
    while cur != n and cur >= 0:
        chain.append(cur)
        cur = int(pred[cur])
    chain.reverse()
    flat = idx[np.array(chain, dtype=np.int64)]
    rr, cc = np.divmod(flat, land.shape[1])
    return rr, cc, float(dist[end])


def route_loading(routes, barrier_rows, barrier_cols, shape, res):
    """How much attacker traffic each barrier cell carries.

    A route loads the barrier where it comes within
    ``cfg.ROUTE_LOADING_RADIUS_M`` of it. Returns a load value per barrier cell,
    normalised to [0, 1].
    """
    barrier = np.zeros(shape, dtype=bool)
    barrier[barrier_rows, barrier_cols] = True
    radius_cells = max(1, int(round(cfg.ROUTE_LOADING_RADIUS_M / res)))

    load = np.zeros(shape, dtype=np.float32)
    for route in routes:
        touch = np.zeros(shape, dtype=bool)
        touch[route["rows"], route["cols"]] = True
        near = ndimage.binary_dilation(touch, structure=np.ones((3, 3), bool),
                                       iterations=radius_cells)
        load += (near & barrier).astype(np.float32)

    per_cell = load[barrier_rows, barrier_cols]
    if per_cell.max() > 0:
        per_cell = per_cell / per_cell.max()
    return per_cell, load


def classify_strength(sufficiency, load, slope):
    """Assign a construction class to each cell of the line."""
    out = np.empty(sufficiency.shape, dtype=object)
    for i in range(sufficiency.size):
        s = sufficiency[i]
        ld = load[i]
        sl = slope[i]
        if s >= 0.99 and ld <= 0.0:
            out[i] = "natural"
        elif s >= 0.99:
            out[i] = "observation"
        elif ld >= 0.5:
            out[i] = "strongpoint"
        elif sl >= cfg.B_SCARP_RELIEF_SLOPE_DEG and s >= 0.5:
            out[i] = "palisade"
        else:
            out[i] = "rampart"
    return out


def iterate(b0, a, land, west, east, res, south_mask, north_mask,
            max_iter=None, verbose=True):
    """Run the adversarial loop and return the converged cut.

    ``b0`` is the defender surface from Model 1 or 2. It is not mutated; each
    iteration builds a fresh surface from it plus the current reinforcement
    field, so the loop cannot drift by accumulating rounding.
    """
    assert_sealed("adversarial iteration")
    max_iter = cfg.ADVERSARIAL_MAX_ITER if max_iter is None else max_iter

    reinforce = np.zeros_like(b0)
    prev = None
    history = []

    for it in range(1, max_iter + 1):
        b = b0 + reinforce
        b[~land] = np.inf
        cut = mincut.solve_cut(b, land, west, east, res,
                               connectivity=cfg.BARRIER_CONNECTIVITY)

        # Barrier presence raises the attacker's cost of crossing those cells.
        barrier_cost = np.zeros_like(a)
        barrier_cost[cut["rows"], cut["cols"]] = (
            cfg.A_IMPASSABLE * (1.0 + reinforce[cut["rows"], cut["cols"]]))

        routes = attacker_routes(a, land, south_mask, north_mask, res,
                                 barrier_cost=barrier_cost)
        per_cell, load_field = route_loading(routes, cut["rows"], cut["cols"],
                                             land.shape, res)

        moved = _line_movement(prev, cut, res)
        history.append({"iter": it, "cost": cut["cost"],
                        "n_routes": len(routes), "moved_m": moved,
                        "loaded_frac": float(np.mean(per_cell > 0))})
        if verbose:
            print(f"    iter {it:2d}  cost {cut['cost']:9,.0f}  "
                  f"routes {len(routes):2d}  loaded "
                  f"{np.mean(per_cell > 0) * 100:5.1f}%  "
                  f"moved {moved:7.0f} m")

        if moved is not None and moved < cfg.ADVERSARIAL_CONVERGENCE_M:
            return {"cut": cut, "routes": routes, "load": per_cell,
                    "load_field": load_field, "reinforce": reinforce,
                    "history": history, "converged": True, "iterations": it}

        # Reinforce where routes load the line; leave the rest alone. The
        # reinforcement field is rebuilt from scratch each iteration rather than
        # accumulated, so an early spurious route cannot permanently scar the
        # surface.
        reinforce = np.zeros_like(b0)
        strong = (cfg.STRONGPOINT_MULT - 1.0) * per_cell
        reinforce[cut["rows"], cut["cols"]] = strong * b0[cut["rows"],
                                                          cut["cols"]]
        prev = cut

    return {"cut": cut, "routes": routes, "load": per_cell,
            "load_field": load_field, "reinforce": reinforce,
            "history": history, "converged": False, "iterations": max_iter}


def _line_movement(prev, cut, res):
    """Mean nearest-neighbour distance between successive lines, in metres."""
    if prev is None:
        return None
    a = np.column_stack([prev["rows"], prev["cols"]]).astype(np.float64)
    b = np.column_stack([cut["rows"], cut["cols"]]).astype(np.float64)
    # Sample to keep the pairwise comparison cheap on long lines.
    step = max(1, b.shape[0] // 400)
    b = b[::step]
    d = np.sqrt(((b[:, None, :] - a[None, ::max(1, a.shape[0] // 400), :])
                 ** 2).sum(-1)).min(axis=1)
    return float(np.mean(d) * res)
