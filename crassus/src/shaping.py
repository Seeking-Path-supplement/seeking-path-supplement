"""
Shaping: a barrier built to control the direction of a breach.
==============================================================

Models 1 to 3 all ask the same question in different ways: what is the cheapest
way to stop everything? That question assumes the commander's aim was
containment as an absolute.

A commander who believes his own force sufficient has a different aim. He does
not build for fallback — he builds so that if the line breaks, it breaks where
he can afford it. The barrier is then not a uniform obstacle but a graded one,
and its strongest sector is not where the enemy is most likely to push but
where a breakthrough would cost most.

For Crassus in Calabria the asymmetry is stark. A breakout onto the Tyrrhenian
side opens the western seaboard toward Campania and Rome. A breakout onto the
Ionian side leads up a poorer, longer coast, away from the capital. Those are
not equivalent failures, and a line designed as though they were is a line
designed for a commander who did not exist.

Deriving the asymmetry rather than asserting it
-----------------------------------------------
Consequence is computed from terrain. For every cell, the cost of moving from
there to the north-western seaboard is compared with the cost of moving to the
north-eastern one, both on the attacker's own movement surface. Where the
western route is much cheaper, a breach at that cell is expensive to Rome.

    consequence = normalised( cost_to_northeast - cost_to_northwest )

This makes the shaping field an output of the landscape, not an input of the
analyst. Setting ``SHAPING_WEIGHT = 0`` recovers the symmetric model exactly,
which is the implementation check.

What it predicts
----------------
Under shaping, works concentrate where consequence is high, not merely where
the terrain is weak. Where terrain weakness and high consequence coincide the
two hypotheses are indistinguishable; where they diverge, the pattern of works
discriminates between them. That divergence is the field test.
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


def _cost_from(seed, a, land, res):
    """Accumulated attacker movement cost from a seed region to every cell."""
    rows, cols, data, node, idx, n = mincut.build_graph(
        a.astype(np.float32), land, res,
        connectivity=cfg.ATTACKER_CONNECTIVITY)

    src = node[seed & land]
    src = src[src >= 0].astype(np.int32)
    if src.size == 0:
        raise RuntimeError("shaping seed region contains no land")

    rows = np.concatenate([rows, np.full(src.size, n, dtype=np.int32)])
    cols = np.concatenate([cols, src])
    data = np.concatenate([data, np.full(src.size, 1e-12)])
    graph = sparse.coo_matrix((data, (rows, cols)),
                              shape=(n + 1, n + 1)).tocsr()

    dist = csgraph.dijkstra(graph, directed=False, indices=n)
    out = np.full(land.shape, np.inf, dtype=np.float64)
    out.ravel()[idx] = dist[:n]
    return out


def seaboard_seeds(sea, land, fraction=0.25):
    """Northern seaboard on each side, as seed regions.

    The northern band of the AOI is taken, and its coastal land is split into a
    western and an eastern seed by easting. These stand for the two directions
    a breakout can develop in: up the Tyrrhenian side toward Campania, or up the
    Ionian side away from it.
    """
    h, w = land.shape
    band = int(round(h * fraction))
    coast = ndimage.binary_dilation(sea, structure=np.ones((3, 3), bool)) & land
    north = np.zeros_like(coast)
    north[:band] = coast[:band]

    cols = np.flatnonzero(north.any(axis=0))
    if cols.size == 0:
        raise RuntimeError("no northern coastline in the AOI")
    mid = 0.5 * (cols[0] + cols[-1])

    west = north.copy()
    west[:, int(mid):] = False
    east = north.copy()
    east[:, :int(mid)] = False
    return west, east


def consequence_field(a, sea, land, res, verbose=True):
    """Cost to Rome of a breach at each cell, normalised to [0, 1]."""
    assert_sealed("shaping field")
    west_seed, east_seed = seaboard_seeds(sea, land)
    if verbose:
        print(f"    seaboard seeds: west {west_seed.sum():,} cells, "
              f"east {east_seed.sum():,}")

    to_west = _cost_from(west_seed, a, land, res)
    to_east = _cost_from(east_seed, a, land, res)

    # Both are inf over sea and over land unreachable from a seaboard; the
    # isfinite test below discards those cells.
    with np.errstate(invalid="ignore"):
        diff = to_east - to_west      # positive where the west is the easy way
    finite = np.isfinite(diff) & land
    if not finite.any():
        return np.zeros_like(a)

    vals = diff[finite]
    lo, hi = np.percentile(vals, [5, 95])
    field = np.zeros_like(a, dtype=np.float32)
    if hi > lo:
        field[finite] = np.clip((diff[finite] - lo) / (hi - lo), 0.0, 1.0)
    if verbose:
        print(f"    consequence: median {np.median(field[finite]):.2f}, "
              f"{np.mean(field[finite] > 0.75) * 100:.0f}% of land in the "
              f"high-consequence quartile")
    return field


def apply_shaping(b, consequence, land, weight=None):
    """Scale defender cost by the consequence of a breach at each cell.

    A cell where a breakthrough would be cheap for Rome to absorb is cheap to
    hold thinly; a cell opening the road to Campania is not. Weight 0 returns
    ``b`` unchanged.
    """
    weight = cfg.SHAPING_WEIGHT if weight is None else weight
    if weight == 0:
        return b
    out = (b * (1.0 + weight * consequence)).astype(np.float32)
    out[~land] = np.inf
    return out
