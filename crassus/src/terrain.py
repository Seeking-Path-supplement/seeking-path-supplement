"""
Terrain derivatives from the DEM.
=================================

Everything here is a local convolution or a masked morphological operation, and
everything is derived solely from elevation. No modern vector layer, no road, no
settlement, no known structure enters this module.

Products, all on the grid of the DEM they are computed from:

    sea            bool   sea, from TINITALY nodata connected to the AOI edge
    land           bool   complement of sea and of data gaps
    slope          deg
    ruggedness     m      terrain ruggedness index, mean absolute local relief
    incision       m      depth below a smoothed surface: ravines and gorges
    relief         m      local relief range
    confinement    0-1    valley confinement, high in narrow steep-sided valleys

Sea is nodata in TINITALY, so the modern coastline comes free with the
elevation data and needs no coastline vector. Data gaps that are *not* connected
to the AOI edge are treated as gaps rather than sea and filled by nearest
neighbour before derivatives are computed.
"""

import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed

NODATA = -9999.0


# ── Loading and masks ────────────────────────────────────────────

def load_dem(path):
    """Return (elev, transform, res, nodata_mask). Elevation is float32 with
    nodata as NaN."""
    import rasterio
    with rasterio.open(path) as src:
        elev = src.read(1).astype(np.float32)
        transform = src.transform
        nodata = src.nodata if src.nodata is not None else NODATA
        res = float(abs(transform.a))
    missing = (elev == nodata) | ~np.isfinite(elev)
    elev = elev.copy()
    elev[missing] = np.nan
    return elev, transform, res, missing


def sea_and_land(missing):
    """Split the missing-data mask into sea and interior data gaps.

    Sea is missing data connected to the edge of the AOI. Anything missing but
    enclosed by land is a gap in the source product, not water.
    """
    lab, n = ndimage.label(missing, structure=np.ones((3, 3), bool))
    if n == 0:
        return np.zeros_like(missing), ~missing, np.zeros_like(missing)

    edge_labels = set()
    for row in (lab[0, :], lab[-1, :]):
        edge_labels.update(np.unique(row).tolist())
    for col in (lab[:, 0], lab[:, -1]):
        edge_labels.update(np.unique(col).tolist())
    edge_labels.discard(0)

    sea = np.isin(lab, list(edge_labels)) if edge_labels else np.zeros_like(missing)
    gaps = missing & ~sea
    land = ~missing
    return sea, land, gaps


def extend_sea_to_zero(elev, sea, land, threshold=None):
    """Add near-zero cells connected to the sea to the sea mask.

    TINITALY encodes most water as nodata, but not all of it: parts of the
    Ionian come back as valid elevations of exactly 0.0 m. Left alone those
    cells are flat land at sea level, which corrupts the coastline, misplaces
    the coastal terminals, and offers the solver a free corridor through the
    water.

    Connectivity is required, so an inland basin at 0 m is not flooded by a sea
    it has no connection to.
    """
    threshold = cfg.COAST_ELEV_MODERN if threshold is None else threshold
    z = np.where(land, np.nan_to_num(elev, nan=9999.0), -1.0)
    candidate = (land & (z <= threshold)) | sea

    lab, n = ndimage.label(candidate, structure=np.ones((3, 3), bool))
    if n == 0:
        return sea, land
    keep = np.unique(lab[sea & (lab > 0)])
    keep = keep[keep > 0]
    if keep.size == 0:
        return sea, land

    new_sea = np.isin(lab, keep)
    return new_sea, land & ~new_sea


def fill_gaps(elev, gaps):
    """Fill interior data gaps by nearest valid neighbour."""
    if not gaps.any():
        return elev
    valid = np.isfinite(elev) & ~gaps
    _, idx = ndimage.distance_transform_edt(~valid, return_indices=True)
    out = elev.copy()
    out[gaps] = elev[idx[0][gaps], idx[1][gaps]]
    return out


def coastal_land(sea, land):
    """Land cells directly adjacent to sea."""
    grown = ndimage.binary_dilation(sea, structure=np.ones((3, 3), bool))
    return grown & land


def split_coast(coast, land, anchor_row):
    """Split the coastline into a western and an eastern branch.

    The sea around the toe of Calabria is one connected component, so 'west sea'
    and 'east sea' cannot be separated by labelling water. They are separated
    geometrically instead: for each row of the grid, the westernmost coastal
    cell belongs to the Tyrrhenian branch and the easternmost to the Ionian
    branch.

    Only rows north of ``anchor_row`` are eligible, which is what keeps the
    solver from returning the degenerate cut that severs the southern cape.
    See PREREGISTRATION.md §4.5.
    """
    west = np.zeros_like(coast)
    east = np.zeros_like(coast)
    for r in range(0, anchor_row + 1):
        cols = np.flatnonzero(coast[r])
        if cols.size == 0:
            continue
        west[r, cols[0]] = True
        east[r, cols[-1]] = True
    # A row whose westernmost and easternmost coastal cell coincide is a row
    # that does not cross the peninsula; drop it from both sets.
    both = west & east
    west &= ~both
    east &= ~both
    return west, east


# ── Derivatives ──────────────────────────────────────────────────

def coastal_terminals(sea, land, anchor_row):
    """Western and eastern coastal terminal sets for a given sea/land pair.

    Recomputed per paleo scenario, because moving the shoreline moves the
    terminals; using the modern coastline under a paleo scenario would let the
    barrier end in what that scenario treats as water.
    """
    coast = coastal_land(sea, land)
    west, east = split_coast(coast, land, anchor_row)
    return coast, west, east


def slope_deg(elev, res):
    """Slope in degrees, from the elevation gradient."""
    dy, dx = np.gradient(elev, res)
    return np.degrees(np.arctan(np.hypot(dx, dy))).astype(np.float32)


def ruggedness(elev, res, radius_m=150.0):
    """Terrain ruggedness index: mean absolute difference from local mean.

    Distinguishes broken, gullied ground from a uniform steep slope. A uniform
    45 degree hillside is easy to walk across compared with badlands of the same
    mean gradient, and only this index separates them.
    """
    k = max(1, int(round(radius_m / res)))
    size = 2 * k + 1
    local_mean = ndimage.uniform_filter(elev, size=size, mode="nearest")
    return ndimage.uniform_filter(np.abs(elev - local_mean), size=size,
                                  mode="nearest").astype(np.float32)


def local_relief(elev, res, radius_m=250.0):
    """Range of elevation within a moving window."""
    k = max(1, int(round(radius_m / res)))
    size = 2 * k + 1
    hi = ndimage.maximum_filter(elev, size=size, mode="nearest")
    lo = ndimage.minimum_filter(elev, size=size, mode="nearest")
    return (hi - lo).astype(np.float32)


def incision(elev, res, radius_m=None):
    """Depth of a cell below the smoothed surface around it, in metres.

    This is the ravine and gorge detector. It is deliberately independent of
    flow accumulation: a dry gorge is as much of an obstacle to a mass army as a
    wet one, and a broad shallow river on a plain is not an obstacle merely
    because it carries water.
    """
    radius_m = cfg.INCISION_RADIUS_M if radius_m is None else radius_m
    k = max(1, int(round(radius_m / res)))
    size = 2 * k + 1
    # Morphological closing: dilate then erode. The result is the surface that
    # would exist if every valley narrower than the structuring element were
    # bridged over, so the difference from it is valley depth measured against
    # the shoulders rather than against a smoothed mean, which would be dragged
    # down into the valley floor.
    #
    # Rectangular max and min filters are separable, which is what makes this
    # tractable on a 43-megacell grid; a percentile filter is not.
    dilated = ndimage.maximum_filter(elev, size=size, mode="nearest")
    closed = ndimage.minimum_filter(dilated, size=size, mode="nearest")
    return np.maximum(closed - elev, 0.0).astype(np.float32)


def confinement(elev, res, radius_m=400.0):
    """Valley confinement in [0, 1].

    High where a cell sits low relative to its surroundings *and* those
    surroundings rise steeply on more than one side: a defile. Low on an open
    plain and low on a ridge crest.
    """
    k = max(1, int(round(radius_m / res)))
    size = 2 * k + 1
    lo = ndimage.minimum_filter(elev, size=size, mode="nearest")
    hi = ndimage.maximum_filter(elev, size=size, mode="nearest")
    rng = np.maximum(hi - lo, 1e-3)
    depth_below_rim = (hi - elev) / rng          # 1 at valley floor
    height_above_floor = (elev - lo) / rng       # 0 at valley floor
    return np.clip(depth_below_rim - height_above_floor, 0.0, 1.0).astype(np.float32)


# ── Driver ───────────────────────────────────────────────────────

def derive_all(dem_path, out_npz, anchor_northing=None):
    """Compute and cache every terrain derivative for one DEM product."""
    assert_sealed("terrain derivation")

    if os.path.exists(out_npz):
        print(f"  {os.path.basename(out_npz)} exists, skipping")
        return out_npz

    elev, transform, res, missing = load_dem(dem_path)
    sea, land, gaps = sea_and_land(missing)
    sea_nodata = int(sea.sum())
    sea, land = extend_sea_to_zero(elev, sea, land)
    print(f"  {os.path.basename(dem_path)}: {elev.shape} at {res:g} m  "
          f"land {land.mean() * 100:.1f}%  sea {sea.mean() * 100:.1f}%  "
          f"gaps {gaps.sum()} cells")
    print(f"  sea from nodata {sea_nodata:,}, "
          f"plus {int(sea.sum()) - sea_nodata:,} cells at or below "
          f"{cfg.COAST_ELEV_MODERN} m connected to it")

    # Derivatives need a finite surface everywhere. Sea is set to 0 m and gaps
    # to their nearest land value; both are masked out of every product after.
    work = fill_gaps(elev, gaps)
    work = np.where(np.isfinite(work), work, 0.0).astype(np.float32)

    out = {
        "res": np.float32(res),
        "transform": np.array(transform).reshape(3, 3)[:2].ravel(),
        "sea": sea,
        "land": land,
        "elev": np.where(land, work, np.nan).astype(np.float32),
        "slope": slope_deg(work, res),
        "ruggedness": ruggedness(work, res),
        "relief": local_relief(work, res),
        "incision": incision(work, res),
        "confinement": confinement(work, res),
    }

    coast = coastal_land(sea, land)
    out["coast"] = coast
    if anchor_northing is not None:
        north = transform.f            # northing of the top edge
        anchor_row = int(round((north - anchor_northing) / res))
        anchor_row = int(np.clip(anchor_row, 0, elev.shape[0] - 1))
        west, east = split_coast(coast, land, anchor_row)
        out["coast_west"] = west
        out["coast_east"] = east
        out["anchor_row"] = np.int32(anchor_row)
        print(f"  coast: {coast.sum()} cells, west terminals {west.sum()}, "
              f"east terminals {east.sum()}, anchor row {anchor_row}")

    np.savez_compressed(out_npz, **out)
    print(f"  wrote {out_npz}")
    return out_npz


def main():
    assert_sealed("terrain derivation")
    jobs = [
        (os.path.join(cfg.DATA_DIR, "dem_regional_50m.tif"),
         os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz")),
        (os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif"),
         os.path.join(cfg.DERIVED_DIR, "terrain_isthmus_10m.npz")),
    ]
    for dem, out in jobs:
        if not os.path.exists(dem):
            print(f"  {dem} not present, run acquire_dem.py first")
            continue
        derive_all(dem, out, anchor_northing=cfg.CONTAINMENT_ANCHOR[1])


if __name__ == "__main__":
    main()
