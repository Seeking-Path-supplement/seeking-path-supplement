"""
The sector at 10 m: does the way through survive the resolution?
================================================================

At 50 m every passage across the Serre measures 100 to 140 m of usable width,
which is two or three cells. That is the resolution floor, not a measurement.
This module rebuilds the sector at native 10 m and asks whether those passages
are real.

Two separate questions, reported separately, because conflating them would make
the result look sharper than it is:

  conditional   hold the 50 m line fixed and measure the corridors against it
  robustness    re-solve the line inside the sector at 10 m and see if it stays

The second matters because 10 m does not merely sharpen A, it changes it.
Incision and slope are computed natively, ravines stop being bridged over by the
coarse grid, local A rises, sufficiency shifts. A line derived from the coarse
surface may not be where the fine surface would put it.

The search is not aimed at the predicted breach. It covers the whole sector and
is free to find something better elsewhere, or nothing at all.

Contributing area stays at 50 m
-------------------------------
Discharge is a regional quantity and a 20 km window would clip the basins that
feed these streams. So channel *strength* is sampled from the 50 m grid while
channel *position* comes from 10 m incision, which is where the fine resolution
actually earns its keep.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import costs
import terrain as terr
from guard import assert_sealed


# ── Loading ──────────────────────────────────────────────────────

def load_sector():
    """Read the sector window from the 10 m product and derive terrain."""
    import rasterio
    from rasterio.windows import from_bounds

    path = os.path.join(cfg.DATA_DIR, "dem_isthmus_10m.tif")
    e0, n0, e1, n1 = cfg.SECTOR_UTM
    with rasterio.open(path) as src:
        win = from_bounds(e0, n0, e1, n1, src.transform)
        elev = src.read(1, window=win).astype(np.float32)
        transform = src.window_transform(win)
        nodata = src.nodata if src.nodata is not None else -9999.0
    res = float(abs(transform.a))
    missing = (elev == nodata) | ~np.isfinite(elev)
    elev = elev.copy()
    elev[missing] = np.nan

    sea, land, gaps = terr.sea_and_land(missing)
    sea, land = terr.extend_sea_to_zero(elev, sea, land)
    work = terr.fill_gaps(elev, gaps)
    work = np.where(np.isfinite(work), work, 0.0).astype(np.float32)

    # The coarse line was solved under a paleo shoreline. Building the sector on
    # the modern one leaves a strip of land beyond each terminus that the line
    # does not cover, and a flood fill then leaks around its ends: the line
    # stops separating the window at all.
    sea, land, _wet = costs.apply_scenario(
        np.where(land, work, np.nan).astype(np.float32), sea, land,
        cfg.PALEO_DEFAULT)

    print(f"  sector {elev.shape} at {res:g} m, land {land.mean() * 100:.1f}% "
          f"under paleo scenario '{cfg.PALEO_DEFAULT}'")
    return {
        "elev": np.where(land, work, np.nan).astype(np.float32),
        "work": work, "land": land, "sea": sea, "res": res,
        "origin": (float(transform.c), float(transform.f)),
        "slope": terr.slope_deg(work, res),
        "ruggedness": terr.ruggedness(work, res),
        "incision": terr.incision(work, res),
        "confinement": terr.confinement(work, res),
    }


def sample_catchment(sec):
    """Contributing area from the 50 m regional grid, sampled into 10 m."""
    reg = np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"),
                  allow_pickle=False)
    cat = reg["catchment"]
    rt = np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"),
                 allow_pickle=False)["transform"]
    re0, rn0, rres = float(rt[2]), float(rt[5]), 50.0

    h, w = sec["land"].shape
    e0, n0 = sec["origin"]
    res = sec["res"]
    cols = np.arange(w) * res + e0 + res / 2
    rows = np.arange(h) * res
    east = np.broadcast_to(cols, (h, w))
    north = (n0 - rows - res / 2)[:, None]

    rc = np.clip(((east - re0) / rres).astype(np.int32), 0, cat.shape[1] - 1)
    rr = np.clip(((rn0 - north) / rres).astype(np.int32), 0, cat.shape[0] - 1)
    return cat[rr, rc]


# ── Openness, as a proxy for being seen ──────────────────────────

def openness(work, res, radii_m=(200.0, 600.0, 1500.0)):
    """How exposed a cell is to observation from around it, in [0, 1].

    A cell in a defile is screened; a cell on an open slope is not. Computed as
    the fraction of sampled directions and distances in which the surrounding
    ground is *lower* than the cell, which is cheap and needs no viewshed.

    This is deliberately a terrain measure, not a line-of-sight calculation from
    Roman positions. A full viewshed over nine megacells is affordable only for
    a handful of observer points, and choosing those points would smuggle in an
    assumption about where the garrison stood.
    """
    dirs = [(-1, 0), (1, 0), (0, -1), (0, 1),
            (-1, -1), (-1, 1), (1, -1), (1, 1)]
    total = np.zeros_like(work, dtype=np.float32)
    count = 0
    for rad in radii_m:
        k = max(1, int(round(rad / res)))
        for dr, dc in dirs:
            shifted = np.roll(np.roll(work, dr * k, axis=0), dc * k, axis=1)
            total += (work > shifted).astype(np.float32)
            count += 1
    return (total / max(count, 1)).astype(np.float32)


# ── Weather ──────────────────────────────────────────────────────

def snow_fraction(elev):
    """How much lying snow to expect, 0 to 1, by elevation."""
    return np.clip((np.nan_to_num(elev, nan=0.0) - cfg.SNOW_BASE_M)
                   / max(cfg.SNOW_FULL_M - cfg.SNOW_BASE_M, 1e-6),
                   0.0, 1.0).astype(np.float32)


def build_state(sec, catchment, weather, season="winter"):
    """Surfaces A, sufficiency and visibility for one weather state.

    The defender's thinning under snow is not applied as a separate discount.
    A rises with snow, sufficiency follows, and garrison follows from
    sufficiency — the same chain the model already uses. Adding a second
    "they would not expect an attempt here" term would apply the rebate twice.
    """
    spec = cfg.WEATHER_STATES[weather]
    land = sec["land"]
    snow = snow_fraction(sec["elev"]) * float(spec["snow"])

    channel, discharge = costs.seasonal_discharge(catchment, land, season)
    # Channel position refined at 10 m: a cell only counts as a watercourse if
    # the fine grid also shows it incised. This is what the resolution buys.
    incised = sec["incision"] >= 3.0
    channel = channel & (incised | (discharge > 0.6))
    discharge = np.where(channel, discharge, 0.0).astype(np.float32)

    a = costs.attacker_cost(sec["slope"], sec["ruggedness"], sec["incision"],
                            discharge, np.zeros_like(land), land)
    a = a * (1.0 + cfg.SNOW_A_PENALTY * snow)
    a[~land] = np.inf

    suff = costs.sufficiency(a)

    vis = openness(sec["work"], sec["res"])
    vis = vis * (1.0 - cfg.SNOW_VISIBILITY_LOSS * snow)
    vis = vis * (1.0 - cfg.NIGHT_VISIBILITY_LOSS * float(spec["night"]))

    return {"A": a, "sufficiency": suff, "visibility": vis.astype(np.float32),
            "channel": channel, "discharge": discharge, "snow": snow,
            "weather": weather}


# ── Throughput and breakout value ────────────────────────────────

def passable_width(a, land, res, max_a=None, step_over_m=20.0):
    """Width of usable ground, with isolated obstacles removed first.

    At 50 m the grid smoothed the traversal surface implicitly. At 10 m it does
    not, and single cells above the threshold are scattered across otherwise
    open ground — a boulder field, a gully head, one steep step. A column walks
    over those; they are not what stops an army.

    Measuring width against the raw mask therefore reports a corridor as two
    cells wide when it is in fact open, and produced exactly that: a median
    width of 20 m on nine routes out of ten, which is one cell from the nearest
    "impassable" cell rather than a real defile.

    So the mask is morphologically closed over ``step_over_m`` before the
    distance transform. An obstacle only counts if it is continuous over more
    than a stride. This is the same reasoning already applied to the percentile
    bottleneck, applied to the mask instead of to the statistic.
    """
    max_a = cfg.MASS_ARMY_MAX_A if max_a is None else max_a
    passable = land & np.isfinite(a) & (a <= max_a)

    k = max(1, int(round(step_over_m / res)))
    size = 2 * k + 1
    yy, xx = np.ogrid[-k:k + 1, -k:k + 1]
    disc = (yy * yy + xx * xx) <= k * k
    passable = ndimage.binary_closing(passable, structure=disc)
    passable &= land

    return (2.0 * ndimage.distance_transform_edt(passable, sampling=res)
            ).astype(np.float32)


def breakout_value(width, slope, visibility, sufficiency, land):
    """Where a bridgehead can be forced, as a continuous field in [0, 1].

    Not a threshold. Spartacus does not need the whole army through at once; he
    needs enough men across to hold the far side while the rest follow. A
    fifteen-metre gap is poor for a march and can still be excellent for a night
    assault.

        P(gets through)  rises with usable width, falls with slope
        P(undetected)    rises as the ground screens, and as the garrison the
                         defender rationally posts there falls

    Garrison is taken as proportional to what the terrain does NOT do, which is
    the same relation the cost model uses, so nothing new is asserted here.
    """
    p_width = np.clip(width / cfg.BREAKOUT_REF_WIDTH_M, 0.0, 1.0)
    p_slope = np.clip(1.0 - slope / cfg.SLOPE_IMPASSABLE_DEG, 0.0, 1.0)
    p_through = p_width * p_slope

    garrison = 1.0 - sufficiency            # men posted where terrain is weak
    p_undetected = (1.0 - visibility) * (1.0 - 0.7 * garrison)

    out = (p_through * p_undetected).astype(np.float32)
    out[~land] = 0.0
    return out


def main():
    assert_sealed("sector analysis at 10 m")
    out_dir = os.path.join(cfg.DERIVED_DIR, "sector10m")
    os.makedirs(out_dir, exist_ok=True)

    sec = load_sector()
    cat = sample_catchment(sec)
    print(f"  catchment sampled: max {cat.max():.0f} km2")

    states = {}
    for weather in ("normal", "snow_night"):
        st = build_state(sec, cat, weather)
        w = passable_width(st["A"], sec["land"], sec["res"])
        bv = breakout_value(w, sec["slope"], st["visibility"],
                            st["sufficiency"], sec["land"])
        st["width"] = w
        st["breakout"] = bv
        states[weather] = st
        land = sec["land"]
        print(f"  [{weather:10s}] A median {np.nanmedian(st['A'][land]):.2f}  "
              f"free {np.mean(st['sufficiency'][land] >= 0.99) * 100:.1f}%  "
              f"width median {np.median(w[land]):.0f} m  "
              f"breakout max {bv.max():.3f}")

    np.savez_compressed(
        os.path.join(out_dir, "sector.npz"),
        res=np.float32(sec["res"]),
        origin=np.array(sec["origin"]),
        land=sec["land"], sea=sec["sea"], elev=sec["elev"],
        slope=sec["slope"], incision=sec["incision"],
        A_normal=states["normal"]["A"],
        A_snow=states["snow_night"]["A"],
        suff_normal=states["normal"]["sufficiency"],
        suff_snow=states["snow_night"]["sufficiency"],
        width_normal=states["normal"]["width"],
        width_snow=states["snow_night"]["width"],
        breakout_normal=states["normal"]["breakout"],
        breakout_snow=states["snow_night"]["breakout"],
        visibility_normal=states["normal"]["visibility"],
        visibility_snow=states["snow_night"]["visibility"],
    )
    print(f"  wrote {out_dir}/sector.npz")


if __name__ == "__main__":
    main()
