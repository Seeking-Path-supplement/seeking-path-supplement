"""
Is the landfall the terrain's answer, or the starting band's?
=============================================================

The seeking walk begins somewhere along a permitted stretch of the Tyrrhenian
coast and ends wherever it reaches the Ionian. The eastern landfall is therefore
an output. That only means something if the output is not the input carried
across the peninsula.

So move the permitted stretch and change its width, and watch what the landfall
does.

    if the landfall is an artefact      it follows the band, metre for metre
    if the terrain decides              it stays where it is

The statistic is the slope of landfall northing against band-centre northing,
fitted across the offsets. A slope near 1 means the model is reporting its own
starting condition back. A slope near 0 means the ground is choosing.

This is the control the ensemble export asserted in prose. It is computed here
so that the claim and the number are the same object.
"""

import json
import os
import sys
import time

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import barrier_chain as bc
import config as cfg
import seeking_path as sp
from guard import assert_sealed

# The band as the main analysis sets it: centred near Vibo, 12 km either way.
BASE_LON, BASE_LAT = 16.100, 38.676
BASE_HALF_SPAN_M = 12000.0

OFFSETS_KM = (-25.0, -12.5, 0.0, 12.5, 25.0)   # move the band along the coast
WIDTH_FACTORS = (1.0 / 3.0, 1.0, 3.0)          # and change its width threefold
N_PER_SETTING = int(os.environ.get("CRASSUS_N_PER_SETTING", "40"))

M_PER_DEG_LAT = 111_132.0


def run_setting(obs, land, east, to_east, res, e0, n0, offset_m, half_span_m,
                coast_west, rng):
    """One band setting. Returns the traverses it produced."""
    from pyproj import Geod, Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    geod = Geod(ellps="WGS84")

    _, bn = tf.transform(BASE_LON, BASE_LAT)
    cn = bn + offset_m                  # a positive offset moves the band north
    cr = int(round((n0 - cn) / res))
    span = int(round(half_span_m / res))

    band = np.zeros_like(coast_west)
    band[max(0, cr - span):cr + span] = True
    starts = np.argwhere(coast_west & band)
    if len(starts) == 0:
        return {"n_starts": 0, "traverses": [], "band_north": float(cn)}

    out = []
    for _ in range(N_PER_SETTING):
        s = starts[rng.integers(len(starts))]
        bm = sp.BARRIER_M * rng.uniform(0.8, 1.25)
        hw = sp.HEADING_W * rng.uniform(0.8, 1.25)
        p, _dug = sp.iterated(tuple(s), obs, land, east, res, rng, bm, hw,
                              to_east=to_east)
        if p.shape[0] < 4:
            continue
        rr, cc = [], []
        for k in range(len(p) - 1):
            a, b = sp.segment(p[k], p[k + 1], res)
            rr.append(a)
            cc.append(b)
        rr = np.concatenate(rr)
        cc = np.concatenate(cc)
        lon, lat = tb.transform(e0 + (cc + 0.5) * res, n0 - (rr + 0.5) * res)
        lon, lat = np.asarray(lon), np.asarray(lat)
        _, _, seg = geod.inv(lon[:-1], lat[:-1], lon[1:], lat[1:])
        length_km = float(seg.sum()) / 1000.0
        if length_km < 25:
            continue
        out.append({"start_lat": float(lat[0]), "start_lon": float(lon[0]),
                    "end_lat": float(lat[-1]), "end_lon": float(lon[-1]),
                    "length_km": length_km})
    return {"n_starts": int(len(starts)), "traverses": out,
            "band_north": float(cn)}


def main():
    assert_sealed("displacement control")
    t0 = time.time()

    t = dict(np.load(os.path.join(cfg.DERIVED_DIR, "terrain_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])
    land = t["land"]
    z = np.nan_to_num(t["elev"], nan=0.0).astype(np.float32)

    print("  measuring directional obstruction ...", flush=True)
    obs = bc.directional_obstruction(z, res)

    # The eastern coast is left as wide as the main analysis leaves it, so that
    # nothing about the landing is constrained by this control.
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    _, bn = tf.transform(BASE_LON, BASE_LAT)
    br = int(round((n0 - bn) / res))
    span = int(round(BASE_HALF_SPAN_M / res))
    eb = np.zeros_like(t["coast_east"])
    eb[max(0, br - 4 * span):br + 4 * span] = True
    east = t["coast_east"] & eb
    to_east = ndimage.distance_transform_edt(~east, sampling=res)
    coast_west = t["coast_west"]

    rows = []
    n_total = len(OFFSETS_KM) * len(WIDTH_FACTORS)
    k = 0
    for wf in WIDTH_FACTORS:
        for off in OFFSETS_KM:
            k += 1
            rng = np.random.default_rng(cfg.NULL_SEED + k)
            half = BASE_HALF_SPAN_M * wf
            print(f"  [{k}/{n_total}] offset {off:+6.1f} km, "
                  f"half-span {half / 1000:5.1f} km ...", end="", flush=True)
            r = run_setting(obs, land, east, to_east, res, e0, n0,
                            off * 1000.0, half, coast_west, rng)
            tv = r["traverses"]
            if tv:
                lats = np.array([x["end_lat"] for x in tv])
                lons = np.array([x["end_lon"] for x in tv])
                slats = np.array([x["start_lat"] for x in tv])
                med_lat, med_lon = float(np.median(lats)), float(np.median(lons))
                spread_km = float(lats.std() * M_PER_DEG_LAT / 1000.0)
                med_start_lat = float(np.median(slats))
            else:
                med_lat = med_lon = spread_km = med_start_lat = float("nan")
            print(f" {len(tv):3d} traverses, landfall {med_lat:.4f} N",
                  flush=True)
            rows.append({"offset_km": off, "width_factor": wf,
                         "half_span_km": half / 1000.0,
                         "n_starts": r["n_starts"], "n_traverses": len(tv),
                         "median_start_lat": med_start_lat,
                         "median_landfall_lat": med_lat,
                         "median_landfall_lon": med_lon,
                         "landfall_spread_km": spread_km})

    # The statistic: how far does the landfall move per kilometre of start?
    base = [r for r in rows if r["width_factor"] == 1.0
            and np.isfinite(r["median_landfall_lat"])]
    if len(base) >= 3:
        x = np.array([r["median_start_lat"] for r in base]) * M_PER_DEG_LAT
        y = np.array([r["median_landfall_lat"] for r in base]) * M_PER_DEG_LAT
        slope, _ = np.polyfit(x - x.mean(), y - y.mean(), 1)
        resid = (y - y.mean()) - slope * (x - x.mean())
        rmse_km = float(np.sqrt(np.mean(resid ** 2)) / 1000.0)
        landfall_shift_km = float((y.max() - y.min()) / 1000.0)
        start_shift_km = float((x.max() - x.min()) / 1000.0)
    else:
        slope = rmse_km = landfall_shift_km = start_shift_km = float("nan")

    # And whether widening the band changes the answer at all.
    by_width = {}
    for wf in WIDTH_FACTORS:
        g = [r["median_landfall_lat"] for r in rows
             if r["width_factor"] == wf
             and np.isfinite(r["median_landfall_lat"])]
        by_width[f"{wf:.3f}"] = float(np.median(g)) if g else float("nan")
    wv = [v for v in by_width.values() if np.isfinite(v)]
    width_range_km = (float((max(wv) - min(wv)) * M_PER_DEG_LAT / 1000.0)
                      if len(wv) > 1 else float("nan"))

    out = {"n_per_setting": N_PER_SETTING,
           "offsets_km": list(OFFSETS_KM),
           "width_factors": list(WIDTH_FACTORS),
           "base_half_span_km": BASE_HALF_SPAN_M / 1000.0,
           "settings": rows,
           "displacement_slope": float(slope),
           "slope_residual_rmse_km": rmse_km,
           "start_band_shift_km": start_shift_km,
           "landfall_shift_km": landfall_shift_km,
           "median_landfall_by_width": by_width,
           "landfall_range_across_widths_km": width_range_km,
           "seconds": round(time.time() - t0, 1)}

    jp = os.path.join(cfg.RESULTS_DIR, "displacement_control.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=2)

    md = ["# Displacement control", "",
          "Moving the permitted starting stretch along the coast, and changing "
          "its width, to see whether the landfall follows.", "",
          f"{N_PER_SETTING} traverses per setting; base half-span "
          f"{BASE_HALF_SPAN_M / 1000:.0f} km.", "",
          "| offset | half-span | n | median start | median landfall | spread |",
          "|---:|---:|---:|---|---|---:|"]
    for r in rows:
        md.append(f"| {r['offset_km']:+.1f} km | {r['half_span_km']:.1f} km | "
                  f"{r['n_traverses']} | {r['median_start_lat']:.4f} N | "
                  f"{r['median_landfall_lat']:.4f} N "
                  f"{r['median_landfall_lon']:.4f} E | "
                  f"{r['landfall_spread_km']:.1f} km |")
    md += ["",
           f"**Displacement slope {slope:.3f}** (1.0 = the landfall is the "
           f"starting band restated; 0.0 = the ground decides), residual RMSE "
           f"{rmse_km:.1f} km.", "",
           f"The starting band was moved {start_shift_km:.1f} km along the "
           f"coast; the median landfall moved {landfall_shift_km:.1f} km.", "",
           f"Across a threefold change of band width the median landfall "
           f"varies by {width_range_km:.1f} km."]
    mp = os.path.join(cfg.RESULTS_DIR, "displacement_control.md")
    with open(mp, "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")

    print()
    print("\n".join(md[-7:]))
    print(f"\n  wrote {jp}")
    print(f"  wrote {mp}")
    print(f"  {out['seconds']:.0f} s")


if __name__ == "__main__":
    main()
