"""
Out-of-sample validation. Runs LAST.
====================================

The only script permitted to unlock the hold-out register. It must be run after
model outputs are committed, and nothing it prints may be used to choose among
model variants or to adjust a parameter. That constraint is in
PREREGISTRATION.md §7 and it is the whole point of the exercise: if a parameter
moves after this script has been read, the study is no longer preregistered.

Usage:
    CRASSUS_UNLOCK_HOLDOUT=1 python src/validate_holdout.py <run-tag> [...]

Reports, in the order §7 requires:
    1. agreement with the L0 hand-drawn line
    2. which named features the model routed through, applied as labels
    3. L1, L2, L3
    4. only then, comparison against Plutarch's 300 stadia
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_unlocked

assert_unlocked("hold-out validation")

import holdout_register as hold  # noqa: E402  (import must follow the unlock)


def load_run(tag):
    d = os.path.join(cfg.RESULTS_DIR, tag)
    with open(os.path.join(d, "summary.json"), encoding="utf-8") as fh:
        meta = json.load(fh)
    cut = np.load(os.path.join(d, "cut.npz"))
    return meta, cut


def load_l0():
    """The hand-drawn line, if it has been supplied as GeoJSON."""
    path = os.path.join(cfg.PROJECT_ROOT, hold.L0_GEOJSON)
    if not os.path.exists(path):
        return None
    with open(path, encoding="utf-8") as fh:
        gj = json.load(fh)
    for feat in gj.get("features", []):
        geom = feat.get("geometry", {})
        if geom.get("type") == "LineString":
            coords = np.asarray(geom["coordinates"], dtype=float)
            return coords[:, 0], coords[:, 1]
    return None


def _to_utm(lon, lat):
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    e, n = tf.transform(lon, lat)
    return np.asarray(e), np.asarray(n)


def _resample(e, n, step_m=100.0):
    d = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(e), np.diff(n)))])
    if d[-1] <= 0:
        return e, n
    t = np.arange(0.0, d[-1], step_m)
    return np.interp(t, d, e), np.interp(t, d, n)


def compare_to_l0(cut, l0):
    """Hausdorff distance, mean offset, and the fraction of the model line
    within 1, 2 and 5 km of the hand-drawn line."""
    me, mn = _resample(cut["east"], cut["north"])
    le, ln = _to_utm(*l0)
    le, ln = _resample(le, ln)

    d_m_to_l = np.sqrt(((me[:, None] - le[None, :]) ** 2
                        + (mn[:, None] - ln[None, :]) ** 2)).min(axis=1)
    d_l_to_m = np.sqrt(((le[:, None] - me[None, :]) ** 2
                        + (ln[:, None] - mn[None, :]) ** 2)).min(axis=1)

    return {
        "hausdorff_km": max(d_m_to_l.max(), d_l_to_m.max()) / 1000.0,
        "mean_offset_km": float(d_m_to_l.mean()) / 1000.0,
        "median_offset_km": float(np.median(d_m_to_l)) / 1000.0,
        "frac_within_1km": float(np.mean(d_m_to_l <= 1000)),
        "frac_within_2km": float(np.mean(d_m_to_l <= 2000)),
        "frac_within_5km": float(np.mean(d_m_to_l <= 5000)),
        "L0_length_km": float(np.sum(np.hypot(np.diff(le), np.diff(ln)))) / 1000.0,
    }


def plutarch_comparison(result):
    lo, hi = hold.PLUTARCH_LENGTH_BAND_KM
    out = {"band_km": [round(lo, 1), round(hi, 1)]}
    for key in ("L1_km", "L2_km", "L3_km"):
        v = result.get(key)
        if v is None:
            continue
        out[key] = {
            "value": round(v, 1),
            "in_band": bool(lo <= v <= hi),
            "ratio_to_band_centre": round(v / ((lo + hi) / 2), 3),
        }
    # Effort implied by Plutarch's stated profile, for context only.
    w = hold.PLUTARCH_DITCH_WIDTH_FT * hold.ROMAN_FOOT_M
    d = hold.PLUTARCH_DITCH_DEPTH_FT * hold.ROMAN_FOOT_M
    out["stated_ditch_section_m2"] = round(0.5 * w * d, 2)
    if result.get("L2_km"):
        out["implied_spoil_Mm3_at_L2"] = round(
            0.5 * w * d * result["L2_km"] * 1000 / 1e6, 3)
    return out


def main():
    tags = sys.argv[1:]
    if not tags:
        print(__doc__)
        return

    l0 = load_l0()
    if l0 is None:
        print(f"note: {hold.L0_GEOJSON} not present; the L0 geometry "
              "comparison is skipped and only its stated length is used.\n")

    for tag in tags:
        meta, cut = load_run(tag)
        res = meta["result"]
        print(f"=== {tag} ===")
        print(f"  params: {json.dumps(meta['params'], default=str)[:160]}...")

        print("\n  1. agreement with L0")
        if l0 is not None:
            cmp = compare_to_l0(cut, l0)
            for k, v in cmp.items():
                print(f"     {k:22s} {v:.3f}")
        else:
            print(f"     L0 stated length {hold.L0_LENGTH_KM} km, "
                  f"model L1 {res['L1_km']:.1f} km, "
                  f"difference {res['L1_km'] - hold.L0_LENGTH_KM:+.1f} km")
            print("     geometry comparison unavailable")

        print("\n  2. named features (labels applied after the fact)")
        print(f"     west terminus {res['west_terminus']}  "
              f"east terminus {res['east_terminus']}")
        for name, note in hold.L0_PLACES.items():
            print(f"     {name:14s} {note}")

        print("\n  3. length measures")
        print(f"     L1 {res['L1_km']:.1f} km (raw {res['L1_raw_km']:.1f})   "
              f"L2 {res['L2_km']:.1f} km   L3 {res['L3_km']:.1f} km")
        print(f"     mean sufficiency {res['mean_sufficiency']:.2f}   "
              f"free fraction {res['frac_free'] * 100:.0f}%")

        print("\n  4. Plutarch, only now")
        print(f"     {hold.PLUTARCH_SOURCE}: {hold.PLUTARCH_STADIA} stadia")
        pc = plutarch_comparison(res)
        print(f"     band {pc['band_km'][0]}-{pc['band_km'][1]} km")
        for key in ("L1_km", "L2_km", "L3_km"):
            if key in pc:
                e = pc[key]
                print(f"     {key:6s} {e['value']:6.1f} km   "
                      f"in band: {e['in_band']}   "
                      f"ratio to centre {e['ratio_to_band_centre']}")
        print(f"     stated ditch section {pc['stated_ditch_section_m2']} m2; "
              f"spoil at L2 {pc.get('implied_spoil_Mm3_at_L2')} Mm3")

        print("\n  5. Dossone della Melia (excluded from the model)")
        print(f"     {hold.MELIA['note']}")
        print()


if __name__ == "__main__":
    main()
