"""
Cross-evaluation of candidate lines.
====================================

Every candidate is scored on every axis, under both objectives, so the numbers
are comparable. A line solved under Model 2 is still integrated over the Model 1
surface and vice versa; otherwise "cost" means a different thing in each row and
the table is worthless.

Axes:

  structure    L1, L2, gap count, longest gap, sufficiency
  effort       spoil, man-days, calendar time at a stated workforce
  defence      observation, ground in front, weakest point
  logistics    water on the Roman side, lateral mobility, reserve ground
  resilience   cost of a second cut behind the first, and its depth
  sequence     order of encounter for a commander arriving from the north

The sequence axis is not a cost. It encodes a different decision rule: an army
marching south meets the candidates in order and may stop at the first adequate
one rather than searching for the cheapest. Least-cost analysis assumes global
optimisation under full information; a campaigning commander has neither, and
the two rules select different lines here.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import costs
import mincut
import terrain as terr

GAP_THRESHOLD = 0.5      # sufficiency below this counts as a gap
SATISFICE_TOLERANCE = 0.25   # "adequate" = within this fraction of the best


def load_line(tag):
    d = os.path.join(cfg.RESULTS_DIR, tag)
    cut = np.load(os.path.join(d, "cut.npz"))
    with open(os.path.join(d, "summary.json"), encoding="utf-8") as fh:
        meta = json.load(fh)
    return {"tag": tag, "rows": cut["rows"], "cols": cut["cols"],
            "lon": cut["lon"], "lat": cut["lat"],
            "east": cut["east"], "north": cut["north"], "meta": meta}


def load_external(path, terrain, res, origin, name):
    """Map an externally drawn line (GeoJSON LineString) onto the grid.

    Used for hand-drawn reconstructions exported from Google Earth. The line is
    resampled to the grid pitch so that per-cell integrals are comparable with
    solver output.
    """
    from pyproj import Transformer
    with open(path, encoding="utf-8") as fh:
        gj = json.load(fh)
    coords = None
    for feat in gj.get("features", [gj]):
        geom = feat.get("geometry", feat)
        if geom.get("type") == "LineString":
            coords = np.asarray(geom["coordinates"], dtype=float)
            break
    if coords is None:
        raise ValueError(f"no LineString in {path}")

    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    e, n = tf.transform(coords[:, 0], coords[:, 1])
    e, n = np.asarray(e), np.asarray(n)

    d = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(e), np.diff(n)))])
    t = np.arange(0.0, d[-1], res)
    e = np.interp(t, d, e)
    n = np.interp(t, d, n)

    e0, n0 = origin
    cols = np.clip(((e - e0) / res).astype(int), 0,
                   terrain["land"].shape[1] - 1)
    rows = np.clip(((n0 - n) / res).astype(int), 0,
                   terrain["land"].shape[0] - 1)
    keep = np.concatenate([[True], (np.diff(rows) != 0) | (np.diff(cols) != 0)])
    rows, cols, e, n = rows[keep], cols[keep], e[keep], n[keep]

    # An externally drawn line ends on the modern shoreline, which a paleo
    # scenario may have flooded, and may cross ground the scenario turns to
    # water. Trim the ends back to land so the integrals are finite, and count
    # what remains in the water: that count is a result, not a nuisance.
    land = terrain.get("land_scenario", terrain["land"])
    on_land = land[rows, cols]
    if not on_land.any():
        raise ValueError(f"{name}: no part of the line is on land")
    first, last = np.flatnonzero(on_land)[[0, -1]]
    trimmed_start, trimmed_end = int(first), int(on_land.size - 1 - last)
    sl = slice(first, last + 1)
    rows, cols, e, n = rows[sl], cols[sl], e[sl], n[sl]

    interior_sea = int(np.sum(~land[rows, cols]))
    if interior_sea or trimmed_start or trimmed_end:
        print(f"  {name}: trimmed {trimmed_start} cells at the west end and "
              f"{trimmed_end} at the east end back to land; "
              f"{interior_sea} interior cells still fall in water under this "
              f"scenario")

    # Interior water is bridged for the cost integral by treating those cells
    # as the most expensive land on the line, rather than as infinite, so one
    # displaced cell does not make the whole comparison meaningless.
    return {"tag": name, "rows": rows, "cols": cols,
            "lon": coords[:, 0], "lat": coords[:, 1],
            "east": e, "north": n, "meta": None,
            "interior_sea_cells": interior_sea,
            "trimmed_cells": trimmed_start + trimmed_end}


def _segments(rows, cols, res):
    dr = np.diff(rows.astype(np.float64))
    dc = np.diff(cols.astype(np.float64))
    return np.hypot(dr, dc) * res


def gap_structure(suff, seg):
    """Contiguous runs where the terrain does not do the work."""
    gap = suff < GAP_THRESHOLD
    if gap.size < 2:
        return 0, 0.0, []
    mid = gap[:-1] & gap[1:]
    lab, n = ndimage.label(mid)
    lengths = []
    for i in range(1, n + 1):
        lengths.append(float(seg[lab == i].sum()))
    lengths.sort(reverse=True)
    return n, (lengths[0] if lengths else 0.0), lengths


def fallback_cut(b, land, west, east, res, rows, cols, buffer_m=None):
    """Cheapest second cut with a corridor around the first one forbidden."""
    buffer_m = cfg.FALLBACK_BUFFER_M if buffer_m is None else buffer_m
    mask = np.zeros(land.shape, dtype=bool)
    mask[rows, cols] = True
    k = max(1, int(round(buffer_m / res)))
    forbidden = ndimage.binary_dilation(mask, structure=np.ones((3, 3), bool),
                                        iterations=k)
    allowed = land & ~forbidden
    try:
        cut = mincut.solve_cut(b, allowed, west & allowed, east & allowed,
                               res, connectivity=cfg.BARRIER_CONNECTIVITY)
    except RuntimeError:
        return None
    l1, _ = mincut.smoothed_length(cut["rows"], cut["cols"], res)
    # Depth: how far behind the primary line the fallback sits, north-positive.
    depth = float(np.mean(rows) - np.mean(cut["rows"])) * res
    return {"cost": cut["cost"], "L1_km": l1 / 1000.0, "depth_m": depth,
            "rows": cut["rows"], "cols": cut["cols"]}


def evaluate(line, s1, s2, parts, land, west, east, res, with_fallback=True):
    r, c = line["rows"], line["cols"]
    seg = _segments(r, c, res)
    suff = s1["sufficiency"][r, c]
    a = s1["A"][r, c]
    b1 = s1["B"][r, c]
    b2 = s2["B"][r, c]

    # Cells the scenario puts under water carry infinite defender cost. For a
    # solver output that never happens; for an externally drawn line it does,
    # and one such cell would otherwise make every cost row read "inf" and
    # destroy the comparison. Substitute the most expensive land value on the
    # line and report the substitution count.
    for arr in (b1, b2):
        bad = ~np.isfinite(arr)
        if bad.any():
            arr[bad] = np.max(arr[~bad]) if (~bad).any() else 1.0
    bad_a = ~np.isfinite(a)
    if bad_a.any():
        a[bad_a] = cfg.A_BASE
        suff[bad_a] = 0.0

    seg_mid = lambda v: 0.5 * (v[:-1] + v[1:])  # noqa: E731

    l1, _ = mincut.smoothed_length(r, c, res)
    l1_raw = float(seg.sum())
    scale = l1 / max(l1_raw, 1e-9)
    l2 = float(np.sum(seg * (1.0 - seg_mid(suff))) * scale)
    l2_hard = float(np.sum(seg[seg_mid(suff) < GAP_THRESHOLD]) * scale)

    n_gaps, longest_gap, gap_lengths = gap_structure(suff, seg)

    spoil = l2 * cfg.DITCH_SECTION_M2
    man_days = spoil / cfg.EXCAVATION_M3_PER_MAN_DAY
    days = man_days / cfg.ILLUSTRATIVE_WORKFORCE

    obs_adv = parts["observation"][r, c]      # penalty, 0 good 1 bad
    water = parts["water"][r, c]
    lateral = parts["lateral"][r, c]
    reserve = parts["reserve"][r, c]

    out = {
        "tag": line["tag"],
        "L1_km": l1 / 1000.0,
        "L1_raw_km": l1_raw / 1000.0,
        "L2_km": l2 / 1000.0,
        "L2_hard_km": l2_hard / 1000.0,
        "frac_artificial": l2 / max(l1, 1e-9),
        "n_gaps": int(n_gaps),
        "longest_gap_km": longest_gap * scale / 1000.0,
        "gap_km_top3": [round(g * scale / 1000.0, 2) for g in gap_lengths[:3]],
        "mean_sufficiency": float(np.mean(suff)),
        "frac_free": float(np.mean(suff >= 0.99)),

        "cost_build": float(np.sum(seg * seg_mid(b1))),
        "cost_hold": float(np.sum(seg * seg_mid(b2))),

        "spoil_m3": spoil,
        "man_days": man_days,
        "days_at_workforce": days,

        "mean_A": float(np.mean(a[np.isfinite(a)])),
        "min_A": float(np.min(a[np.isfinite(a)])),
        "frac_A_below_free": float(np.mean(a <= cfg.A_FREE)),

        "observation_penalty": float(np.mean(obs_adv)),
        "water_penalty": float(np.mean(water)),
        "frac_water_supplied": float(np.mean(water <= 0.01)),
        "lateral_penalty": float(np.mean(lateral)),
        "reserve_penalty": float(np.mean(reserve)),

        "centroid_lat": float(np.mean(line["lat"])),
        "north_extent_lat": float(np.max(line["lat"])),
        "interior_sea_cells": line.get("interior_sea_cells", 0),
        "is_schematic": line.get("meta") is None,
    }

    if with_fallback:
        fb = fallback_cut(s2["B"], land, west, east, res, r, c)
        if fb is None:
            out["fallback_cost_ratio"] = None
            out["fallback_L1_km"] = None
            out["fallback_depth_km"] = None
        else:
            out["fallback_cost_ratio"] = fb["cost"] / max(out["cost_hold"], 1e-9)
            out["fallback_L1_km"] = fb["L1_km"]
            out["fallback_depth_km"] = fb["depth_m"] / 1000.0
    return out


def sequence_analysis(rows):
    """Order of encounter for a commander marching south, and whether a
    satisficing rule would stop at each candidate.

    A satisficer moving south stops at the first line whose cost is within
    ``SATISFICE_TOLERANCE`` of the best line available anywhere further south.
    An optimiser with complete local knowledge takes the cheapest outright.
    """
    ordered = sorted(rows, key=lambda r: -r["centroid_lat"])
    for i, row in enumerate(ordered, 1):
        row["encounter_order"] = i

    best_hold = min(r["cost_hold"] for r in ordered)
    satisficer = None
    for row in ordered:
        remaining = [r for r in ordered
                     if r["encounter_order"] >= row["encounter_order"]]
        best_ahead = min(r["cost_hold"] for r in remaining)
        adequate = row["cost_hold"] <= best_ahead * (1 + SATISFICE_TOLERANCE)
        row["adequate_on_arrival"] = bool(adequate)
        row["excess_over_best"] = row["cost_hold"] / best_hold - 1.0
        if adequate and satisficer is None:
            satisficer = row["tag"]
    for row in ordered:
        row["satisficer_choice"] = (row["tag"] == satisficer)
        row["optimiser_choice"] = (row["cost_hold"] == best_hold)
    return ordered


def main():
    tags = sys.argv[1:] or ["m2_anchor38.83", "m2_unconstrained",
                            "m1_unconstrained"]

    t = dict(np.load(os.path.join(cfg.DERIVED_DIR,
                                  "terrain_regional_50m.npz"),
                     allow_pickle=False))
    h = dict(np.load(os.path.join(cfg.DERIVED_DIR, "hydro_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    origin = (float(tr[2]), float(tr[5]))

    s1 = costs.build_surfaces(t, h, logistic_weight=0.0)
    s2 = costs.build_surfaces(t, h, logistic_weight=1.0)
    parts = s2["logistic_parts"]
    land = s2["land"]

    anchor_rc = mincut.anchor_cell(t, res, origin)
    _, west, east = terr.coastal_terminals(s2["sea"], land, anchor_rc[0])
    # Externally drawn lines are clipped against the land of the *scenario*,
    # not the modern coastline, or their coastal ends fall in flooded ground.
    t["land_scenario"] = land

    lines = []
    for tag in tags:
        # A tag may name a solver run under results/, or an externally drawn
        # line given either as a bare filename in holdout/ or as a full path.
        candidates = [os.path.join(cfg.HOLDOUT_DIR, tag), tag]
        path = next((p for p in candidates
                     if p.endswith(".geojson") and os.path.exists(p)), None)
        if path is not None:
            name = os.path.basename(path).replace(".geojson", "")
            lines.append(load_external(path, t, res, origin, name))
        else:
            lines.append(load_line(tag))

    rows = [evaluate(ln, s1, s2, parts, land, west, east, res) for ln in lines]
    rows = sequence_analysis(rows)

    out = os.path.join(cfg.RESULTS_DIR, "comparison.json")
    with open(out, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1)
    print(f"wrote {out}\n")
    _print_table(rows)
    _write_markdown(rows)


AXES = [
    ("Structure", [
        ("L1, functional line", "L1_km", "{:.1f} km"),
        ("L2, artificial works", "L2_km", "{:.1f} km"),
        ("artificial fraction", "frac_artificial", "{:.0%}"),
        ("gaps in the natural chain", "n_gaps", "{:.0f}"),
        ("longest single gap", "longest_gap_km", "{:.2f} km"),
        ("mean sufficiency", "mean_sufficiency", "{:.2f}"),
    ]),
    ("Effort and time", [
        ("spoil", "spoil_m3", "{:,.0f} m3"),
        ("man-days", "man_days", "{:,.0f}"),
        ("days at 20,000 diggers", "days_at_workforce", "{:.1f}"),
    ]),
    ("Cost, cross-evaluated", [
        ("cost to build (M1 surface)", "cost_build", "{:,.0f}"),
        ("cost to build and hold (M2)", "cost_hold", "{:,.0f}"),
        ("excess over cheapest", "excess_over_best", "{:+.0%}"),
    ]),
    ("Defensibility", [
        ("mean attacker cost in front", "mean_A", "{:.2f}"),
        ("weakest point, attacker cost", "min_A", "{:.2f}"),
        ("line easily crossed", "frac_A_below_free", "{:.1%}"),
        ("overlooked (0 good, 1 bad)", "observation_penalty", "{:.2f}"),
    ]),
    ("Logistics", [
        ("water on Roman side", "water_penalty", "{:.2f}"),
        ("fraction fully supplied", "frac_water_supplied", "{:.0%}"),
        ("lateral mobility penalty", "lateral_penalty", "{:.2f}"),
        ("reserve ground penalty", "reserve_penalty", "{:.2f}"),
    ]),
    ("Resilience", [
        ("fallback cost / primary", "fallback_cost_ratio", "{:.2f}"),
        ("fallback line length", "fallback_L1_km", "{:.1f} km"),
        ("fallback depth behind", "fallback_depth_km", "{:+.1f} km"),
    ]),
    ("Provenance", [
        ("hand-drawn, reconstructed", "is_schematic", "{}"),
        ("cells in water this scenario", "interior_sea_cells", "{:.0f}"),
    ]),
    ("Sequence of encounter", [
        ("order arriving from north", "encounter_order", "{:.0f}"),
        ("adequate on arrival", "adequate_on_arrival", "{}"),
        ("a satisficer stops here", "satisficer_choice", "{}"),
        ("an optimiser picks this", "optimiser_choice", "{}"),
    ]),
]


def _fmt(row, key, spec):
    v = row.get(key)
    if v is None:
        return "n/a"
    if isinstance(v, bool):
        return "yes" if v else "no"
    try:
        return spec.format(v)
    except (ValueError, TypeError):
        return str(v)


def _print_table(rows):
    w = 30
    head = "".ljust(w) + "".join(r["tag"][:20].ljust(22) for r in rows)
    print(head)
    print("-" * len(head))
    for group, items in AXES:
        print(f"\n{group}")
        for label, key, spec in items:
            line = ("  " + label).ljust(w)
            line += "".join(_fmt(r, key, spec).ljust(22) for r in rows)
            print(line)


def _write_markdown(rows):
    path = os.path.join(cfg.RESULTS_DIR, "comparison.md")
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("# Candidate comparison\n\n")
        fh.write("Cross-evaluated: every line is integrated over both cost "
                 "surfaces, so the cost rows are comparable.\n\n")
        fh.write("| | " + " | ".join(r["tag"] for r in rows) + " |\n")
        fh.write("|---|" + "---|" * len(rows) + "\n")
        for group, items in AXES:
            fh.write(f"| **{group}** |" + " |" * len(rows) + "\n")
            for label, key, spec in items:
                fh.write(f"| {label} | "
                         + " | ".join(_fmt(r, key, spec) for r in rows)
                         + " |\n")
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
