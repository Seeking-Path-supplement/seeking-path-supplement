"""
Read the displacement control, and say what kind of dependence it found.
========================================================================

The control moves the permitted starting band along the coast and reports how
far the landfall moves with it. A slope near one is usually read as the landfall
being nothing but the starting band restated, and a slope near zero as the
landfall being terrain-determined. Both readings assume the relationship is a
line.

It is not. The landfalls fall into a small number of tight clusters with wide
gaps between them, so the slope is an average over a step and its residual is
large by construction. A step and a line carry quite different amounts of
information: a line says the landfall is a free parameter, while a step says the
terrain admits a few outcomes and the starting band selects among them.

This module therefore reports the decomposition rather than the slope: how many
distinguishable landfalls the sweep produces, how tightly each one holds while
the band moves beneath it, and how far apart they lie. Run after
displacement_control.py; it reads that module's output and writes its own.
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg

# A gap wider than this between sorted landfalls separates two outcomes rather
# than scattering one. Chosen as several times the within-setting spread the
# control already reports, and the sensitivity of the count to it is printed.
GAP_KM = 10.0
M_PER_DEG_LAT = 111_132.0


def cluster(lats, gap_km):
    order = np.argsort(lats)
    groups, cur = [], [order[0]]
    for a, b in zip(order, order[1:]):
        if (lats[b] - lats[a]) * M_PER_DEG_LAT / 1000.0 > gap_km:
            groups.append(cur)
            cur = []
        cur.append(b)
    groups.append(cur)
    return groups


def main():
    path = os.path.join(cfg.RESULTS_DIR, "displacement_control.json")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)

    s = d["settings"]
    land = np.array([x["median_landfall_lat"] for x in s])
    start = np.array([x["median_start_lat"] for x in s])
    off = np.array([x["offset_km"] for x in s])
    wf = np.array([x["width_factor"] for x in s])

    groups = cluster(land, GAP_KM)
    out = {"n_per_setting": d["n_per_setting"], "gap_km": GAP_KM,
           "overall_slope": d["displacement_slope"],
           "overall_residual_rmse_km": d["slope_residual_rmse_km"],
           "start_band_shift_km": d["start_band_shift_km"],
           "landfall_shift_km": d["landfall_shift_km"],
           "n_outcomes": len(groups), "outcomes": []}

    for gi, g in enumerate(sorted(groups, key=lambda g: land[list(g)].mean())):
        g = list(g)
        gl, gs = land[g], start[g]
        spread = (gl.max() - gl.min()) * M_PER_DEG_LAT / 1000.0
        band = (gs.max() - gs.min()) * M_PER_DEG_LAT / 1000.0
        within = (np.polyfit(gs, gl, 1)[0] if len(g) > 2 and band > 1e-9
                  else None)
        out["outcomes"].append({
            "mean_landfall_lat": round(float(gl.mean()), 5),
            "n_settings": len(g),
            "landfall_spread_km": round(float(spread), 2),
            "start_band_spanned_km": round(float(band), 1),
            "within_outcome_slope": (round(float(within), 4)
                                     if within is not None else None),
            "offsets_km": sorted(set(float(x) for x in off[g])),
            "width_factors": sorted(set(round(float(x), 3) for x in wf[g]))})

    means = [o["mean_landfall_lat"] for o in out["outcomes"]]
    out["outcome_separation_km"] = [
        round((b - a) * M_PER_DEG_LAT / 1000.0, 1)
        for a, b in zip(means, means[1:])]
    out["max_within_outcome_spread_km"] = round(
        max(o["landfall_spread_km"] for o in out["outcomes"]), 2)
    out["sensitivity_of_count_to_gap"] = {
        str(gk): len(cluster(land, gk)) for gk in (5.0, 10.0, 20.0, 40.0)}

    md = ["# Displacement control: what kind of dependence", "",
          f"Starting band moved {out['start_band_shift_km']:.0f} km along the "
          f"coast; landfall moved {out['landfall_shift_km']:.0f} km, an overall "
          f"slope of {out['overall_slope']:.2f} with a residual of "
          f"{out['overall_residual_rmse_km']:.1f} km.", "",
          "A residual that large is not a line. The landfalls separate "
          "into distinct outcomes:", "",
          "| landfall | settings | spread | band spanned | slope within |",
          "|---:|---:|---:|---:|---:|"]
    for o in out["outcomes"]:
        w = (f"{o['within_outcome_slope']:.3f}"
             if o["within_outcome_slope"] is not None else "—")
        md.append(f"| {o['mean_landfall_lat']:.4f} N | {o['n_settings']} | "
                  f"{o['landfall_spread_km']:.1f} km | "
                  f"{o['start_band_spanned_km']:.0f} km | {w} |")
    md += ["", f"Separations between outcomes: "
               + ", ".join(f"{x:.0f} km" for x in out["outcome_separation_km"])
               + f". Largest spread within an outcome: "
                 f"{out['max_within_outcome_spread_km']:.1f} km.", "",
           f"Number of outcomes under other gap thresholds: "
           + ", ".join(f"{k} km -> {v}"
                       for k, v in out["sensitivity_of_count_to_gap"].items())
           + ".", ""]

    if out["n_outcomes"] == 1:
        md.append("One outcome: the landfall is terrain-determined across the "
                  "whole permitted band, and the control passes.")
    elif out["n_outcomes"] >= len(s) - 1:
        md.append("As many outcomes as settings: the landfall tracks the "
                  "starting band continuously and carries no terrain "
                  "information. The control fails.")
    else:
        p = np.array([o["n_settings"] for o in out["outcomes"]], float)
        p /= p.sum()
        out["outcome_entropy_bits"] = round(float(-(p * np.log2(p)).sum()), 3)
        out["outcome_entropy_ceiling_bits"] = round(
            float(np.log2(out["n_outcomes"])), 3)
        md.append(f"{out['n_outcomes']} outcomes from {len(s)} settings. The "
                  f"landfall is neither free nor determined: the terrain admits "
                  f"{out['n_outcomes']} landfalls, each stable to "
                  f"{out['max_within_outcome_spread_km']:.1f} km while the band "
                  f"moves tens of kilometres beneath it, and the starting band "
                  f"selects between them. The endpoint therefore resolves at "
                  f"most "
                  f"{out['outcome_entropy_ceiling_bits']:.0f} bit(s) about the "
                  f"terrain and nothing finer. The realised split across these "
                  f"settings gives "
                  f"{out['outcome_entropy_bits']:.3f} bits, but that figure "
                  f"describes how the sweep was laid out rather than how often "
                  f"nature takes each outcome, so the bound is the result and "
                  f"the entropy is not a posterior. Any claim resolving the "
                  f"landfall more precisely than the separation between "
                  f"outcomes is a claim about the starting band.")

    jp = os.path.join(cfg.RESULTS_DIR, "displacement_decompose.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=1)
    mp = os.path.join(cfg.RESULTS_DIR, "displacement_decompose.md")
    with open(mp, "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")
    print("\n".join(md))
    print(f"\n  wrote {jp}\n  wrote {mp}")


if __name__ == "__main__":
    main()
