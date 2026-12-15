"""
Hand-traced candidate lines, measured as drawn
==============================================

The author traces; the model measures. This measures candidate lines from sea to
sea before anything is adjusted, and records the result. Three measures, each
already in use:

1. **Barrier effect** (`compare_lines.measure`): works(E), the length along the
   line where crossing costs less than the line's cheapest crossing plus E, and
   the openings, for E = 5, 10, 20, 40 km-equivalent.
2. **Walls and gaps inside the Serre** (`serre_chains.measure_line`): where an
   attacker from the front must gain at least 12 m on steep ground within
   200 m, by the easiest approach.
3. **Length** as drawn, geodesic. The length definition is still open; the
   proposal (primary: simplified at 100 m tolerance; also 50 and 250 m) is
   shown beside it and marked as a proposal.

Control: each candidate displaced 1 and 2 km north and south, measured the
same way. If the trace sits on the ground that does the work, its copies do
worse.

The candidates of 1 Nov 2026:
- **A**: the yellow line (`holdout/L0_yellow_line.geojson`), from the coast
  east of Vibo Marina to vertex 80 of line 2, then line 2 to the Ionian at
  Soverato.
- **B**: as A, with the southern variant of the middle
  (`holdout/L0_yellow_line_2.geojson`) between vertices 7 and 25 of the yellow
  line.

Joins between traced pieces are straight; their lengths are recorded.

    python src/measure_candidates.py
"""

import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl
import config as cfg
import serre_chains as sc
from guard import assert_sealed

HOLDOUT = os.path.join(cfg.PROJECT_ROOT, "holdout")
DISPLACEMENTS_KM = (-2.0, -1.0, 1.0, 2.0)
TOLERANCES_M = (50.0, 100.0, 250.0)
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "candidates.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "candidates.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "candidates.kmz")


def hav_km(a, b):
    lon1, lat1, lon2, lat2 = map(math.radians, (*a, *b))
    h = (math.sin((lat2 - lat1) / 2) ** 2
         + math.cos(lat1) * math.cos(lat2) * math.sin((lon2 - lon1) / 2) ** 2)
    return 2 * 6371.0088 * math.asin(math.sqrt(h))


def nearest(p, line):
    j = min(range(len(line)), key=lambda i: hav_km(p, line[i]))
    return j, hav_km(p, line[j])


def candidates():
    """Candidate polylines with a part label per vertex, and the joins."""
    l2 = cl.geojson_line("L0_line2.geojson")
    y1 = cl.geojson_line("L0_yellow_line.geojson")
    y2 = cl.geojson_line("L0_yellow_line_2.geojson")
    j2, gap_end = nearest(y1[-1], l2)
    tail = l2[j2:]
    a0, gap_a0 = nearest(y2[0], y1)
    a1, gap_a1 = nearest(y2[-1], y1)
    out = {
        "A": {"coords": y1 + tail,
              "part": ["yellow"] * len(y1) + ["line2_east"] * len(tail),
              "joins_km": {"yellow to line 2": gap_end}},
        "B": {"coords": y1[:a0 + 1] + y2 + y1[a1:] + tail,
              "part": (["yellow"] * (a0 + 1) + ["yellow_2"] * len(y2)
                       + ["yellow"] * (len(y1) - a1) + ["line2_east"] * len(tail)),
              "joins_km": {"yellow to variant": gap_a0,
                           "variant to yellow": gap_a1,
                           "yellow to line 2": gap_end}},
    }
    for c in out.values():
        c["line2_from_vertex"] = j2
    return out


def lengths(ll, to_utm):
    from shapely.geometry import LineString
    geo = sum(hav_km(ll[i], ll[i + 1]) for i in range(len(ll) - 1))
    en = LineString([to_utm.transform(*c) for c in ll])
    k = geo / (en.length / 1000)            # grid to ground
    return {"as_drawn_km": geo,
            "simplified_km": {f"{t:g}": en.simplify(t).length / 1000 * k
                              for t in TOLERANCES_M}}


def serre_measure(ll, to_utm, to_ll):
    z = np.load(sc.OBS_NPZ)
    d = {"win": tuple(int(x) for x in z["win"]), "e0": float(z["e0"]),
         "n0": float(z["n0"]), "res": float(z["res"])}
    return sc.measure_line(ll, d, z["serre"], z["obs"], to_utm, to_ll)


def write_md(rep):
    E = [str(e) for e in cl.EFFECTS_KM]
    out = ["# Hand-traced candidates, measured as drawn", "",
           "Produced by `measure_candidates.py`; method in its docstring. "
           "Works in km along the line, for barrier effect E in "
           "km-equivalent (20 is about a day's march). Walls and gaps inside "
           "the Serre in km. Measured before any adjustment.", "",
           "## Barrier effect", "",
           "| line | cheapest crossing | works 5 | works 10 | works 20 | works 40 "
           "| openings at E = 40 |", "|---|---|---|---|---|---|---|"]
    for key, c in rep["candidates"].items():
        for nm, r in [(key, c["barrier"])] + [
                (f"{key} {dk}", c["displaced"][dk]["barrier"])
                for dk in c["displaced"]]:
            ops = ", ".join(
                f"{o['from'][0]:.2f}-{o['to'][0]:.2f} E ({o['length_km']:.1f} km, "
                f"+{o['excess_km']:.0f})" for o in sorted(
                    r["openings"]["40.0"], key=lambda o: o["from"][0])
                if o["length_km"] >= 0.1)
            out.append(f"| {nm} | {r['cheapest_crossing'][1]:.3f} N "
                       f"{r['cheapest_crossing'][0]:.3f} E | "
                       + " | ".join(f"{r['works_km'][e]:.1f}" for e in E)
                       + f" | {ops} |")
    out += ["", "For reference: the scan's best straight line needs 18.4 km at "
            "E = 40 (38.733 N); the best August traverses 22.3-23.0 km; the "
            "sketch with the eastern third 28.2 km; line 2 42.0 km.", "",
            "### By part, as drawn", "",
            "| line | part | length | works 10 | works 20 | works 40 |",
            "|---|---|---|---|---|---|"]
    for key, c in rep["candidates"].items():
        for nm, v in c["barrier"].get("by_part", {}).items():
            out.append(f"| {key} | {nm} | {v['length_km']:.1f} | "
                       + " | ".join(f"{v['works_km'][e]:.1f}"
                                    for e in ("10.0", "20.0", "40.0")) + " |")
    out += ["", "## Walls and gaps inside the Serre", "",
            "| line | inside the Serre | walls | gaps | wall share |",
            "|---|---|---|---|---|"]
    for key, c in rep["candidates"].items():
        for nm, s in [(key, c["serre"])] + [
                (f"{key} {dk}", c["displaced"][dk]["serre"])
                for dk in c["displaced"]]:
            share = s["wall_km"] / s["inside_km"] if s["inside_km"] else 0.0
            out.append(f"| {nm} | {s['inside_km']:.1f} | {s['wall_km']:.1f} | "
                       f"{s['gap_km']:.1f} | {share:.0%} |")
    out += ["", "For reference, inside the Serre: the five model chains have "
            "walls on 35-52 % of their length, line 2's eastern third on "
            "34 %, the August traverses on 7-22 %.", "",
            "## Length", "",
            "Geodesic, sea to sea, before extension to the sea. The length "
            "definition is not decided; the simplified lengths are the "
            "proposal (primary 100 m), shown so the choice can be seen.", "",
            "| line | as drawn | simplified 50 m | 100 m | 250 m | joins |",
            "|---|---|---|---|---|---|"]
    for key, c in rep["candidates"].items():
        ln = c["length"]
        sk = ln["simplified_km"]
        joins = ", ".join(f"{k} {v:.2f} km" for k, v in c["joins_km"].items())
        out.append(f"| {key} | {ln['as_drawn_km']:.1f} | {sk['50']:.1f} | "
                   f"{sk['100']:.1f} | {sk['250']:.1f} | {joins} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(rep, traces):
    green, red = "ff32cd32", "ff1e1ec8"
    folders = []
    for key, c in rep["candidates"].items():
        folders.append(cl.kml_trace(
            f"{key}: barrier effect, as drawn", traces[key], True,
            desc="Coloured by how much dearer crossing is here than at the "
                 "line's cheapest crossing: a stretch in class X needs works "
                 "for any barrier effect above X."))
        tr = c["serre"]["trace"]
        items, start = [], 0
        flags = [("w" if p[3] else "g") if p[2] else None for p in tr]
        for i in range(1, len(flags) + 1):
            if i == len(flags) or flags[i] != flags[start]:
                if flags[start]:
                    seg = tr[start:min(i + 1, len(tr))]
                    col = green if flags[start] == "w" else red
                    items.append(
                        f"<Placemark><Style><LineStyle><color>{col}</color>"
                        f"<width>6</width></LineStyle></Style><LineString>"
                        f"<tessellate>1</tessellate><coordinates>"
                        + " ".join(f"{p[0]:.5f},{p[1]:.5f},0" for p in seg)
                        + "</coordinates></LineString></Placemark>")
                start = i
        folders.append(f"<Folder><name>{key}: walls (green) and gaps (red) "
                       f"inside the Serre</name><visibility>0</visibility>"
                       f"{''.join(items)}</Folder>")
        folders.append(f"<Folder><name>{key}: displaced copies</name>"
                       f"<visibility>0</visibility>" + "".join(
                           cl.kml_trace(f"{dk} north", traces[f"{key} {dk}"],
                                        False) for dk in c["displaced"])
                       + "</Folder>")
    cl.write_kmz(OUT_KMZ, folders)


def main():
    assert_sealed("candidate measurement")
    t0 = time.time()
    to_utm, to_ll = cl.transformers()
    net, grid, _ = cl.network()
    print(f"  network ready, T* {net.tstar:.1f}, {time.time() - t0:.0f} s",
          flush=True)
    rep = {"tstar_km": net.tstar, "candidates": {}}
    traces = {}
    for key, c in candidates().items():
        ll = c["coords"]
        en = np.array([to_utm.transform(*p) for p in ll])
        rec, tr = cl.measure(net, grid, en, key, to_ll, np.array(c["part"]),
                             keep_profile=True)
        traces[key] = tr
        entry = {"joins_km": c["joins_km"],
                 "line2_from_vertex": c["line2_from_vertex"],
                 "barrier": rec, "serre": serre_measure(ll, to_utm, to_ll),
                 "length": lengths(ll, to_utm), "displaced": {}}
        for dk in DISPLACEMENTS_KM:
            sh = en + np.array([0.0, dk * 1000])
            ll_sh = [to_ll.transform(e, n) for e, n in sh]
            name = f"{dk:+.0f} km"
            r2, tr2 = cl.measure(net, grid, sh, f"{key} {name}", to_ll,
                                 np.array(c["part"]))
            traces[f"{key} {name}"] = tr2
            entry["displaced"][name] = {"barrier": r2,
                                        "serre": serre_measure(ll_sh, to_utm,
                                                               to_ll)}
        rep["candidates"][key] = entry
        w = rec["works_km"]
        s = entry["serre"]
        print(f"  {key}: works 10/20/40 {w['10.0']:.1f} / {w['20.0']:.1f} / "
              f"{w['40.0']:.1f}; Serre walls {s['wall_km']:.1f} of "
              f"{s['inside_km']:.1f} km; length {entry['length']['as_drawn_km']:.1f}"
              f" km  ({time.time() - t0:.0f} s)", flush=True)
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    write_md(rep)
    write_kmz(rep, traces)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
