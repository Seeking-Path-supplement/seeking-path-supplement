"""Level 2: the corridor as a chain of stretches, west to east.

The band model classes each stretch of the reference
alignment from its pin type and the measure. This builds that chain from what
is already computed; it adds no model.

- Stretches: the straight segments between the pins of "Forsvarstrase v2".
  The letter of a segment is that of the pin it ends at (the backward reading,
  which the author fixed from t 56 and which the names of Å1 and Å 2 also
  follow); P is a point in the middle of a pass, so both segments at a P
  are P.
- Class: closure where the letter is P or Å (works expected); natural
  obstacle where it is T, K, F or R (little construction expected).
  Consecutive segments of one class form a run.
- Measured: wall share (12 m of steep height, zone behind 100 m) and least
  climb from the route measure, per run.
- Convergence: the sites of `convergence.py` (two line families or more
  within 200 m), attached to the runs they overlap.
- Alternatives: the documented local alternatives, attached
  by pin.

Outputs results/corridor_chain.md, .json and google_earth/corridor_chain.kmz.

    python src/corridor_chain.py
"""
import json
import os
import shutil
import sys
import time
import zipfile

import numpy as np
from pyproj import Geod

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import compare_lines as cl
import config as cfg
import defence_pins as dp
import line_obstacle as lo
import route_obstacle as ro
import serre_chains as sc

OUT_JSON = os.path.join(cfg.RESULTS_DIR, "corridor_chain.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "corridor_chain.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "corridor_chain.kmz")
CLOSURE = {"P", "Å"}
NATURAL = {"T", "K", "F", "R"}
GEOD = Geod(ellps="WGS84")
# Documented local alternatives, by the pin they attach to.
ALTERNATIVES = {
    "R5 øv": "gate: five variants R3-T61; the path takes R5 to 190 m before T60",
    "f1": "valley: crossing, or detour round the head (3.5 times as long)",
    "p3 sn": "valley: crossing, or detour round the head (2.3 times as long)",
    "P 5": "valley: crossing, or detour round the head (5.1 times as long)",
    "R6 øv": "valley: crossing, or detour (1.4 times as long)",
    "P6 øv": "valley: crossing, or detour round the head (2.1 times as long)",
    "t82 øv": "east end: terrace to the coast, or ridge and forward height",
}


def longest_open(w, wall):
    """Longest contiguous stretch without wall, in km."""
    best = cur = 0.0
    for wi, ok in zip(w, wall):
        cur = 0.0 if ok else cur + wi
        best = max(best, cur)
    return float(best / 1000)


def end_sectors(pins, to_utm, to_ll):
    """The path's stretches beyond the pins: coast to the first pin, last pin to coast."""
    import valley_detours as vd
    co = vd.read_path()
    D = lo.densify(np.array([to_utm.transform(*c) for c in co]))
    out = []
    for label, pin, alts in (
            ("west end", pins[0], ["W1 Angitola mouth (traced)", "W2 inland edge of the marsh",
                                   "W3 pocket round Vibo"]),
            ("east end", pins[-1], ["terrace to the coast (traced)", "ridge and forward height",
                                    "commander landfalls 38.69-38.72 N"])):
        q = np.array(to_utm.transform(pin["lon"], pin["lat"]))
        k = int(np.argmin(np.hypot(*(D - q).T)))
        part = D[:k + 1] if label == "west end" else D[k:]
        ll = [to_ll.transform(*x) for x in part]
        dem = lo.Dem([part], margin=ro.R_DOM_M + 400)
        m = ro.measure(ll, dem, to_utm)
        wall = m["v"][lo.PRIMARY_BACK] >= sc.WALL_M
        lon, lat = np.array(ll).T
        out.append({"from": "coast" if label == "west end" else pin["name"],
                    "to": pin["name"] if label == "west end" else "coast",
                    "class": "end sector", "letters": "-",
                    "km": float(GEOD.line_length(lon, lat) / 1000),
                    "wall": float(m["w"][wall].sum() / m["w"].sum()),
                    "least_climb_m": float(np.median(m["climb"])),
                    "longest_open_km": longest_open(m["w"], wall),
                    "sites": [], "alternatives": alts,
                    "coords": [list(c) for c in ll[::10]] + [list(ll[-1])]})
    return out


def main():
    t0 = time.time()
    pins = dp.read_pins()
    names = [p["name"] for p in pins]
    kind = np.array([p["type"] for p in pins])
    to_utm, to_ll = cl.transformers()
    ll = [(p["lon"], p["lat"]) for p in pins]
    en = np.array([to_utm.transform(*c) for c in ll])
    seg_kind = np.where((kind[:-1] == "P") | (kind[1:] == "P"), "P", kind[1:])
    seg_class = np.array(["closure" if k in CLOSURE else "natural" if k in NATURAL
                          else "unclassed" for k in seg_kind])
    dem = lo.Dem([en], margin=ro.R_DOM_M + 400)
    m = ro.measure(ll, dem, to_utm)
    seg = dp.segment_of_points(en)
    rb = lo.PRIMARY_BACK
    wall = m["v"][rb] >= sc.WALL_M
    print(f"  measured {len(seg)} points ({time.time() - t0:.0f} s)", flush=True)

    conv = json.load(open(os.path.join(cfg.RESULTS_DIR, "convergence.json"),
                          encoding="utf-8"))["sites"]
    site_of = {}
    for k, s in enumerate(conv, 1):
        a, b = names.index(s["pins"][0]), names.index(s["pins"][1])
        for i in range(a, b):
            site_of.setdefault(i, []).append(k)

    runs, start = [], 0
    for i in range(1, len(seg_class) + 1):
        if i == len(seg_class) or seg_class[i] != seg_class[start]:
            sel = (seg >= start) & (seg < i)
            lon, lat = np.array(ll[start:i + 1]).T
            alts = sorted({v for j in range(start, i + 1) for key, v in ALTERNATIVES.items()
                           if names[j].startswith(key)})
            runs.append({
                "longest_open_km": longest_open(m["w"][sel], wall[sel]),
                "from": names[start], "to": names[i], "class": str(seg_class[start]),
                "letters": "".join(sorted(set(seg_kind[start:i]))),
                "km": float(GEOD.line_length(lon, lat) / 1000),
                "wall": float(m["w"][sel & wall].sum() / m["w"][sel].sum()),
                "least_climb_m": float(np.median(m["climb"][sel])),
                "sites": sorted({k for j in range(start, i) for k in site_of.get(j, [])}),
                "alternatives": alts,
                "coords": [list(c) for c in ll[start:i + 1]]})
            start = i
    west, east = end_sectors(pins, to_utm, to_ll)
    runs = [west] + runs + [east]
    total = sum(r["km"] for r in runs)
    summary = {c: {"km": sum(r["km"] for r in runs if r["class"] == c),
                   "runs": sum(r["class"] == c for r in runs)}
               for c in ("natural", "closure", "end sector", "unclassed")}
    rep = {"pins": len(pins), "total_km": total, "summary": summary, "runs": runs,
           "sites": [{"n": k, "pins": s["pins"], "families": s["lines_met"],
                      "anchors": s["anchors"]} for k, s in enumerate(conv, 1)]}
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, ensure_ascii=False)
    write_md(rep)
    write_kmz(rep, conv)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}\n  {time.time() - t0:.0f} s")


def write_md(rep):
    s = rep["summary"]
    out = ["# The corridor as a chain of stretches", "",
           "Produced by `corridor_chain.py`; method in its docstring. Coast to "
           f"coast, {rep['total_km']:.2f} km (geodesic). Natural "
           f"obstacle: {s['natural']['km']:.2f} km in {s['natural']['runs']} runs; "
           f"closure (P, Å): {s['closure']['km']:.2f} km in {s['closure']['runs']} runs; "
           f"end sectors from the traced path (to the modern coast): {s['end sector']['km']:.2f} km. "
           "`longest open` is the longest stretch without wall (12 m) inside the run.",
           "", "| # | from | to | class | letters | km | wall | longest open | least climb | "
           "convergence sites | documented alternatives |",
           "|---|---|---|---|---|---|---|---|---|---|---|"]
    for k, r in enumerate(rep["runs"], 1):
        out.append(f"| {k} | {r['from']} | {r['to']} | {r['class']} | {r['letters']} | "
                   f"{r['km']:.2f} | {r['wall']:.0%} | {r['longest_open_km']:.2f} km | "
                   f"{r['least_climb_m']:.0f} m | "
                   f"{', '.join(map(str, r['sites'])) or '-'} | "
                   f"{'; '.join(r['alternatives']) or '-'} |")
    out += ["", "## Convergence sites", ""]
    for x in rep["sites"]:
        f = x["families"]
        out.append(f"- **{x['n']}**: {x['pins'][0]} to {x['pins'][1]}; drawn {f['drawn']}, "
                   f"chains {f['chains']}, traverses {f['traverses']}"
                   + (f"; {x['anchors'][0]}" if x["anchors"] else ""))
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(rep, conv):
    col = {"natural": "ff00c000", "closure": "ff0000ff", "end sector": "ffff00ff",
           "unclassed": "ff888888"}
    pm = []
    for k, r in enumerate(rep["runs"], 1):
        desc = (f"{r['class']}, {r['letters']}, {r['km']:.2f} km, wall {r['wall']:.0%}, "
                f"least climb {r['least_climb_m']:.0f} m. Convergence sites: "
                f"{', '.join(map(str, r['sites'])) or 'none'}. "
                + ("Alternatives: " + "; ".join(r["alternatives"]) if r["alternatives"] else ""))
        pm.append(f"<Placemark><name>{k}: {r['from']} - {r['to']}</name><description>"
                  f"<![CDATA[{desc}]]></description><Style><LineStyle><color>{col[r['class']]}"
                  f"</color><width>{3 if r['class'] == 'natural' else 6}</width></LineStyle></Style>"
                  "<LineString><tessellate>1</tessellate><coordinates>"
                  + " ".join(f"{a:.6f},{b:.6f},0" for a, b in r["coords"])
                  + "</coordinates></LineString></Placemark>")
    sites = []
    for k, s in enumerate(conv, 1):
        sites.append(f"<Placemark><name>K{k}</name><description><![CDATA[{s['pins'][0]} - "
                     f"{s['pins'][1]}, {s['length_km']:.2f} km]]></description><Point>"
                     f"<coordinates>{s['lon']:.6f},{s['lat']:.6f},0</coordinates></Point></Placemark>")
    kml = ('<?xml version="1.0" encoding="UTF-8"?><kml xmlns="http://www.opengis.net/kml/2.2">'
           "<Document><name>The corridor chain</name><description><![CDATA[Green, thin: natural "
           "obstacle (T, K, F, R). Red, thick: closure (P, Å), where works are expected. Purple: the end sectors from the path. K1-K10: "
           "convergence sites.]]></description><Folder><name>Stretches</name>" + "".join(pm)
           + "</Folder><Folder><name>Convergence sites</name>" + "".join(sites)
           + "</Folder></Document></kml>")
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", kml)


if __name__ == "__main__":
    main()
