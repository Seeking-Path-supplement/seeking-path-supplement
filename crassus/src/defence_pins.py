"""
The defensive alignment, pinned
===============================

The author pins one plausible defensive alignment in Google Earth, in the My
Places folder "Forsvarstrase v2", west to east, judged from where defenders
would stand, what they could see, access from the north, the natural barrier
and the passages. Each pin's name carries a stretch type and, where given, a
direction:

- T: scarp or ridge top, wall in front; K: break of slope; F: foot of a
  scarp, wall behind; R: the rim or scarp behind a ravine or fiumara, the
  ravine in front as a natural ditch; P: a south-north passage closed, the
  pin set in the middle of the pass with the rims on both sides; Å: open
  connection, a flat stretch to be fortified (the long one, R6-Å3, is what
  the author calls the gate: the shortest crossing between the two sides of
  the valley, strongly anchored at each end).
- øv: the stretch runs east-west, a front to the south; sn: it runs
  north-south, a flank along a valley.

A P pin is a point: both stretches at it count as P in every reading. Google
Earth appends a pin added later at the bottom of the folder; PLACE_AFTER puts
such a pin where it was drawn.

The main line is the straight segments between the pins of the folder
itself, in folder order: the barrier sea to sea, whose length is the line's
length. A subfolder holds a secondary line, a short local reinforcement such
as a rear ridge behind a weak stretch (the author, 2 Nov): measured on its own,
drawn apart, and not counted in the main line's length. All pins are saved
to the holdout as drawn before anything is measured.

Each 10 m point is measured with `route_obstacle.py`: the least steep height
an attacker must gain on any route from 450 m in front, plus the climb up to
the highest point in the defenders' zone behind (0, 100, 150 and 250 m); the
least climb to the line at any steepness; and whether the ground behind
overlooks the approach. The straight-approach measure of `line_obstacle.py`
is kept for the pinned line as a comparison. A type is read with the zone
depth that fits it: T at 0 m, the line being the top; K at 100-150 m, the
break and the slope up to the top; F at 150-250 m, the scarp behind the
foot; P and Å by length alone.

A pin's type is applied to the stretch that starts at it (forward) and,
since some notes describe the stretch that ends at the pin, also to the
stretch that ends at it (backward). Up to t 56 the convention is uncertain,
possibly mixed, and both readings are reported side by side; from t 56 the
letter was written after the stretch (the author, 9 Dec), and the backward
reading is the one reported.

Two thresholds are reported side by side: a wall, at least 12 m of steep
height gained, and an obstacle, at least 5 m, which is significant with
defenders standing on it (the author, 9 Dec). At 10 m cells a 5 m step is near
what the terrain model resolves, so the 5 m figures are the weaker evidence.

Controls: the pinned line displaced 1 and 2 km north and south; the best
path and the model line cut at the point nearest the last pin. The barrier
effect is measured with the pinned line continued along the best path to the
Ionian, by part.

The crest check draws where the DEM has a crest across the pinned line,
within 150 m to either side, for comparison with the ridge seen in Google
Earth: on the crest, the pins are behind it; beside it, the DEM and Google
Earth disagree there.

The scarp layer draws, for Google Earth, every patch of steep ground (from
12 degrees) with at least 5 m of height across it, in the areas where the
pinned line is open or not yet drawn, with the way it faces: where to zoom in
before pinning.

    python src/defence_pins.py
    python src/defence_pins.py crest
    python src/defence_pins.py scarps
"""

import json
import os
import re
import shutil
import sys
import time
import xml.etree.ElementTree as ET

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import compare_lines as cl
import config as cfg
import line_obstacle as lo
import route_obstacle as ro
import serre_chains as sc

MYPLACES = os.path.join(os.path.expanduser("~"), "AppData", "LocalLow", "Google",
                        "GoogleEarth", "myplaces.kml")
FOLDER = "Forsvarstrase v2"
TYPES = "ÅKTFPR"
READ_AS = {"Stedsmarkt 19 øv": "T"}   # between T18 and t20; read as T19
PLACE_AFTER = {"t 55c øv": "t 55b øv"}   # added later, drawn between t 55b and t 56
SPLIT_AT = "t 56 øv"                      # from here the letter follows the stretch
HINDER_M = 5.0
SCARP_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "scarps_5m.kmz")
SCARP_AREAS = (("The gate R5-Å3", ("R5 øv", "Å3 øv"), 500.0),
               ("From t80 to the sea", ("t80 øv", None), 1500.0))
SCARP_SEA_M = 4000.0                      # the last area runs this far east of the last pin
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "defence_pins.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "defence_pins.md")
OUT_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "defence_pins.kmz")
CREST_KMZ = os.path.join(cfg.RESULTS_DIR, "google_earth", "dem_crest_check.kmz")
CREST_M = 150.0
CREST_RISE_M = 5.0
FIT = {"T": "0 m", "K": "100-150 m", "F": "150-250 m", "R": "0 m", "P": "length", "Å": "length"}
KML = "{http://www.opengis.net/kml/2.2}"


# ── The pins ─────────────────────────────────────────────────────

def folder():
    root = ET.parse(MYPLACES).getroot()
    return next(f for f in root.iter(KML + "Folder")
                if (f.findtext(KML + "name") or "").strip() == FOLDER)


def read_pins(node=None):
    """The pins of the main line, or of one secondary line's subfolder."""
    main = node is None
    node = folder() if main else node
    pins = []
    for pm in node.findall(KML + "Placemark"):
        c = pm.find(f"{KML}Point/{KML}coordinates")
        if c is None:
            continue
        lon, lat = (float(v) for v in c.text.strip().split(",")[:2])
        name = pm.findtext(KML + "name").strip()
        kind = READ_AS.get(name, name[0].upper())
        kind = kind if kind in TYPES else "?"
        d = re.search(r"(?i)(?<![a-zæøå])(øv|sn)", name)
        pins.append({"order": len(pins) + 1, "name": name, "type": kind,
                     "dir": d.group(1).lower() if d else "",
                     "lon": lon, "lat": lat})
    if main:
        for name, after in PLACE_AFTER.items():
            names = [p["name"] for p in pins]
            if name in names and after in names:
                p = pins.pop(names.index(name))
                pins.insert([q["name"] for q in pins].index(after) + 1, p)
        for k, p in enumerate(pins):
            p["order"] = k + 1
    return pins


def read_secondary():
    """Secondary lines, one per subfolder, with two pins or more."""
    out = {}
    for sub in folder().findall(KML + "Folder"):
        pins = read_pins(sub)
        if len(pins) >= 2:
            out[(sub.findtext(KML + "name") or "").strip()] = pins
    return out


def save_holdout(pins, secondary=None):
    """Save the pins as drawn, once per drawn state; earlier states are kept."""
    import glob
    secondary = secondary or {}
    coords = [[p["lon"], p["lat"]] for p in pins]
    state = ([[p["name"], p["lon"], p["lat"], None] for p in pins]
             + [[p["name"], p["lon"], p["lat"], s] for s, ps in secondary.items()
                for p in ps])
    for f in sorted(glob.glob(os.path.join(cl.HOLDOUT, "L2_defence_pins*.geojson"))):
        with open(f, encoding="utf-8") as fh:
            old = json.load(fh)["features"]
        if ([[x["properties"]["name"]] + x["geometry"]["coordinates"]
             + [x["properties"].get("secondary")]
             for x in old if x["geometry"]["type"] == "Point"] == state):
            return f
    stamp = time.strftime("%Y-%m-%dT%H%M", time.localtime(os.path.getmtime(MYPLACES)))
    path = os.path.join(cl.HOLDOUT, f"L2_defence_pins_{stamp}.geojson")
    feats = [{"type": "Feature",
              "properties": {"order": p["order"], "name": p["name"],
                             "type": p["type"], "dir": p["dir"]},
              "geometry": {"type": "Point", "coordinates": [p["lon"], p["lat"]]}}
             for p in pins]
    for s, ps in secondary.items():
        feats.append({"type": "Feature",
                      "properties": {"name": s, "secondary": s, "pins": len(ps),
                                     "note": "Secondary line, not part of the "
                                             "main line's length."},
                      "geometry": {"type": "LineString",
                                   "coordinates": [[p["lon"], p["lat"]] for p in ps]}})
        feats += [{"type": "Feature",
                   "properties": {"order": p["order"], "name": p["name"],
                                  "type": p["type"], "dir": p["dir"], "secondary": s},
                   "geometry": {"type": "Point", "coordinates": [p["lon"], p["lat"]]}}
                  for p in ps]
    line = {"type": "Feature",
            "properties": {
                "name": f"Forsvarstrase v2, pinned, {pins[0]['name']} to "
                        f"{pins[-1]['name']}",
                "source": "Google Earth, pinned by the author; read from My Places "
                          f"(myplaces.kml, saved {stamp}), folder "
                          "'Forsvarstrase v2'",
                "note": "Pins in folder order, west to east. Held mainly to ridge "
                        "lines for view and defensibility. The line is the "
                        "straight segments between the pins.",
                "pins": len(pins)},
            "geometry": {"type": "LineString", "coordinates": coords}}
    with open(path, "w", encoding="utf-8") as fh:
        json.dump({"type": "FeatureCollection", "features": [line] + feats}, fh,
                  indent=1, ensure_ascii=False)
    return path


def segment_of_points(en):
    """Segment index of each 10 m point, matching `line_obstacle.densify`."""
    pts, idx = [en[0]], [0]
    for i, (a, b) in enumerate(zip(en[:-1], en[1:])):
        n = max(1, int(np.ceil(np.hypot(*(b - a)) / lo.STEP_M)))
        pts.extend(a + (b - a) * (j / n) for j in range(1, n + 1))
        idx.extend([i] * n)
    p = np.array(pts)
    keep = np.r_[True, np.hypot(*np.diff(p, axis=0).T) > 1e-6]
    return np.array(idx)[keep]


def direction_check(pins, en):
    """Stretches whose course disagrees with the direction in the pin name."""
    out = []
    for i in range(len(pins) - 1):
        d = en[i + 1] - en[i]
        L = float(np.hypot(*d))
        course = "øv" if abs(d[0]) >= abs(d[1]) else "sn"
        for side, p in (("forward", pins[i]), ("backward", pins[i + 1])):
            if p["dir"] and p["dir"] != course and L >= 50:
                out.append({"reading": side, "pin": p["name"],
                            "from": pins[i]["name"], "to": pins[i + 1]["name"],
                            "length_m": round(L), "runs": course,
                            "bearing_deg": round(float(np.degrees(
                                np.arctan2(d[0], d[1]))) % 360)})
    return out


# ── Summaries ────────────────────────────────────────────────────

def stats(m, sel):
    L = m["w"][sel].sum()
    rec = {"length_km": float(L / 1000)}
    for key, h in (("wall", sc.WALL_M), ("hinder", HINDER_M)):
        for rb in lo.R_BACK_M:
            rec[f"{key}_{rb:g}"] = float(m["w"][sel & (m["v"][rb] >= h)].sum() / L)
    for rb, d in m["dom"].items():
        rec[f"dom_{rb:g}"] = float(m["w"][sel & d].sum() / L)
    if "climb" in m:
        rec["climb_median_m"] = float(np.median(m["climb"][sel]))
        rec["climb_under_wall"] = float(m["w"][sel & (m["climb"] < sc.WALL_M)].sum() / L)
        rec["climb_under_hinder"] = float(m["w"][sel & (m["climb"] < HINDER_M)].sum() / L)
    return rec


def by_label(m, labels, sel=None):
    sel = np.ones(len(labels), bool) if sel is None else sel
    return {lab: stats(m, sel & (labels == lab)) for lab in sorted(set(labels[sel]))
            if m["w"][sel & (labels == lab)].sum() > 0}


def by_zone(m, zone):
    out = {"all": stats(m, zone != "sea")}
    out.update({zn: stats(m, zone == zn) for zn in ("west", "serre", "east")
                if (zone == zn).any()})
    return out


def cut_at(ll, target_en, to_utm):
    en = np.array([to_utm.transform(*c) for c in ll])
    k = int(np.argmin(np.hypot(*(en - target_en).T)))
    return ll[:k + 1], ll[k:], float(np.hypot(*(en[k] - target_en)))


# ── The run ──────────────────────────────────────────────────────

def main():
    t0 = time.time()
    pins = read_pins()
    secondary = read_secondary()
    holdout = save_holdout(pins, secondary)
    print(f"  {len(pins)} pins, {len(secondary)} secondary lines, as drawn in "
          f"{holdout}", flush=True)
    to_utm, to_ll = cl.transformers()
    ll = [(p["lon"], p["lat"]) for p in pins]
    en = np.array([to_utm.transform(*c) for c in ll])
    seg = segment_of_points(en)

    ref = lo.lines_to_measure()
    lines = {"pinned line": ll}
    cuts = {}
    for name in ("best path", "model line (node)"):
        head, tail, d = cut_at(ref[name], en[-1], to_utm)
        lines[f"{name}, same stretch"] = head
        cuts[name] = {"tail": tail, "cut_from_last_pin_m": d}
    for dk in (-2.0, -1.0, 1.0, 2.0):
        lines[f"pinned line {dk:+.0f} km"] = [to_ll.transform(*q)
                                             for q in en + [0.0, dk * 1000]]
    dem = lo.Dem([np.array([to_utm.transform(*c) for c in v]) for v in lines.values()],
                 margin=ro.R_DOM_M + 400)
    print(f"  DEM {dem.z.shape}, {time.time() - t0:.0f} s", flush=True)

    rep = {"pins": pins, "holdout": os.path.basename(holdout),
           "cuts": {k: v["cut_from_last_pin_m"] for k, v in cuts.items()},
           "lines": {}, "types": {}}
    traces = {}
    lines = dict(list(lines.items())[:1] + [("pinned line, straight measure", ll)]
                 + list(lines.items())[1:])
    for name, v in lines.items():
        m = (lo.measure if name.endswith("straight measure") else ro.measure)(
            v, dem, to_utm)
        zone, lon, lat = lo.zones(m["p"], to_ll)
        rep["lines"][name] = {"obstacle": by_zone(m, zone),
                              "gaps": lo.gaps(m, lon, lat, zone)}
        if "climb" in m:
            for g in rep["lines"][name]["gaps"]:
                j = int(np.argmin(np.hypot(lon - g["lon"], lat - g["lat"])))
                g["climb_m"] = float(m["climb"][j])
        if name == "pinned line":
            assert len(seg) == len(m["p"]), (len(seg), len(m["p"]))
            kind = np.array([p["type"] for p in pins])
            dirs = np.array([p["dir"] or "-" for p in pins])
            names = [p["name"] for p in pins]
            # P is a point in the middle of the pass: both stretches at it are P.
            at_p = (kind[seg] == "P") | (kind[seg + 1] == "P")
            p_idx = np.where(kind[seg] == "P", seg, seg + 1)
            if SPLIT_AT in names:
                k = names.index(SPLIT_AT)
                readings = [("forward", f"to {SPLIT_AT}", seg < k),
                            ("backward", f"to {SPLIT_AT}", seg < k),
                            ("backward", f"from {SPLIT_AT}", seg >= k)]
            else:
                whole = np.ones(len(seg), bool)
                readings = [("forward", "whole line", whole),
                            ("backward", "whole line", whole)]
            for side, part, sel in readings:
                idx = seg if side == "forward" else seg + 1
                lab = np.where(at_p, "P", kind[idx])
                dl = np.where(at_p, dirs[p_idx], dirs[idx])
                rep["types"][f"{side}, {part}"] = {
                    "reading": side, "part": part,
                    "type": by_label(m, lab, sel),
                    "type_dir": by_label(m, np.char.add(np.char.add(lab, " "), dl), sel)}
            for g in rep["lines"][name]["gaps"]:
                j = int(np.argmin(np.hypot(lon - g["lon"], lat - g["lat"])))
                g["between"] = [pins[seg[j]]["name"], pins[seg[j] + 1]["name"]]
            traces[name] = (lon, lat, m["v"])
        s = rep["lines"][name]["obstacle"]["all"]
        print(f"  {name:32s} {s['length_km']:5.1f} km  wall at back "
              + " / ".join(f"{s[f'wall_{rb:g}']:.0%}" for rb in lo.R_BACK_M)
              + f"  ({time.time() - t0:.0f} s)", flush=True)
    rep["direction_check"] = direction_check(pins, en)

    # Secondary lines, each on its own.
    rep["secondary"] = {}
    for sname, sp in secondary.items():
        sll = [(p["lon"], p["lat"]) for p in sp]
        sen = np.array([to_utm.transform(*c) for c in sll])
        sdem = lo.Dem([sen], margin=ro.R_DOM_M + 400)
        m = ro.measure(sll, sdem, to_utm)
        s = stats(m, np.ones(len(m["p"]), bool))
        s["pins"] = [p["name"] for p in sp]
        s["coords"] = [list(c) for c in sll]
        rep["secondary"][sname] = s
        print(f"  secondary {sname}: {s['length_km']:.2f} km, wall at back 100 "
              f"{s['wall_100']:.0%}, least climb {s['climb_median_m']:.0f} m", flush=True)

    # Barrier effect: each western part continued along the best path.
    net, grid, _ = cl.network()
    print(f"  network ready, {time.time() - t0:.0f} s", flush=True)
    tail = cuts["best path"]["tail"]
    whole = {"pinned line": ll,
             "best path, same stretch": lines["best path, same stretch"],
             "model line (node), same stretch": lines["model line (node), same stretch"]}
    rep["barrier"] = {}
    for name, head in whole.items():
        rest = tail if name != "model line (node), same stretch" else cuts["model line (node)"]["tail"]
        v = list(head) + list(rest[1:])
        part = np.array(["west part"] * len(head) + ["rest"] * (len(rest) - 1))
        en_v = np.array([to_utm.transform(*c) for c in v])
        br, tr = cl.measure(net, grid, en_v, name, to_ll, part)
        rep["barrier"][name] = (
            {"works_km": br["works_km"], "by_part": br["by_part"],
             "cheapest_crossing": br["cheapest_crossing"],
             "rest": "best path" if rest is tail else "model line (node)"}
            if br["complete"] else {"way_round_excess_km": br["way_round_excess_km"]})
        if name == "pinned line":
            traces["barrier"] = tr
        print(f"  barrier {name}: done ({time.time() - t0:.0f} s)", flush=True)

    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, ensure_ascii=False)
    write_md(rep)
    write_kmz(rep, pins, traces)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  wrote {OUT_KMZ}\n"
          f"  {time.time() - t0:.0f} s")


def write_md(rep):
    cols = " / ".join(f"{rb:g}" for rb in lo.R_BACK_M)
    doms = " / ".join(f"{rb:g}" for rb in lo.R_BACK_M[1:])

    def row(lab, s, km=".2f"):
        climb = (f"{s['climb_median_m']:.0f} m / {s['climb_under_wall']:.0%} / "
                 f"{s['climb_under_hinder']:.0%}" if "climb_median_m" in s else "-")
        return (f"| {lab} | {s['length_km']:{km}} km | "
                + " / ".join(f"{s[f'wall_{rb:g}']:.0%}" for rb in lo.R_BACK_M) + " | "
                + " / ".join(f"{s[f'hinder_{rb:g}']:.0%}" for rb in lo.R_BACK_M)
                + f" | {climb} | " + " / ".join(f"{s[f'dom_{rb:g}']:.0%}"
                                                for rb in lo.R_BACK_M[1:]) + " |")

    head = (f"| wall {sc.WALL_M:.0f} m, back {cols} m | obstacle {HINDER_M:.0f} m, "
            f"back {cols} m | least climb: median / under {sc.WALL_M:.0f} m / under "
            f"{HINDER_M:.0f} m | defensible, {doms} m |")
    sep = "|---|---|---|---|---|---|"
    out = [f"# The defensive alignment, pinned: {rep['pins'][0]['name']} to "
           f"{rep['pins'][-1]['name']}", "",
           "Produced by `defence_pins.py`; method in its docstring and in "
           f"`route_obstacle.py`. {len(rep['pins'])} pins from My Places, saved "
           f"as drawn to `holdout/{rep['holdout']}`.", "",
           f"- Wall: at least {sc.WALL_M:.0f} m of steep height gained on the "
           "attacker's cheapest route from 450 m in front, plus the climb up to "
           "the highest point in the defenders' zone behind.",
           f"- Obstacle: the same measure, at least {HINDER_M:.0f} m, significant "
           "with defenders standing on it (the author, 9 Dec). At 10 m cells a "
           f"{HINDER_M:.0f} m step is near what the terrain model resolves: the "
           "weaker evidence of the two.",
           "- Least climb: the smallest total ascent, at any steepness, from "
           f"450 m in front; the shares under {sc.WALL_M:.0f} and "
           f"{HINDER_M:.0f} m are where the attacker reaches the line almost on "
           "the level or downhill.",
           "- A P pin is set in the middle of the pass, with the rims on both "
           "sides: both stretches at it count as P in every reading.",
           "- Defensible: the ground behind overlooks everything in front "
           "within 150 m.",
           "- The straight-approach measure (`line_obstacle.py`) is shown for "
           "the pinned line as a comparison.", "",
           "Fitting zone depth by type: "
           + "; ".join(f"{k} {v}" for k, v in FIT.items()) + ".", ""]
    txt = {"forward": "a pin's type applies to the stretch that starts at it",
           "backward": "a pin's type applies to the stretch that ends at it"}
    for key, t in rep["types"].items():
        out += [f"## By type, {key}: {txt[t['reading']]}", "",
                f"| type | length {head}", sep]
        out += [row(k, s) for k, s in t["type"].items()]
        out += ["", f"| type and direction | length {head}", sep]
        out += [row(k, s) for k, s in t["type_dir"].items()]
        out.append("")
    out += ["## Against the controls, by zone", "",
            "The best path and the model line are cut at their point nearest "
            "the last pin: "
            + ", ".join(f"{k} {v:.0f} m away" for k, v in rep["cuts"].items())
            + ".", "",
            f"| line | zone | length {head}", sep + "---|"]
    for name, r in rep["lines"].items():
        for zn, s in r["obstacle"].items():
            out.append(f"| {name} " + row(zn, s, ".1f"))
    out += ["", "## Barrier effect, each western part continued to the Ionian",
            "", "Works in km.", "",
            "| line | continued along | whole: E = 10 / 20 / 40 | western part: "
            "E = 10 / 20 / 40 | cheapest crossing |", "|---|---|---|---|---|"]
    for name, b in rep["barrier"].items():
        if "works_km" not in b:
            out.append(f"| {name} | | leaves a way round, "
                       f"+{b['way_round_excess_km']:.1f} | | |")
            continue
        w, wp = b["works_km"], b["by_part"]["west part"]["works_km"]
        out.append(f"| {name} | {b['rest']} | "
                   + " / ".join(f"{w[e]:.1f}" for e in ("10.0", "20.0", "40.0"))
                   + f" | " + " / ".join(f"{wp[e]:.1f}" for e in ("10.0", "20.0", "40.0"))
                   + f" (of {b['by_part']['west part']['length_km']:.1f}) | "
                   f"{b['cheapest_crossing'][1]:.3f} N {b['cheapest_crossing'][0]:.3f} E |")
    if rep.get("secondary"):
        out += ["", "## Secondary lines", "",
                "Local reinforcements, measured on their own with the same "
                "measure and not counted in the main line's length.", "",
                f"| line | pins | length {head}", sep + "---|"]
        for sname, s in rep["secondary"].items():
            out.append(f"| {sname} " + row(f"{s['pins'][0]} → {s['pins'][-1]}", s))
    out += ["", "## Gaps over 100 m on the pinned line (back 100 m)", "",
            "| gap | at | between pins | least climb there | zone |",
            "|---|---|---|---|---|"]
    for g in rep["lines"]["pinned line"]["gaps"]:
        out.append(f"| {g['length_km']:.2f} km | {g['lat']:.4f} N {g['lon']:.4f} E | "
                   f"{g['between'][0]} → {g['between'][1]} | {g['climb_m']:.0f} m | "
                   f"{g['zone']} |")
    out += ["", "## Stretches whose course disagrees with the direction in the "
            "pin name", "", "Course: øv if the stretch runs more east-west than "
            "north-south. Stretches under 50 m left out.", "",
            "| reading | pin | stretch | length | bearing | runs |",
            "|---|---|---|---|---|---|"]
    for d in rep["direction_check"]:
        out.append(f"| {d['reading']} | {d['pin']} | {d['from']} → {d['to']} | "
                   f"{d['length_m']} m | {d['bearing_deg']}° | {d['runs']} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


def write_kmz(rep, pins, traces):
    import zipfile
    green, red = "ff32cd32", "ff1e1ec8"
    lon, lat, v = traces["pinned line"]

    def layer(name, wall, vis):
        items, s = [], 0
        for j in range(1, len(wall) + 1):
            if j == len(wall) or wall[j] != wall[s]:
                seg = slice(s, min(j + 1, len(wall)))
                coords = " ".join(f"{a:.6f},{b:.6f},0" for a, b in
                                  zip(lon[seg], lat[seg]))
                items.append(f"<Placemark><Style><LineStyle><color>"
                             f"{green if wall[s] else red}</color><width>5</width>"
                             f"</LineStyle></Style><LineString><tessellate>1"
                             f"</tessellate><coordinates>{coords}</coordinates>"
                             f"</LineString></Placemark>")
                s = j
        return (f"<Folder><name>{name}</name><visibility>{vis}</visibility>"
                f"{''.join(items)}</Folder>")

    folders = [layer(f"Pinned line: wall (green) and gap (red), back {rb:g} m",
                     v[rb] >= sc.WALL_M, int(rb == lo.PRIMARY_BACK))
               for rb in lo.R_BACK_M]
    folders.append(layer(f"Pinned line: obstacle of {HINDER_M:.0f} m or more (green), "
                         f"back {lo.PRIMARY_BACK:g} m", v[lo.PRIMARY_BACK] >= HINDER_M, 0))
    gp = "".join(
        f"<Placemark><name>{g['length_km']:.2f} km gap</name><Point>"
        f"<coordinates>{g['lon']},{g['lat']},0</coordinates></Point></Placemark>"
        for g in rep["lines"]["pinned line"]["gaps"] if g["length_km"] >= 0.2)
    folders.append(f"<Folder><name>Gaps of 0.2 km or more (back 100 m)</name>"
                   f"{gp}</Folder>")
    if rep.get("secondary"):
        sec = "".join(
            f"<Placemark><name>{n}: {s['length_km']:.2f} km, wall {s['wall_100']:.0%}, "
            f"least climb {s['climb_median_m']:.0f} m</name><Style><LineStyle><color>"
            f"ff00a5ff</color><width>3</width></LineStyle></Style><LineString>"
            f"<tessellate>1</tessellate><coordinates>"
            + " ".join(f"{a},{b},0" for a, b in s["coords"])
            + "</coordinates></LineString></Placemark>"
            for n, s in rep["secondary"].items())
        folders.append(f"<Folder><name>Secondary lines (not in the main length)"
                       f"</name>{sec}</Folder>")
    if traces.get("barrier") is not None:
        folders.append(cl.kml_trace("Pinned line + best path: barrier effect",
                                    traces["barrier"], False))
    styles = "".join(f"<Style id=\"x{k}\"><LineStyle><color>{c}</color><width>5"
                     f"</width></LineStyle></Style>"
                     for k, (_, c, _) in enumerate(cl.CLASSES))
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Forsvarstrase v2, measured as pinned</name>
<description><![CDATA[Obstacle across the pinned line: the attacker's cheapest
route from 450 m in front, plus the climb to the highest point in the
defenders' zone behind. Green: wall (at least
{sc.WALL_M:.0f} m of steep height gained). Red: gap. The pins themselves stay in
My Places.]]></description>
{styles}{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(OUT_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)


def crest():
    """The DEM's crest across the pinned line, as a KMZ for Google Earth."""
    import zipfile
    pins = read_pins()
    to_utm, to_ll = cl.transformers()
    en = np.array([to_utm.transform(p["lon"], p["lat"]) for p in pins])
    dem = lo.Dem([en], margin=CREST_M + 450)
    p = lo.densify(en)
    t = lo.tangents(p)
    nrm = np.c_[t[:, 1], -t[:, 0]]
    z0 = dem.sample(dem.z, p[:, 0], p[:, 1])
    off = np.arange(-CREST_M, CREST_M + 1, lo.STEP_M)
    xy = p[:, None, :] + off[None, :, None] * nrm[:, None, :]
    zz = dem.sample(dem.z, xy[..., 0], xy[..., 1])
    k = np.nanargmax(zz, 1)
    zmax = zz[np.arange(len(p)), k]
    on = ((k > 0) & (k < len(off) - 1)
          & (zmax - np.fmax(zz[:, 0], zz[:, -1]) >= CREST_RISE_M))
    runs, s0 = [], None
    for i in range(len(p) + 1):
        if i < len(p) and on[i]:
            s0 = i if s0 is None else s0
        elif s0 is not None:
            if i - s0 >= 5:
                runs.append((s0, i))
            s0 = None
    items = []
    for a, b in runs:
        q = xy[np.arange(a, b), k[a:b]]
        lon, lat = to_ll.transform(q[:, 0], q[:, 1])
        coords = " ".join(f"{x:.6f},{y:.6f},0" for x, y in zip(lon, lat))
        med = float(np.median(off[k[a:b]]))
        rise = float(np.median(zmax[a:b] - z0[a:b]))
        side = "foran" if med > 0 else "bak"
        items.append(f"<Placemark><name>rygg {abs(med):.0f} m {side}, {rise:+.0f} m"
                     f"</name><styleUrl>#c</styleUrl><LineString><tessellate>1"
                     f"</tessellate><coordinates>{coords}</coordinates></LineString>"
                     f"</Placemark>")
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>The TINITALY crest along the pinned line</name>
<description><![CDATA[Where the terrain model (TINITALY 10 m) has a crest across the
pinned line within {CREST_M:.0f} m to either side: the highest point across, where it is
at least {CREST_RISE_M:.0f} m higher than both ends. The front is the right-hand side in the
order of the pins. If the white line lies on the ridge visible in the imagery, the pins
lie behind the ridge. If it lies beside the visible ridge, the terrain model and the
imagery are offset there.]]></description>
<Style id="c"><LineStyle><color>ffffffff</color><width>4</width></LineStyle></Style>
{''.join(items)}
</Document></kml>"""
    with zipfile.ZipFile(CREST_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)
    far = [(a, b) for a, b in runs if abs(np.median(off[k[a:b]])) >= 50]
    print(f"  {len(runs)} crest runs, {sum(b - a for a, b in runs) / 100:.1f} km; "
          f"{sum(b - a for a, b in far) / 100:.1f} km lie 50 m or more from the "
          f"line\n  wrote {CREST_KMZ}")


def scarps():
    """Steep ground with 5 m or more across it, where the line is open or not
    yet drawn, as a KMZ for Google Earth."""
    import zipfile
    from rasterio import Affine, features
    from scipy import ndimage
    pins = read_pins()
    names = [p["name"] for p in pins]
    to_utm, to_ll = cl.transformers()
    en = np.array([to_utm.transform(p["lon"], p["lat"]) for p in pins])
    areas = []
    for title, (a, b), buf in SCARP_AREAS:
        if a not in names:
            continue
        i = names.index(a)
        poly = (en[i:names.index(b) + 1] if b in names
                else np.vstack([en[i:], en[-1] + [SCARP_SEA_M, 0.0]]))
        areas.append((title, poly, buf))
    dem = lo.Dem([p for _, p, _ in areas], margin=max(b for _, _, b in areas) + 50)
    ny, nx = dem.z.shape
    X = dem.x0 + (np.arange(nx) + 0.5) * dem.res
    Y = dem.y0 - (np.arange(ny) + 0.5) * dem.res
    gx, gy = np.meshgrid(X, Y)
    dzdy, dzdx = np.gradient(dem.z, dem.res)
    down = np.degrees(np.arctan2(-dzdx, dzdy)) % 360        # bearing of the fall line
    steep = dem.slope >= sc.STEEP_FROM_DEG
    compass = ("N", "NE", "E", "SE", "S", "SW", "W", "NW")
    aff = Affine(dem.res, 0, dem.x0, 0, -dem.res, dem.y0)
    folders, total = [], 0
    for title, poly, buf in areas:
        d = np.full(gx.shape, np.inf)
        for a, b in zip(poly[:-1], poly[1:]):
            ab = b - a
            t = np.clip(((gx - a[0]) * ab[0] + (gy - a[1]) * ab[1]) / (ab @ ab), 0, 1)
            d = np.fmin(d, np.hypot(gx - a[0] - t * ab[0], gy - a[1] - t * ab[1]))
        lab, n = ndimage.label(steep & (d <= buf), structure=np.ones((3, 3)))
        idx = np.arange(1, n + 1)
        zmax = ndimage.maximum(dem.z, lab, idx)
        zmin = ndimage.minimum(dem.z, lab, idx)
        cnt = ndimage.sum(np.ones_like(dem.z), lab, idx)
        ex = ndimage.sum(np.sin(np.radians(down)), lab, idx)
        ey = ndimage.sum(np.cos(np.radians(down)), lab, idx)
        keep = {int(k): (float(h), float(np.degrees(np.arctan2(sx, sy)) % 360))
                for k, h, c, sx, sy in zip(idx, zmax - zmin, cnt, ex, ey)
                if h >= HINDER_M and c >= 3}
        items = []
        for geom, k in features.shapes(lab.astype(np.int32), mask=np.isin(lab, list(keep)),
                                       transform=aff):
            h, face = keep[int(k)]
            south = 90 < face < 270
            rings = []
            for ring in geom["coordinates"]:
                lon, lat = to_ll.transform(*np.array(ring).T)
                rings.append(" ".join(f"{x:.6f},{y:.6f},0" for x, y in zip(lon, lat)))
            inner = "".join(f"<innerBoundaryIs><LinearRing><coordinates>{r}</coordinates>"
                            f"</LinearRing></innerBoundaryIs>" for r in rings[1:])
            items.append(f"<Placemark><name>{h:.0f} m, vender mot "
                         f"{compass[int((face + 22.5) // 45) % 8]}</name>"
                         f"<styleUrl>#{'s' if south else 'n'}</styleUrl><Polygon>"
                         f"<outerBoundaryIs><LinearRing><coordinates>{rings[0]}"
                         f"</coordinates></LinearRing></outerBoundaryIs>{inner}</Polygon>"
                         f"</Placemark>")
        total += len(keep)
        folders.append(f"<Folder><name>{title}: {len(keep)} skrenter</name>"
                       f"{''.join(items)}</Folder>")
        print(f"  {title}: {len(keep)} patches of steep ground with "
              f"{HINDER_M:.0f} m or more across", flush=True)
    doc = f"""<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2"><Document>
<name>Scarps of {HINDER_M:.0f} m or more</name>
<description><![CDATA[Steep ground (from {sc.STEEP_FROM_DEG:.0f} degrees) with at least
{HINDER_M:.0f} m of height difference above it, in the terrain model TINITALY 10 m, where the
line is open or not yet drawn. The name gives the height difference and the direction in
which the scarp falls. Orange falls to the south (towards the front where the line runs
east-west), blue to the north. A point to zoom in on, not a detection: a step of
{HINDER_M:.0f} m is close to what the terrain model resolves.]]></description>
<Style id="s"><LineStyle><color>ff0080ff</color><width>1.5</width></LineStyle>
<PolyStyle><color>800080ff</color></PolyStyle></Style>
<Style id="n"><LineStyle><color>ffff8000</color><width>1.5</width></LineStyle>
<PolyStyle><color>80ff8000</color></PolyStyle></Style>
{''.join(folders)}
</Document></kml>"""
    with zipfile.ZipFile(SCARP_KMZ, "w", zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)
    print(f"  {total} in all\n  wrote {SCARP_KMZ}")


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    {"crest": crest, "scarps": scarps}.get((sys.argv[1:] or [""])[0], main)()
