"""
Traceable route export.
=======================

Writes, for every candidate:

  results/kml/<tag>.kml          the line, its required-works segments as a
                                 separate folder, and waypoints every 2 km
  results/routes/<tag>.md        a waypoint table in decimal degrees with the
                                 terrain state at each point

Open the KML directly in Google Earth, or load it in QGIS. The required-works
folder is the one to look at: those are the only places where the model expects
an artificial linear structure, and they are the cheap field test.

Waypoint columns
----------------
  suff   sufficiency, 0 to 1. 1 means the terrain is the barrier and Rome built
         nothing there. Below 0.5 the works are substantial.
  A      attacker traversal cost. 1 is open ground, 6 is impassable to a mass
         army under the declared threshold.
  state  natural / observation / works, from suff
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg

KML_HEAD = """<?xml version="1.0" encoding="UTF-8"?>
<kml xmlns="http://www.opengis.net/kml/2.2">
<Document>
<name>{name}</name>
<description>{desc}</description>
<Style id="line"><LineStyle><color>ff{colour}</color><width>3</width></LineStyle></Style>
<Style id="works"><LineStyle><color>ff0000ff</color><width>7</width></LineStyle></Style>
<Style id="wp"><IconStyle><scale>0.7</scale></IconStyle></Style>
"""
KML_TAIL = "</Document>\n</kml>\n"

COLOURS = {  # KML is aabbggrr, so these are written blue-green-red
    "m2_anchor38.83": "a86c1b",
    "m2_unconstrained": "3f5a3a",
    "m1_unconstrained": "1f12c1",
    "default": "808080",
}


def _linestring(coords, style, name, desc=""):
    pts = " ".join(f"{lo:.6f},{la:.6f},0" for lo, la in coords)
    return (f"<Placemark><name>{name}</name>"
            f"<description>{desc}</description>"
            f"<styleUrl>#{style}</styleUrl>"
            f"<LineString><tessellate>1</tessellate>"
            f"<coordinates>{pts}</coordinates></LineString></Placemark>\n")


def _point(lon, lat, name, desc):
    return (f"<Placemark><name>{name}</name>"
            f"<description>{desc}</description><styleUrl>#wp</styleUrl>"
            f"<Point><coordinates>{lon:.6f},{lat:.6f},0</coordinates>"
            f"</Point></Placemark>\n")


def load(tag):
    d = os.path.join(cfg.RESULTS_DIR, tag)
    cut = np.load(os.path.join(d, "cut.npz"))
    meta = None
    sm = os.path.join(d, "summary.json")
    if os.path.exists(sm):
        with open(sm, encoding="utf-8") as fh:
            meta = json.load(fh)
    return cut, meta


def state_of(s):
    if s >= 0.99:
        return "natural"
    if s >= 0.5:
        return "observation"
    return "works"


def export(tag, waypoint_km=2.0):
    cut, meta = load(tag)
    lon, lat = cut["lon"], cut["lat"]
    e, n = cut["east"], cut["north"]
    suff, a = cut["sufficiency"], cut["A"]

    d = np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(e), np.diff(n)))])
    total = d[-1]

    kml_dir = os.path.join(cfg.RESULTS_DIR, "kml")
    md_dir = os.path.join(cfg.RESULTS_DIR, "routes")
    os.makedirs(kml_dir, exist_ok=True)
    os.makedirs(md_dir, exist_ok=True)

    r = meta["result"] if meta else {}
    desc = (f"L1 {r.get('L1_km', 0):.1f} km, artificial works "
            f"{r.get('L2_km', 0):.1f} km, "
            f"{r.get('frac_free', 0) * 100:.0f}% of the line needs nothing "
            f"built.")

    colour = COLOURS.get(tag, COLOURS["default"])
    body = KML_HEAD.format(name=tag, desc=desc, colour=colour)
    body += "<Folder><name>line</name>\n"
    body += _linestring(zip(lon, lat), "line", tag, desc)
    body += "</Folder>\n"

    # Required-works segments as their own folder: the field targets.
    gap = suff < 0.5
    lab, ng = ndimage.label(gap)
    body += "<Folder><name>required artificial works</name>\n"
    gaps = []
    for i in range(1, ng + 1):
        idx = np.flatnonzero(lab == i)
        length = d[idx[-1]] - d[idx[0]]
        if length < 200:
            continue
        gaps.append((length, idx))
    gaps.sort(key=lambda g: -g[0])
    for rank, (length, idx) in enumerate(gaps, 1):
        gname = f"gap {rank}: {length / 1000:.2f} km"
        gdesc = (f"km {d[idx[0]] / 1000:.1f} to {d[idx[-1]] / 1000:.1f} along "
                 f"the line. mean sufficiency {suff[idx].mean():.2f}, "
                 f"mean attacker cost {a[idx].mean():.2f}. "
                 f"centre {lat[idx].mean():.4f} N {lon[idx].mean():.4f} E")
        body += _linestring(zip(lon[idx], lat[idx]), "works", gname, gdesc)
    body += "</Folder>\n"

    body += "<Folder><name>waypoints</name>\n"
    rows = []
    step = waypoint_km * 1000.0
    targets = np.arange(0.0, total + step * 0.5, step)
    for t in targets:
        i = int(np.argmin(np.abs(d - t)))
        st = state_of(float(suff[i]))
        body += _point(lon[i], lat[i], f"{d[i] / 1000:.0f} km",
                       f"sufficiency {suff[i]:.2f}, attacker cost {a[i]:.2f}, "
                       f"{st}")
        rows.append((d[i] / 1000.0, lat[i], lon[i], float(suff[i]),
                     float(a[i]), st))
    body += "</Folder>\n" + KML_TAIL

    kml_path = os.path.join(kml_dir, f"{tag}.kml")
    with open(kml_path, "w", encoding="utf-8") as fh:
        fh.write(body)

    md_path = os.path.join(md_dir, f"{tag}.md")
    with open(md_path, "w", encoding="utf-8") as fh:
        fh.write(f"# {tag}\n\n{desc}\n\n")
        fh.write(f"West terminus **{lat[0]:.4f} N, {lon[0]:.4f} E** — "
                 f"east terminus **{lat[-1]:.4f} N, {lon[-1]:.4f} E**\n\n")
        fh.write("## Waypoints\n\n")
        fh.write("| km | lat | lon | suff | A | state |\n")
        fh.write("|---:|---:|---:|---:|---:|---|\n")
        for km, la, lo, s, av, st in rows:
            fh.write(f"| {km:.0f} | {la:.4f} | {lo:.4f} | {s:.2f} | "
                     f"{av:.2f} | {st} |\n")
        fh.write(f"\n## Required artificial works ({len(gaps)} segments, "
                 f"{sum(g[0] for g in gaps) / 1000:.2f} km total)\n\n")
        fh.write("| rank | length | from km | to km | centre lat | centre lon "
                 "| mean suff |\n")
        fh.write("|---:|---:|---:|---:|---:|---:|---:|\n")
        for rank, (length, idx) in enumerate(gaps, 1):
            fh.write(f"| {rank} | {length / 1000:.2f} km | "
                     f"{d[idx[0]] / 1000:.1f} | {d[idx[-1]] / 1000:.1f} | "
                     f"{lat[idx].mean():.4f} | {lon[idx].mean():.4f} | "
                     f"{suff[idx].mean():.2f} |\n")

    print(f"  {tag}: {kml_path}")
    print(f"  {tag}: {md_path}  ({len(gaps)} works segments)")
    return kml_path, md_path


def main():
    tags = sys.argv[1:] or ["m2_anchor38.83", "m2_unconstrained",
                            "m1_unconstrained"]
    for tag in tags:
        export(tag)


if __name__ == "__main__":
    main()
