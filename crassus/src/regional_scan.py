"""Level 1: the regional comparison at one resolution, strait to isthmus.

The band model asks for the alternatives to the
Angitola–Serre position (the Catanzaro isthmus and the Aspromonte neck) to be
judged by the same criteria at the same resolution, without tracing them by
hand. This runs the landscape scan (`landscape_scan.py`, method in its
docstring) unchanged in method, with three differences:

- every latitude at 50 m only (the scan's `only_50m` variant), because the
  10 m model ends at about 38.62 N and the Aspromonte lies outside it;
- lines from LAT_FROM, about 38.18 N, on the same grid as the saved scan, so
  rows from 38.40 N coincide with it;
- the army's origin moved from the toe south of 38.30 N
  (`mass_corridors.SOUTH_LAT_MAX`) to the strait, south of ORIGIN_LAT. This
  is a premise about where Spartacus' army stood when the works began:
  Plutarch (Crassus 10.3-4) has him at the strait, failing to cross to
  Sicily, before Crassus walls off the peninsula. The saved `only_50m`
  variant (origin 38.30 N) is the check that moving the origin does not change
  the ranking north of 38.40 N.

Outputs results/regional_scan.json and .md. The saved landscape scan is not
touched. The lines are straight and of constant northing; the isthmus and the
Aspromonte neck run obliquely, so straight lines describe them less well than
the Angitola–Serre position. Read as zones and openings, not as barriers.

    python src/regional_scan.py           the scan by latitude
    python src/regional_scan.py chords    one oblique chord per neck

The chords: in each zone, the shortest straight line from the mainland's
Tyrrhenian coast to its Ionian coast (rows of the 50 m land mask, Sicily
excluded), measured as a drawn barrier (`compare_lines.measure`) on the same
50 m network with the same origin. A geometric rule, the same for every neck;
not a reconstruction of any line.
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
import landscape_scan as ls
from guard import assert_sealed

ORIGIN_LAT = 38.15
LAT_FROM = round(ls.LAT_FROM - 24 / 111.2, 6)      # 24 rows of 1 km south of 38.40
OUT_JSON = os.path.join(cfg.RESULTS_DIR, "regional_scan.json")
OUT_MD = os.path.join(cfg.RESULTS_DIR, "regional_scan.md")
ZONES = (("Aspromonte neck", 38.15, 38.40),
         ("Serre, south of the 10 m model", 38.40, 38.62),
         ("Angitola–Serre", 38.62, 38.80),
         ("Marsh and Catanzaro isthmus", 38.80, 39.11))


def lon_of(s, r, c):
    lon, _ = ls.lonlat(s, [r], [c])
    return float(lon[0])


def main():
    assert_sealed("regional scan")
    t0 = time.time()
    t, h = ls.regional()
    tr = t["transform"]
    n0, res = float(tr[5]), float(t["res"])
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    _, n_south = tf.transform(15.90, ORIGIN_LAT)
    row_south = int(round((n0 - n_south) / res))
    p = dict(ls.BASE, use_10m=False)
    print(f"  building surfaces {p}", flush=True)
    s = ls.surfaces(p, t, h)
    ls.LAT_FROM = LAT_FROM
    rows = ls.scan_rows(1.0, t)
    rows = [(lat, r) for lat, r in rows if r < row_south]
    res_rows, _, g, _ = ls.scan(s, rows, row_south)
    for rec in res_rows:
        for e, ops in rec["openings"].items():
            for o in ops:
                o["lon_from"] = lon_of(s, rec["row"], o["col_from"])
                o["lon_to"] = lon_of(s, rec["row"], o["col_to"])
    saved = {}
    path = os.path.join(cfg.RESULTS_DIR, "landscape_scan.json")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as fh:
            v = json.load(fh)["variants"]
        saved = {k: {round(r["lat"], 3): r for r in v[k]} for k in ("base", "only_50m") if k in v}
    rep = {"origin_lat": ORIGIN_LAT, "lat_from": LAT_FROM, "parameters": p,
           "effects_km": ls.EFFECTS_KM, "rows": res_rows}
    with open(OUT_JSON, "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1)
    write_md(rep, saved)
    print(f"  wrote {OUT_JSON}\n  wrote {OUT_MD}\n  {time.time() - t0:.0f} s")


def near(table, lat):
    hit = [v for k, v in table.items() if abs(k - lat) < 0.002]
    return hit[0] if hit else None


def write_md(rep, saved):
    rows = rep["rows"]
    out = ["# Regional scan: strait to isthmus at 50 m", "",
           "Produced by `regional_scan.py`; method in `landscape_scan.py`. Every "
           f"latitude at 50 m; the army starts at the strait, south of "
           f"{rep['origin_lat']} N. `works E` is the length of the straight line "
           "Rome must close so that the cheapest remaining crossing costs E more "
           "than the best one (km; E in km-equivalent, 20 about a day's march).",
           "", "## Least works by zone", "",
           "| zone | E = 10 | E = 20 | E = 40 |", "|---|---|---|---|"]
    for name, a, b in ZONES:
        zr = [r for r in rows if a <= r["lat"] < b]
        if not zr:
            continue
        cells = []
        for e in ("10.0", "20.0", "40.0"):
            r = min(zr, key=lambda r: r["works_km"][e])
            cells.append(f"{r['works_km'][e]:.1f} km at {r['lat']:.3f} N")
        out.append(f"| {name} ({a}-{b} N) | " + " | ".join(cells) + " |")
    out += ["", "## Every line", "",
            "| lat (at 16.35 E) | P* | works 10 | works 20 | works 40 | openings at 40 "
            "(lon, width, excess) | saved only_50m, works 40 (origin 38.30 N) | saved base, works 40 (10 m) |",
            "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        w = r["works_km"]
        ops = "; ".join(f"{o['lon_from']:.2f}-{o['lon_to']:.2f} E, {o['width_km']:.1f} km, "
                        f"+{o['excess_km']:.1f}" for o in r["openings"]["40.0"])
        so = near(saved.get("only_50m", {}), r["lat"])
        sb = near(saved.get("base", {}), r["lat"])
        so_t = f"{so['works_km']['40.0']:.1f}" if so else ""
        sb_t = f"{sb['works_km']['40.0']:.1f}" if sb else ""
        out.append(f"| {r['lat']:.3f} | {r['pstar_km']:.0f} | {w['10.0']:.1f} | "
                   f"{w['20.0']:.1f} | {w['40.0']:.1f} | {ops} | {so_t} | {sb_t} |")
    with open(OUT_MD, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")


CHORD_ZONES = (("Aspromonte neck", 38.17, 38.45),
               ("Angitola–Serre", 38.62, 38.80),
               ("Catanzaro isthmus", 38.84, 39.05))
OUT_CHORDS = os.path.join(cfg.RESULTS_DIR, "regional_chords.md")


def chords():
    import numpy as np
    from scipy import ndimage
    import compare_lines as cl
    import movement_profile as mp
    assert_sealed("regional chords")
    t0 = time.time()
    t, h = ls.regional()
    tr = t["transform"]
    n0, res = float(tr[5]), float(t["res"])
    to_utm, to_ll = cl.transformers()
    _, n_south = to_utm.transform(15.90, ORIGIN_LAT)
    row_south = int(round((n0 - n_south) / res))
    s = ls.surfaces(dict(ls.BASE, use_10m=False), t, h)
    g, idx = mp.build_graph({"land": s["land"], "res": s["res"]}, s["steps"],
                            extra=s["extra"])
    net, grid = cl.Network(s, g.tocsr(), idx, row_south), cl.Grid(s)
    lab, _ = ndimage.label(s["land"])
    e, n = to_utm.transform(16.30, 38.70)
    main_lab = lab[int((s["n0"] - n) / res), int((e - s["e0"]) / res)]
    mainland = lab == main_lab
    out = ["# Regional chords: one oblique line per neck, 50 m", "",
           f"Produced by `regional_scan.py chords`; the army starts at the strait, "
           f"south of {ORIGIN_LAT} N. Each chord is the shortest straight line from "
           "the mainland's Tyrrhenian coast to its Ionian coast within the zone, "
           "measured as a drawn barrier on the 50 m network (`compare_lines.measure`).",
           "", "| zone | chord | length | works 10 | works 20 | works 40 | cheapest crossing |",
           "|---|---|---|---|---|---|---|"]
    rep = []
    for name, la, lb in CHORD_ZONES:
        _, na = to_utm.transform(16.3, la)
        _, nb = to_utm.transform(16.3, lb)
        r_hi, r_lo = int((s["n0"] - nb) / res), int((s["n0"] - na) / res)
        west, east = [], []
        for r in range(r_hi, r_lo + 1):
            cols = np.flatnonzero(mainland[r])
            if cols.size:
                y = s["n0"] - (r + 0.5) * res
                west.append((s["e0"] + (cols[0] + 0.5) * res, y))
                east.append((s["e0"] + (cols[-1] + 0.5) * res, y))
        W, E = np.array(west), np.array(east)
        d = np.hypot(W[:, None, 0] - E[None, :, 0], W[:, None, 1] - E[None, :, 1])
        i, j = np.unravel_index(np.argmin(d), d.shape)
        en = np.vstack([W[i], E[j]])
        br, _ = cl.measure(net, grid, en, name, to_ll)
        (lw, aw), (le, ae) = [to_ll.transform(*q) for q in en]
        rec = {"zone": name, "west": [lw, aw], "east": [le, ae], "result": br}
        rep.append(rec)
        if br.get("complete"):
            wk = br["works_km"]
            cc = br["cheapest_crossing"]
            out.append(f"| {name} | {aw:.3f} N {lw:.3f} E to {ae:.3f} N {le:.3f} E | "
                       f"{br['length_km']:.1f} km | {wk['10.0']:.1f} | {wk['20.0']:.1f} | "
                       f"{wk['40.0']:.1f} | {cc[1]:.3f} N {cc[0]:.3f} E |")
        else:
            out.append(f"| {name} | {aw:.3f} N {lw:.3f} E to {ae:.3f} N {le:.3f} E | "
                       f"{br['length_km']:.1f} km | incomplete: way round "
                       f"+{br['way_round_excess_km']:.1f} | | | |")
        print(f"  {name}: done ({time.time() - t0:.0f} s)", flush=True)
    with open(OUT_CHORDS, "w", encoding="utf-8") as fh:
        fh.write("\n".join(out) + "\n")
    with open(OUT_CHORDS.replace(".md", ".json"), "w", encoding="utf-8") as fh:
        json.dump(rep, fh, indent=1, default=float)
    print(f"  wrote {OUT_CHORDS}")


if __name__ == "__main__":
    chords() if sys.argv[1:2] == ["chords"] else main()
