"""
The seeking-path ensemble as KML, with a table keyed to it.
===========================================================

Each traverse is one commander's judgement under one setting. The file carries
them all so the alignment can be judged by eye against the ground, which is the
one check the model cannot do for itself.

Lines are coloured by how much of them has to be dug — green where the terrain
does the work, red where it does not — so the table and the map can be read
against each other without counting.

The dug stretches of the least-costly traverses are carried as their own
segments. Those are the only places the model expects an artificial structure,
and therefore the only places worth looking.
"""

import json
import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import barrier_chain as bc
import config as cfg
import seeking_path as sp
from guard import assert_sealed

N_PER_WEIGHT = 10
WEIGHTS = (0.15, 0.30, 0.60, 1.20)
SHOW_DUG_FOR = 6           # detail the works only for the cheapest traverses
SKETCH_LINE = "L0_vibo_scolacium.geojson"   # illustrative, not a candidate


def stability_note():
    """Whether the landfall survives displacement of the starting band.

    The answer is whatever displacement_control.py last computed. If it has not
    been run, the map says so rather than asserting stability.
    """
    path = os.path.join(cfg.RESULTS_DIR, "displacement_control.json")
    if not os.path.exists(path):
        return ("Stability under displacement of the starting band has not "
                "been computed; run displacement_control.py.")
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    return (f"Starting band moved {d['start_band_shift_km']:.0f} km along the "
            f"coast: landfall moved {d['landfall_shift_km']:.1f} km "
            f"(slope {d['displacement_slope']:.2f}). Band width varied "
            f"threefold: landfall varies "
            f"{d['landfall_range_across_widths_km']:.1f} km.")


def ramp(frac):
    """Green through amber to red as the dug fraction rises. KML is aabbggrr."""
    f = float(np.clip(frac, 0.0, 1.0))
    if f < 0.5:
        g, r = 255, int(510 * f)
    else:
        g, r = int(510 * (1 - f)), 255
    return f"ff{0:02x}{g:02x}{r:02x}"


def runs_below(mask):
    out, start = [], None
    for i, v in enumerate(mask):
        if v and start is None:
            start = i
        elif not v and start is not None:
            out.append((start, i))
            start = None
    if start is not None:
        out.append((start, len(mask)))
    return out


def main():
    assert_sealed("seeking path export")
    t = dict(np.load(os.path.join(cfg.DERIVED_DIR,
                                  "terrain_regional_50m.npz"),
                     allow_pickle=False))
    res = float(t["res"])
    tr = t["transform"]
    e0, n0 = float(tr[2]), float(tr[5])
    land = t["land"]
    z = np.nan_to_num(t["elev"], nan=0.0).astype(np.float32)

    print("  measuring directional obstruction ...")
    obs = bc.directional_obstruction(z, res)

    from pyproj import Transformer, Geod
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    tb = Transformer.from_crs(cfg.CRS, "EPSG:4326", always_xy=True)
    geod = Geod(ellps="WGS84")

    ve, vn = tf.transform(16.100, 38.676)
    vr = int(round((n0 - vn) / res))
    span = int(round(12000.0 / res))
    band = np.zeros_like(t["coast_west"])
    band[max(0, vr - span):vr + span] = True
    starts = np.argwhere(t["coast_west"] & band)

    eb = np.zeros_like(t["coast_east"])
    eb[max(0, vr - 4 * span):vr + 4 * span] = True
    east = t["coast_east"] & eb
    to_east = ndimage.distance_transform_edt(~east, sampling=res)

    lines = []
    rng = np.random.default_rng(cfg.NULL_SEED)
    for hw in WEIGHTS:
        for _ in range(N_PER_WEIGHT):
            s = starts[rng.integers(len(starts))]
            bm = sp.BARRIER_M * rng.uniform(0.8, 1.25)
            p, dug = sp.iterated(tuple(s), obs, land, east, res, rng, bm, hw,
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
            keep = np.concatenate([[True],
                                   (np.diff(rr) != 0) | (np.diff(cc) != 0)])
            rr, cc = rr[keep], cc[keep]
            lon, lat = tb.transform(e0 + (cc + 0.5) * res,
                                    n0 - (rr + 0.5) * res)
            lon, lat = np.asarray(lon), np.asarray(lat)
            _, _, seg = geod.inv(lon[:-1], lat[:-1], lon[1:], lat[1:])
            length = float(seg.sum()) / 1000.0
            if length < 25:
                continue
            need = obs[rr, cc] < bm
            dug_km = float(np.sum(seg[need[:-1]])) / 1000.0
            lines.append({"lon": lon, "lat": lat, "need": need,
                          "length_km": length, "dug_km": dug_km,
                          "frac": dug_km / max(length, 1e-9),
                          "heading_w": hw, "barrier_m": bm,
                          "start": (lat[0], lon[0]), "end": (lat[-1], lon[-1])})
    if not lines:
        print("  no traverse completed")
        return

    lines.sort(key=lambda L: L["dug_km"])
    for i, L in enumerate(lines, 1):
        L["id"] = f"S{i:02d}"
    print(f"  {len(lines)} traverses kept")

    # ── KML ──────────────────────────────────────────────────────
    out = ['<?xml version="1.0" encoding="UTF-8"?>',
           '<kml xmlns="http://www.opengis.net/kml/2.2"><Document>',
           '<name>Seeking path ensemble</name>',
           '<description><![CDATA[Each line is one traverse by a commander with '
           'scouts: local knowledge only, no going back. Coloured by how much '
           'must be dug, green low to red high. Start free along 12 km of coast '
           'near Vibo; the landfall was NOT given.]]></description>',
           '<Style id="dug"><LineStyle><color>ff2020ff</color><width>8</width>'
           '</LineStyle></Style>',
           '<Style id="conv"><IconStyle><scale>1.3</scale><Icon><href>'
           'http://maps.google.com/mapfiles/kml/paddle/red-stars.png</href>'
           '</Icon></IconStyle></Style>',
           '<Style id="drawn"><LineStyle><color>ffff00ff</color><width>4</width>'
           '</LineStyle></Style>']
    for L in lines:
        out.append(f'<Style id="c{L["id"]}"><LineStyle>'
                   f'<color>{ramp(L["frac"])}</color><width>3</width>'
                   f'</LineStyle></Style>')

    out.append('<Folder><name>01 Traverses (ranked, least digging first)</name>'
               '<open>1</open>')
    for L in lines:
        pts = " ".join(f"{a:.6f},{b:.6f},0" for a, b in zip(L["lon"], L["lat"]))
        desc = (f"length {L['length_km']:.1f} km<br>"
                f"digging {L['dug_km']:.1f} km ({L['frac'] * 100:.0f}%)<br>"
                f"heading weight {L['heading_w']:.2f}<br>"
                f"barrier threshold {L['barrier_m']:.1f} m<br>"
                f"start {L['start'][0]:.4f} N {L['start'][1]:.4f} E<br>"
                f"landfall {L['end'][0]:.4f} N {L['end'][1]:.4f} E")
        out.append(f'<Placemark><name>{L["id"]}  {L["length_km"]:.0f} km, '
                   f'{L["dug_km"]:.0f} dug</name>'
                   f'<description><![CDATA[{desc}]]></description>'
                   f'<styleUrl>#c{L["id"]}</styleUrl><LineString>'
                   f'<tessellate>1</tessellate><coordinates>{pts}</coordinates>'
                   f'</LineString></Placemark>')
    out.append('</Folder>')

    out.append('<Folder><name>02 Where digging is required, cheapest '
               'traverses</name><open>1</open>')
    for L in lines[:SHOW_DUG_FOR]:
        sub = [f'<Folder><name>{L["id"]}</name><visibility>0</visibility>']
        for a, b in runs_below(L["need"]):
            if b - a < 4:
                continue
            pts = " ".join(f"{x:.6f},{y:.6f},0"
                           for x, y in zip(L["lon"][a:b], L["lat"][a:b]))
            _, _, s = geod.inv(L["lon"][a:b - 1], L["lat"][a:b - 1],
                               L["lon"][a + 1:b], L["lat"][a + 1:b])
            sub.append(f'<Placemark><name>{s.sum() / 1000:.2f} km</name>'
                       f'<styleUrl>#dug</styleUrl><LineString><tessellate>1'
                       f'</tessellate><coordinates>{pts}</coordinates>'
                       f'</LineString></Placemark>')
        sub.append('</Folder>')
        out.append("".join(sub))
    out.append('</Folder>')

    lats = np.array([L["end"][0] for L in lines])
    lons = np.array([L["end"][1] for L in lines])
    stability = stability_note()
    out.append('<Folder><name>03 Convergence</name><open>1</open>')
    out.append(f'<Placemark><name>Landfall, median of {len(lines)}</name>'
               f'<description><![CDATA[{np.median(lats):.4f} N '
               f'{np.median(lons):.4f} E<br>spread {lats.std() * 111:.1f} km '
               f'north-south.<br>{stability}]]>'
               f'</description><styleUrl>#conv</styleUrl><Point>'
               f'<coordinates>{np.median(lons):.6f},{np.median(lats):.6f},0'
               f'</coordinates></Point></Placemark>')
    out.append('</Folder>')

    drawn = os.path.join(cfg.HOLDOUT_DIR, SKETCH_LINE)
    if os.path.exists(drawn):
        with open(drawn, encoding="utf-8") as fh:
            gj = json.load(fh)
        feat = gj["features"][0]
        src = feat.get("properties", {}).get("source", "unknown")
        c = np.asarray(feat["geometry"]["coordinates"])
        pts = " ".join(f"{a:.6f},{b:.6f},0" for a, b in c)
        out.append('<Folder><name>04 Illustrative corridor sketch</name>'
                   '<visibility>0</visibility>'
                   f'<Placemark><name>{SKETCH_LINE} &#8212; {src}</name>'
                   f'<description><![CDATA[A corridor indicator, not a traced '
                   f'candidate alignment, and not an input to the traverses '
                   f'above.]]></description>'
                   f'<styleUrl>#drawn</styleUrl><LineString><tessellate>1'
                   f'</tessellate><coordinates>{pts}</coordinates>'
                   f'</LineString></Placemark></Folder>')

    out.append('</Document></kml>')
    doc = "\n".join(out)

    d = os.path.join(cfg.RESULTS_DIR, "google_earth")
    os.makedirs(d, exist_ok=True)
    kml = os.path.join(d, "seeking_ensemble.kml")
    with open(kml, "w", encoding="utf-8") as fh:
        fh.write(doc)
    import zipfile
    with zipfile.ZipFile(os.path.join(d, "seeking_ensemble.kmz"), "w",
                         zipfile.ZIP_DEFLATED) as zf:
        zf.writestr("doc.kml", doc)

    # ── Table ────────────────────────────────────────────────────
    md = ["# Seeking-path ensemble", "",
          "Each row is one traverse. IDs match the KML.", "",
          "| id | length | digging | dug % | heading w | threshold | "
          "landfall | start |",
          "|---|---:|---:|---:|---:|---:|---|---|"]
    for L in lines:
        md.append(f"| {L['id']} | {L['length_km']:.1f} km | "
                  f"{L['dug_km']:.1f} km | {L['frac'] * 100:.0f}% | "
                  f"{L['heading_w']:.2f} | {L['barrier_m']:.1f} m | "
                  f"{L['end'][0]:.4f} N {L['end'][1]:.4f} E | "
                  f"{L['start'][0]:.4f} N {L['start'][1]:.4f} E |")
    ln = np.array([L["length_km"] for L in lines])
    dg = np.array([L["dug_km"] for L in lines])
    md += ["", f"median length {np.median(ln):.1f} km, "
               f"median digging {np.median(dg):.1f} km "
               f"({np.median(dg / ln) * 100:.0f}%)",
           f"landfall median {np.median(lats):.4f} N {np.median(lons):.4f} E, "
           f"spread {lats.std() * 111:.1f} km north-south"]
    tab = os.path.join(cfg.RESULTS_DIR, "seeking_ensemble.md")
    with open(tab, "w", encoding="utf-8") as fh:
        fh.write("\n".join(md) + "\n")

    print(f"  wrote {kml}")
    print(f"  wrote {tab}")
    print("\n" + "\n".join(md[4:6] + md[6:16]))


if __name__ == "__main__":
    main()
