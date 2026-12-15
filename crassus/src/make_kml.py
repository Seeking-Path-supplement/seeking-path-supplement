"""
One KML for manual inspection in Google Earth.
==============================================

Everything is read from the result files. Nothing is reconstructed from
coordinates typed in by hand, and no point is snapped to a road or a place
name: the positions are the model's own.

Folders, each switchable in Google Earth:

    01 Winning intermediate line
    02 Artificial works L2
    03 Breakout candidates
    04 Natural barriers
    05 Alternative defensive lines
    06 Original human reconstruction L0

Geometry is already in WGS84 in the result files — ``cut.npz`` carries lon and
lat converted from UTM 32N at solve time — so this module performs no
transformation of its own. The final check reports where each terminus lands so
an axis-order or CRS fault would be obvious rather than silent.

A note on the three-way classification. Sufficiency is how much of the barrier
the terrain already provides. Above 0.99 the terrain is the barrier and nothing
was built. Below 0.5 substantial works were needed. Between the two is ground
that contributed but did not suffice, which is where the model is least certain
and where a light work would leave the least trace.
"""

import json
import os
import sys
import zipfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed

NATURAL = 0.99
WORKS = 0.50

STYLES = """
<Style id="win"><LineStyle><color>ff00d7ff</color><width>4</width></LineStyle></Style>
<Style id="win10"><LineStyle><color>ff00ffff</color><width>2</width>
  </LineStyle></Style>
<Style id="works"><LineStyle><color>ff2020e0</color><width>7</width></LineStyle></Style>
<Style id="natural"><LineStyle><color>ff40b040</color><width>5</width></LineStyle></Style>
<Style id="transition"><LineStyle><color>ff20a0ff</color><width>5</width></LineStyle></Style>
<Style id="altA"><LineStyle><color>ffd08040</color><width>3</width></LineStyle></Style>
<Style id="altB"><LineStyle><color>ff8060c0</color><width>3</width></LineStyle></Style>
<Style id="altC"><LineStyle><color>ff909090</color><width>3</width></LineStyle></Style>
<Style id="l0"><LineStyle><color>ffffc000</color><width>3</width></LineStyle></Style>
<Style id="sector"><LineStyle><color>ff00ffff</color><width>2</width></LineStyle>
  <PolyStyle><color>2000ffff</color></PolyStyle></Style>
<Style id="cand"><IconStyle><scale>0.9</scale><Icon><href>
  http://maps.google.com/mapfiles/kml/paddle/wht-blank.png</href></Icon></IconStyle></Style>
<Style id="best"><IconStyle><scale>1.4</scale><Icon><href>
  http://maps.google.com/mapfiles/kml/paddle/red-stars.png</href></Icon></IconStyle></Style>
"""


def esc(text):
    return (str(text).replace("&", "&amp;").replace("<", "&lt;")
            .replace(">", "&gt;"))


def line(lon, lat, style, name, desc=""):
    pts = " ".join(f"{a:.6f},{b:.6f},0" for a, b in zip(lon, lat))
    return (f"<Placemark><name>{esc(name)}</name>"
            f"<description><![CDATA[{desc}]]></description>"
            f"<styleUrl>#{style}</styleUrl><LineString><tessellate>1</tessellate>"
            f"<coordinates>{pts}</coordinates></LineString></Placemark>\n")


def point(lon, lat, style, name, desc=""):
    return (f"<Placemark><name>{esc(name)}</name>"
            f"<description><![CDATA[{desc}]]></description>"
            f"<styleUrl>#{style}</styleUrl>"
            f"<Point><coordinates>{lon:.6f},{lat:.6f},0</coordinates></Point>"
            f"</Placemark>\n")


def box(lon0, lat0, lon1, lat1, style, name, desc=""):
    ring = [(lon0, lat0), (lon1, lat0), (lon1, lat1), (lon0, lat1), (lon0, lat0)]
    pts = " ".join(f"{a:.6f},{b:.6f},0" for a, b in ring)
    return (f"<Placemark><name>{esc(name)}</name>"
            f"<description><![CDATA[{desc}]]></description>"
            f"<styleUrl>#{style}</styleUrl><Polygon><outerBoundaryIs>"
            f"<LinearRing><coordinates>{pts}</coordinates></LinearRing>"
            f"</outerBoundaryIs></Polygon></Placemark>\n")


def folder(name, body, open_=0, visible=True):
    """A Google Earth folder.

    ``open_`` only collapses the tree. Visibility is a separate tag, and
    getting that wrong is how analysis furniture — a bounding box, a rough
    sketch — ends up drawn on the map alongside model output and read as a
    claim about the ground.
    """
    vis = "" if visible else "<visibility>0</visibility>"
    return (f"<Folder><name>{esc(name)}</name><open>{open_}</open>{vis}\n"
            f"{body}</Folder>\n")


def load_cut(tag):
    d = os.path.join(cfg.RESULTS_DIR, tag)
    cut = np.load(os.path.join(d, "cut.npz"))
    meta = None
    sm = os.path.join(d, "summary.json")
    if os.path.exists(sm):
        with open(sm, encoding="utf-8") as fh:
            meta = json.load(fh)
    return cut, meta


def runs_of(mask):
    """Contiguous index runs where mask is true."""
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


def seg_km(lon, lat, i, j):
    from pyproj import Geod
    g = Geod(ellps="WGS84")
    if j - i < 2:
        return 0.0
    _, _, d = g.inv(lon[i:j - 1], lat[i:j - 1], lon[i + 1:j], lat[i + 1:j])
    return float(np.sum(d)) / 1000.0


# ── Folders ──────────────────────────────────────────────────────

def f01_winner(cut, meta):
    r = meta["result"] if meta else {}
    desc = (f"Model-generated defensive cut, terrain-following, "
            f"{cut['lon'].size} vertices.<br>"
            f"L1 {r.get('L1_km', 0):.1f} km, artificial works "
            f"{r.get('L2_km', 0):.1f} km, "
            f"{r.get('frac_free', 0) * 100:.0f}% of the line needs nothing "
            f"built.<br>Solved at 50 m under the man-day cost model, winter, "
            f"90 days.")
    body = line(cut["lon"], cut["lat"], "win",
                "Intermediate line - full defensive cut", desc)

    fine = os.path.join(cfg.RESULTS_DIR, "sector_resolve_line.npz")
    if os.path.exists(fine):
        z = np.load(fine)
        with open(os.path.join(cfg.RESULTS_DIR, "sector_resolve.json"),
                  encoding="utf-8") as fh:
            st = json.load(fh)
        body += line(z["lon"], z["lat"], "win10",
                     "Same line re-solved at 10 m",
                     f"Robustness check. Median offset from the 50 m line "
                     f"{st['median_offset_km'] * 1000:.0f} m, "
                     f"{st['frac_within_1km'] * 100:.0f}% within 1 km. "
                     f"Confined to a 4 km corridor, so movement beyond that "
                     f"could not be detected.")
    return folder("01 Winning intermediate line", body, 1)


def f02_works(cut):
    lon, lat, suff = cut["lon"], cut["lat"], cut["sufficiency"]
    body = ""
    segs = [(i, j) for i, j in runs_of(suff < WORKS) if j - i >= 3]
    segs.sort(key=lambda s: -(seg_km(lon, lat, *s)))
    for n, (i, j) in enumerate(segs, 1):
        km = seg_km(lon, lat, i, j)
        body += line(lon[i:j], lat[i:j], "works",
                     f"L2-{n:02d}  {km:.2f} km",
                     f"Sufficiency {suff[i:j].mean():.2f}. Ditch, upcast "
                     f"rampart and palisade expected.<br>"
                     f"Centre {lat[i:j].mean():.4f} N {lon[i:j].mean():.4f} E")
    total = sum(seg_km(lon, lat, i, j) for i, j in segs)
    # This is the ground-length of the segments below the works threshold,
    # which is the field target. The L2 reported in the summaries is the
    # sufficiency-weighted integral over the whole line and is larger, because
    # partial works are spread along stretches that never cross the threshold.
    return folder(f"02 Artificial works L2 ({len(segs)} segments, "
                  f"{total:.1f} km of continuous works)", body, 1)


def f00_furniture():
    """Things that are not claims about the ground."""
    lo, la, hi, ha = cfg.SECTOR_WGS84
    body = box(lo, la, hi, ha, "sector",
               "10 m analysis window (NOT a feature)",
               "A rectangle in latitude and longitude marking the area "
               "rebuilt at 10 m. Its straight edges are an artefact of the "
               "bounding box and mean nothing on the ground.")
    return folder("00 Analysis furniture - not model output", body, 0,
                  visible=False)


def f03_breakout(cut):
    body = ""

    path = os.path.join(cfg.RESULTS_DIR, "sector_corridors.json")
    if not os.path.exists(path):
        return folder("03 Breakout candidates", body, 1)
    with open(path, encoding="utf-8") as fh:
        sc = json.load(fh)
    normal = {r["route"]: r for r in sc.get("normal", [])}
    snow = {r["route"]: r for r in sc.get("snow_night", [])}

    order = sorted(normal.values(), key=lambda r: -r["breakout_value"])
    best = order[0] if order else None

    for r in order:
        s = snow.get(r["route"])
        desc = (
            f"<b>Corridor {r['route']}</b><br>"
            f"position along the line: {r['crossing_fraction']:.2f}<br>"
            f"elevation: {r['crossing_elev_m']:.0f} m<br>"
            f"sufficiency at the crossing: {r['sufficiency']:.2f}<br>"
            f"corridor bottleneck (10 m): {r['bottleneck_m']:.0f} m<br>"
            f"median corridor width: {r['median_width_m']:.0f} m<br>"
            f"onward bearing beyond the line: {r['onward_class']}"
            + (f" ({r['onward_bearing']:.0f}&#176;)"
               if r["onward_bearing"] is not None else "") + "<br>"
            f"breakout value, fair conditions: {r['breakout_value']:.3f}<br>"
            + (f"breakout value, snow at night: {s['breakout_value']:.3f}"
               if s else ""))
        style = "best" if (best and r["route"] == best["route"]) else "cand"
        name = (f"BEST breakout candidate - corridor {r['route']} "
                f"(fair conditions only)"
                if style == "best" else f"Corridor {r['route']}")
        body += point(r["crossing_lon"], r["crossing_lat"], style, name, desc)

    if best:
        body += ("<!-- best is ranked on fair-conditions breakout value; under "
                 "snow at night it does not lead -->\n")
    return folder("03 Breakout candidates", body, 1)


def f04_natural(cut):
    lon, lat, suff = cut["lon"], cut["lat"], cut["sufficiency"]
    nat, trans = "", ""
    for i, j in runs_of(suff >= NATURAL):
        if j - i < 3:
            continue
        nat += line(lon[i:j], lat[i:j], "natural",
                    f"natural {seg_km(lon, lat, i, j):.2f} km",
                    "Terrain alone. No artificial work expected.")
    for i, j in runs_of((suff >= WORKS) & (suff < NATURAL)):
        if j - i < 3:
            continue
        trans += line(lon[i:j], lat[i:j], "transition",
                      f"transition {seg_km(lon, lat, i, j):.2f} km",
                      "The terrain contributes but does not suffice. Light "
                      "works expected, and the least likely to leave a trace.")
    return folder("04 Natural barriers",
                  folder("natural barrier", nat)
                  + folder("transition / uncertain", trans), 0,
                  visible=False)


def f05_alternatives():
    alts = [("md90_isthmus_true", "altA", "Catanzaro isthmus"),
            ("md90_unconstrained", "altB", "Angitola-Soverato"),
            ("m1_unconstrained", "altC", "Aspromonte")]
    body = ""
    for tag, style, label in alts:
        d = os.path.join(cfg.RESULTS_DIR, tag)
        if not os.path.exists(os.path.join(d, "cut.npz")):
            continue
        cut, meta = load_cut(tag)
        r = meta["result"] if meta else {}
        body += folder(label, line(
            cut["lon"], cut["lat"], style, label,
            f"L1 {r.get('L1_km', 0):.1f} km, works {r.get('L2_km', 0):.1f} km, "
            f"{r.get('frac_free', 0) * 100:.0f}% needs nothing built.<br>"
            f"tag: {tag}"))
    return folder("05 Alternative defensive lines", body, 0, visible=False)


def f06_l0():
    body = ""
    for name, label in (("L0a_schematic_42km", "L0a schematic (42 km version)"),
                        ("L0b_schematic_37km", "L0b schematic (37.5 km version)")):
        p = os.path.join(cfg.HOLDOUT_DIR, f"{name}.geojson")
        if not os.path.exists(p):
            continue
        with open(p, encoding="utf-8") as fh:
            gj = json.load(fh)
        feat = gj["features"][0]
        c = np.asarray(feat["geometry"]["coordinates"])
        body += line(c[:, 0], c[:, 1], "l0", label,
                     "<b>THIS IS NOT YOUR LINE.</b> It is a reconstruction "
                     "drawn by eye from a screenshot, with 15 to 17 vertices, "
                     "so it runs dead straight between them.<br>"
                     "Reconstructed by eye from a Google Earth screenshot. "
                     "Positional uncertainty 2 to 5 km, which is larger than "
                     "the features it would be compared against. Replace by "
                     "exporting the original path as KML.<br>"
                     + esc(feat["properties"].get("note", "")))
    return folder("06 L0 - MY SKETCH of the human reconstruction, not yours",
                  body, 0, visible=False)


# ── Assembly ─────────────────────────────────────────────────────

def verify(cut):
    """Report where the termini land, so a CRS or axis fault is not silent."""
    checks = [
        ("west terminus", float(cut["lon"][0]), float(cut["lat"][0])),
        ("east terminus", float(cut["lon"][-1]), float(cut["lat"][-1])),
    ]
    ok = True
    print("\n  coordinate check")
    for label, lon, lat in checks:
        inside = (15.0 <= lon <= 18.0) and (37.5 <= lat <= 40.0)
        ok &= inside
        print(f"    {label:15s} {lat:.4f} N  {lon:.4f} E   "
              f"{'inside Calabria' if inside else 'OUT OF RANGE'}")
    return ok


def main():
    assert_sealed("KML export")
    out_dir = os.path.join(cfg.RESULTS_DIR, "google_earth")
    os.makedirs(out_dir, exist_ok=True)

    cut, meta = load_cut("md90_catanzaro")
    if not verify(cut):
        raise RuntimeError("a terminus falls outside Calabria; check the CRS "
                           "and axis order before accepting this file")

    doc = ("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n"
           "<kml xmlns=\"http://www.opengis.net/kml/2.2\"><Document>\n"
           "<name>Crassus line - model output</name>\n"
           "<description><![CDATA["
           "Model-generated geometry, WGS84. Positions are the model's own and "
           "are not snapped to roads or settlements."
           "]]></description>\n" + STYLES)
    doc += f00_furniture()
    doc += f01_winner(cut, meta)
    doc += f02_works(cut)
    doc += f03_breakout(cut)
    doc += f04_natural(cut)
    doc += f05_alternatives()
    doc += f06_l0()
    doc += "</Document></kml>\n"

    kml = os.path.join(out_dir, "crassus_analysis.kml")
    with open(kml, "w", encoding="utf-8") as fh:
        fh.write(doc)
    kmz = os.path.join(out_dir, "crassus_analysis.kmz")
    with zipfile.ZipFile(kmz, "w", zipfile.ZIP_DEFLATED) as z:
        z.writestr("doc.kml", doc)

    print(f"\n  wrote {kml}  ({os.path.getsize(kml) / 1024:.0f} kB)")
    print(f"  wrote {kmz}  ({os.path.getsize(kmz) / 1024:.0f} kB)")


if __name__ == "__main__":
    main()
