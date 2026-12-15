"""
Schematic reconstruction of the hand-drawn lines from screenshots.
==================================================================

Two Google Earth screenshots of hand-drawn paths were supplied, measuring
41.89 km and 37.51 km. No KML was available, so the routes here are rebuilt
from the screenshots by eye.

What that means for the numbers
-------------------------------
The screenshots are oblique 3D views. Reconstructing a route from them means
reading pixel positions against place labels under perspective distortion, and
an affine fit to three confident landmarks (Maida, Soverato, Vibo Valentia)
misplaces a fourth check point (Cardinale) by about 5 km. A projective fit does
better but the pixel readings themselves are worth no more than about 1 km.

**Positional uncertainty is therefore roughly 2 to 5 km.** Consequences:

  robust at this accuracy      enclosed area, encounter order, corridor
                               identity, water / lateral / reserve terms,
                               overall length
  NOT robust at this accuracy  the sufficiency profile, gap count, gap
                               lengths, L2

The gap structure is the part that matters most for fieldwork and it is exactly
the part this reconstruction cannot support: modelled gaps run from 0.35 to
4.7 km, which is inside the error bar. Treat the gap rows for these two lines as
indicative of nothing.

Exporting the two paths from Google Earth as KML replaces all of this with
exact geometry, and ``compare_candidates.load_external`` reads them directly.
"""

import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg

# Screenshot 1, ruler reading 41.89 km. Tyrrhenian coast south of Lamezia
# airport, east along the Amato plain passing north of Maida, then south-east
# and down the long corridor through the Serre to the Ionian coast in the
# Squillace-Soverato sector.
L0A = [
    (16.2200, 38.9020), (16.2500, 38.8970), (16.2850, 38.8900),
    (16.3200, 38.8840), (16.3550, 38.8790), (16.3850, 38.8720),
    (16.4120, 38.8600), (16.4350, 38.8450), (16.4550, 38.8280),
    (16.4720, 38.8100), (16.4820, 38.7900), (16.4870, 38.7700),
    (16.4920, 38.7520), (16.5050, 38.7360), (16.5220, 38.7260),
    (16.5420, 38.7200), (16.5580, 38.7160),
]

# Screenshot 2, ruler reading 37.51 km. Same western terminus, but a more
# direct south-easterly run passing east of Maida before turning south.
L0B = [
    (16.2280, 38.9180), (16.2580, 38.9060), (16.2900, 38.8930),
    (16.3200, 38.8800), (16.3500, 38.8680), (16.3780, 38.8550),
    (16.4000, 38.8380), (16.4180, 38.8180), (16.4300, 38.7960),
    (16.4400, 38.7750), (16.4520, 38.7550), (16.4680, 38.7400),
    (16.4900, 38.7270), (16.5150, 38.7170), (16.5380, 38.7080),
]

TARGETS = {"L0a_schematic_42km": 41.89, "L0b_schematic_37km": 37.51}


def length_km(coords):
    from pyproj import Transformer
    tf = Transformer.from_crs("EPSG:4326", cfg.CRS, always_xy=True)
    c = np.asarray(coords)
    e, n = tf.transform(c[:, 0], c[:, 1])
    return float(np.sum(np.hypot(np.diff(e), np.diff(n)))) / 1000.0


def write(name, coords, note):
    os.makedirs(cfg.HOLDOUT_DIR, exist_ok=True)
    path = os.path.join(cfg.HOLDOUT_DIR, f"{name}.geojson")
    gj = {
        "type": "FeatureCollection",
        "features": [{
            "type": "Feature",
            "properties": {
                "name": name,
                "note": note,
                "positional_uncertainty_km": "2 to 5",
                "source": "reconstructed by eye from a Google Earth screenshot",
                "straight_chord_length_km": round(length_km(coords), 2),
            },
            "geometry": {"type": "LineString",
                         "coordinates": [[round(a, 5), round(b, 5)]
                                         for a, b in coords]},
        }],
    }
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(gj, fh, indent=1)
    return path


def main():
    for name, coords in (("L0a_schematic_42km", L0A),
                         ("L0b_schematic_37km", L0B)):
        lk = length_km(coords)
        target = TARGETS[name]
        note = (f"Schematic reconstruction. Polyline length {lk:.2f} km "
                f"against a ruler reading of {target:.2f} km on the "
                f"screenshot; the difference is meander the reconstruction "
                f"does not carry.")
        path = write(name, coords, note)
        print(f"  {name}: {lk:.2f} km (screenshot ruler {target:.2f} km, "
              f"{lk - target:+.2f})")
        print(f"    {path}")


if __name__ == "__main__":
    main()
