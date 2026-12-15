"""
Hold-out register — PREREGISTRATION.md §6.
==========================================

Everything the model is not allowed to see. Importing this module raises unless
the caller sets the environment variable ``CRASSUS_UNLOCK_HOLDOUT=1``.

This is not decoration. It is the mechanism that makes the preregistration
enforceable rather than merely declared: the optimisation modules cannot import
these values, and ``guard.assert_sealed()`` fails loudly at the top of every
optimisation entry point if this module has been loaded into the interpreter.
The only script that unlocks it is ``validate_holdout.py``, which runs after
model outputs are committed.

If you find yourself wanting to unlock this during model development, that
impulse is the exact failure mode the register exists to prevent.
"""

import os
import sys

_UNLOCK_VAR = "CRASSUS_UNLOCK_HOLDOUT"

if os.environ.get(_UNLOCK_VAR) != "1":
    raise ImportError(
        "holdout_register is sealed. These values are withheld from the model "
        f"by preregistration (§6). Set {_UNLOCK_VAR}=1 only in the "
        "out-of-sample validation step, after model outputs are committed."
    )

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

# ── 1. Plutarch ──────────────────────────────────────────────────

PLUTARCH_STADIA = 300
PLUTARCH_SOURCE = "Plutarch, Life of Crassus 10"
PLUTARCH_DESCRIPTION = (
    "A ditch across the isthmus from sea to sea, 300 stadia in length, "
    "15 feet in width and depth, with a high and strong wall along it."
)

# Stadion lengths in metres. The ambiguity is genuine and is carried through
# rather than resolved: Plutarch does not say which stadion he means.
STADION_M = {
    "attic": 177.6,
    "roman": 185.0,
    "olympic": 192.3,
}
PLUTARCH_LENGTH_BAND_KM = (
    PLUTARCH_STADIA * min(STADION_M.values()) / 1000.0,   # 53.28 km
    PLUTARCH_STADIA * max(STADION_M.values()) / 1000.0,   # 57.69 km
)

# Plutarch's stated ditch profile, for the L2 effort estimate only.
PLUTARCH_DITCH_WIDTH_FT = 15
PLUTARCH_DITCH_DEPTH_FT = 15
ROMAN_FOOT_M = 0.296

# ── 2. L0 — the hand-drawn human reconstruction ──────────────────
# Made before modelling, frozen as a human prior. Not an input to any model.
# Geometry, when supplied, lives in holdout/L0_human_reconstruction.geojson.

L0_LENGTH_KM = 42.0
L0_DESCRIPTION = (
    "Moderately terrain-following line drawn by hand before modelling. "
    "West to east: Tyrrhenian coast south of Lamezia Terme, lower Amato "
    "system, into the Amato/Pesipe system, Pesipe, an arc north and east of "
    "Girifalco, linking to Vallone Pucciarello, through the ravine and stream "
    "systems toward Fosso Mielle/Milello, down to the Squillace/Roccelletta "
    "coast. An earlier and cruder version measured ~37.5 km; extending the "
    "Girifalco arc to follow the terrain gave ~42 km. Not refined against any "
    "target length."
)
L0_GEOJSON = "holdout/L0_human_reconstruction.geojson"

# Place names appearing in L0 and in the framing discussion. Withheld as
# inputs; applied as labels to model output only in the validation step.
L0_PLACES = {
    "amato": "Lower Amato system; heavily canalised and bonifica-modified today.",
    "pesipe": "Candidate west/central natural line; ravine plus water on the "
              "northern side.",
    "girifalco": "Hypothesis is a line north and east of the modern town, not "
                 "south and west of it.",
    "pucciarello": "Vallone Pucciarello, candidate natural barrier east of "
                   "Girifalco.",
    "mielle": "Fosso Mielle/Milello ravine and stream system, eastern sector.",
    "squillace": "Squillace/Roccelletta, candidate eastern terminus. Not fixed.",
    "marcellinara": "Low saddle with deep gullies. Explicitly not hard-coded.",
    "tiriolo": "Height above the isthmus; downgraded, not necessarily related "
               "to the barrier itself.",
    "cottola": "Steep ground; H2 alternative to Pesipe.",
    "maida": "Possible forward position in the Cottola/Maida variant.",
}

# The specific human hypothesis to be tested against model output.
L0_PRIMARY_PREDICTION = (
    "Artificial works concentrate in the gap between Pesipe and Pucciarello, "
    "north/east of Girifalco, because the natural barrier systems do not meet "
    "there."
)

L0_RANKED_VARIANTS = {
    "H1": "Pesipe on the west/central sector; line north and east of Girifalco; "
          "Pucciarello and Mielle/Milello eastward; Squillace terminus.",
    "H2": "Cottola/Maida on the west/central sector, with Maida as a forward "
          "position.",
    "H3": "Alternative eastern terminus, if the model finds a cheaper barrier "
          "sequence than Squillace.",
}

# ── 3. Dossone della Melia ───────────────────────────────────────

MELIA = {
    "lat": 38.25,
    "lon": 15.93,
    "note": (
        "Roman ditch and rampart, ~2.7 km, reported 2024, Aspromonte massif. "
        "Approximately 75 km SOUTH of the Catanzaro isthmus, i.e. on the "
        "Spartacus side of the isthmus hypothesis. Excluded from the model. "
        "Not adjudicated by this study: it may be a separate work, a shaping "
        "or contingency position, or part of the campaign without being the "
        "sea-to-sea barrier."
    ),
    "length_km": 2.7,
    "coordinates_are_approximate": True,
}

# ── 4. Modern proposals ──────────────────────────────────────────

MODERN_PROPOSALS_NOTE = (
    "The Catanzaro isthmus as the regional candidate is not original to this "
    "study and is stated as a prior in PREREGISTRATION.md §2, not claimed as a "
    "finding. The open question is the precise line through the isthmus. "
    "Specific published line proposals are withheld from the model."
)

# ── 5. Modern infrastructure ─────────────────────────────────────

EXCLUDED_MODERN_LAYERS = (
    "road network, including SP59",
    "railway",
    "modern settlement extent",
    "canalised river courses and bonifica flood defences",
    "any known linear archaeological structure",
)
MODERN_ROAD_NOTE = (
    "Modern roads are not a positive proxy for ancient passability. A modern "
    "corridor may be cut through ground that was impassable, which inverts the "
    "signal. Roads are excluded from every cost surface."
)
