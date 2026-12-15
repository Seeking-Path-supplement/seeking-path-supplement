"""
Single source of truth for the Crassus line reconstruction.
===========================================================

Every parameter that shapes a cost surface or an objective function is declared
here, once, before any model is run. Modules import from this file rather than
defining their own copies.

Nothing in this file may be derived from, or tuned against, any variable in the
hold-out register (PREREGISTRATION.md §6). Those variables live in
``holdout_register.py``, which refuses to load without an explicit unlock and is
never imported by an optimisation module.

Coordinate reference system
---------------------------
EPSG:32632 (UTM 32N) throughout. This is the TINITALY delivery CRS. Calabria
falls in UTM zone 33N geographically, so eastings here are large (~1.06-1.23e6),
but working in the source CRS avoids a resampling step before terrain
derivatives are computed, which matters at 10 m for narrow incisions.
"""

import os
import sys

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8")

# ── Paths ────────────────────────────────────────────────────────

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(PROJECT_ROOT, "data")
RAW_DIR = os.path.join(DATA_DIR, "raw")
DERIVED_DIR = os.path.join(DATA_DIR, "derived")
RESULTS_DIR = os.path.join(PROJECT_ROOT, "results")
HOLDOUT_DIR = os.path.join(PROJECT_ROOT, "holdout")

for _d in (DATA_DIR, RAW_DIR, DERIVED_DIR, RESULTS_DIR):
    os.makedirs(_d, exist_ok=True)

# ── Elevation source ─────────────────────────────────────────────

CRS = "EPSG:32632"
CRS_EPSG = 32632

TINITALY_WCS = "https://tinitaly.pi.ingv.it/TINItaly_1_1/wcs"
TINITALY_COVERAGE = "TINItaly_1_1__tinitaly_dem"
TINITALY_DOI = "10.13127/tinitaly/1.1"
TINITALY_CITATION = (
    "Tarquini, S., Isola, I., Favalli, M., Battistini, A., Dotta, G. (2023). "
    "TINITALY, a digital elevation model of Italy with a 10 m cell size "
    "(Version 1.1) [Data set]. Istituto Nazionale di Geofisica e Vulcanologia "
    "(INGV). https://doi.org/10.13127/tinitaly/1.1"
)
TINITALY_LICENCE = "CC BY 4.0"

# ── Analysis areas (PREREGISTRATION.md §3) ───────────────────────
# Bounds are in EPSG:32632 metres, aligned to the 10 m source grid.
# Derived once from the WGS84 boxes below and frozen here.

# Whole Calabrian toe. Deliberately larger than the isthmus so the model is
# free to place the cheapest cut anywhere, rather than having the region
# assumed. 15.55-17.25 E, 37.85-39.20 N.
AOI_REGIONAL = (1_060_000.0, 4_205_000.0, 1_232_000.0, 4_376_000.0)
AOI_REGIONAL_WGS84 = (15.55, 37.85, 17.25, 39.20)

# Catanzaro isthmus, for the fine-resolution pass.
# 16.05-16.85 E, 38.66-39.06 N.
AOI_ISTHMUS = (1_108_000.0, 4_300_000.0, 1_186_000.0, 4_355_000.0)
AOI_ISTHMUS_WGS84 = (16.05, 38.66, 16.85, 39.06)

RES_REGIONAL = 50.0   # m, aggregated from 10 m source
RES_FINE = 10.0       # m, native

# Chunk size for WCS retrieval, metres. Keeps single responses well under
# server limits: 20 km at 10 m is a 2000x2000 float32 tile (~16 MB).
WCS_CHUNK_M = 20_000
WCS_TIMEOUT_S = 300
WCS_RETRIES = 4

# ── Sea and coast definition ─────────────────────────────────────
# The dual path must terminate on both seas. Sea cells are defined by
# elevation, not by a coastline vector, so that paleo-shoreline scenarios can
# be expressed as a single changed threshold rather than a new dataset.

SEA_LEVEL_M = 0.0
# Cells at or below this are sea in the modern scenario. TINITALY encodes
# nodata as -9999; sea is generally at or slightly below 0.
COAST_ELEV_MODERN = 0.5

# The Tyrrhenian side is west, the Ionian side is east. A cut must reach both.
# These are directional labels, not fixed endpoints: the model chooses where
# the line meets each sea.
WEST_SEA = "tyrrhenian"
EAST_SEA = "ionian"

# ── Containment anchor (PREREGISTRATION.md §4.5) ─────────────────
# The sea wraps around the southern cape of Calabria as a single connected
# body, so a curve from "the west sea" to "the east sea" can be satisfied
# degenerately by severing the tip of the toe. That is a valid cut of the land
# but does not contain an army positioned north of it.
#
# The anchor is the premise of the problem, not a hold-out variable: Spartacus
# was confined in the far south of the peninsula. It is placed near Rhegium and
# used only for its northing, which bounds the eligible coastal terminals. It
# carries no information about where the barrier ran; any cut anywhere north of
# Rhegium remains admissible, including cuts deep in Aspromonte.
CONTAINMENT_ANCHOR = (1_083_292.0, 4_238_964.0)  # UTM 32N, Rhegium
CONTAINMENT_ANCHOR_WGS84 = (15.650, 38.110)

# ── Attacker traversal cost, surface A (PREREGISTRATION.md §4.3) ─
# Cost for a large encumbered mass army to cross a cell. Dimensionless,
# normalised so that easy open ground is ~1.0.

A_WEIGHTS = {
    "slope": 0.30,          # steepness, via a Tobler-like penalty
    "ruggedness": 0.15,     # local relief roughness (TRI)
    "incision": 0.25,       # depth below local surroundings: ravines, gorges
    "channel": 0.20,        # watercourse presence, scaled by modelled discharge
    "wetland": 0.10,        # floodplain / marsh, modelled or scenario-supplied
}

# Each component is normalised to [0, 1] and the weighted sum is scaled by
# A_SCALE and added to a baseline of 1.0, so easy open ground is A = 1 and a
# cell adverse in every respect is A = 1 + A_SCALE. The scale is set so that a
# deep incised gorge clears A_IMPASSABLE comfortably while a large river on a
# plain does not, which is the distinction the whole model turns on.
A_BASE = 1.0
A_SCALE = 10.0

# Normalisation references, in the units of each derivative.
RUGGEDNESS_FULL_M = 25.0   # terrain ruggedness index at which the term saturates

# Slope beyond which a mass army with baggage is effectively stopped.
SLOPE_IMPASSABLE_DEG = 35.0
# Slope below which slope contributes nothing.
SLOPE_FREE_DEG = 5.0

# Channel crossing resistance scales with modelled upstream contributing area.
# Cells above this many square kilometres of catchment count as a real
# watercourse rather than a rill.
CHANNEL_MIN_CATCHMENT_KM2 = 2.0
# Catchment at which channel resistance saturates.
CHANNEL_SAT_CATCHMENT_KM2 = 150.0

# Incision measured as depth below a smoothed surface, in metres.
INCISION_RADIUS_M = 300.0
INCISION_FULL_M = 40.0   # incision at which the channel counts as a gorge

# ── Attacker sufficiency thresholds ──────────────────────────────
# The coupling that makes this model different from a single-surface LCP:
# where the terrain already stops a mass army, the Romans build nothing.
#
# sufficiency = 0                      for A <= A_FREE
# sufficiency = smoothstep(A)          for A_FREE < A < A_IMPASSABLE
# sufficiency = 1                      for A >= A_IMPASSABLE
#
# A_IMPASSABLE is the single most consequential parameter in the study and is
# varied across the full sensitivity range below.

A_FREE = 1.5
A_IMPASSABLE = 6.0
A_IMPASSABLE_SENSITIVITY = (4.0, 5.0, 6.0, 8.0, 10.0)

# ── Defender cost, surface B (PREREGISTRATION.md §4.3) ───────────
# Cost for Rome to make a cell an effective part of the barrier.
# Units are notional labour-equivalents per metre of line.

# Baseline: ditch plus upcast rampart plus palisade on level, diggable ground.
B_BASE_LEVEL = 1.0

# Building on a slope costs more per metre of line: spoil moves downhill,
# the trench must be terraced, and the work platform is unstable.
B_SLOPE_PENALTY_PER_DEG = 0.04
B_SLOPE_MAX_MULT = 3.0

# Steep ground reduces required works even before full sufficiency: a short
# palisade on a scarp substitutes for a full ditch-and-rampart.
B_SCARP_RELIEF_SLOPE_DEG = 25.0
B_SCARP_FULL_SLOPE_DEG = 35.0    # slope at which the relief reaches its maximum
B_SCARP_MAX_RELIEF = 0.5         # at most half the works are saved by the scarp

# Garrison cost is paid on every metre of line regardless of natural strength:
# even a gorge needs eyes on it. Small relative to construction, but nonzero,
# which is what stops the optimiser from preferring an infinitely long free
# line that follows every meander.
B_GARRISON = 0.12

# Crossing a live watercourse imposes a construction cost of its own where the
# line must span it rather than follow it.
B_CHANNEL_CROSSING = 2.5

# ── Model 2: logistic terms ──────────────────────────────────────
# Added to B. Weight LOGISTIC_WEIGHT = 0 reduces Model 2 to Model 1 exactly,
# which is used as an implementation check.

LOGISTIC_WEIGHT = 1.0

L_WEIGHTS = {
    "water_north": 0.30,      # water available on the Roman side
    "lateral_mobility": 0.25,  # ability to move troops along behind the line
    "observation": 0.20,       # forward visibility from the line
    "reserve_ground": 0.15,    # ground behind the line able to hold reserves
    "supply_access": 0.10,     # reachability from the rear
}

# Distance to water within which the Roman side is considered supplied.
WATER_SUPPLY_RADIUS_M = 2000.0
# Depth of the band behind the line evaluated for mobility and reserves.
REAR_ZONE_M = 2500.0
# Radius for the viewshed proxy used for observation.
OBSERVATION_RADIUS_M = 3000.0

# Normalisation references for the logistic terms.
LATERAL_SLOPE_FULL_DEG = 20.0   # east-west gradient at which lateral movement
                                # behind the line is considered impractical
OBSERVATION_ADVANTAGE_M = 50.0  # height above the forward ground giving full
                                # observation; below -OBSERVATION_ADVANTAGE_M
                                # the position is overlooked
RESERVE_SLOPE_MAX_DEG = 10.0    # ground flatter than this can hold reserves

# ── Model 3: adversarial iteration ───────────────────────────────

ADVERSARIAL_N_ROUTES = 12       # attacker routes recomputed each iteration
ADVERSARIAL_MAX_ITER = 25
ADVERSARIAL_CONVERGENCE_M = 250.0  # line movement below this counts as converged
# Multiplier applied to segments carrying attacker traffic.
STRONGPOINT_MULT = 2.5
# Corridor width, in metres, within which an attacker route is said to load a
# barrier segment.
ROUTE_LOADING_RADIUS_M = 500.0

# ── Paleo-hydrology scenarios (PREREGISTRATION.md §8.1) ──────────
# Expressed as an effective shoreline elevation threshold plus a wetland
# elevation ceiling on the two coastal plains. Raising the threshold moves the
# shoreline inland and floods the low plain, which is the direction Holocene
# progradation implies.

PALEO_SCENARIOS = {
    "modern": {
        "coast_elev_m": COAST_ELEV_MODERN,
        "wetland_ceiling_m": 0.0,
        "note": "Modern shoreline and drained plains. Baseline, not a "
                "historical claim.",
    },
    "conservative": {
        "coast_elev_m": 2.0,
        "wetland_ceiling_m": 8.0,
        "note": "Modest regression of the shoreline; low plains treated as "
                "seasonally wet.",
    },
    "moderate": {
        "coast_elev_m": 5.0,
        "wetland_ceiling_m": 15.0,
        "note": "Shoreline inland of the modern one on both plains; "
                "Sant'Eufemia and Squillace plains largely marsh and lagoon.",
    },
    "maximal": {
        "coast_elev_m": 10.0,
        "wetland_ceiling_m": 25.0,
        "note": "Upper bound on progradation and wetland extent. Tests whether "
                "the line is stable when both plains are effectively barriers.",
    },
}
PALEO_DEFAULT = "moderate"

# Traversal cost assigned to modelled wetland. High, but finite: marsh is
# crossable by determined infantry in dry season, unlike open water.
WETLAND_TRAVERSAL_COST = 5.0

# ── Connectivity convention (PREREGISTRATION.md §4.2) ────────────

BARRIER_CONNECTIVITY = 8   # primary
ATTACKER_CONNECTIVITY = 4  # primary
BARRIER_CONNECTIVITY_STRICT = 4   # sensitivity variant
ATTACKER_CONNECTIVITY_STRICT = 8

# ── Null model (PREREGISTRATION.md §9) ───────────────────────────

NULL_N_DRAWS = 2000
NULL_SEED = 71  # fixed for reproducibility

# ── Season (phase 2) ─────────────────────────────────────────────
# Spartacus broke out in winter. Whatever else is uncertain, the line existed
# in winter, which is when Calabrian fiumare are at their most obstructive:
# torrential regime, dry beds in summer and impassable in flood. Discharge
# derived from contributing area alone is an annual-average quantity and
# understates winter for exactly the small steep catchments that dominate here.
#
# A season is expressed as a discharge multiplier and a lower threshold for
# what counts as a watercourse at all. It changes surface A, and therefore
# sufficiency, and therefore how much has to be built.

SEASON_PROFILES = {
    "annual": {
        "discharge_mult": 1.0,
        "channel_min_catchment_km2": CHANNEL_MIN_CATCHMENT_KM2,
        "note": "Contributing-area discharge as computed. The default.",
    },
    "winter": {
        "discharge_mult": 2.0,
        "channel_min_catchment_km2": 0.5,
        "note": "Fiumare in flood. Small catchments become real obstacles and "
                "large ones become severe. The season the line is known to "
                "have been standing in.",
    },
    "summer": {
        "discharge_mult": 0.35,
        "channel_min_catchment_km2": 8.0,
        "note": "Dry beds. Most channels stop being obstacles; a test of how "
                "much of the result rests on water at all.",
    },
}
SEASON_DEFAULT = "annual"

# ── Shaping (phase 2) ────────────────────────────────────────────
# A commander who believes his own force sufficient does not build for
# fallback; he builds to control the direction of a breach. If the line is
# broken, it should break where the consequence is least.
#
# Consequence is derived from terrain, not asserted: for every cell, compare
# the cost of moving from there to the north-western seaboard against the cost
# of moving to the north-eastern one. Where the western route is much the
# easier, a breach opens the corridor toward Campania and Rome and is
# expensive; where the eastern route is easier, a breach leads away.
#
# SHAPING_WEIGHT = 0 recovers the symmetric blocking model exactly.

SHAPING_WEIGHT = 1.0
SHAPING_SENSITIVITY = (0.0, 0.5, 1.0, 2.0)

# ── Weather states (phase 2) ─────────────────────────────────────
# Snow is not a one-sided variable and must not be modelled as one.
#
# For the defender it raises the cost of the ground and therefore lowers his
# estimate of the probability of an attempt there, which lowers the garrison he
# rationally posts. That effect is DERIVED, not asserted: surface A itself
# changes with the weather, sufficiency follows, and garrison follows from
# sufficiency. No second discount is applied, because the first one already
# encodes "difficult ground needs fewer men" and applying it twice would be
# calibrating to the answer.
#
# For the attacker the calculation is different in kind. He is not choosing a
# comfortable march; he is choosing where to get through somewhere they do not
# expect. His objective is
#
#     breakout value  =  P(gets through)  x  P(undetected)
#
# Snow lowers the first and raises the second, so the product peaks somewhere
# the traversal surface alone does not. That divergence is the test: not whether
# snow moves the ranking, but whether the passage whose relative rank improves
# most under snow is the one the model already identified.

SNOW_BASE_M = 200.0        # below this, lying snow is not expected
SNOW_FULL_M = 700.0        # above this, full winter conditions
SNOW_A_PENALTY = 0.6       # fractional rise in traversal cost at full snow
SNOW_VISIBILITY_LOSS = 0.7 # fractional loss of observation at full snow
NIGHT_VISIBILITY_LOSS = 0.6  # further loss for a night attempt

WEATHER_STATES = {
    "normal": {"snow": 0.0, "night": 0.0,
               "note": "Fair winter day. The conditions a garrison is posted "
                       "for."},
    "snow_night": {"snow": 1.0, "night": 1.0,
                   "note": "The conditions the breakout is recorded under."},
}

# Reference width for the throughput model. Not a threshold: throughput is
# continuous, because a bridgehead does not need the whole army at once.
BREAKOUT_REF_WIDTH_M = 200.0

# ── Sector for the fine pass (phase 2) ───────────────────────────
# The span of the intermediate line, generously bounded, not the predicted
# breach point. The search must be able to kill that point, not confirm it.
SECTOR_WGS84 = (16.18, 38.70, 16.62, 38.88)
SECTOR_UTM = (1_123_000.0, 4_308_000.0, 1_163_100.0, 4_331_200.0)

# ── Effort model (reporting only) ────────────────────────────────
# Added in phase 2, after the phase-1 model set was frozen. These constants
# convert a modelled construction length into labour and calendar time for the
# comparison table. They enter no cost surface and no objective function, and
# changing them cannot move a line.
#
# The ditch section is a generic Roman field work, deliberately NOT the section
# Plutarch states, which is in the hold-out register. Anyone reading the table
# should treat these three numbers as dials.

DITCH_SECTION_M2 = 3.0            # spoil cross-section, m2 per metre of ditch
EXCAVATION_M3_PER_MAN_DAY = 2.0   # soft ground, military pace, includes upcast
ILLUSTRATIVE_WORKFORCE = 20_000   # men actually digging at one time

# ── Man-day cost model (phase 2) ─────────────────────────────────
# The phase-1 surface used notional units with garrison fixed at 0.12 against a
# construction baseline of 1.0, which silently asserted that holding a metre of
# line costs an eighth of digging it. That is only true for a line held for
# about a fortnight.
#
# The barrier was not built for starvation alone. It was a fixing operation:
# hold the enemy in place until Rome could bring overwhelming force. Duration is
# therefore months, not weeks and not years, and over months the garrison term
# dominates construction by roughly an order of magnitude.
#
# This model expresses both terms in man-days per metre of line, which is
# physically interpretable and removes the arbitrary ratio:
#
#   build    = spoil per metre / excavation rate, scaled by how much is needed
#   garrison = men per metre * days held, thinner where the terrain does the work
#
# COST_MODEL = "notional" reproduces phase 1 exactly.

COST_MODEL = "notional"          # "notional" | "mandays"

HOLD_DAYS = 90                   # ~3 months, the central estimate
HOLD_DAYS_SENSITIVITY = (30, 60, 90, 150)

# Sentry density. Open ground has to be watched continuously; a gorge needs
# eyes on it, not a line of men.
GARRISON_MEN_PER_M_OPEN = 0.10       # a man every 10 m
GARRISON_MEN_PER_M_NATURAL = 0.02    # a man every 50 m

# ── Corridor capacity (phase 2) ──────────────────────────────────
# A route is not usable merely because a man can walk it. A force of tens of
# thousands with baggage needs width, and the narrowest point on a route sets
# what it can carry. This is what separates the roads Crassus had to hold in
# strength from the tracks he could watch.
#
# Crassus is assumed to have reasoned in this direction rather than in ours:
# not "where is a barrier cheapest" but "which ways out exist, and what does
# each cost me to close".

MASS_ARMY_MAX_A = 5.0            # ground above this is not a route for a mass
                                 # army, whatever a single man could manage
CORRIDOR_MIN_WIDTH_M = 150.0     # narrower than this carries nothing in bulk
CORRIDOR_MAJOR_WIDTH_M = 1000.0  # a bottleneck this wide is a highway, and a
                                 # commander fortifies it as one
CORRIDOR_N_ROUTES = 12

# ── Fallback analysis ────────────────────────────────────────────
# A second cut is solved with a corridor around the first one forbidden. Its
# cost, relative to the first, measures whether the position has depth: a line
# with no affordable fallback is one defeat away from open country.

FALLBACK_BUFFER_M = 3000.0

# ── Sensitivity grid ─────────────────────────────────────────────

SENSITIVITY_AXES = {
    "paleo_scenario": list(PALEO_SCENARIOS.keys()),
    "a_impassable": list(A_IMPASSABLE_SENSITIVITY),
    "logistic_weight": [0.0, 0.5, 1.0, 2.0],
    "connectivity": ["primary", "strict"],
    "resolution_m": [RES_REGIONAL, RES_FINE],
    "incision_full_m": [20.0, 40.0, 60.0],
}
