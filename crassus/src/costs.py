"""
The two cost surfaces and the coupling between them.
====================================================

Surface A — what it costs Spartacus to cross a cell.
Surface B — what it costs Rome to make that cell an effective barrier.

The coupling is the whole point of the model:

    B = C_build · (1 − sufficiency(A)) + C_garrison + C_channel_crossing

Sufficiency rises from 0 to 1 as A rises from ``A_FREE`` to ``A_IMPASSABLE``.
Where the terrain already stops a mass army, Rome builds nothing and pays only
for watching the ground. This inverts the usual relationship in a least-cost
study, where difficult terrain is expensive for everyone, and it is what allows
the solution to be a *system* — natural barriers joined by short artificial
segments — rather than a continuous ditch.

Nothing in this module may consult the hold-out register.
"""

import os
import sys

import numpy as np
from scipy import ndimage

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import config as cfg
from guard import assert_sealed


# ── Helpers ──────────────────────────────────────────────────────

def _ramp(x, lo, hi):
    """Linear ramp from 0 at ``lo`` to 1 at ``hi``, clipped."""
    if hi <= lo:
        return np.zeros_like(x, dtype=np.float32)
    return np.clip((x - lo) / (hi - lo), 0.0, 1.0).astype(np.float32)


def _smoothstep(x, lo, hi):
    """Smooth 0-to-1 transition. Used where a hard threshold would make the
    result hostage to a single declared number."""
    t = _ramp(x, lo, hi)
    return (t * t * (3.0 - 2.0 * t)).astype(np.float32)


def _shift_north(field, offset_cells):
    """Return a field in which each cell reads the value ``offset_cells`` to its
    north. Used to evaluate conditions behind the line rather than on it."""
    if offset_cells <= 0:
        return field
    out = np.empty_like(field)
    out[offset_cells:, :] = field[:-offset_cells, :]
    out[:offset_cells, :] = field[0, :]
    return out


def _shift_south(field, offset_cells):
    """Each cell reads the value ``offset_cells`` to its south: the ground the
    line faces."""
    if offset_cells <= 0:
        return field
    out = np.empty_like(field)
    out[:-offset_cells, :] = field[offset_cells:, :]
    out[-offset_cells:, :] = field[-1, :]
    return out


# ── Paleo-hydrology scenario ─────────────────────────────────────

def apply_scenario(elev, sea, land, scenario):
    """Return (sea, land, wetland) under a paleo-shoreline scenario.

    The scenario is expressed as two elevation thresholds rather than as a new
    dataset, so that changing it is a one-line change and the sensitivity
    analysis is honest about what varies.
    """
    spec = cfg.PALEO_SCENARIOS[scenario]
    coast_z = float(spec["coast_elev_m"])
    wet_z = float(spec["wetland_ceiling_m"])

    z = np.where(land, np.nan_to_num(elev, nan=0.0), -1.0)

    # Land below the scenario shoreline becomes sea, but only where it is
    # connected to the existing sea: an inland basin below 5 m is not flooded
    # by a marine transgression it has no connection to.
    candidate = land & (z <= coast_z)
    flooded = _connected_to(candidate | sea, sea)
    new_sea = sea | (candidate & flooded)
    new_land = land & ~new_sea

    wetland = np.zeros_like(new_land)
    if wet_z > 0:
        wet_candidate = new_land & (z <= wet_z)
        # Wetland likewise has to connect to the coast or to a watercourse; a
        # low upland plateau is not marsh.
        wetland = wet_candidate & _connected_to(wet_candidate | new_sea, new_sea)

    return new_sea, new_land, wetland


def _connected_to(region, seed):
    """Components of ``region`` that touch ``seed``."""
    lab, n = ndimage.label(region, structure=np.ones((3, 3), bool))
    if n == 0:
        return np.zeros_like(region)
    keep = np.unique(lab[seed & (lab > 0)])
    keep = keep[keep > 0]
    if keep.size == 0:
        return np.zeros_like(region)
    return np.isin(lab, keep)


# ── Surface A: attacker traversal cost ───────────────────────────

def attacker_cost(slope, ruggedness, incision, discharge, wetland, land):
    """Cost for a large encumbered mass army to cross each cell.

    Returns a float32 array. Open, flat, dry ground is 1.0. Sea is +inf.
    """
    w = cfg.A_WEIGHTS

    f_slope = _ramp(slope, cfg.SLOPE_FREE_DEG, cfg.SLOPE_IMPASSABLE_DEG)
    f_rugged = _ramp(ruggedness, 0.0, cfg.RUGGEDNESS_FULL_M)
    f_incision = _ramp(incision, 0.0, cfg.INCISION_FULL_M)
    f_channel = np.asarray(discharge, dtype=np.float32)
    f_wet = wetland.astype(np.float32)

    weighted = (w["slope"] * f_slope
                + w["ruggedness"] * f_rugged
                + w["incision"] * f_incision
                + w["channel"] * f_channel
                + w["wetland"] * f_wet)

    a = (cfg.A_BASE + cfg.A_SCALE * weighted).astype(np.float32)

    # Marsh is a floor, not a weighted contribution. A wide reed marsh stops a
    # baggage train regardless of how gentle its slope is, and the weighted
    # form cannot express that because every other term is near zero there.
    a = np.maximum(a, np.where(wetland, cfg.WETLAND_TRAVERSAL_COST, 0.0))

    a[~land] = np.inf
    return a


def sufficiency(a):
    """How much of the barrier the terrain already provides, in [0, 1]."""
    finite = np.where(np.isfinite(a), a, cfg.A_IMPASSABLE)
    s = _smoothstep(finite, cfg.A_FREE, cfg.A_IMPASSABLE)
    return s.astype(np.float32)


# ── Surface B: defender construction and garrison cost ───────────

def defender_cost(a, slope, discharge, channel, land, suff=None):
    """Cost per metre of line for Rome to hold each cell.

    Sea is +inf: a rampart cannot be built in water. This is what forces the
    dual path to stay on land and makes the coastal termini outputs of the
    model rather than inputs to it.
    """
    if suff is None:
        suff = sufficiency(a)

    # Building on a slope: spoil runs downhill, the trench must be terraced,
    # and the working platform is unstable.
    slope_mult = np.minimum(1.0 + cfg.B_SLOPE_PENALTY_PER_DEG * slope,
                            cfg.B_SLOPE_MAX_MULT)

    # A scarp does part of the work even when it is not a complete barrier: a
    # palisade along the crest substitutes for a full ditch and rampart.
    scarp = _ramp(slope, cfg.B_SCARP_RELIEF_SLOPE_DEG, cfg.B_SCARP_FULL_SLOPE_DEG)
    scarp_relief = 1.0 - cfg.B_SCARP_MAX_RELIEF * scarp

    c_build = cfg.B_BASE_LEVEL * slope_mult * scarp_relief

    # Works carried across a live watercourse are washed out and need a
    # different, more expensive solution. This applies only where the channel
    # is not already doing the work, so it does not double-count the coupling.
    c_cross = np.where(channel & (suff < 1.0),
                       cfg.B_CHANNEL_CROSSING * discharge * (1.0 - suff),
                       0.0)

    b = c_build * (1.0 - suff) + cfg.B_GARRISON + c_cross
    b = b.astype(np.float32)
    b[~land] = np.inf
    return b


def defender_cost_mandays(a, slope, discharge, channel, land, suff=None,
                          hold_days=None):
    """Defender cost per metre of line, in man-days.

    Same structure as ``defender_cost`` but in physical units, so the ratio
    between digging and watching is a consequence of how long the line is held
    rather than an asserted constant.

    Digging is a one-off. Watching is men times days, and over a campaign of
    months it dominates. That is why a line chosen to minimise earthwork is not
    the line a commander holding ground for a season would choose.
    """
    if suff is None:
        suff = sufficiency(a)
    hold_days = cfg.HOLD_DAYS if hold_days is None else hold_days

    slope_mult = np.minimum(1.0 + cfg.B_SLOPE_PENALTY_PER_DEG * slope,
                            cfg.B_SLOPE_MAX_MULT)
    scarp = _ramp(slope, cfg.B_SCARP_RELIEF_SLOPE_DEG, cfg.B_SCARP_FULL_SLOPE_DEG)
    scarp_relief = 1.0 - cfg.B_SCARP_MAX_RELIEF * scarp

    # Excavation: spoil per metre divided by the rate one man moves in a day.
    dig_per_m = cfg.DITCH_SECTION_M2 / cfg.EXCAVATION_M3_PER_MAN_DAY
    build = dig_per_m * slope_mult * scarp_relief * (1.0 - suff)

    # Works carried across a live watercourse need rebuilding, so their cost
    # recurs rather than being paid once.
    rebuilds = np.where(channel & (suff < 1.0),
                        cfg.B_CHANNEL_CROSSING * discharge * (1.0 - suff), 0.0)
    build = build * (1.0 + rebuilds)

    # Sentry density falls where the ground itself is the obstacle.
    men_per_m = (cfg.GARRISON_MEN_PER_M_NATURAL
                 + (cfg.GARRISON_MEN_PER_M_OPEN - cfg.GARRISON_MEN_PER_M_NATURAL)
                 * (1.0 - suff))
    garrison = men_per_m * hold_days

    b = (build + garrison).astype(np.float32)
    b[~land] = np.inf
    return b


# ── Model 2: logistic terms ──────────────────────────────────────

def logistic_penalty(elev, slope, channel, land, res, access_cost=None):
    """Penalty in [0, 1] per cell for holding the line there, weighted by
    ``cfg.L_WEIGHTS``. Added to B, scaled by ``cfg.LOGISTIC_WEIGHT``.

    Conditions are evaluated behind the line — to the north — because that is
    where a Roman garrison camps, draws water and moves reserves. Direction is
    handled by reading the field at an offset rather than by any assumption
    about where the line runs.
    """
    rear = max(1, int(round(cfg.REAR_ZONE_M / res)))
    band = 2 * rear + 1

    # Water on the Roman side.
    dist_water = ndimage.distance_transform_edt(~channel, sampling=res)
    water_north = _shift_north(dist_water.astype(np.float32), rear)
    p_water = _ramp(water_north, 0.0, cfg.WATER_SUPPLY_RADIUS_M)

    # Lateral mobility behind the line. Movement along the line is east-west,
    # so it is the east-west gradient that matters, not total slope.
    dz_dx = np.abs(np.gradient(np.nan_to_num(elev, nan=0.0), res, axis=1))
    lateral_deg = np.degrees(np.arctan(dz_dx)).astype(np.float32)
    lateral_rear = _shift_north(
        ndimage.uniform_filter(lateral_deg, size=band, mode="nearest"), rear)
    p_lateral = _ramp(lateral_rear, 0.0, cfg.LATERAL_SLOPE_FULL_DEG)

    # Observation over the ground the line faces.
    obs = max(1, int(round(cfg.OBSERVATION_RADIUS_M / res)))
    fore_mean = _shift_south(
        ndimage.uniform_filter(np.nan_to_num(elev, nan=0.0),
                               size=2 * obs + 1, mode="nearest"), obs)
    advantage = np.nan_to_num(elev, nan=0.0) - fore_mean
    p_observation = 1.0 - _ramp(advantage, -cfg.OBSERVATION_ADVANTAGE_M,
                                cfg.OBSERVATION_ADVANTAGE_M)

    # Ground behind the line able to hold reserves.
    gentle = (slope <= cfg.RESERVE_SLOPE_MAX_DEG) & land
    frac_gentle = ndimage.uniform_filter(gentle.astype(np.float32),
                                         size=band, mode="nearest")
    p_reserve = 1.0 - _shift_north(frac_gentle, rear)

    # Reachability from the rear. Supplied by the caller as an accumulated
    # movement cost from the northern edge; if absent the term is dropped
    # rather than guessed.
    if access_cost is None:
        p_supply = np.zeros_like(p_water)
    else:
        finite = access_cost[np.isfinite(access_cost)]
        ref = np.percentile(finite, 90) if finite.size else 1.0
        p_supply = _ramp(np.nan_to_num(access_cost, nan=ref, posinf=ref),
                         0.0, max(ref, 1e-6))

    w = cfg.L_WEIGHTS
    penalty = (w["water_north"] * p_water
               + w["lateral_mobility"] * p_lateral
               + w["observation"] * p_observation
               + w["reserve_ground"] * p_reserve
               + w["supply_access"] * p_supply)

    return np.clip(penalty, 0.0, 1.0).astype(np.float32), {
        "water": p_water, "lateral": p_lateral, "observation": p_observation,
        "reserve": p_reserve, "supply": p_supply,
    }


# ── Assembly ─────────────────────────────────────────────────────

def seasonal_discharge(catchment, land, season):
    """Recompute channel presence and strength for a season.

    Contributing area is fixed by the landscape; what changes with the season is
    how much of it is running. Winter is applied as an effective multiplier on
    contributing area together with a lower threshold for what counts as a
    watercourse, which is how a torrential regime actually behaves: beds that
    are nothing in August are uncrossable in January.
    """
    spec = cfg.SEASON_PROFILES[season]
    mult = float(spec["discharge_mult"])
    min_c = float(spec["channel_min_catchment_km2"])

    effective = np.asarray(catchment, dtype=np.float32) * mult
    channel = land & (effective >= min_c)

    lo = np.log10(min_c)
    hi = np.log10(cfg.CHANNEL_SAT_CATCHMENT_KM2)
    with np.errstate(divide="ignore", invalid="ignore"):
        logc = np.log10(np.maximum(effective, 1e-6))
    discharge = np.clip((logc - lo) / max(hi - lo, 1e-6), 0.0, 1.0)
    discharge = discharge.astype(np.float32)
    discharge[~channel] = 0.0
    return channel, discharge


def build_surfaces(terrain, hydro, scenario=None, logistic_weight=None,
                   a_impassable=None, season=None, shaping_weight=0.0,
                   cost_model=None, hold_days=None):
    """Assemble A, B and sufficiency for one parameter combination.

    ``terrain`` and ``hydro`` are the cached npz mappings. Overrides for the
    sensitivity analysis are passed explicitly rather than mutated into the
    config, so that a sweep cannot leave global state behind.
    """
    assert_sealed("cost surface assembly")

    scenario = cfg.PALEO_DEFAULT if scenario is None else scenario
    season = cfg.SEASON_DEFAULT if season is None else season
    logistic_weight = (cfg.LOGISTIC_WEIGHT if logistic_weight is None
                       else logistic_weight)

    elev = terrain["elev"]
    slope = terrain["slope"]
    rugged = terrain["ruggedness"]
    incis = terrain["incision"]
    res = float(terrain["res"])

    sea, land, wetland = apply_scenario(elev, terrain["sea"], terrain["land"],
                                        scenario)

    if season == cfg.SEASON_DEFAULT:
        discharge = hydro["discharge"]
        channel = hydro["channel"] & land
    else:
        channel, discharge = seasonal_discharge(hydro["catchment"], land,
                                                season)

    a = attacker_cost(slope, rugged, incis, discharge, wetland, land)

    if a_impassable is None:
        suff = sufficiency(a)
    else:
        finite = np.where(np.isfinite(a), a, a_impassable)
        suff = _smoothstep(finite, cfg.A_FREE, a_impassable)

    cost_model = cfg.COST_MODEL if cost_model is None else cost_model
    hold_days = cfg.HOLD_DAYS if hold_days is None else hold_days
    if cost_model == "mandays":
        b = defender_cost_mandays(a, slope, discharge, channel, land,
                                  suff=suff, hold_days=hold_days)
        # The logistic penalty is dimensionless; in the man-day model it is
        # scaled to the garrison it modifies, since poor water and poor lateral
        # movement cost men, not spoil.
        logistic_scale = cfg.GARRISON_MEN_PER_M_OPEN * hold_days
    else:
        b = defender_cost(a, slope, discharge, channel, land, suff=suff)
        logistic_scale = 1.0

    parts = None
    if logistic_weight > 0:
        penalty, parts = logistic_penalty(elev, slope, channel, land, res)
        b = b + (logistic_weight * logistic_scale * penalty).astype(np.float32)
        b[~land] = np.inf

    # Shaping is applied last, on the assembled defender surface, so that
    # weight 0 reproduces the symmetric model bit for bit.
    consequence = None
    if shaping_weight:
        import shaping as shp
        consequence = shp.consequence_field(a, sea, land, res)
        b = shp.apply_shaping(b, consequence, land, weight=shaping_weight)

    return {
        "A": a, "B": b, "sufficiency": suff, "land": land, "sea": sea,
        "wetland": wetland, "channel": channel, "res": res,
        "logistic_parts": parts, "scenario": scenario,
        "logistic_weight": logistic_weight, "season": season,
        "shaping_weight": shaping_weight, "consequence": consequence,
        "cost_model": cost_model, "hold_days": hold_days,
    }
