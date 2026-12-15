# Withdrawn results

Recorded in the working notes on 1 November 2026, when the analysis was reset.
This is the basis for article §§3 and 5.1.

## What was withdrawn

Everything built on the per-cell minimum-cut estimator and on directionless
incision:

- the results of the first model generation (11–12 August 2026), among them the
  model runs (`results/m1_*` to `results/md90_*`), the comparison matrix
  (`results/comparison.*`), the breakout analysis (`results/breach_test.json`)
  and the 10 m sector work (`results/sector_*`);
- the absolute numbers of `src/minimal_model.py`;
- the commander ensemble as evidence. It is retained as a generator of
  plausible alignments (article §5.3).

The files remain in `results/` so that the withdrawal can be inspected.

## Why

Two faults, both found by inspecting the output against satellite imagery
rather than by computation:

1. **Incision was measured without regard to direction.** A valley running
   east–west, which an army moving north must descend and climb, could not be
   told from one running north–south, which serves it as a road. Forty-one per
   cent of one line was credited with terrain that obstructs nobody. The
   calculation was correctly implemented; its representation of military
   obstruction was invalid.
2. **The estimator minimised a cost integral cell by cell** and so had no
   notion of following anything. It produced lines that ran across farmland and
   along ridge roads through villages.

The commander model (`src/seeking_path.py`) avoids the second fault by
construction, since it never compares unrelated cells. At 50 m with
kilometre-scale legs, however, it cannot resolve a ravine one or two cells wide.
It generates plausible alignments, not precise ones.

## What was retained

- the data pipeline and the terrain derivatives;
- the handling of coastline and former shorelines;
- the directional obstruction measure (`barrier_chain.directional_obstruction`
  in `src/barrier_chain.py`), described in article §5.1;
- the displacement control: a line scored against copies of itself shifted 1
  and 2 km to either side (article §5.4).

## Which code belongs to which analysis

**First generation only** (`src/`): `mincut.py`, `run_model.py`, `shaping.py`,
`adversarial.py`, `compare_candidates.py`, `breach_test.py`, `corridors.py`,
`sector10m.py`, `sector_corridors.py` and `minimal_model.py`.

**Shared.** `costs.py` holds both. The functions that use the directionless
incision measure (`attacker_cost`, `sufficiency`, the defender-cost functions and
`build_surfaces`) are called only by first-generation scripts. The retained
scripts take two things from it: the former shoreline (`apply_scenario`) and the
seasonal river flow (`seasonal_discharge`). From `mass_corridors.py` they take
limits for altitude, slope and distance to water; its August movement cost is
used only as a comparison in `movement_profile.py`.

**Retained.** The scripts listed in the repository README under "Where the
Crassus results come from", except the row for the withdrawn incision measure.
None of them calls a function that uses the incision measure.
