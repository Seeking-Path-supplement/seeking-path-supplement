# Phase 2 freeze — stated before the 10 m pass

Frozen 12 August 2026, before any fine-resolution analysis of the sector south
of Girifalco. The machine-readable snapshot of every candidate and every axis is
`results/freeze_phase2.json`, generated at the same commit.

The point of this document is the last section. A freeze that records only what
we currently believe is a timestamp. A freeze that records what would destroy
the belief is a test.

---

## 1. The candidate set

Four lines, all solved on the 50 m regional grid, TINITALY/1.1 aggregated.

| tag | route | L1 | works |
|---|---|---|---|
| `md90_isthmus_true` | Lamezia airport coast → Simeri Mare | 40.6 km | 10.1 km |
| `md90_catanzaro` | Curinga → Squillace | 34.0 km | 10.1 km |
| `md90_unconstrained` | Angitola mouth → Montepaone Lido | 30.7 km | 7.1 km |
| `m1_unconstrained` | Bagnara Calabra → Bovalino Marina | 42.6 km | 3.3 km |

Solved under: paleo scenario `moderate`, season `winter`, cost model `mandays`
at 90 days, logistic weight 1.0, shaping 0, 8-connected barrier against a
4-connected attacker. (`m1_unconstrained` is a phase-1 line, `notional` cost
model, season `annual`, logistic 0 — retained because it is the terrain-only
optimum and eliminating it is one of the things under test.)

## 2. The ranking as it stands

`md90_catanzaro`, the intermediate line, leads. Not by winning any single axis
outright except observation, but by never being worse than second on the axes
that matter:

- within 6% of the cheapest to build and hold
- best observation of the four, 0.41 against the isthmus's 0.80
- second on water, lateral mobility and reserve ground, behind only the isthmus
- +10.2 km of fallback depth behind the line, where the isthmus has −13.7 km,
  meaning the isthmus's fallback lies toward the enemy
- retains 90% of the isthmus's feedable containment area
- the satisficing choice for a commander arriving from the north
- the only candidate with a crossing satisfying all four breakout conditions

## 3. The breakout criterion, with its weak point named

A crossing qualifies if it is inside the central window of the line, on a
corridor that can carry a column, weakly held, through a section that had works,
and opening on a northward bearing.

**The window is the weak part of this and is not a threshold.** It was set at
0.40–0.60 from a reading of Crassus's recorded reaction. Aspromonte has zero
crossings inside it — but two inside 0.35–0.65. Five percentage points either
side and its elimination disappears. The 10 m pass will treat the window as a
sensitivity axis and report the result at 0.40–0.60, 0.35–0.65 and 0.30–0.70.

## 4. The prediction

In the Serre roughly six kilometres south of Girifalco, in the upland around
Palermiti, Centrache and Olivadi, there is a stretch of watershed about four
kilometres long between 570 and 785 m where several northbound passages cross
the intermediate line. Around the central one, near 710 m:

- the terrain does most of the defensive work, but not all, so artificial works
  exist there and were light
- garrison is rationally in the lowest third of the line
- beyond the crossing the ground opens into a long corridor running due north,
  toward Girifalco and the Corace

## 5. What would kill it

Stated now, before the measurement.

**The passages evaporate.** If the 100–140 m corridors measured at 50 m turn out
at 10 m to be artefacts of a smoothed DEM — scarps and ravines that the coarse
grid bridged over — then there is no way through the sector at all, and the
breakout result is gone. This is the most likely way for it to die and it is a
clean falsification.

**The line moves.** At 10 m, incision and slope sharpen, A rises locally, and
sufficiency changes. If re-solving the line inside the sector moves it more than
about two kilometres, the conditional test was measured against the wrong line
and the crossing coordinates are void.

**The sector turns out comfortable.** If the passages are broad valleys of
several hundred metres rather than defiles, then the model has underestimated
both the garrison and the works required there, the crossing is no longer weakly
held for any rational commander, and the explanation of why it was thin
collapses.

**Snow makes no difference.** If the relative ranking of passages is unchanged
between the normal and the snow/night state, then the weather in the narrative
is colour rather than mechanism, and the account of *why this point* loses its
force.

**Something better appears elsewhere in the sector.** The search is not aimed at
the 710 m crossing. If 10 m finds a materially better breakout candidate
somewhere else in the sector, the specific prediction in §4 is wrong even though
the line survives.

## 6. What must not be claimed afterwards

**Observation is not out-of-sample.** `L_WEIGHTS["observation"] = 0.20` was in
the Model 2 objective that generated these lines. The intermediate line's
observation advantage is larger than that weight alone explains, and that is all
that may be said.

**The reported length is parked**, pending a source-critical reading of the
Greek. No candidate reaches 53.3–57.7 km; the runs that do are phase-1
terrain-only lines whose length comes from being allowed to meander for free.

**No parameter may be changed after the 10 m result is read** without saying so
explicitly and re-running everything downstream of it.
