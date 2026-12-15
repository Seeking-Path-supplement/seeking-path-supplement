# Preregistration

**Study.** Least-cost reconstruction of the barrier Crassus is reported to have
built across southern Calabria to contain Spartacus, 71 BC.

**Status.** This document is frozen at commit time. It is written *before* any
cost surface is computed and *before* any candidate line is generated. All
subsequent commits that alter analysis parameters must state, in the commit
message, that they postdate this file and why the change was made.

---

## 1. What this study is and is not

This is not an attempt to prove where the barrier was. It is an attempt to
answer a narrower and testable question:

> Given terrain, hydrology and the logistics of a Roman field army, what is
> the cheapest sea-to-sea barrier system that blocks all realistic
> south-to-north routes for a large mass army across the Calabrian toe?

The answer is a model output. Whether it corresponds to anything Crassus built
is a separate question, addressed only in §7 by comparison against variables
withheld from the model.

The methodological target is a paper on **Bayesian/causal hypothesis
prospecting**: showing that a long chain of individually moderate constraints
can converge on a concrete, cheap, discriminating field test. A negative result
is as informative as a positive one, because the model is specified in advance.

---

## 2. Regional prior (stated, not claimed as a finding)

The Catanzaro isthmus is the narrowest land connection between the Tyrrhenian
and Ionian seas in Calabria, and is the obvious regional candidate. This is not
original to this study and is not treated as a result.

To avoid encoding it as an assumption, the **analysis area is the entire
Calabrian toe** (§3), from north of the isthmus to Capo Spartivento. The model
is free to place the cheapest cut anywhere in that area. If it independently
selects the isthmus, that is a weak internal consistency check, not a finding.
The open question this study addresses is the **precise line through the
isthmus**, conditional on the isthmus being the region.

---

## 3. Analysis area and reference frames

| | |
|---|---|
| Regional AOI | 15.55–17.25 °E, 37.85–39.20 °N |
| Regional AOI, UTM 32N | E 1 060 000–1 232 000, N 4 205 000–4 376 000 (172 × 171 km) |
| Fine AOI (isthmus) | 16.05–16.85 °E, 38.66–39.06 °N |
| Fine AOI, UTM 32N | E 1 108 000–1 186 000, N 4 300 000–4 355 000 (78 × 55 km) |
| Native CRS | EPSG:32632 (UTM 32N) — TINITALY delivery CRS; retained to avoid a resampling step |
| Regional grid | 50 m, aggregated from 10 m source |
| Fine grid | 10 m, native |

Elevation source: **TINITALY/1.1** (INGV), 10 m, CC BY 4.0,
DOI [10.13127/tinitaly/1.1](https://doi.org/10.13127/tinitaly/1.1), retrieved
via the OGC WCS 2.0.1 endpoint. No other elevation product is used in the
primary analysis.

---

## 4. Estimator

### 4.1 The barrier is a cut, not a path between two points

A barrier that stops all south-to-north movement is a *cut* of the land
surface, not a route between two chosen endpoints. Modelled naively this is a
minimum s-t cut on a grid graph with ~10^7–10^8 nodes.

We use the planar duality instead. In a planar graph the minimum s-t cut equals
the shortest path in the dual graph. Concretely: with a super-source
representing all southern territory and a super-sink representing all northern
territory, the minimum cut corresponds to a connected curve running from the
Tyrrhenian coast to the Ionian coast, and its cost is the sum of per-cell
defender costs along that curve.

**Therefore the minimum cut is computed as a least-cost path from the west sea
to the east sea on the defender cost surface B.** This is exact, not an
approximation, and it reduces the problem to a Dijkstra run.

This is the reason the study does not use least-cost path between two assumed
coastal endpoints: the endpoints are *outputs*, being wherever the dual path
meets the two coastlines, not inputs.

### 4.2 Connectivity convention

- Attacker movement: **4-connected**.
- Barrier curve: **8-connected**, diagonal steps weighted √2 × cell size.

Rationale: an 8-connected barrier blocks 4-connected movement, and a physical
rampart is a geometric curve whose length must be measured with correct
diagonal weighting. The strict topological dual (4-connected barrier vs
8-connected attacker) is more conservative and is run as a sensitivity variant,
not as the primary specification.

### 4.3 Two cost surfaces

**A — attacker traversal cost.** Cost for a large, encumbered, non-professional
mass army to cross a cell. Inputs: slope, terrain ruggedness, incision /
ravine depth, channel presence and modelled discharge, floodplain and wetland
extent, valley confinement.

**B — defender construction and maintenance cost.** Cost for the Roman army to
make a cell an effective part of the barrier. Inputs: earthwork volume implied
by the local terrain, slope-corrected excavation effort, accessibility, and
the coupling below.

**The coupling is the core of the model:**

```
B(cell) = C_build(cell) · (1 − sufficiency(A(cell))) + C_garrison(cell)
```

where `sufficiency` rises from 0 to 1 as attacker traversal cost A rises from
`A_free` to `A_impassable`. A gorge that a mass army cannot cross costs the
Romans nothing to fortify. High attacker cost therefore *reduces* defender
cost, which is the opposite of a conventional single-surface least-cost model
and is the reason a river line can be cheap despite being topographically
severe.

Threshold values `A_free` and `A_impassable` are declared in `src/config.py`
before any run and are varied in the sensitivity analysis (§8).

### 4.4 Three models

**Model 1 — terrain only.** Inputs: DEM, slope, ruggedness, DEM-derived
hydrology, incision, paleo-hydrology scenario. Nothing else. Produces the
minimum-cost cut.

**Model 2 — military/logistic.** Adds to B: water supply on the Roman (north)
side, internal lateral mobility behind the line, observation and intervisibility,
positions for reserves and command, and a penalty for lines that are cheap to
build but expensive to hold. Objective becomes cheapest to *man and hold*, not
merely cheapest to build.

**Model 3 — adversarial.** Iterative. (i) Compute the attacker's *n* cheapest
south→north routes on surface A given the current barrier. (ii) Identify which
barrier segments those routes actually load. (iii) Reinforce loaded segments
and relax unloaded ones. (iv) Recompute. Iterate to convergence. Output is a
barrier with *differentiated* segment strength: strongpoints where mass-army
routes concentrate, minimal or no works where they do not. This is expected to
be the most realistic model.

### 4.5 Containment anchor

*Added after the initial freeze. Reason: §4.1 was underspecified, not
reweighted. This constrains the estimator; it changes no cost, weight or
threshold, and it was written before any cut was solved.*

The sea wraps around the southern cape of Calabria as one connected body.
"A curve from the west sea to the east sea" is therefore satisfied degenerately
by a short cut severing the tip of the toe — a valid cut of the land surface
that contains nobody positioned north of it.

The cut is therefore required to **separate a containment anchor near Rhegium
from the northern edge of the AOI**. Implementation: eligible coastal terminals
are restricted to those north of the anchor, and the separation is verified by
flood fill after solving.

The anchor is the premise of the problem — Spartacus was confined in the far
south of the peninsula — not a hold-out variable. It carries no information
about where the barrier ran: every cut north of Rhegium remains admissible,
including cuts deep in Aspromonte, and only its northing is used.

Because the sea is one body, the west and east coastlines cannot be separated
by labelling water. They are separated geometrically instead: per grid row, the
westernmost coastal land cell belongs to the Tyrrhenian branch and the
easternmost to the Ionian branch.

---

## 5. Length measures — to be reported separately and never conflated

| | Definition |
|---|---|
| **L0** | Hand-drawn human reconstruction, made before modelling. ≈42 km. Preregistered as a human prior; **not an input to any model**. |
| **L1** | Geometric length of the model-generated functional defence line, coast to coast, measured on the smoothed centreline. |
| **L2** | Estimated length of **artificial construction only** — the subset of L1 where `sufficiency < 1`, i.e. where terrain does not already provide the barrier. |
| **L3** | Length of the continuous operational barrier including natural segments. Equals L1 by construction unless the line uses non-contiguous natural elements. |

The raw 8-connected graph length is also reported as an upper bound alongside
the smoothed L1, so that the smoothing step cannot be used to move L1 toward
any target value.

---

## 6. Hold-out register

The following are **excluded from every cost surface, weight, threshold and
objective function**. They are used only in §7.

1. **Plutarch's ~300 stadia.** (*Crassus* 10. Ditch of 300 stadia, 15 feet wide
   and deep, with wall and palisade.) Corresponding band, at 177.6–192.3 m per
   stadion: **53.3–57.7 km**.
2. **Modern scholarly proposals** for the location of the barrier, including
   proposals favouring the Catanzaro isthmus.
3. **The Dossone della Melia structure** (2024). See §6.1.
4. **The L0 hand-drawn 42 km line**, and every place name in its description
   (Amato, Pesipe, Girifalco, Vallone Pucciarello, Fosso Mielle/Milello,
   Squillace/Roccelletta, Marcellinara, Tiriolo, Cottola, Maida).
5. **The modern road network**, including SP59. Modern roads are not used as a
   positive proxy for ancient passability: a modern road may be cut through
   terrain that was impassable, which would invert the signal.
6. **Any known linear archaeological structure.**

Modern settlement is likewise excluded as an input. Named places enter the
analysis only as *labels applied to model output after the fact*, in §7.

### 6.1 Dossone della Melia

The ~2.7 km of Roman ditch and rampart reported from the Dossone della Melia in
2024 lies in the Aspromonte massif at approximately 38.25 °N, roughly 75 km
**south** of the Catanzaro isthmus — that is, on the Spartacus side of the
isthmus hypothesis, not behind it. It falls inside the regional AOI and is
therefore available to the model as terrain like any other, but it is not
supplied as a known structure, is not used to steer the model, and is not
treated as evidence for or against the resulting line.

Reasoning for exclusion: it may be a separate Roman military work, a shaping or
contingency position, or part of the campaign without being the sea-to-sea
barrier Plutarch describes. Treated as the main line it can be outflanked
geographically. It is a distinct hypothesis and is not adjudicated here.

---

## 7. Out-of-sample comparison — performed only after §4 is complete

Executed in this order, after model outputs are committed:

1. Compare the model line against L0. Report Hausdorff distance, mean
   perpendicular offset, and fraction of L1 within 1 / 2 / 5 km of L0.
2. Report whether the model independently routes through each of the L0
   features: lower Amato, Pesipe, north/east vs south/west of Girifalco,
   Vallone Pucciarello, Mielle/Milello, and which coastal terminus it selects
   in the east.
3. Report L1, L2, L3.
4. **Only then** compare L1 and L2 against the 53.3–57.7 km band.
5. If L1 or L2 falls in that band, it is reported as independent
   convergence. It is not used to select among model variants, and no
   parameter is adjusted after this comparison.

**Binding constraint:** no model parameter, weight, threshold or variant is
selected, tuned or preferred on the basis of its agreement with any hold-out
variable. Model selection among variants uses only internal criteria declared
in §8.

---

## 8. Sensitivity analysis — declared in advance

Axes to be varied:

1. **Paleo-coastline scenario.** Modern shoreline; plus scenarios for the
   Sant'Eufemia and Squillace plains reflecting Holocene progradation and
   lagoon/marsh extent. Both plains have prograded substantially since
   antiquity; the ancient coastal termini were probably inland of the modern
   shore, and the plains behind them were probably wetland rather than the
   drained (*bonifica*) surface visible today.
2. **`A_impassable` threshold** — what counts as "not traversable by a mass
   army". The single most consequential parameter, since it governs how much of
   the line is free.
3. **Logistic weight** — the weight of water supply, lateral mobility and
   observation in Model 2, from zero (reduces to Model 1) to dominant.
4. **Connectivity convention** — primary (§4.2) vs strict topological dual.
5. **Grid resolution** — 50 m regional vs 10 m fine, over the same corridor.
6. **Channel incision measure** — the definition of what constitutes a ravine.

A variant is preferred only if it lowers total modelled cost under its own
objective, or is more conservative. Never because it agrees with §6.

---

## 9. Null model

The selected line's cost is compared against a null distribution of alternative
sea-to-sea cuts, generated by constraining the dual path to pass through
randomly drawn interior waypoints. This yields a permutation p-value: how
unusual is the selected line's cost among geometrically admissible barriers?
A line that is barely cheaper than an arbitrary cut is a weak hypothesis
regardless of how well it matches the hold-out variables.

---

## 10. Archaeological predictions

If the model is right, the following should hold. These are stated now so they
cannot be adjusted to fit the output.

1. There is **no** continuous 50+ km ditch. L2 is substantially smaller than L1.
2. Artificial works concentrate in **topological gaps** — places where two
   natural barrier systems fail to meet — not along the coasts and not along
   major river lines.
3. Where a river or ravine already provides crossing resistance, there is no
   parallel artificial ditch.
4. Strongpoints occur at the small number of cells that carry the attacker's
   cheapest routes in Model 3.
5. Roman camps and observation positions lie behind the line, on the north
   side, near water.

The deliverable most useful for fieldwork is therefore a ranked list of 3–5
gap segments — the cheapest places to falsify or support the model with LiDAR
or geophysics.

---

## 11. Falsification

The model is falsified, or substantially weakened, if:

- the minimum cut is not appreciably cheaper than the null distribution (§9);
- the identified gap segments show, on high-resolution survey, no anthropogenic
  linear anomaly and no plausible ground for one having been removed;
- L2 is so large as to imply an effort inconsistent with a single campaign
  season;
- the result is unstable across the §8 sensitivity axes, i.e. the line moves
  materially under small changes in threshold.

A negative field result at a predicted gap is a publishable outcome of the
method, not a failure of it.
