# The Crassus Line

A preregistered least-cost reconstruction of the barrier Crassus is reported to
have built across southern Calabria to contain Spartacus in 71 BC.

The study asks one question: **given terrain, hydrology and the logistics of a
Roman field army, what is the cheapest sea-to-sea barrier that blocks every
realistic south-to-north route for a large mass army across the Calabrian toe?**

It does not ask where the barrier was. That question is approached only
indirectly, by comparing the model's answer against evidence deliberately
withheld from it.

## Why this is not an ordinary least-cost path study

Three things distinguish the design.

**The barrier is a cut, not a route.** A line that stops movement is a *cut* of
the land surface, and its endpoints are outputs rather than inputs — wherever
the cut meets the two seas. Solving this as a minimum s-t cut on a 10 m grid
would mean a max-flow problem with 10^7–10^8 nodes. Planar duality removes the
difficulty: the minimum cut equals the shortest path in the dual graph, so the
problem reduces to a single Dijkstra run from the west sea to the east sea on
the defender cost surface. This is exact, not an approximation.

**High attacker cost lowers defender cost.** The model carries two surfaces —
what it costs Spartacus to cross a cell, and what it costs Rome to make that
cell an effective barrier — and couples them inversely. A gorge a mass army
cannot cross is free to fortify. This is the opposite of a conventional
single-surface model, and it is what allows the result to be a *system* of
natural barriers joined by short artificial segments rather than a continuous
ditch.

**The evidence is sealed in code.** Plutarch's 300 stadia, the hand-drawn human
reconstruction, modern proposals, the Dossone della Melia structure and the
modern road network are held out. They live in `src/holdout_register.py`, which
raises `ImportError` unless explicitly unlocked, and `src/guard.py` aborts any
optimisation run in which they are reachable. The preregistration is a runtime
invariant, not a promise.

## Reading order

1. **[PREREGISTRATION.md](PREREGISTRATION.md)** — frozen before any cost
   surface was computed. Estimator, hold-out register, length definitions,
   sensitivity axes, falsification conditions.
2. **[src/config.py](src/config.py)** — every parameter that shapes a cost
   surface, declared once.
3. `results/` — model outputs, once runs exist.

## Length measures

Reported separately and never conflated:

| | |
|---|---|
| **L0** | hand-drawn human reconstruction, ≈42 km, made before modelling — a prior, not an input |
| **L1** | model-generated functional defence line, coast to coast |
| **L2** | artificial construction only — the subset of L1 where terrain does not already do the work |
| **L3** | continuous operational barrier including natural segments |

Only L1 and L2 are compared against Plutarch, and only after the model outputs
are committed.

## Data

Elevation: **TINITALY/1.1**, INGV, 10 m, CC BY 4.0,
DOI [10.13127/tinitaly/1.1](https://doi.org/10.13127/tinitaly/1.1), retrieved
via the OGC WCS 2.0.1 endpoint. Hydrology is derived from the DEM rather than
taken from modern vector data, so that canalised and flood-defended modern
courses do not enter the model as though they were ancient.

`data/` and large raster outputs are not tracked.

## Status

Preregistration frozen. Model not yet run.
