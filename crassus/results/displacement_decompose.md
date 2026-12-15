# Displacement control: what kind of dependence

Starting band moved 45 km along the coast; landfall moved 53 km, an overall slope of 1.42 with a residual of 10.8 km.

A residual that large is not a line. The landfalls separate into distinct outcomes:

| landfall | settings | spread | band spanned | slope within |
|---:|---:|---:|---:|---:|
| 38.2597 N | 8 | 8.1 km | 25 km | 0.313 |
| 38.7133 N | 7 | 1.1 km | 22 km | 0.041 |

Separations between outcomes: 50 km. Largest spread within an outcome: 8.1 km.

Number of outcomes under other gap thresholds: 5.0 km -> 2, 10.0 km -> 2, 20.0 km -> 2, 40.0 km -> 2.

2 outcomes from 15 settings. The landfall is neither free nor determined: the terrain admits 2 landfalls, each stable to 8.1 km while the band moves tens of kilometres beneath it, and the starting band selects between them. The endpoint therefore resolves at most 1 bit(s) about the terrain and nothing finer. The realised split across these settings gives 0.997 bits, but that figure describes how the sweep was laid out rather than how often nature takes each outcome, so the bound is the result and the entropy is not a posterior. Any claim resolving the landfall more precisely than the separation between outcomes is a claim about the starting band.
