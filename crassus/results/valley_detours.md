# Crossing a valley or building round its head

Exploratory. Generates local alternatives; does not decide between them. Assumptions in the docstring of `src/valley_detours.py`.

- Path: 'Crassus terrain path lenth', 645 points, 45.26 km along the ground surface of the ellipsoid (geodesic), as drawn in `holdout/L2_terrain_path_2026-12-10T1504.geojson`.
- Valleys: the path rises at least 15 m on both sides within 1000 m. Level: the lower rim less 5 m.
- Detour: shortest way never below the level, searched within 5 km. 'None within' is a search limit.
- Measure: route measure, wall 12 m, zone behind 100 m. 'Straight' is the share with 12 m relief within 150 m in front, as a check.
- Cost per km: open 1.25, natural wall 0.5 (works 0.25 + holding 0.25 against works 1 + holding 0.25).

| valley at | depth | crossing km | wall (straight) | climb | detour km | ratio | side, reach | wall (straight) | climb | choice | detour wins if crossing costs |
|---|---|---|---|---|---|---|---|---|---|---|---|
| f1 skrent (6.56 km) | 122 m | 1.16 | 41% (54%) | 7 m | 4.12 | 3.5 | behind (north), 1.51 km | 29% (68%) | 36 m | cross | 3.9 times |
| p3 sn (8.77 km) | 81 m | 1.15 | 38% (69%) | 26 m | 2.65 | 2.3 | behind (north), 1.00 km | 55% (86%) | 57 m | cross | 2.0 times |
| P 5 (11.29 km) | 156 m | 1.55 | 46% (48%) | 13 m | 7.86 | 5.1 | behind (north), 2.86 km | 47% (69%) | 56 m | cross | 5.0 times |
| k10 b (16.19 km) | 31 m | 0.60 | 0% (39%) | 1 m | 0.43 | 0.7 | in front (south), 0.16 km | 0% (2%) | 0 m | round | 0.7 times |
| R6 øv (26.66 km) | 67 m | 0.94 | 0% (0%) | 0 m | 1.36 | 1.4 | in front (south), 0.40 km | 0% (2%) | 0 m | cross | 1.4 times |
| T60 sn (28.23 km) | 44 m | 0.52 | 5% (12%) | 1 m | none within 5 km | | | | | cross | |
| P6 øv (30.07 km) | 48 m | 0.43 | 17% (33%) | 8 m | 0.91 | 2.1 | behind (north), 0.39 km | 35% (100%) | 51 m | cross | 1.9 times |
| T 65 (31.64 km) | 55 m | 0.80 | 0% (60%) | 5 m | none within 5 km | | | | | cross | |

## Length of the path under each choice

| rates F / H | detours taken | length km |
|---|---|---|
| 0.1/0 | k10 b | 45.09 |
| 0.25/0.25 | k10 b | 45.09 |
| 0.5/0.5 | k10 b | 45.09 |

All detours that exist inside the search box: 56.75 km.

## Reading

- The detours are geometric bounds. A line that would actually have been laid round a valley head, or a closure at a narrowing further up the valley, lies between the crossing and the detour.
- The dip at k10 b is a small hollow in the drawing, not a valley.
- The rates are assumptions. The last column of the table is the quantity to judge: how much dearer per km crossing works would have to be, for stream beds and steep valley sides, before the detour pays.
