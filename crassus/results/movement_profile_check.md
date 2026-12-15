# Movement cost check, Angitola window

Window (16.13, 38.68, 16.33, 38.86), paleo scenario `moderate`, season `winter`. Produced by `movement_profile.py check`.

## Slope factor, per metre, relative to flat ground

| reference | 0 deg | 5 deg | 10 deg | 15 deg | 22 deg | 30 deg | 45 deg | 60 deg |
|---|---|---|---|---|---|---|---|---|
| 18.0 | 1 | 1.88 | 3.48 | 5.56 | 9.11 | 13.91 | 24.72 | 37.51 |
| 22.0 | 1 | 1.65 | 2.84 | 4.38 | 7 | 10.55 | 18.55 | 28.02 |
| 28.0 | 1 | 1.45 | 2.28 | 3.35 | 5.18 | 7.65 | 13.22 | 19.82 |

## Flat ground

72,426 steps with no 10 m sub-step steeper than 2 deg cost a median 1.029 per metre (flat ground is 1).

## Orientation: across a valley against along it

7,904 valley cells (trench at least 12 m on some axis). Passing through across the valley costs a median 1.71 times passing along it, and is dearer in 78 % of cells. The 10 m profile prices the crossing at a median 1.17 times what the 50 m elevation alone gives.

| trench depth | cells | across / along | across dearer | 10 m / 50 m across |
|---|---|---|---|---|
| 12-25 m | 4,591 | 1.50 | 72 % | 1.17 |
| 25-50 m | 2,847 | 1.99 | 85 % | 1.17 |
| 50- m | 466 | 2.83 | 95 % | 1.14 |

## Narrow ravines: what 10 m sees that 50 m does not

Steps that cross a ravine at fiumara scale (trench of at least 5 m at 30/80 m) where the 50 m trench sees less than 12 m: 8,525. Read at 10 m they cost a median 1.45 times the 50 m reading (90th percentile 3.91). Steps that cross no ravine: 407,944, median 1.00.

## Flat water surfaces in the elevation model

- 1.05 km2 at 45.0 m, 38.7396 N 16.2384 E

## Cheapest paths across the window

| cost model | start | length km | cost, km-equivalent | cost per metre | cheapest |
|---|---|---|---|---|---|
| profile | 113525 | 27.9 | 37.9 | 1.36 |  |
| profile | 113559 | 26.8 | 35.7 | 1.33 |  |
| profile | 113594 | 26.0 | 35.3 | 1.36 |  |
| profile | 113628 | 26.6 | 34.7 | 1.31 |  |
| profile | 113663 | 25.9 | 34.5 | 1.33 |  |
| profile | 113697 | 25.2 | 32.5 | 1.29 |  |
| profile | 113732 | 26.6 | 33.4 | 1.26 |  |
| profile | 113766 | 27.0 | 33.9 | 1.25 |  |
| profile | 113801 | 26.3 | 34.7 | 1.32 |  |
| profile | 113835 | 27.3 | 36.2 | 1.33 |  |
| profile | 113870 | 29.1 | 40.5 | 1.39 |  |
| profile | 113904 | 30.8 | 45.7 | 1.48 |  |
| profile | 113695 | 25.1 | 32.3 | 1.29 | yes |
| august | 113525 | 27.7 | 45.8 | 1.65 |  |
| august | 113559 | 26.8 | 43.5 | 1.62 |  |
| august | 113594 | 25.9 | 42.4 | 1.64 |  |
| august | 113628 | 26.1 | 44.0 | 1.68 |  |
| august | 113663 | 25.5 | 43.2 | 1.70 |  |
| august | 113697 | 25.4 | 41.2 | 1.62 |  |
| august | 113732 | 26.5 | 42.9 | 1.62 |  |
| august | 113766 | 27.3 | 44.8 | 1.64 |  |
| august | 113801 | 26.1 | 43.5 | 1.66 |  |
| august | 113835 | 27.3 | 46.8 | 1.72 |  |
| august | 113870 | 28.8 | 51.0 | 1.77 |  |
| august | 113904 | 30.5 | 57.2 | 1.88 |  |
| august | 113694 | 25.3 | 40.9 | 1.61 | yes |
