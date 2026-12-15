# The best path, measured as drawn

Produced by `line_obstacle.py`; method in its docstring. Wall: at least 12 m of steep height gained across the line, from 200 m in front into the defenders' zone behind, by the easiest approach. Back 0 m is the front-only measure. Defensibility: ground behind reaches as high as anything in front within 150 m.

## Wall share by zone

| line | zone | length | wall, back 0 / 100 / 150 / 250 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|
| best path | all | 43.1 km | 29% / 38% / 41% / 44% | 55% / 64% / 71% |
| best path | west | 14.7 km | 24% / 34% / 40% / 48% | 69% / 81% / 87% |
| best path | serre | 18.5 km | 38% / 47% / 48% / 50% | 42% / 48% / 55% |
| best path | east | 9.6 km | 21% / 26% / 27% / 28% | 56% / 67% / 74% |
| model line (node) | all | 42.0 km | 45% / 54% / 57% / 61% | 47% / 54% / 65% |
| model line (node) | west | 14.8 km | 66% / 75% / 76% / 79% | 38% / 41% / 45% |
| model line (node) | serre | 18.4 km | 46% / 58% / 62% / 66% | 53% / 62% / 74% |
| model line (node) | east | 8.7 km | 9% / 12% / 15% / 20% | 49% / 60% / 78% |
| line 2 from vertex 80 | all | 15.0 km | 30% / 37% / 44% / 51% | 43% / 57% / 79% |
| line 2 from vertex 80 | serre | 6.2 km | 59% / 73% / 85% / 93% | 33% / 54% / 82% |
| line 2 from vertex 80 | east | 8.7 km | 9% / 12% / 15% / 20% | 49% / 60% / 78% |
| best path -2 km | all | 43.1 km | 32% / 36% / 38% / 39% | 48% / 52% / 55% |
| best path -2 km | west | 13.5 km | 41% / 45% / 48% / 49% | 50% / 52% / 54% |
| best path -2 km | serre | 22.5 km | 27% / 31% / 32% / 33% | 49% / 54% / 59% |
| best path -2 km | east | 6.8 km | 30% / 34% / 36% / 38% | 40% / 43% / 43% |
| best path -1 km | all | 43.1 km | 29% / 33% / 34% / 36% | 50% / 52% / 56% |
| best path -1 km | west | 13.9 km | 40% / 47% / 49% / 52% | 41% / 44% / 50% |
| best path -1 km | serre | 21.5 km | 29% / 32% / 33% / 35% | 49% / 52% / 54% |
| best path -1 km | east | 7.5 km | 9% / 10% / 10% / 11% | 68% / 69% / 69% |
| best path +1 km | all | 43.1 km | 28% / 33% / 35% / 37% | 59% / 61% / 64% |
| best path +1 km | west | 14.9 km | 26% / 33% / 35% / 40% | 65% / 69% / 72% |
| best path +1 km | serre | 18.4 km | 35% / 40% / 42% / 42% | 55% / 56% / 59% |
| best path +1 km | east | 9.0 km | 18% / 20% / 21% / 24% | 57% / 59% / 62% |
| best path +2 km | all | 43.1 km | 16% / 25% / 28% / 30% | 63% / 67% / 71% |
| best path +2 km | west | 15.2 km | 15% / 22% / 25% / 27% | 83% / 87% / 89% |
| best path +2 km | serre | 16.9 km | 7% / 18% / 22% / 24% | 57% / 61% / 66% |
| best path +2 km | east | 9.2 km | 23% / 30% / 34% / 35% | 50% / 54% / 59% |

## How close the best path runs to the model line and line 2

| zone | median distance to the model line | within 200 m | median distance to line 2 | within 200 m |
|---|---|---|---|---|
| west | 774 m | 5% | 15432 m | 0% |
| serre | 190 m | 52% | 1918 m | 17% |
| east | 169 m | 56% | 169 m | 56% |

## Barrier effect (works in km)

| line | E = 10 | E = 20 | E = 40 | cheapest crossing |
|---|---|---|---|---|
| best path | 7.7 | 11.1 | 23.5 | 38.779 N 16.218 E |
| best path -2 km | 8.7 | 11.4 | 21.0 | 38.742 N 16.234 E |
| best path -1 km | 7.5 | 10.0 | 21.2 | 38.750 N 16.229 E |
| best path +1 km | 8.9 | 11.6 | 24.0 | 38.788 N 16.219 E |
| best path +2 km | 8.0 | 10.8 | 23.3 | 38.793 N 16.224 E |

## Gaps over 100 m on the best path (back 100 m)

| gap | at | zone |
|---|---|---|
| 6.66 km | 38.679 N 16.521 E | east |
| 2.10 km | 38.694 N 16.407 E | serre |
| 1.66 km | 38.757 N 16.267 E | west |
| 1.49 km | 38.733 N 16.356 E | serre |
| 1.33 km | 38.745 N 16.334 E | west |
| 1.23 km | 38.750 N 16.284 E | west |
| 1.22 km | 38.759 N 16.229 E | west |
| 1.13 km | 38.759 N 16.251 E | west |
| 1.02 km | 38.667 N 16.420 E | serre |
| 0.87 km | 38.707 N 16.385 E | serre |
| 0.84 km | 38.778 N 16.220 E | west |
| 0.83 km | 38.679 N 16.411 E | serre |
| 0.82 km | 38.658 N 16.455 E | serre |
| 0.68 km | 38.672 N 16.413 E | serre |
| 0.65 km | 38.768 N 16.223 E | west |
| 0.63 km | 38.705 N 16.398 E | serre |
| 0.48 km | 38.747 N 16.312 E | west |
| 0.28 km | 38.668 N 16.466 E | east |
| 0.26 km | 38.745 N 16.343 E | west |
| 0.25 km | 38.656 N 16.448 E | serre |
| 0.21 km | 38.664 N 16.462 E | serre |
| 0.19 km | 38.745 N 16.316 E | west |
| 0.18 km | 38.713 N 16.375 E | serre |
| 0.16 km | 38.765 N 16.226 E | west |
| 0.16 km | 38.668 N 16.471 E | east |
| 0.13 km | 38.665 N 16.466 E | serre |
| 0.12 km | 38.666 N 16.464 E | serre |
| 0.12 km | 38.750 N 16.276 E | west |
| 0.11 km | 38.757 N 16.258 E | west |
| 0.11 km | 38.744 N 16.346 E | west |
