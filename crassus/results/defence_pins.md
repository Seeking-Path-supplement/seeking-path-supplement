# The defensive alignment, pinned: Å1 to t82 øv

Produced by `defence_pins.py`; method in its docstring and in `route_obstacle.py`. 114 pins from My Places, saved as drawn to `holdout/L2_defence_pins_2026-12-09T2304.geojson`.

- Wall: at least 12 m of steep height gained on the attacker's cheapest route from 450 m in front, plus the climb up to the highest point in the defenders' zone behind.
- Obstacle: the same measure, at least 5 m, significant with defenders standing on it (the author, 9 Dec). At 10 m cells a 5 m step is near what the terrain model resolves: the weaker evidence of the two.
- Least climb: the smallest total ascent, at any steepness, from 450 m in front; the shares under 12 and 5 m are where the attacker reaches the line almost on the level or downhill.
- A P pin is set in the middle of the pass, with the rims on both sides: both stretches at it count as P in every reading.
- Defensible: the ground behind overlooks everything in front within 150 m.
- The straight-approach measure (`line_obstacle.py`) is shown for the pinned line as a comparison.

Fitting zone depth by type: T 0 m; K 100-150 m; F 150-250 m; R 0 m; P length; Å length.

## By type, forward, to t 56 øv: a pin's type applies to the stretch that starts at it

| type | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|
| F | 0.37 km | 0% / 3% / 3% / 3% | 31% / 34% / 34% / 34% | 9 m / 61% / 3% | 60% / 74% / 100% |
| K | 1.21 km | 43% / 44% / 44% / 44% | 56% / 57% / 57% / 57% | 26 m / 26% / 26% | 57% / 58% / 67% |
| P | 0.86 km | 12% / 13% / 17% / 24% | 41% / 46% / 50% / 56% | 24 m / 22% / 12% | 70% / 70% / 76% |
| T | 16.27 km | 40% / 43% / 43% / 45% | 58% / 61% / 62% / 62% | 25 m / 20% / 8% | 82% / 82% / 82% |
| Å | 0.58 km | 0% / 0% / 0% / 0% | 0% / 0% / 0% / 0% | 3 m / 75% / 68% | 83% / 83% / 83% |

| type and direction | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|
| F - | 0.37 km | 0% / 3% / 3% / 3% | 31% / 34% / 34% / 34% | 9 m / 61% / 3% | 60% / 74% / 100% |
| K sn | 0.29 km | 62% / 62% / 62% / 62% | 87% / 87% / 87% / 87% | 28 m / 0% / 0% | 13% / 13% / 42% |
| K øv | 0.92 km | 37% / 38% / 38% / 38% | 46% / 47% / 47% / 47% | 24 m / 35% / 35% | 71% / 72% / 75% |
| P - | 0.19 km | 0% / 5% / 5% / 5% | 85% / 85% / 85% / 85% | 52 m / 0% / 0% | 50% / 50% / 50% |
| P sn | 0.67 km | 15% / 15% / 21% / 29% | 29% / 35% / 40% / 48% | 23 m / 28% / 15% | 76% / 76% / 83% |
| T - | 0.39 km | 0% / 28% / 33% / 40% | 90% / 100% / 100% / 100% | 39 m / 0% / 0% | 100% / 100% / 100% |
| T sn | 1.54 km | 19% / 19% / 19% / 19% | 26% / 27% / 27% / 27% | 23 m / 8% / 4% | 100% / 100% / 100% |
| T øv | 14.34 km | 44% / 46% / 46% / 48% | 61% / 64% / 65% / 65% | 25 m / 22% / 8% | 80% / 80% / 80% |
| Å - | 0.58 km | 0% / 0% / 0% / 0% | 0% / 0% / 0% / 0% | 3 m / 75% / 68% | 83% / 83% / 83% |

## By type, backward, to t 56 øv: a pin's type applies to the stretch that ends at it

| type | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|
| F | 0.21 km | 86% / 86% / 86% / 86% | 100% / 100% / 100% / 100% | 24 m / 5% / 0% | 100% / 100% / 100% |
| K | 1.49 km | 13% / 13% / 15% / 17% | 31% / 33% / 35% / 37% | 17 m / 44% / 39% | 85% / 85% / 88% |
| P | 0.86 km | 12% / 13% / 17% / 24% | 41% / 46% / 50% / 56% | 24 m / 22% / 12% | 70% / 70% / 76% |
| T | 16.49 km | 41% / 43% / 44% / 45% | 58% / 61% / 62% / 62% | 24 m / 21% / 8% | 80% / 80% / 81% |
| Å | 0.24 km | 0% / 4% / 4% / 4% | 4% / 8% / 8% / 8% | 7 m / 75% / 0% | 42% / 63% / 100% |

| type and direction | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|
| F - | 0.21 km | 86% / 86% / 86% / 86% | 100% / 100% / 100% / 100% | 24 m / 5% / 0% | 100% / 100% / 100% |
| K sn | 0.38 km | 0% / 0% / 5% / 13% | 67% / 74% / 77% / 85% | 30 m / 13% / 3% | 85% / 85% / 97% |
| K øv | 1.12 km | 18% / 18% / 18% / 19% | 20% / 20% / 20% / 21% | 4 m / 54% / 51% | 85% / 85% / 85% |
| P - | 0.19 km | 0% / 5% / 5% / 5% | 85% / 85% / 85% / 85% | 52 m / 0% / 0% | 50% / 50% / 50% |
| P sn | 0.67 km | 15% / 15% / 21% / 29% | 29% / 35% / 40% / 48% | 23 m / 28% / 15% | 76% / 76% / 83% |
| T - | 0.33 km | 0% / 35% / 35% / 35% | 76% / 82% / 82% / 82% | 38 m / 0% / 0% | 100% / 100% / 100% |
| T sn | 1.60 km | 15% / 15% / 15% / 15% | 53% / 53% / 53% / 53% | 27 m / 0% / 0% | 53% / 53% / 58% |
| T øv | 14.56 km | 44% / 46% / 47% / 48% | 58% / 61% / 62% / 62% | 23 m / 24% / 10% | 82% / 83% / 83% |
| Å - | 0.24 km | 0% / 4% / 4% / 4% | 4% / 8% / 8% / 8% | 7 m / 75% / 0% | 42% / 63% / 100% |

## By type, backward, from t 56 øv: a pin's type applies to the stretch that ends at it

| type | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|
| P | 0.68 km | 12% / 12% / 12% / 12% | 22% / 26% / 26% / 29% | 17 m / 39% / 23% | 74% / 77% / 81% |
| R | 2.20 km | 67% / 70% / 73% / 73% | 82% / 84% / 84% / 84% | 18 m / 32% / 19% | 90% / 100% / 100% |
| T | 13.06 km | 67% / 69% / 70% / 70% | 78% / 80% / 81% / 81% | 59 m / 10% / 7% | 86% / 87% / 89% |
| Å | 2.35 km | 0% / 0% / 0% / 0% | 7% / 7% / 7% / 7% | 0 m / 100% / 100% | 14% / 14% / 14% |

| type and direction | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|
| P sn | 0.30 km | 0% / 0% / 0% / 0% | 3% / 3% / 3% / 3% | 5 m / 78% / 52% | 71% / 71% / 71% |
| P øv | 0.37 km | 21% / 21% / 21% / 21% | 37% / 45% / 45% / 50% | 29 m / 8% / 0% | 76% / 81% / 89% |
| R øv | 2.20 km | 67% / 70% / 73% / 73% | 82% / 84% / 84% / 84% | 18 m / 32% / 19% | 90% / 100% / 100% |
| T sn | 1.83 km | 1% / 4% / 5% / 5% | 23% / 26% / 27% / 27% | 26 m / 11% / 2% | 86% / 86% / 90% |
| T øv | 11.23 km | 78% / 80% / 80% / 81% | 87% / 89% / 90% / 90% | 77 m / 10% / 7% | 86% / 87% / 88% |
| Å øv | 2.35 km | 0% / 0% / 0% / 0% | 7% / 7% / 7% / 7% | 0 m / 100% / 100% | 14% / 14% / 14% |

## Against the controls, by zone

The best path and the model line are cut at their point nearest the last pin: best path 162 m away, model line (node) 456 m away.

| line | zone | length | wall 12 m, back 0 / 100 / 150 / 250 m | obstacle 5 m, back 0 / 100 / 150 / 250 m | least climb: median / under 12 m / under 5 m | defensible, 100 / 150 / 250 m |
|---|---|---|---|---|---|---|
| pinned line | all | 37.6 km | 46% / 49% / 49% / 50% | 61% / 63% / 64% / 65% | 28 m / 24% / 16% | 78% / 79% / 81% |
| pinned line | west | 14.8 km | 43% / 45% / 45% / 47% | 62% / 65% / 66% / 67% | 26 m / 20% / 11% | 81% / 81% / 83% |
| pinned line | serre | 17.7 km | 40% / 43% / 44% / 45% | 55% / 57% / 58% / 58% | 23 m / 33% / 23% | 77% / 79% / 81% |
| pinned line | east | 5.1 km | 79% / 79% / 79% / 79% | 81% / 81% / 81% / 81% | 77 m / 7% / 3% | 76% / 76% / 76% |
| pinned line, straight measure | all | 37.6 km | 34% / 41% / 42% / 45% | 53% / 58% / 60% / 62% | - | 78% / 79% / 81% |
| pinned line, straight measure | west | 14.8 km | 41% / 47% / 49% / 54% | 62% / 70% / 71% / 74% | - | 81% / 81% / 83% |
| pinned line, straight measure | serre | 17.7 km | 30% / 38% / 39% / 41% | 48% / 52% / 54% / 56% | - | 77% / 79% / 81% |
| pinned line, straight measure | east | 5.1 km | 30% / 33% / 34% / 35% | 44% / 47% / 47% / 50% | - | 76% / 76% / 76% |
| best path, same stretch | all | 40.0 km | 36% / 40% / 42% / 45% | 51% / 55% / 56% / 59% | 3 m / 75% / 58% | 51% / 61% / 68% |
| best path, same stretch | west | 14.7 km | 25% / 31% / 36% / 43% | 36% / 44% / 48% / 56% | 8 m / 59% / 40% | 69% / 81% / 87% |
| best path, same stretch | serre | 18.5 km | 42% / 45% / 46% / 48% | 64% / 66% / 66% / 67% | 1 m / 79% / 65% | 42% / 48% / 55% |
| best path, same stretch | east | 6.8 km | 44% / 44% / 44% / 44% | 47% / 47% / 47% / 47% | 2 m / 99% / 79% | 38% / 53% / 63% |
| model line (node), same stretch | all | 39.2 km | 57% / 59% / 60% / 62% | 74% / 75% / 75% / 77% | 4 m / 72% / 53% | 47% / 54% / 65% |
| model line (node), same stretch | west | 14.8 km | 66% / 69% / 70% / 72% | 83% / 85% / 85% / 86% | 4 m / 69% / 53% | 38% / 41% / 45% |
| model line (node), same stretch | serre | 18.4 km | 55% / 58% / 58% / 60% | 76% / 77% / 77% / 78% | 7 m / 65% / 41% | 53% / 62% / 74% |
| model line (node), same stretch | east | 5.9 km | 40% / 40% / 41% / 46% | 44% / 45% / 46% / 50% | 0 m / 99% / 92% | 50% / 64% / 88% |
| pinned line -2 km | all | 37.6 km | 35% / 36% / 37% / 38% | 53% / 54% / 54% / 55% | 3 m / 72% / 59% | 48% / 51% / 54% |
| pinned line -2 km | west | 14.2 km | 49% / 51% / 52% / 52% | 71% / 72% / 72% / 73% | 2 m / 69% / 60% | 39% / 41% / 45% |
| pinned line -2 km | serre | 19.7 km | 25% / 25% / 26% / 26% | 39% / 41% / 41% / 42% | 3 m / 72% / 58% | 58% / 61% / 64% |
| pinned line -2 km | east | 3.6 km | 36% / 40% / 41% / 41% | 56% / 56% / 56% / 56% | 3 m / 80% / 63% | 32% / 32% / 32% |
| pinned line -1 km | all | 37.6 km | 34% / 35% / 36% / 36% | 47% / 48% / 49% / 50% | 2 m / 74% / 63% | 44% / 48% / 52% |
| pinned line -1 km | west | 14.6 km | 38% / 38% / 40% / 41% | 48% / 50% / 50% / 51% | 9 m / 53% / 36% | 59% / 63% / 69% |
| pinned line -1 km | serre | 18.3 km | 32% / 33% / 33% / 34% | 46% / 47% / 47% / 49% | 1 m / 85% / 75% | 39% / 42% / 46% |
| pinned line -1 km | east | 4.7 km | 31% / 31% / 31% / 33% | 47% / 47% / 48% / 48% | 0 m / 100% / 97% | 18% / 20% / 22% |
| pinned line +1 km | all | 37.6 km | 23% / 28% / 29% / 31% | 40% / 43% / 44% / 47% | 6 m / 63% / 47% | 55% / 58% / 64% |
| pinned line +1 km | west | 15.5 km | 32% / 36% / 37% / 41% | 47% / 50% / 52% / 58% | 13 m / 48% / 31% | 64% / 66% / 70% |
| pinned line +1 km | serre | 16.5 km | 16% / 19% / 21% / 23% | 32% / 35% / 36% / 37% | 3 m / 74% / 58% | 55% / 58% / 65% |
| pinned line +1 km | east | 5.5 km | 23% / 31% / 31% / 32% | 43% / 45% / 45% / 46% | 5 m / 70% / 57% | 31% / 37% / 42% |
| pinned line +2 km | all | 37.2 km | 13% / 14% / 15% / 16% | 25% / 26% / 27% / 29% | 5 m / 64% / 50% | 62% / 65% / 68% |
| pinned line +2 km | west | 15.9 km | 12% / 14% / 15% / 19% | 27% / 29% / 30% / 32% | 8 m / 55% / 42% | 72% / 77% / 80% |
| pinned line +2 km | serre | 15.9 km | 5% / 6% / 6% / 6% | 16% / 16% / 16% / 18% | 1 m / 83% / 68% | 53% / 55% / 57% |
| pinned line +2 km | east | 5.5 km | 36% / 38% / 39% / 39% | 47% / 48% / 48% / 51% | 21 m / 36% / 26% | 59% / 61% / 65% |

## Barrier effect, each western part continued to the Ionian

Works in km.

| line | continued along | whole: E = 10 / 20 / 40 | western part: E = 10 / 20 / 40 | cheapest crossing |
|---|---|---|---|---|
| pinned line | best path | 7.0 / 11.5 / 22.7 | 7.0 / 11.5 / 20.2 (of 38.0) | 38.779 N 16.218 E |
| best path, same stretch | best path | 7.7 / 11.1 / 23.5 | 7.7 / 11.1 / 21.0 (of 40.4) | 38.779 N 16.218 E |
| model line (node), same stretch | model line (node) | 8.1 / 11.7 / 23.1 | 8.1 / 11.7 / 20.7 (of 39.7) | 38.748 N 16.230 E |

## Gaps over 100 m on the pinned line (back 100 m)

| gap | at | between pins | least climb there | zone |
|---|---|---|---|---|
| 3.88 km | 38.6980 N 16.4131 E | R6 øv → Å3 øv | 2 m | serre |
| 3.30 km | 38.7292 N 16.3652 E | t 53 øv → t 54 øv | 20 m | serre |
| 1.65 km | 38.7474 N 16.3350 E | k10 b øv -O → T46 øv  -O | 0 m | west |
| 1.50 km | 38.7714 N 16.2254 E | T4 sn → T5 sn | 22 m | west |
| 1.13 km | 38.7620 N 16.2627 E | T18 øv → Stedsmarkt 19 øv | 45 m | west |
| 0.93 km | 38.6779 N 16.4122 E | T60 sn → T61 sn | 38 m | serre |
| 0.80 km | 38.6804 N 16.5196 E | t80 øv → t81 øv | 28 m | east |
| 0.73 km | 38.7566 N 16.2838 E | t29 øv → t 30 øv | 46 m | west |
| 0.56 km | 38.7791 N 16.2186 E | Å1 → K-øv1 | 2 m | west |
| 0.55 km | 38.7544 N 16.2866 E | t31 øv → t32 sn følger ryggen ut mot sør | 54 m | west |
| 0.45 km | 38.6730 N 16.4168 E | T62 øv → T 63 øv | 60 m | serre |
| 0.43 km | 38.7142 N 16.3758 E | t57 øv → T58 øv | 3 m | serre |
| 0.35 km | 38.7482 N 16.2894 E | K 9 øv stup ned mot elve dal skar → P 5 sn smalt elve pass | 0 m | west |
| 0.33 km | 38.7503 N 16.2865 E | t32 sn følger ryggen ut mot sør → t 33 øv | 21 m | west |
| 0.32 km | 38.6742 N 16.4239 E | T 63 øv → T 64 øv | 83 m | serre |
| 0.26 km | 38.6775 N 16.5134 E | T77 øv → T78 øv | 20 m | east |
| 0.25 km | 38.7567 N 16.2792 E | F2 bratt ned fra t 27 stenger mot sør → k 8 sn op fra f2 | 32 m | west |
| 0.21 km | 38.7503 N 16.3123 E | t 39 øv → t40 øv | 8 m | west |
| 0.19 km | 38.7168 N 16.3743 E | t 56 øv → t57 øv | 0 m | serre |
| 0.18 km | 38.7602 N 16.2770 E | k 6 sn bratt ned fra 2 26 → p3 sn smalt | 15 m | west |
| 0.17 km | 38.7092 N 16.3863 E | r 1 øv → R 2 øv | 5 m | serre |
| 0.16 km | 38.7616 N 16.2761 E | t 25 øv → t 26 øv | 68 m | west |
| 0.16 km | 38.7419 N 16.3491 E | t 50 øv → t51 øv | 3 m | serre |
| 0.13 km | 38.7622 N 16.2729 E | T 21 øv → T 22 øv | 76 m | west |
| 0.11 km | 38.7668 N 16.2342 E | t10 øv → t11 øv | 54 m | west |

## Stretches whose course disagrees with the direction in the pin name

Course: øv if the stretch runs more east-west than north-south. Stretches under 50 m left out.

| reading | pin | stretch | length | bearing | runs |
|---|---|---|---|---|---|
| forward | T 6 sn | T 6 sn → T7 øv | 213 m | 113° | øv |
| forward | P2  sn | P2  sn → K4 øv | 92 m | 87° | øv |
| forward | T 22 øv | T 22 øv → T 23 øv | 109 m | 40° | sn |
| backward | T 23 øv | T 22 øv → T 23 øv | 109 m | 40° | sn |
| forward | t 25 øv | t 25 øv → t 26 øv | 123 m | 138° | sn |
| backward | t 26 øv | t 25 øv → t 26 øv | 123 m | 138° | sn |
| forward | t 26 øv | t 26 øv → k 6 sn bratt ned fra 2 26 | 86 m | 160° | sn |
| forward | k7 sn bratt | k7 sn bratt → t27 øv  årsrygg åpen sv men stnger mot sørøst | 92 m | 128° | øv |
| forward | t27 øv  årsrygg åpen sv men stnger mot sørøst | t27 øv  årsrygg åpen sv men stnger mot sørøst → F2 bratt ned fra t 27 stenger mot sør | 98 m | 139° | sn |
| forward | t 30 øv | t 30 øv → t31 øv | 146 m | 140° | sn |
| backward | t31 øv | t 30 øv → t31 øv | 146 m | 140° | sn |
| forward | t31 øv | t31 øv → t32 sn følger ryggen ut mot sør | 695 m | 185° | sn |
| backward | t 33 øv | t32 sn følger ryggen ut mot sør → t 33 øv | 355 m | 137° | sn |
| forward | P 5 sn smalt elve pass | P 5 sn smalt elve pass → K10 sn | 124 m | 49° | øv |
| backward | K10 sn | P 5 sn smalt elve pass → K10 sn | 124 m | 49° | øv |
| forward | T 34 sn | T 34 sn → t 34b øv | 271 m | 105° | øv |
| forward | k10 b øv -O | k10 b øv -O → T46 øv  -O | 321 m | 337° | sn |
| backward | T46 øv  -O | k10 b øv -O → T46 øv  -O | 321 m | 337° | sn |
| forward | t 50 øv | t 50 øv → t51 øv | 1263 m | 153° | sn |
| backward | t51 øv | t 50 øv → t51 øv | 1263 m | 153° | sn |
| forward | t 55 øv | t 55 øv → t 55b øv | 264 m | 142° | sn |
| backward | t 55b øv | t 55 øv → t 55b øv | 264 m | 142° | sn |
| forward | t 56 øv | t 56 øv → t57 øv | 343 m | 166° | sn |
| backward | t57 øv | t 56 øv → t57 øv | 343 m | 166° | sn |
| forward | t57 øv | t57 øv → T58 øv | 419 m | 151° | sn |
| backward | T58 øv | t57 øv → T58 øv | 419 m | 151° | sn |
| forward | R6 øv | R6 øv → Å3 øv | 2346 m | 141° | sn |
| backward | Å3 øv | R6 øv → Å3 øv | 2346 m | 141° | sn |
| forward | Å3 øv | Å3 øv → T60 sn | 1337 m | 198° | sn |
| backward | P6 øv | T61 sn → P6 øv | 189 m | 155° | sn |
| forward | T68 øv | T68 øv → T69 øv | 926 m | 41° | sn |
| backward | T69 øv | T68 øv → T69 øv | 926 m | 41° | sn |
| forward | t79 øv | t79 øv → P7 sn | 167 m | 22° | sn |
| backward | t80 øv | P7 sn → t80 øv | 135 m | 20° | sn |
