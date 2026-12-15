# Drawn lines measured as barriers

Produced by `compare_lines.py`; method in its docstring. Same cost model as the landscape scan, base case. Works in km along the line as drawn, for barrier effect E in km-equivalent; 20 is about a day's march.

Cheapest route from the toe to the northern edge: 171.3 km-equivalent.

## The scan's best straight lines, for reference

| E | least works | at |
|---|---|---|
| 5 | 1.7 km | 38.787 N |
| 10 | 3.0 km | 38.985 N |
| 20 | 5.9 km | 38.985 N |
| 40 | 18.4 km | 38.733 N |

## Drawn lines

`same row` is the scan's straight line through the grid row of the drawn line's cheapest crossing. Openings at E = 40 are given by longitude, with their length along the line and how much dearer crossing there is than at the line's cheapest crossing.

| line | length | cheapest crossing | works 5 | works 10 | works 20 | works 40 | same row: works 10 / 20 / 40 | openings at E = 40 |
|---|---|---|---|---|---|---|---|---|
| line2 | 59.2 km | 38.642 N 16.179 E | 9.9 | 19.5 | 28.5 | 42.0 | 38.634 N: 15.9 / 23.6 / 45.4 | 16.10-16.33 E (33.5 km, +0), 16.47-16.56 E (8.5 km, +23) |
| sketch_plus_line2_east | 41.9 km | 38.697 N 16.205 E | 9.0 | 11.8 | 15.6 | 28.2 | 38.688 N: 13.3 / 22.6 / 40.9 | 16.15-16.35 E (19.7 km, +0), 16.47-16.56 E (8.5 km, +23) |
| line2_shift_+1km | 59.1 km | 38.649 N 16.190 E | 8.3 | 18.2 | 28.2 | 40.8 | 38.643 N: 17.4 / 24.7 / 45.2 | 16.10-16.33 E (32.5 km, +0), 16.47-16.55 E (8.3 km, +23) |
| line2_shift_+2km | 59.1 km | 38.655 N 16.207 E | 10.4 | 17.1 | 27.8 | 39.0 | 38.643 N: 17.4 / 24.7 / 45.2 | 16.10-16.33 E (31.5 km, +0), 16.47-16.55 E (7.5 km, +23) |
| line2_shift_-1km | 60.2 km | 38.624 N 16.160 E | 8.0 | 24.2 | 28.5 | 40.5 | 38.616 N: 16.4 / 22.9 / 44.9 | 16.10-16.33 E (34.2 km, +0), 16.48-16.55 E (6.3 km, +23) |
| line2_shift_-2km | 61.2 km | 38.619 N 16.154 E | 8.3 | 24.3 | 29.4 | 40.1 | 38.607 N: 16.4 / 23.6 / 44.9 | 16.10-16.32 E (34.5 km, +0), 16.49-16.55 E (5.5 km, +23) |

### By part

`least excess` is how much dearer the cheapest crossing of the part is than the line's cheapest crossing.

| line | part | length | works 5 | works 10 | works 20 | works 40 | least excess |
|---|---|---|---|---|---|---|---|
| line2 | east | 19.2 km | 0.0 | 0.0 | 0.0 | 8.5 | +23.1 |
| line2 | west_and_middle | 40.1 km | 9.9 | 19.5 | 28.5 | 33.5 | +0.0 |
| sketch_plus_line2_east | line2_east | 15.4 km | 0.0 | 0.0 | 0.0 | 8.5 | +23.1 |
| sketch_plus_line2_east | sketch | 26.5 km | 9.0 | 11.8 | 15.6 | 19.7 | +0.0 |
| line2_shift_+1km | east | 19.2 km | 0.0 | 0.0 | 0.0 | 8.3 |  |
| line2_shift_+1km | west_and_middle | 39.9 km | 8.3 | 18.2 | 28.2 | 32.5 |  |
| line2_shift_+2km | east | 19.2 km | 0.0 | 0.0 | 0.0 | 7.5 |  |
| line2_shift_+2km | west_and_middle | 39.9 km | 10.4 | 17.1 | 27.8 | 31.5 |  |
| line2_shift_-1km | east | 19.2 km | 0.0 | 0.0 | 0.0 | 6.3 |  |
| line2_shift_-1km | west_and_middle | 41.1 km | 8.0 | 24.2 | 28.5 | 34.2 |  |
| line2_shift_-2km | east | 19.2 km | 0.0 | 0.0 | 0.0 | 5.5 |  |
| line2_shift_-2km | west_and_middle | 42.1 km | 8.3 | 24.3 | 29.4 | 34.5 |  |

The sketch's last vertex is 1.22 km from the nearest vertex of the eastern third; the join skips the first 3.8 km of the third. Share of the sketch within 200 m of a traverse: S14 59%, S07 19%, S23 14%, S32 13%, S21 9%. Of line 2: S22 10%.

## Traverses, inside the 10 m model

| id | length | dug (own measure) | extended | cheapest crossing | works 5 | works 10 | works 20 | works 40 | openings at E = 40 |
|---|---|---|---|---|---|---|---|---|---|
| S01 | 40.0 km | 15.1 km | 0.0 km | 38.757 N 16.228 E | 5.9 | 9.2 | 13.4 | 22.4 | 16.19-16.35 E (17.7 km, +0), 16.49-16.53 E (4.7 km, +23) |
| S02 | 41.0 km | 15.1 km | 0.3 km | 38.761 N 16.225 E | 4.8 | 8.8 | 13.8 | 23.1 | 16.20-16.35 E (18.5 km, +0), 16.49-16.53 E (4.5 km, +23) |
| S03 | 41.4 km | 16.7 km | 0.0 km | 38.771 N 16.219 E | 3.4 | 9.6 | 15.1 | 23.1 | 16.20-16.35 E (18.7 km, +0), 16.49-16.53 E (4.3 km, +23) |
| S04 | 41.1 km | 17.0 km | 0.0 km | 38.752 N 16.230 E | 7.8 | 10.3 | 13.8 | 25.1 | 16.19-16.34 E (17.9 km, +0), 16.47-16.54 E (7.2 km, +23) |
| S05 | 42.6 km | 17.2 km | 0.4 km | 38.757 N 16.228 E | 5.4 | 9.5 | 12.9 | 28.2 | 16.19-16.36 E (18.8 km, +0), 16.47-16.55 E (9.4 km, +23) |
| S06 | 38.2 km | 18.6 km | 0.0 km | 38.776 N 16.218 E | 2.9 | 8.1 | 12.5 | 22.3 | 16.21-16.36 E (17.7 km, +0), 16.49-16.53 E (4.6 km, +23) |
| S08 | 41.6 km | 20.8 km | 0.0 km | 38.729 N 16.226 E | 10.6 | 12.4 | 15.3 | 24.6 | 16.15-16.34 E (20.1 km, +0), 16.34-16.34 E (0.1 km, +40), 16.49-16.53 E (4.5 km, +23) |
| S09 | 40.9 km | 21.3 km | 0.0 km | 38.723 N 16.221 E | 10.5 | 12.1 | 14.3 | 25.3 | 16.15-16.34 E (18.6 km, +0), 16.47-16.53 E (6.7 km, +23) |
| S10 | 48.3 km | 22.5 km | 0.0 km | 38.750 N 16.229 E | 6.6 | 9.2 | 17.0 | 29.0 | 16.19-16.36 E (22.9 km, +0), 16.36-16.35 E (0.6 km, +40), 16.49-16.53 E (5.4 km, +23) |
| S11 | 41.1 km | 22.8 km | 0.0 km | 38.723 N 16.221 E | 11.1 | 13.2 | 15.4 | 24.3 | 16.15-16.34 E (19.6 km, +0), 16.49-16.53 E (4.7 km, +23) |
| S12 | 53.0 km | 25.2 km | 0.1 km | 38.739 N 16.202 E | 14.2 | 22.3 | 26.0 | 38.6 | 16.17-16.35 E (31.4 km, +0), 16.47-16.53 E (7.2 km, +21) |
| S14 | 75.3 km | 27.9 km | 2.4 km | 38.698 N 16.204 E | 12.2 | 15.6 | 24.8 | 41.1 | 16.10-16.34 E (30.1 km, +0), 16.48-16.53 E (11.0 km, +23) |
| S15 | 48.1 km | 29.2 km | 0.1 km | 38.773 N 16.218 E | 3.1 | 8.8 | 12.8 | 23.0 | 16.21-16.35 E (17.9 km, +0), 16.49-16.53 E (5.1 km, +23) |
| S16 | 59.0 km | 30.9 km | 0.1 km | 38.718 N 16.218 E | 13.2 | 16.4 | 19.9 | 28.9 | 16.11-16.34 E (24.4 km, +0), 16.49-16.53 E (4.5 km, +23) |
| S19 | 77.6 km | 32.0 km | 0.5 km | 38.752 N 16.230 E | 10.4 | 13.0 | 19.6 | 38.8 | 16.15-16.33 E (18.5 km, +0), 16.32-16.33 E (0.2 km, +39), 16.34-16.32 E (12.2 km, +11), 16.47-16.54 E (7.9 km, +23) |
| S21 | 64.8 km | 33.3 km | 0.0 km | 38.723 N 16.221 E | 13.9 | 16.5 | 19.4 | 29.9 | 16.12-16.34 E (23.8 km, +0), 16.47-16.54 E (6.0 km, +23) |
| S23 | 69.0 km | 34.0 km | 0.2 km | 38.710 N 16.213 E | 12.7 | 15.8 | 27.8 | 55.6 | 15.94-16.34 E (46.7 km, +0), 16.46-16.54 E (8.9 km, +23) |
| S32 | 61.6 km | 41.0 km | 0.0 km | 38.719 N 16.218 E | 12.1 | 15.7 | 21.5 | 33.5 | 16.10-16.34 E (26.2 km, +0), 16.47-16.53 E (7.2 km, +23) |

## Traverses, south, 50 m only

Outside the 10 m model, priced from 50 m elevation alone; comparable with the lines above only roughly.

| id | length | dug (own measure) | extended | cheapest crossing | works 5 | works 10 | works 20 | works 40 | openings at E = 40 |
|---|---|---|---|---|---|---|---|---|---|
| S17 | 78.7 km | 31.3 km | 0.0 km | 38.531 N 16.057 E | 6.1 | 15.0 | 30.8 | 55.2 | 15.86-15.88 E (1.4 km, +38), 15.89-15.89 E (0.6 km, +40), 15.90-15.90 E (0.1 km, +40), 15.90-16.20 E (45.8 km, +0), 16.29-16.34 E (7.3 km, +23) |
| S18 | 76.8 km | 31.7 km | 0.0 km | 38.536 N 16.058 E | 6.5 | 12.1 | 26.8 | 52.2 | 15.85-15.87 E (2.0 km, +38), 15.90-15.90 E (0.1 km, +40), 15.90-16.20 E (42.4 km, +0), 16.29-16.33 E (7.7 km, +23) |
| S20 | 80.6 km | 33.1 km | 0.2 km | 38.529 N 16.057 E | 5.4 | 13.5 | 26.2 | 53.3 | 15.85-15.87 E (2.1 km, +38), 15.90-15.90 E (0.2 km, +40), 15.90-16.20 E (42.6 km, +0), 16.30-16.34 E (8.4 km, +23) |
| S22 | 101.6 km | 33.3 km | 0.5 km | 38.619 N 16.154 E | 10.7 | 23.3 | 42.8 | 61.4 | 16.06-16.33 E (51.5 km, +0), 16.48-16.55 E (9.9 km, +23) |
| S25 | 74.5 km | 35.6 km | 0.1 km | 38.522 N 16.056 E | 5.1 | 13.8 | 30.0 | 52.4 | 15.87-15.88 E (1.5 km, +38), 15.89-15.89 E (1.1 km, +40), 15.90-16.16 E (42.0 km, +0), 15.90-15.90 E (0.4 km, +40), 16.26-16.32 E (7.4 km, +23) |
| S26 | 94.9 km | 36.5 km | 0.4 km | 38.545 N 16.064 E | 7.8 | 20.2 | 35.9 | 62.5 | 15.85-15.87 E (2.0 km, +38), 15.90-15.90 E (0.1 km, +40), 15.90-16.20 E (50.4 km, +0), 16.33-16.38 E (9.9 km, +23) |
| S27 | 70.0 km | 38.5 km | 0.0 km | 38.484 N 16.029 E | 9.7 | 16.7 | 28.2 | 54.0 | 15.83-15.86 E (3.7 km, +38), 15.87-16.15 E (41.8 km, +0), 16.26-16.32 E (8.5 km, +23) |
| S28 | 87.1 km | 38.6 km | 0.2 km | 38.512 N 16.048 E | 7.3 | 12.4 | 26.1 | 52.4 | 15.86-15.87 E (1.3 km, +38), 15.87-15.87 E (0.1 km, +40), 15.88-16.20 E (43.3 km, +0), 16.29-16.35 E (7.6 km, +23) |
| S29 | 65.0 km | 38.9 km | 0.4 km | 38.480 N 16.028 E | 9.7 | 16.2 | 26.4 | 43.6 | 15.90-16.15 E (35.7 km, +0), 16.26-16.31 E (7.8 km, +23) |
| S30 | 74.2 km | 39.2 km | 0.0 km | 38.493 N 16.030 E | 9.7 | 15.0 | 27.9 | 54.5 | 15.85-15.87 E (2.8 km, +38), 15.87-15.87 E (0.1 km, +40), 15.87-16.16 E (43.4 km, +0), 16.26-16.32 E (8.2 km, +23) |
| S31 | 64.3 km | 39.9 km | 0.3 km | 38.468 N 16.026 E | 10.9 | 18.1 | 22.9 | 39.8 | 15.94-16.15 E (30.0 km, +0), 16.25-16.26 E (1.5 km, +40), 16.27-16.32 E (8.3 km, +23) |
| S33 | 132.2 km | 47.4 km | 0.4 km | 38.686 N 16.204 E | 18.0 | 29.8 | 59.7 | 111.3 | 15.85-15.87 E (2.2 km, +38), 15.90-16.34 E (101.3 km, +0), 16.47-16.54 E (7.8 km, +23) |

## Traverses, not coast to coast

These do not reach the sea at both ends within 3 km, so their numbers measure the extension rather than the traverse.

| id | length | dug (own measure) | extended | cheapest crossing | works 5 | works 10 | works 20 | works 40 | openings at E = 40 |
|---|---|---|---|---|---|---|---|---|---|
| S07 | 48.6 km | 19.6 km | 15.8 km | 38.732 N 16.228 E | 13.9 | 15.6 | 18.1 | 28.3 | 16.15-16.34 E (23.6 km, +0), 16.48-16.53 E (4.7 km, +23) |
| S13 | 72.7 km | 27.4 km | 22.0 km | leaves a way round, +23.1 | | | | | |
| S24 | 95.8 km | 34.8 km | 7.6 km | leaves a way round, +0.0 | | | | | |
| S34 | 141.3 km | 79.9 km | 7.5 km | leaves a way round, +0.0 | | | | | |
| S35 | 222.4 km | 89.8 km | 10.9 km | 38.573 N 16.161 E | 14.3 | 82.7 | 158.7 | 183.0 | 15.84-16.23 E (176.3 km, +0), 16.36-16.39 E (6.7 km, +21) |

## Ancient roads across the isthmus

The via ab Regio ad Capuam existed before 71 BC: the Lapis Pollae (CIL I2 638 = ILLRP 454) dates it to 153-128 BC whoever its builder was, and gives Consentia-Valentia as 57 miles, the same as the imperial itineraries. Its course across the isthmus is reconstruction from the itineraries (3rd-4th c. AD). The only Republican evidence in the area is the milestone CCLX of T. Annius, found in place beside a paved stretch north-east of Vibo. The lines are the Barrington Atlas courses (map 46) as digitised in the Itiner-e dataset, all marked Conjectured. Points marked 'placed from description' were located from the author's wording, not surveyed.

Corridor excess: how much dearer than the best route a route through the point is, in km-equivalent. `within` is the least excess inside the point's stated uncertainty.

| point | lat | lon | basis | uncertainty | excess | within |
|---|---|---|---|---|---|---|
| Vibona / Valentia | 38.6756 | 16.0976 | city; secure | 0.5 km | 8.6 | 8.5 |
| Milestone CCLX, T. Annius (Republican, in place, beside paved road) | 38.7000 | 16.1600 | physical, Republican; placed from description (Contrada Vaccarizzu, S. Onofrio), 4 miles before Valentia | 2.0 km | 1.7 | 1.3 |
| Ad fluvium Angitulam (Taliano Grasso) | 38.7250 | 16.1900 | itinerary distance and reconstruction; placed from description (between Casa Tabaccaro and Fontana Mantania) | 3.0 km | 2.0 | 0.0 |
| Rocca Angitola: the road climbs here after crossing the Angitola below Monte Marello (Taliano Grasso) | 38.7460 | 16.2225 | reconstruction; place from OSM | 1.0 km | 2.3 | 0.0 |
| Acconia baths, by the road (Annicia?) | 38.8382 | 16.2746 | physical, imperial (1st-2nd c. AD) | 1.0 km | 0.9 | 0.0 |
| Ad Turres (Turrazzo / Palazzo, lower Amato) | 38.8800 | 16.2700 | itinerary distance only; placed from description | 4.0 km | 0.6 | 0.0 |
| Aque Ange (Terravecchia, near Terina) | 38.9400 | 16.2350 | Tabula distance only; placed from description | 5.0 km | 0.5 | 0.0 |
| Ad Sabatum fl. (near Martirano) | 39.0850 | 16.2400 | itinerary distance; placed from description | 4.0 km | 22.9 | 19.3 |

### Courses

Share of each course, by length, where the corridor excess is below a level, and the share in the paleo marsh or sea (scenario 'moderate'). `isthmus` is the part south of 38.95 N (Terina): north of it the road climbs towards Consentia, while the model's army goes on along the coast to the northern edge, so the two have different goals.

| course | part | length | below 2 | below 5 | below 10 | below 20 | in marsh | in sea |
|---|---|---|---|---|---|---|---|---|
| via ab Regio ad Capuam, Vibo to the Savuto | all | 59.8 km | 34% | 56% | 72% | 75% | 7% | 4% |
| via ab Regio ad Capuam, Vibo to the Savuto | isthmus | 40.7 km | 51% | 81% | 100% | 100% | 11% | 6% |
| Hipponion-Scolacium, Tabula Peutingeriana | all | 52.0 km | 16% | 33% | 41% | 47% | 0% | 0% |
| Hipponion-Scolacium, Tabula Peutingeriana | isthmus | 52.0 km | 16% | 33% | 41% | 47% | 0% | 0% |
| Scolacium-Ad Turres | all | 42.0 km | 2% | 7% | 13% | 24% | 0% | 0% |
| Scolacium-Ad Turres | isthmus | 42.0 km | 2% | 7% | 13% | 24% | 0% | 0% |
| Tyrrhenian coastal road, Tabula Peutingeriana | all | 19.5 km | 95% | 100% | 100% | 100% | 39% | 14% |
| Tyrrhenian coastal road, Tabula Peutingeriana | isthmus | 6.7 km | 100% | 100% | 100% | 100% | 25% | 1% |

### Where the courses cross the measured lines

For a drawn line: how much dearer crossing that line is where the road crosses it than at its cheapest crossing. Below 40, the road passes through an opening that needs works for E = 40. For the scan's line: whether the road passes through one of its openings at E = 40. A course that runs along a line crosses it many times; the range is given.

| course | line | crossings | first at | dearer than cheapest crossing |
|---|---|---|---|---|
| via ab Regio ad Capuam, Vibo to the Savuto | sketch_plus_line2_east | 1 | 38.7238 N 16.1542 E | +3.1 |
| via ab Regio ad Capuam, Vibo to the Savuto | S06 | 1 | 38.7750 N 16.2106 E | in the sea |
| via ab Regio ad Capuam, Vibo to the Savuto | S01 | 1 | 38.7593 N 16.2027 E | +3.1 |
| via ab Regio ad Capuam, Vibo to the Savuto | S15 | 1 | 38.7734 N 16.2138 E | +1.5 |
| via ab Regio ad Capuam, Vibo to the Savuto | scan 38.733 N | 1 | 38.7428 N 16.1860 E | in the opening 16.18-16.34 E |
| Hipponion-Scolacium, Tabula Peutingeriana | sketch_plus_line2_east | 1 | 38.7021 N 16.1915 E | +1.3 |
| Hipponion-Scolacium, Tabula Peutingeriana | S06 | 1 | 38.7530 N 16.3951 E | +59.0 |
| Hipponion-Scolacium, Tabula Peutingeriana | S01 | 11 | 38.7401 N 16.2722 E | +7.5 to +11.8 |
| Hipponion-Scolacium, Tabula Peutingeriana | S15 | 1 | 38.7514 N 16.3026 E | +17.1 |
| Hipponion-Scolacium, Tabula Peutingeriana | scan 38.733 N | 1 | 38.7379 N 16.2645 E | in the opening 16.18-16.34 E |
