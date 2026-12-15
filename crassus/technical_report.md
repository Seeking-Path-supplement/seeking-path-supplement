# Crassus: technical report

Companion to article §§4–5. The article gives what is needed to assess the
inference; this report gives the settings, sensitivity results and local
measurements behind it. The inferential logic is set out in
`inference_record.md`, the dates in `CHRONOLOGY.md`. Results of the first model
generation were withdrawn and are not used here; `WITHDRAWN.md` lists them and
the code that belongs to them. This report explains the results and points to
their files. Installation and the order in which the scripts are run are in the
repository README.

## 1 Movement and obstruction

**Elevation.** TINITALY/1.1 at 10 m, aggregated to 50 m for regional modelling.

**Movement.** Costs are calculated on the 50 m grid from the 10 m profile of
each step, in kilometre-equivalents of flat, low, watered ground. Twenty
kilometre-equivalents represents approximately a day's march for an army with
baggage (`src/movement_profile.py`; check in `results/movement_profile_check.md`).

**Obstruction.** Measured in the direction of attack. For a traced line, the
measure takes the steep height an attacker must gain on the cheapest approach
from at least 450 m in front, together with the climb to the highest point
within 100 m behind, where defenders could stand. At 12 m or more the stretch
counts as natural wall, requiring no construction. The least climb is the
smallest total ascent, at any steepness, from 450 m in front. The cheapest
approach matters because an attacker can avoid a steep frontal slope by climbing
obliquely.

## 2 The regional scan

**Settings.** Straight lines of constant northing are tried at each kilometre of
latitude. For each line the army chooses its cheapest crossing, and the works
needed to make the cheapest remaining crossing dearer by *E* kilometre-equivalents
are measured (`src/landscape_scan.py`, `results/landscape_scan.md`).

**Variants.** Nine variants test the assumptions: the reference slope (18, 22 and
28 degrees), the former shoreline (conservative, moderate and maximal), the cost
of marsh (half and double), an impassable reservoir, and the 50 m grid alone. At
*E* = 40 the least works lie at 38.724–38.742° N in all nine, between 15.7 and
26.2 km, with 18.4 km in the base case.

**Routes north.** The cheapest route runs on the Tyrrhenian side the whole way:
the Vibo plateau, the Angitola lowland, the inner edge of the Sant'Eufemia plain,
then the coastal strip northwards. A route on the Ionian side costs 23.1
kilometre-equivalents more, wherever the line is drawn. Why the Ionian side is
dearer was not examined; the winter streams across its coastal strip are a likely
reason.

**Positions beyond the marsh.** A line north of the Sant'Eufemia marsh requires
less work at weak barrier effects, but an army stopped there turns inland or to
the Ionian side, where the opening is wide. It is therefore the dearest of
the positions around the marsh for a strong barrier.

**Regional comparison.** The same scan was extended across the Calabrian
peninsula with the army's origin at the Strait of Messina
(`src/regional_scan.py`, `results/regional_scan.md`), and shortest coast-to-coast
chords were measured for the three necks (`results/regional_chords.md`). Where
10 m data are available, using a 50 m grid changes the estimated works by 1–2 km
without changing the ranking.

## 3 The commander ensemble and the starting-band control

**Ensemble.** Thirty-five traverses have a median length of 64.4 km, with a
median 31.7 km (48%) requiring construction. Twenty reach the Ionian coast near
38.71° N, ten near 38.29° N, and five end elsewhere
(`results/seeking_path.json`, `results/seeking_ensemble.md`).

**Control.** The permitted starting stretch was displaced by −25, −12.5, 0, +12.5
and +25 km along the coast, at half-widths of 4, 12 and 36 km, with 100
traverses attempted in each of the fifteen settings (`results/displacement_control.md`).

**Pre-specified statistic.** A regression fixed before the run treated the median
landfall as a linear response to the centre of the stretch. Across the five
positions at the base half-width of 12 km its slope was 1.42, with a residual of
10.8 km: moving the stretch 44.8 km moved the median landfall 53.5 km. The
statistic was retained because it had been fixed in advance.

**Two groups.** The residual prompted examination of the individual outcomes.
The endpoints form two groups about 50 km apart. Variation within either group
is at most 8.1 km, and only 1.1 km within the northern group, despite changes of
more than 20 km in the centre of the stretch and half-widths from 4 to 36 km
(`results/displacement_decompose.md`).

## 4 The traced alignment

**Pin types.** The 114 pins classify each stretch as a ridge with a steep face in
front (T), break of slope (K), foot of a scarp (F), rim behind a ravine serving
as a natural ditch (R), pass requiring closure (P) or open ground requiring
fortification (Å). A finer path follows the pins to both coasts
(`holdout/L2_defence_pins_2026-12-09T2304.geojson`,
`holdout/L2_terrain_path_2026-12-10T1504.geojson`).

**Displacement control** (`results/defence_pins.md`).

| Line | Natural wall | Median least climb | Overlooking ground behind |
|:--|:--|:--|:--|
| Traced alignment | 49% | 28 m | 78% |
| Copies displaced 1 and 2 km to either side | 14–36% | 2–6 m | 44–62% |
| Generated lines over the same stretch | 40–59% | 3–4 m | 47–51% |

At army scale, continued to the Ionian coast, all require 22.7–23.5 km of works
for *E* = 40, with the cheapest crossing at the Angitola mouth.

**Classification against measure.** The author's classification and the numerical
measure differ locally. Between K10 and R6 only 49% of 13.3 km meets the
natural-wall threshold, including 3.3 km of open plateau between t53 and t54.
Between T62 and t79, 89% of 9.6 km qualifies (`results/corridor_chain.md`).

**Convergence sites.** At ten sites, covering 34% of the line, at least two
alignment families pass within 200 m: earlier hand-drawn lines, chains of steep
ground and commander traverses (`results/convergence.md`). Two of the sites lie
on the reconstructed late Roman road from Hipponion to Scolacium.

**Branches and detours.** At the Serre gate, five variants cross 2–3 km of open
ground. Detours around valley heads are 1.4–5.1 times the lengths of direct
crossings and become economical only if construction across the valleys costs
1.4–5 times more per kilometre. A third option, a closure at a narrowing up the
valley, was not computed (`results/valley_detours.md`).

**West end.** The traced line, two generated alignments and the cheapest crossing
meet at the Angitola mouth, where movement can be closed on firm ground ahead of
the Sant'Eufemia marsh. Alternatives follow the marsh's inland edge or a position
around Vibo, approximately 14 km south-west on the attacker's side.

**East end.** The traced and generated lines reach Soverato below a forward
height of 52 m, some 580 m from the reconstructed ancient shore, which any ending
here must keep inside. A second branch follows the ridge behind it
(`holdout/L2_east_end_alternative_2026-12-12T1132.geojson`). The commander
landfalls and the shortest regional chord reach the coast 1–4 km farther north,
near Montepaone.

## 5 Length

| Measure | Length |
|:--|:--|
| Pins, first to last (median spacing 264 m) | 37.4 km |
| Finer path over the same stretch (points about 70 m apart) | 40.1 km |
| Corridor from coast to coast, along the pins with the end sectors | 42.6 km |
| Finer path from coast to coast | 45.3 km |
| Finer path with the shorter plausible detours | about 47.5 km |
| Finer path with every computed detour | 56.7 km |

Relief adds 1.3–1.5%. Two of the computed detours are 3.5 and 5.1 times their
direct crossings, so the last figure is an upper limit and not a plausible
course. The comparison band was specified in advance at 53.3–57.7 km.

## 6 Search sites

1. **The Angitola mouth.** The traced and generated alignments and the cheapest
   crossing converge on open lowland near the road from Regium to Capua. A work
   extending towards the ancient shore would support a constructed western
   closure. A well-supported absence would favour relying on the wetland,
   affecting the western termination rather than the regional hypothesis.
2. **The Serre gate.** Approximately 3 km of open ground interrupts natural
   obstacles where several alignment families converge and an attacker descends
   towards the barrier. Construction was required to close this passage; an
   adequately investigated absence, where preservation permits detection, would
   challenge the proposed course through the Serre.
3. **Soverato and the forward height.** The terrain-following line crosses an
   open coastal terrace beneath the forward height. A closure across the terrace,
   possibly associated with a position on the height, is expected, although
   modern development complicates detection.
4. **The coastal hills at 38.69–38.72° N.** The commander landfalls and the
   shortest regional chord favour an ending north of Soverato. Comparable
   investigations of both coastal endings could distinguish the straight-line and
   terrain-following alternatives through the location of associated works.
5. **River pass P5.** The pass crosses the reconstructed late Roman
   Hipponion–Scolacium road within terrain that already obstructs movement. A
   work would indicate local control of passage; its absence would carry little
   weight against the wider corridor.

Attribution would also have to consider other Roman military activity in the
area, and distinguish a peninsula-wide system from works around an enclosure, a
road or a settlement.

## 7 The road from Regium to Capua

The Lapis Pollae (CIL I² 638) attests the route and its stations; the course
between them is reconstructed partly from later itineraries and from terrain.
South of Terina, 81% of that reconstruction lies within 5 kilometre-equivalents
of the scan's least-cost route. The scan did not produce this agreement, but
ancient and reconstructed routes favour similar terrain for similar reasons, so
it indicates geographical coherence rather than independent confirmation.
