# Svolder: technical report

Companion to article §6. The article gives what is needed to assess the
inference; this report gives the parameters, measurements, distances and
archives behind it. The order in which criteria and candidates entered the
enquiry is set out in `inference_record.md`. Data sources are described in
`data/README.md`.

## 1 The search for the form

**Area.** The coast from Rostock to Usedom. Øresund was examined separately
because Adam of Bremen places the battle there.

**Online search.** Once the criterion had been formulated in full, an online
search was made for coastal landforms matching the proposed shape and visible
from the sea, irrespective of earlier proposals. It yielded several candidates.
The full list is not preserved in the working log.

**Assessment by eye.** The candidates were assessed as seen from the sea, in
three-dimensional views and photographs, and Zickersche Berge was judged the most
distinct. This is one observation: the eye that found the candidate also compared
it with the others.

**Computational attempt, abandoned.** After the candidate was known, height and
prominence were measured on a bare-earth terrain model (`src/knolls2.py`,
`src/bodies.py`, `src/rank.py`, `src/rank2.py`). Height cannot represent a mass
swelling from its surroundings, and fixed thresholds risk excluding forms that
look swollen or admitting forms without character. The measurements are withdrawn
as evidence, including those that favoured Zicker, and the comparison remained
visual.

**Viewpoint.** The criterion set before the search was a landmark named and used
from the sea (`inference_record.md`, steps 7 and 16). The direction was not
stated then; it follows when the criterion is applied to Mönchgut, which ships
from Scandinavia on the outer lead meet from the north, beyond Göhren. Danish
fleets on the inner lead came from the west.

**Views from the sea, made after the candidate was known** (`src/fig_zicker_sea.py`).
True perspective from the 5 m terrain model, eye 4 m above the sea, earth
curvature and refraction included, bare ground and present-day coast.

| View | Position (EPSG:25833) | To the shore | To Zickersche Berge, nearest | To Klein Zicker, summit |
|:--|:--|:--|:--|:--|
| (a) north-east | 418300, 6019600 | 0.9 km | 3.4 km | 5.1 km |
| (b) east | 418000, 6017700 | 1.6 km | 2.6 km | 3.7 km |
| (c) south-east | 417900, 6015700 | 1.3 km | 3.2 km | 3.2 km |

From the north-east Zickersche Berge stands as one rounded mass with Klein
Zicker beside it. From the east and south-east the larger massif is longer and
less regular, while Klein Zicker keeps its rounded form. At 3 km from the shore
the forms are small; at 0.4 km the beach and dunes fill the foreground. The
article shows the vertical scale doubled; the same views without exaggeration are
in `results/zicker_from_sea_true_scale.png`.

**Dome area, measured after the candidate was known** (`src/domes.py`,
`src/tab.py`). Share of coastal land in dome form:

| Place | Share |
|:--|:--|
| Granitz | 5.5% |
| Zickersche Berge | 5.0% |
| Jasmund | 4.8% |
| Ralswiek | 4.6% |
| Göhren | 3.7% |
| Dornbusch (Hiddensee) | 2.6% |
| West of Hiddensee | at most 0.9% |

The figures give the extent of rounded terrain and delimit it to eastern Rügen.
They do not capture the distinction that mattered in the search: a distinctive
silhouette from the sea. Granitz and Jasmund have as much rounded ground, but as
forested massifs, not as smooth, freestanding domes above low coastal land. The
measure therefore neither ranks the candidates on the property sought nor
confirms the identification.

## 2 The concealment test

**Question.** Could a fleet lie hidden while a lookout watched ships passing
outside? The requirement was set before Mönchgut was a candidate; the parameters
were set afterwards.

**Parameters** (`src/ambush.py`, `src/kz_cover.py`). Present-day bare-earth
terrain at 40 m, with earth curvature and refraction. Observer on an approaching
ship, eye 4 m above the sea. Hull 2 m high with the mast lowered, and 12 m with
the mast raised. Lookout on the highest ground near the harbour, eye 2 m, looking
for a sail 10 m high.

**Cover south-west of Klein Zicker** (summit 38 m), seen from ships 5–20 km out:

| Olaf approaches from | Hull hidden, mast lowered | Mast hidden |
|:--|:--|:--|
| north to north-east (0–45°) | 100% | 91–100% |
| east-north-east (60–75°) | 100% | 56–76% |
| east (90–105°) | 100% | 31–59% |
| east-south-east (120°) | 100% | 48% |
| south-east (135°) | 68% | 1% |
| south (150–180°) | 0–39% | 0–19% |

**Zicker See.** Hulls are 87–100% hidden in all tested directions. Raised masts
are visible from the east.

**Lookout.** Sails can be seen at 25–30 km from the summit of Klein Zicker.

**Other places.**

| Place | Result |
|:--|:--|
| Hiddensee (behind Dornbusch) and Barhöft | passed |
| Greifswalder Oie and Ruden | failed: only 52–55% of hulls hidden |
| Dänholm | not tested, since no outcome could change its standing |

**Limits.** The terrain and shoreline are today's. Vegetation is not modelled.
The test shows that concealment was possible, not that it happened.

## 3 Routes and timing

| Party | Approach | Basis |
|:--|:--|:--|
| Swedes and Eiríkr | from the north; Ystad lies about 125 km due north of Klein Zicker | skaldic verse |
| Danes | from the west by the inner lead, about 130 km from Grønsund | the lead is documented for Danish fleets from the 1160s to the 1180s |
| Olaf | from Wendland; Kołobrzeg lies about 123 km due east, the Dziwna about halfway | Oddr names Jómsborg; Kołobrzeg is an inference |

**Daylight.** Oddr dates the battle to 10 or 11 September. Light then lasts from
about 5.40 to 18.20, solar time. A lengthy battle decided before sunset must
begin around midday.

**Olaf's last stop.** From Kołobrzeg to the mouth at Thiessow is 60–65 nautical
miles, 10–16 hours at 4–6 knots. From the Dziwna, the seaway to Jómsborg, it is
36–37 nautical miles, 6–9 hours. A lengthy battle decided before sunset therefore
places his last stop at the Dziwna or nearer. The result depends on speed, wind
and the reading of Oddr's account, and is not used in the article.

**Capacity.** Swedish officers in 1806 assessed the Zicker See as capable of
holding 300–400 ships (Sparre, 1806). The anchorage south-west of Klein Zicker
has room for an outpost only; it is 3.0–3.6 m deep today and 3.4 km from the
sound south of Thiessow.

## 4 The sill and the seabed

**Present form** (`src/terskel.py`; Dwars, 1958, p. 9). Between Thiessow and
Ruden lies a sill at 1.5–4 m, steepest on the inner side. Inside it a trough of
at least 8 m runs continuously from west of Ruden to south-west of Klein Zicker,
reaching 10.7 m.

**Earlier evidence.** A sailing book of 1669 gives 11 feet over the sill and 5–6
fathoms inside. Sixteenth-century chronicles let Ruden be joined to Rügen until
a storm flood in 1304. Dwars rejects a land connection but allows that the
sandbanks may have stood higher and partly dry. A charter of 1254 names only two
entrances, Gellen and Ruden. None of this establishes when a channel south of
Thiessow opened or filled.

**The prediction.** If *Svǫlðrar mynni* was this entrance, a narrow navigable
channel crossed the sill around AD 1000 and is now filled.

**Archives to consult first.** Pipelines and cables cross the sill. The blockship
barrier of 1715, near the Landtief channel, was surveyed for Nord Stream (Auer,
2021), and the wreck Mönchgut Fpl. 46 was raised in 2023 (Trident Archäologie,
2023). Sediment profiles, side-scan sonar and magnetometer data should exist with
the state heritage office and the developers. The published survey reports no
Viking Age finds.

**Other expected traces.**

| Level | What | Where | Preservation |
|:--|:--|:--|:--|
| 2 | a buried, narrow channel through the sill | south of Thiessow, towards Ruden | filled and covered by sand |
| 3 | weapons, anchors, ballast | waters south-east of the proposed mouth, 2.5–9 m | the barrier of 1715 survives under stones at 3.5 m |
| 3 | landing traces, posts and hearths of about 1000 | west and south-west side of Klein Zicker, shore of the Zicker See | little built over, but the coast is eroding |

Few wrecks are expected, since the sources describe the ships as cleared and
taken, not sunk.

## 5 Earlier proposals and the later names

**Ruden.** Proposed by N. M. Petersen in 1837, partly on the possibility that
coastal change had altered the geography (cited in Jónsson, 1912).

**Mohr (2018)** favours the Greifswalder Bodden, with Vilm as the holm and the
entrance between Mönchgut and Ruden closing the trap.

**Aßmann (1955)** proposes Dänholm in the Strelasund. It fits elements of
*Knýtlinga saga* but leaves difficulties with the hidden fleet, the transition
from open water to an inshore approach, the larger ships' manoeuvre and Oddr's
outer lead.

**After 1168.** Danish fleets are described as going to Svǫlðr in 1160 and 1166
but to *Tíkarey* in 1184. By 1360 the wider land bore the name Mönchgut, the
monks' estate. Hiddensee also came under Cistercian ownership, so the loss of the
name does not separate the two.
