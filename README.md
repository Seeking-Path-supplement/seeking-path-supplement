# Seeking Path: supplementary code and records

Supplementary material for the article *Seeking Path: hypothesis prospecting and
inferential accounting in computational landscape archaeology*.

The repository holds code, results and records of the sequence and inferential
logic of two investigations: Crassus (article §§4–5) and Svolder (article §6).
For each, a record shows which premises carried which conclusions, how the tests
were used, and where the standing of a premise or a result changed. The Rhodes
example (§2.1) is presented through closed-form geometry and has no code.

## Contents

| Path | What it holds |
|:--|:--|
| `crassus/inference_record.md` | Premises and their roles, the sequence of inferential decisions, the tests and their functions, dependencies, changes of role, and the three levels of the reconstruction. |
| `crassus/technical_report.md` | Settings, sensitivity results and local measurements behind article §§4–5. |
| `crassus/src/` | Analysis scripts. Every parameter is declared once in `src/config.py`. |
| `crassus/PREREGISTRATION.md` | Study design frozen before the first model run (11 August 2026). |
| `crassus/FREEZE_phase2.md` | Phase-2 freeze before the 10 m pass (12 August 2026). |
| `crassus/CHRONOLOGY.md` | Dated sequence of the analyses and the decisions that shaped them, with the source of each date. |
| `crassus/WITHDRAWN.md` | What was withdrawn, why, and what was retained. |
| `crassus/holdout/` | Hand-drawn lines, pinned alignments and other material kept outside the specified model runs, with dated file names. The screenshot from which one sketch was digitised is not included, as its imagery is third-party. |
| `crassus/results/` | Result tables (`.md`), full outputs (`.json`), figures and KML files. |
| `crassus/README.md` | The study description written at preregistration (11 August 2026), kept as written. |
| `svolder/inference_record.md` | Sequence of the Svolder enquiry: when each criterion was set relative to the candidate, the roles of the premises, the search, the three levels, dependencies and changes of role. |
| `svolder/technical_report.md` | Parameters, measurements, distances and archives behind article §6. |
| `svolder/src/` | Analysis and figure scripts. |
| `svolder/results/` | Derived outputs: sea mask and distance to the sea (`mask40.npz`), knolls (`knolls.json`), dome patches (`domes.npz`), skyline domes (`skyline.npy`), and Figs. 5 and 6 of the article. |

## Where the Crassus results come from

| Article | Analysis | Scripts | Results |
|:--|:--|:--|:--|
| §4.2, §7.3 | Separation of withheld evidence from specified runs | `holdout_register.py`, `guard.py`, `validate_holdout.py` | `holdout/`, `PREREGISTRATION.md`, `FREEZE_phase2.md`, `CHRONOLOGY.md` |
| §5.1 | Movement costs and directional obstruction | `config.py`, `costs.py`, `movement_profile.py`, `barrier_chain.py` | `movement_profile_check.md` |
| §5.1 | Withdrawn directionless incision measure and dependent results | `terrain.py`, `costs.py`, `mincut.py`, `run_model.py`, `compare_candidates.py`, `breach_test.py` | `WITHDRAWN.md` |
| §5.2, Table 3 | Regional scan and regional chords | `landscape_scan.py`, `regional_scan.py` | `landscape_scan.md`, `regional_scan.md`, `regional_chords.md` |
| §5.3 | Commander ensemble | `seeking_path.py` | `seeking_path.json`, `seeking_ensemble.md` |
| §5.3 | Starting-band control | `displacement_control.py`, `displacement_decompose.py` | `displacement_control.md`, `displacement_decompose.md` |
| §5.4 | Traced alignment, pins and displaced copies | `defence_pins.py` | `defence_pins.md`, `holdout/L2_*` |
| §5.4 | Corridor classes, convergence, valley detours, endpoints | `corridor_chain.py`, `convergence.py`, `valley_detours.py`, `water_access.py`, `west_chains.py`, `serre_chains.py` | the `.md` files of the same names |
| §5.5 | Length against 300 stadia | `compare_lines.py`, `validate_holdout.py` | `line_comparison.md` |
| §5.6, Fig. 2 | Regional position, corridor and search sites | `make_fig2_corridor.py` | `docs/fig/fig2_corridor.png` |

Scripts are in `crassus/src/`, results in `crassus/results/` unless a path is
given. Pin names and descriptions are kept as the author recorded them.

## Where the Svolder results come from

| Article | Analysis | Scripts | Results |
|:--|:--|:--|:--|
| §6.2 | Name parallels in Norway (Svolnos, Svolvær and others) | `svolsheet.py`, `svolsheet2.py`, `svull.py`, `svtown.py`, `clust.py`, `pano.py` | |
| §6.3 | Later attempt by height and prominence, abandoned | `knolls2.py`, `bodies.py`, `rank.py`, `rank2.py` | `knolls.json` |
| §6.3 | Three-dimensional views of the candidates | `panels.py`, `isl.py` | |
| §6.3 | Dome area as a share of coastal land | `domes.py`, `tab.py` | `domes.npz`, `skyline.npy` |
| §6.4 | Sill between Thiessow and Ruden | `terskel.py` | |
| §6.4 | Concealment test and cover behind Klein Zicker | `ambush.py`, `kz.py`, `kz_cover.py`, `inlet.py`, `inlets.py` | |
| §6.4 | The two leads around Rügen | `ledene.py` | |
| §6.3, Fig. 5 | Views of Zicker from the sea | `fetch_moenchgut.py`, `mg_mosaic.py`, `view_from_sea.py`, `fig_zicker_sea.py` | `zicker_from_sea_vertical_x2.png` (as in the article), `zicker_from_sea_true_scale.png` (control without exaggeration) |
| Fig. 6 | Three geographical levels | `three_levels_en.py` | `three_levels_en.png` |

Scripts are in `svolder/src/`, results in `svolder/results/`. Labels in some
figure scripts are in Norwegian, as used during the work. The scripts were run
from the case folder with their inputs beside them; see `svolder/data/README.md`.

## Data

Elevation data are not redistributed. The scripts use TINITALY/1.1 (Tarquini et
al., 2023; INGV; CC BY 4.0; doi:10.13127/tinitaly/1.1), retrieved over the INGV
web coverage service by `crassus/src/acquire_dem.py`. See `crassus/data/README.md`.

`crassus/data/ancient_roads.json` contains Roman road courses across the isthmus
derived from Itiner-e, the Digital Atlas of Ancient Roads (CC BY 4.0), which
digitises the Barrington Atlas courses (de Soto et al., 2025,
doi:10.1038/s41597-025-06140-z; data doi:10.5281/zenodo.17122148).

The Svolder scripts use DGM5, the bare-earth terrain model of
Mecklenburg-Vorpommern (© GeoBasis-DE/M-V 2026; CC BY 4.0), retrieved by
`svolder/src/fetch_dgm.py`, and the EMODnet Bathymetry terrain model. See
`svolder/data/README.md`.

## Running

Python 3.11 or later. From `crassus/`:

```
pip install -e .
python -u src/acquire_dem.py
python -u src/terrain.py
python -u src/hydrology.py
```

The retained analyses follow, in the order set by the files each one reads:

```
landscape_scan.py          regional_scan.py
seeking_path.py            displacement_control.py    displacement_decompose.py
compare_lines.py           serre_chains.py            west_chains.py
defence_pins.py            water_access.py            convergence.py
valley_detours.py          corridor_chain.py          make_fig2_corridor.py
```

Each is run as `python -u src/<script>.py`; some have separate modes, described
in their docstrings. `make_fig2_corridor.py` also reads two map layers, the
gate variants and the estimated palaeoshoreline, that are not included; the
finished figure is. The first-generation scripts are kept for the record and
are listed in `crassus/WITHDRAWN.md`. The 10 m
terrain derivations need substantial memory and are computed in sub-windows. The
scripts were run in the author's environment; a test from a clean installation
has not been performed.

## Licence

Code: MIT (see `LICENSE`). Text, results and figures: CC BY 4.0.
