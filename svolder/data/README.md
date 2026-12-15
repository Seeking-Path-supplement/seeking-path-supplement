# Data

No third-party data are redistributed here. The scripts expect the following,
retrieved from the providers.

## Terrain, Mecklenburg-Vorpommern

DGM5, the bare-earth terrain model of Mecklenburg-Vorpommern
(© GeoBasis-DE/M-V 2026; CC BY 4.0). `src/fetch_dgm.py` retrieves it over the
state's open web coverage service (coverage `mv_dgm5`) in 20 km blocks from
Rostock to Usedom, delivered at 10 m, into `dgm/`.

`src/fetch_moenchgut.py` retrieves the same model at 5 m for Mönchgut into
`dgm_moenchgut/`, for the views from the sea.

## Bathymetry

EMODnet Bathymetry digital terrain model at 1/16 arc-minute, cut to
13.28–14.02 E, 54.04–54.42 N and saved as `sources/emodnet_bodden.tif`. Used by
`src/terskel.py` and `src/three_levels_en.py`.

## Norway

Terrain for the Norwegian name parallels is retrieved by `src/pano.py`,
`src/svtown.py` and `src/svolsheet.py` from the Norwegian Mapping Authority's
open web coverage service into `nodem/`. `src/clust.py` reads queries to the
Norwegian place-name register (`ssr/`), which are not included.

## Working directory

The scripts were run from the case folder with their inputs beside them. Some
read `mask40.npz`, `domes.npz`, `knolls.json` and `skyline.npy` from the working
directory; copies of these outputs are in `results/`.
