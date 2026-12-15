# Data

## Elevation

TINITALY/1.1 (Tarquini, S., Isola, I., Favalli, M., Battistini, A., & Dotta, G.,
2023; Istituto Nazionale di Geofisica e Vulcanologia; CC BY 4.0;
doi:10.13127/tinitaly/1.1) is not redistributed here.

`src/acquire_dem.py` retrieves it over OGC WCS 2.0.1 and writes:

- `dem_regional_50m.tif`: the Calabrian toe at 50 m;
- `dem_isthmus_10m.tif`: 16.05–16.85 E, 38.66–39.06 N at 10 m.

Two properties of the service are handled in the script: resolution is set with
`scalesize` on the grid axes, and windows over open sea return an error that is
treated as nodata. TINITALY returns 0.0 m over parts of the Ionian;
`terrain.extend_sea_to_zero` treats these as sea.

Derived terrain and hydrology products are written to `derived/` by
`src/terrain.py` and `src/hydrology.py`.

## Roads

`ancient_roads.json`: Roman road courses across the isthmus from Itiner-e, the
Digital Atlas of Ancient Roads (CC BY 4.0), which digitises the Barrington Atlas
courses (map 46). The file's own note records the dating evidence.
