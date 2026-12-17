# Oregon surf spot model (Manzanita – Otter Rock), v2

Scores surf spots around Pacific City from wave refraction over real bathymetry
(NOAA CUDEM 2025, ~3 m), break type, measured surf-zone slope, multiple swells and wind shelter.

## Run it
```
pip install shapely numpy basemap basemap-data-hires rasterio
python coast.py data/coast.json        # GSHHS full-res coastline (~100 m)
python geometry.py                     # shore facing, swell window + wind rays -> data/geometry.json
python bathy.py                        # download NOAA CUDEM tiles (~2.9 GB, deleted as processed)
                                       #   -> data/bathy_30m.npz, data/spot_patches/ (not in git)
gcc -O3 -march=native -o raytrace raytrace.c -lm
python refraction.py                   # lineups on 5 m contour, slopes, backward ray tracing
                                       #   -> data/refraction.json, updates data/geometry.json
python model.py --swell 6,15,285 --swell 4,12,220 --wind 90,5
python test_parity.py                  # checks model.js == model.py (needs node)
python build_page.py                   # -> site/index.html (self-contained page)
```
Run geometry.py before refraction.py (refraction.py moves the lineups that geometry.py places).
`--swell` is deep-water height ft, period s, direction FROM (deg true); repeat for multi-swell days.
`--wind` is direction FROM, speed kt.

## Files
- `data/spots.json` – spots, break type (beach / jetty / lee / bigreef), bar slope, optional headland `side`. Edit freely.
- `geometry.py` – snaps spots to the coast, finds beach facing, casts 360 swell rays (80 km) and 72 wind rays (6 km).
- `bathy.py` – NOAA CUDEM 1/9 arc-second tiles -> 30 m grid + 3 m patches per spot.
- `raytrace.c` – backward wave ray tracer: 3,600 rays per spot and period (7–19 s) out to deep water.
- `refraction.py` – runs the tracer and turns rays into energy factors per spot / period / direction
  using a directional spread that narrows with period; measures 1–5 m surf-zone slope and sandbars.
- `model.py` – scoring. Tables at the top (size, shape, wind) are meant to be tuned against sessions you log.
- `model.js` – same model for the web page.
- `page_template.html` – the interactive page (data and model.js get inlined).

## Next steps
1. Live conditions: NDBC buoy 46050 + wave/wind forecasts, NOAA tide (Garibaldi) -> daily ranking.
2. Session log to calibrate the size / shape / wind tables.
3. Fresh sandbars: S2Shores / Sentinel-2 depth estimates, refreshed monthly.
4. Wind shelter from terrain height (lidar) instead of coastline outline.
