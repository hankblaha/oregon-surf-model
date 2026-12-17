# Oregon surf spot model (Manzanita – Otter Rock), v1

Scores surf spots around Pacific City from swell window, swell angle, break type,
wave shape, multiple swells and wind shelter.

## Run it
```
pip install shapely numpy basemap basemap-data-hires
python coast.py data/coast.json        # GSHHS full-res coastline (~100 m)
python geometry.py                     # swell window + wind rays per spot -> data/geometry.json
python model.py --swell 6,15,285 --swell 4,12,220 --wind 90,5
python test_parity.py                  # checks model.js == model.py (needs node)
```
`--swell` is deep-water height ft, period s, direction FROM (deg true); repeat for multi-swell days.
`--wind` is direction FROM, speed kt.

## Files
- `data/spots.json` – spots, break type (beach / jetty / lee / bigreef), bar slope, optional headland `side`. Edit freely.
- `geometry.py` – snaps spots to the coast, finds beach facing, casts 360 swell rays (80 km) and 72 wind rays (6 km).
- `model.py` – scoring. Tables at the top (size, shape, wind) are meant to be tuned against sessions you log.
- `model.js` – same model for the web page.
- `page_template.html` – the interactive page (data and model.js get inlined).

## Next steps
1. Bathymetry: download NOAA CUDEM / USACE topobathy lidar DEMs (NOAA Digital Coast, NCEI)
   for 45.7–44.7 N. Then (a) replace `slope` with the measured bar/reef gradient near each lineup and
   (b) replace `energy_factor` with ray tracing over the grid (e.g. `ocean_wave_tracing`, Halsne et al. 2023)
   or SWAN for focusing/defocusing.
2. Fresh sandbars: S2Shores / Sentinel-2 depth estimates, refreshed monthly.
3. Tide, plus a log of real sessions to calibrate the tables.
