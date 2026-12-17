"""Download NOAA CUDEM 1/9 arc-second (~3 m) topobathy tiles for the study area and build:

  data/bathy_30m.npz            whole area at ~30 m (for wave ray tracing)
  data/spot_patches/<id>.npz    3 m patch (+/- 1.5 km) around each spot's lineup (for slopes)

Source: NOAA NCEI Continuously Updated DEM (CUDEM), 2025 versions, which merge
USACE 2020 topobathy lidar with multibeam / single-beam surveys. Elevations are
metres NAVD88 (negative = below water). Raw tiles are deleted after processing.

    python bathy.py            # needs internet access to noaa-nos-coastal-lidar-pds.s3.amazonaws.com
"""
import json, os, subprocess, sys, math
import numpy as np
import rasterio
from rasterio.windows import from_bounds
from rasterio.enums import Resampling

TILE_URLS = "data/cudem_urls.json"
BBOX = (-124.50, 44.50, -123.75, 46.00)      # lon0, lat0, lon1, lat1 of the 30 m grid
STEP = 1 / 3600                               # 1 arc-second ~ 30 m (lat) x 22 m (lon)
PATCH_HALF_DEG_LAT = 0.0135                   # ~1.5 km
TMP = "/tmp/cudem"


def grid_shape():
    nx = round((BBOX[2] - BBOX[0]) / STEP)
    ny = round((BBOX[3] - BBOX[1]) / STEP)
    return ny, nx


def main():
    urls = json.load(open(TILE_URLS))
    spots = json.load(open("data/geometry.json"))
    os.makedirs(TMP, exist_ok=True)
    os.makedirs("data/spot_patches", exist_ok=True)
    ny, nx = grid_shape()
    acc = np.full((ny, nx), np.nan, dtype=np.float32)
    for i, u in enumerate(urls):
        fn = os.path.join(TMP, u.split("/")[-1])
        if not os.path.exists(fn):
            subprocess.run(["curl", "-s", "--retry", "3", "-m", "900", "-o", fn + ".part", u], check=True)
            os.rename(fn + ".part", fn)
        with rasterio.open(fn) as src:
            b = src.bounds
            # --- 30 m mosaic: average-resample this tile onto the shared grid
            c0 = max(0, math.floor((b.left - BBOX[0]) / STEP)); c1 = min(nx, math.ceil((b.right - BBOX[0]) / STEP))
            r0 = max(0, math.floor((BBOX[3] - b.top) / STEP)); r1 = min(ny, math.ceil((BBOX[3] - b.bottom) / STEP))
            if c1 > c0 and r1 > r0:
                w = from_bounds(BBOX[0] + c0 * STEP, BBOX[3] - r1 * STEP, BBOX[0] + c1 * STEP, BBOX[3] - r0 * STEP, src.transform)
                arr = src.read(1, window=w, out_shape=(r1 - r0, c1 - c0), resampling=Resampling.average,
                               boundless=True, fill_value=src.nodata if src.nodata is not None else -9999).astype(np.float32)
                if src.nodata is not None:
                    arr[arr == src.nodata] = np.nan
                arr[arr < -9000] = np.nan
                blk = acc[r0:r1, c0:c1]
                m = np.isnan(blk) & ~np.isnan(arr)
                blk[m] = arr[m]
            # --- 3 m patches around spots inside this tile
            for s in spots:
                lat, lon = s["lineup_lat"], s["lineup_lon"]
                hl = PATCH_HALF_DEG_LAT; hw = hl / math.cos(math.radians(lat))
                if not (b.left <= lon <= b.right and b.bottom <= lat <= b.top):
                    continue
                w = from_bounds(lon - hw, lat - hl, lon + hw, lat + hl, src.transform)
                z = src.read(1, window=w, boundless=True, fill_value=-9999).astype(np.float32)
                z[z < -9000] = np.nan
                if src.nodata is not None:
                    z[z == src.nodata] = np.nan
                np.savez_compressed(f"data/spot_patches/{s['id']}.npz", z=z,
                                    lon0=lon - hw, lat1=lat + hl, dlon=src.res[0], dlat=src.res[1])
        os.remove(fn)
        print(f"[{i+1}/{len(urls)}] {u.split('/')[-1]} done", flush=True)
    np.savez_compressed("data/bathy_30m.npz", z=acc, bbox=np.array(BBOX), step=STEP)
    print("grid", acc.shape, "valid", float(np.isfinite(acc).mean()))


if __name__ == "__main__":
    main()
