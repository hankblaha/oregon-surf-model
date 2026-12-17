"""Use real bathymetry: re-place lineups, measure surf-zone slopes, run the wave ray tracer.

Needs data/bathy_30m.npz and data/spot_patches/ from bathy.py, and data/geometry.json.
Writes data/refraction.json and updates data/geometry.json in place
(fields: lineup_lat/lon moved to the LINEUP_DEPTH contour, slope_measured, bar, depth profile).

    gcc -O3 -march=native -o raytrace raytrace.c -lm
    python refraction.py
"""
import json, math, struct, subprocess
import numpy as np

LINEUP_DEPTH = 5.0           # m below NAVD88: roughly where 1.5-3 m waves break on the outer bar
PERIODS = [7, 9, 11, 13, 15, 17, 19]
DIRS = [170 + 2.5 * i for i in range(73)]


def spread_deg(T):
    """Directional spread (1 sd, deg) of a deep-water swell: wide for wind swell, narrow for groundswell."""
    return min(30.0, max(8.0, 30 - 1.5 * (T - 6)))


def load_grid():
    d = np.load("data/bathy_30m.npz")
    z, bb, step = d["z"], d["bbox"], float(d["step"])
    lat_mid = (bb[1] + bb[3]) / 2
    dx = step * 111320 * math.cos(math.radians(lat_mid))
    dy = step * 110540
    return z, bb, step, dx, dy


def sample(z, bb, step, lon, lat):
    c = (lon - bb[0]) / step - 0.5
    r = (bb[3] - lat) / step - 0.5
    i, j = int(math.floor(c)), int(math.floor(r))
    if i < 0 or j < 0 or i >= z.shape[1] - 1 or j >= z.shape[0] - 1:
        return float("nan")
    fx, fy = c - i, r - j
    q = z[j:j + 2, i:i + 2]
    return float((1 - fx) * (1 - fy) * q[0, 0] + fx * (1 - fy) * q[0, 1] + (1 - fx) * fy * q[1, 0] + fx * fy * q[1, 1])


def move(lon, lat, bearing, dist):
    b = math.radians(bearing)
    return (lon + dist * math.sin(b) / (111320 * math.cos(math.radians(lat))),
            lat + dist * math.cos(b) / 110540)


def place_lineup(z, bb, step, s):
    """Walk seaward from the shore point along the beach facing until LINEUP_DEPTH."""
    if s.get("offshore"):
        return s["lineup_lon"], s["lineup_lat"], sample(z, bb, step, s["lineup_lon"], s["lineup_lat"])
    lon, lat = s["shore_lon"], s["shore_lat"]
    # back up 300 m onto land first so we start from the real (lidar) shoreline, not GSHHS's
    lon, lat = move(lon, lat, s["facing"] + 180, 300)
    for d in range(0, 3000, 10):
        x, y = move(lon, lat, s["facing"], d)
        e = sample(z, bb, step, x, y)
        if e == e and e <= -LINEUP_DEPTH:
            return x, y, e
    return s["lineup_lon"], s["lineup_lat"], sample(z, bb, step, s["lineup_lon"], s["lineup_lat"])


def patch_profile(sid, lon, lat, facing, length=1200, ds=3.0):
    p = np.load(f"data/spot_patches/{sid}.npz")
    zz, lon0, lat1, dl, dla = p["z"], float(p["lon0"]), float(p["lat1"]), float(p["dlon"]), float(p["dlat"])
    out = []
    for k in np.arange(-length / 2, length / 2, ds):
        x, y = move(lon, lat, facing, k)
        c, r = int((x - lon0) / dl), int((lat1 - y) / dla)
        out.append(zz[r, c] if 0 <= r < zz.shape[0] and 0 <= c < zz.shape[1] else np.nan)
    return np.array(out), ds


def measure_slope(s, lon, lat):
    """Median slope between the 1 m and LINEUP_DEPTH contours over 13 cross-shore transects 50 m apart.
    Also flags a sandbar: a rise of >0.4 m on the way out within the surf zone."""
    if s.get("offshore"):
        return None, None, None
    slopes, bars = [], 0
    prof_keep = None
    for off in range(-300, 301, 50):
        x, y = move(lon, lat, s["facing"] + 90, off)
        prof, ds = patch_profile(s["id"], x, y, s["facing"])
        if np.isnan(prof).mean() > 0.5:
            continue
        i1 = next((i for i, v in enumerate(prof) if v == v and v <= -1.0), None)
        i5 = next((i for i, v in enumerate(prof) if v == v and v <= -LINEUP_DEPTH), None)
        if i1 is None or i5 is None or i5 <= i1:
            continue
        slopes.append((LINEUP_DEPTH - 1.0) / ((i5 - i1) * ds))
        seg = prof[i1:min(len(prof), i5 + int(300 / ds))]
        seg = seg[~np.isnan(seg)]
        if len(seg) > 5:
            running_min = np.minimum.accumulate(seg)
            if np.max(seg - running_min) > 0.4:
                bars += 1
        if off == 0:
            prof_keep = prof[::10]
    if not slopes:
        return None, None, None
    return float(np.median(slopes)), bars / len(slopes), prof_keep


def main():
    z, bb, step, dx, dy = load_grid()
    spots = json.load(open("data/geometry.json"))
    for s in spots:
        lon, lat, e = place_lineup(z, bb, step, s)
        s["lineup_lon"], s["lineup_lat"], s["lineup_depth_m"] = round(lon, 5), round(lat, 5), round(-e, 1)
        sl, bar, prof = measure_slope(s, lon, lat)
        s["slope_measured"] = round(sl, 4) if sl else None
        s["bar_fraction"] = round(bar, 2) if bar is not None else None
        if prof is not None:
            s["profile_30m"] = [None if v != v else round(float(v), 1) for v in prof]
        print(f"{s['id']:11s} lineup depth {-e:5.1f} m  slope {sl if sl else float('nan'):.4f}  bar {bar}")
    # grid + spots for the C tracer
    with open("/tmp/grid.bin", "wb") as f:
        f.write(struct.pack("<iidd", z.shape[0], z.shape[1], dx, dy))
        f.write(z.astype("<f4").tobytes())
    with open("/tmp/spots.txt", "w") as f:
        f.write(f"{len(spots)}\n")
        for s in spots:
            f.write(f"{(s['lineup_lon'] - bb[0]) / step * dx:.1f} {(bb[3] - s['lineup_lat']) / step * dy:.1f}\n")
    subprocess.run(["./raytrace", "/tmp/grid.bin", "/tmp/spots.txt", "/tmp/rays.bin"], check=True)
    NPHI = 3600
    rays = np.fromfile("/tmp/rays.bin", dtype="<f4").reshape(len(spots), len(PERIODS), NPHI + 1)
    kr2 = np.zeros((len(spots), len(PERIODS), len(DIRS)))
    for i in range(len(spots)):
        for p, T in enumerate(PERIODS):
            th0, cratio = rays[i, p, :NPHI], rays[i, p, NPHI]
            ok = th0 >= 0
            sig = spread_deg(T)
            for j, d in enumerate(DIRS):
                diff = (th0[ok] - d + 180) % 360 - 180
                D = np.exp(-0.5 * (diff / sig) ** 2) / (sig * math.sqrt(2 * math.pi))   # per degree
                kr2[i, p, j] = D.sum() * cratio * (360 / NPHI)
    open_frac = {s["id"]: [round(float((rays[i, p, :NPHI] >= 0).mean()), 3) for p in range(len(PERIODS))]
                 for i, s in enumerate(spots)}
    json.dump({"periods": PERIODS, "dirs": DIRS, "method": "backward rays, spread sigma(T)",
               "kr2": {s["id"]: np.round(kr2[i], 3).tolist() for i, s in enumerate(spots)},
               "open_fraction": open_frac}, open("data/refraction.json", "w"))
    json.dump(spots, open("data/geometry.json", "w"))


if __name__ == "__main__":
    main()
