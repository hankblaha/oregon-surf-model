"""Per-spot geometry: shore orientation, swell window and wind-shelter rays.

Reads data/coast.json + data/spots.json, writes data/geometry.json.
Directions are meteorological/oceanographic "coming FROM", degrees true.
"""
import json, math
import numpy as np
from shapely.geometry import Polygon, Point, LineString, MultiPolygon
from shapely.ops import unary_union, nearest_points

LAT0, LON0 = 45.2, -124.0
KX = math.cos(math.radians(LAT0)) * 111320.0
KY = 110540.0
def to_xy(lon, lat): return ((lon - LON0) * KX, (lat - LAT0) * KY)
def to_ll(x, y): return (x / KX + LON0, y / KY + LAT0)

RAY_LEN_SWELL = 80_000   # m; beyond this the ocean is treated as open
RAY_LEN_WIND = 6_000     # m; land within this distance can shelter wind
LINEUP_OFFSET = 250      # m seaward of the shoreline = where waves break


def load_land(path="data/coast.json"):
    polys = [Polygon([to_xy(*p) for p in poly]).buffer(0) for poly in json.load(open(path))]
    return unary_union(polys)


def unit(dir_from_deg):
    """Unit vector pointing TOWARD the direction something comes from."""
    r = math.radians(dir_from_deg)
    return math.sin(r), math.cos(r)


def ray_hit(land, x, y, dir_from, length):
    ux, uy = unit(dir_from)
    line = LineString([(x + ux * 1, y + uy * 1), (x + ux * length, y + uy * length)])
    inter = line.intersection(land)
    if inter.is_empty:
        return None
    return Point(x, y).distance(inter)


def shore_frame(land, x, y):
    """Snap to the coast, fit the local shoreline over ~1.2 km, return (snap point, seaward normal deg)."""
    boundary = land.boundary
    p = Point(x, y)
    snap = nearest_points(boundary, p)[0]
    # sample boundary points within 600 m
    segs = boundary.intersection(snap.buffer(600))
    pts = []
    for g in getattr(segs, "geoms", [segs]):
        pts.extend(list(g.coords))
    pts = np.array(pts)
    pts = pts - pts.mean(0)
    _, _, vt = np.linalg.svd(pts, full_matrices=False)
    tx, ty = vt[0]
    # two candidate normals; pick the seaward one (point 200 m out is water)
    for nx, ny in ((-ty, tx), (ty, -tx)):
        if not land.contains(Point(snap.x + nx * 200, snap.y + ny * 200)):
            break
    normal_deg = (math.degrees(math.atan2(nx, ny)) + 360) % 360  # direction the beach faces
    return snap, normal_deg, (nx, ny)


def build(spots_path="data/spots.json", out="data/geometry.json"):
    land = load_land()
    spots = json.load(open(spots_path))["spots"]
    result = []
    for s in spots:
        x, y = to_xy(s["lon"], s["lat"])
        snap, normal, (nx, ny) = shore_frame(land, x, y)
        if s.get("offshore"):
            ox, oy = x, y                      # reef sits offshore: use given point
        else:
            ox, oy = snap.x + nx * LINEUP_OFFSET, snap.y + ny * LINEUP_OFFSET
        if land.contains(Point(ox, oy)):
            raise RuntimeError(f"lineup point on land for {s['id']}")
        # swell window: distance to land for every 1 deg (None = open ocean)
        window = []
        for d in range(360):
            h = ray_hit(land, ox, oy, d, RAY_LEN_SWELL)
            window.append(None if h is None else round(h))
        # wind rays every 5 deg
        wind = []
        for d in range(0, 360, 5):
            h = ray_hit(land, ox, oy, d, RAY_LEN_WIND)
            wind.append(None if h is None else round(h))
        lon, lat = to_ll(ox, oy)
        slon, slat = to_ll(snap.x, snap.y)
        result.append({**s, "lineup_lat": round(lat, 5), "lineup_lon": round(lon, 5),
                       "shore_lat": round(slat, 5), "shore_lon": round(slon, 5),
                       "facing": round(normal, 1), "window_land_m": window, "wind_land_m": wind})
        open_dirs = [d for d in range(360) if window[d] is None]
        print(f"{s['id']:11s} faces {normal:5.1f}  open {len(open_dirs):3d} deg  "
              f"range {open_dirs[0] if open_dirs else '-'}..{open_dirs[-1] if open_dirs else '-'}")
    json.dump(result, open(out, "w"))
    return result


if __name__ == "__main__":
    build()
