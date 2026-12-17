"""Build a detailed seafloor map for one stretch of coast (e.g. Cape Lookout) from NOAA CUDEM 1/9 arc-second tiles.

    python local_map.py --bbox -124.15 45.29 -123.93 45.43 --out maps/capelookout

Writes into --out:
  relief.jpg    shaded relief (seafloor x4 vertical exaggeration, land x1.5), coloured by depth / elevation
  rock.png      rough bottom = likely rock (local roughness above a depth-dependent threshold)
  highs.png     raised features: > 0.8 m above the ~60 m smoothed seafloor, 1-40 m deep
  contours.png  depth contours
  depth.txt     base64 int16 grid (decimetres, row 0 = north, -32768 = no data) for depth readout / wave paths
  meta.json     bounds and grid spacing
Pair with a Leaflet page (not in this repo) that overlays the images on the bounds in meta.json.
"""
import argparse, base64, json, math, os, subprocess
import numpy as np
import rasterio
from rasterio.windows import from_bounds
from scipy import ndimage as nd
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap

RES = 1 / 32400                              # 1/9 arc-second
BASE = "https://noaa-nos-coastal-lidar-pds.s3.amazonaws.com/dem/NCEI_ninth_Topobathy_2014_8483/"


def tiles_for(bbox):
    urls = json.load(open("data/cudem_urls.json"))
    out = []
    for u in urls:
        n = u.split("/")[-1]                  # ncei19_n45x50_w124x25_...: north edge / west edge
        north = float(n.split("_")[1][1:].replace("x", "."))
        west = -float(n.split("_")[2][1:].replace("x", "."))
        if west < bbox[2] and west + 0.25 > bbox[0] and north > bbox[1] and north - 0.25 < bbox[3]:
            out.append(u)
    return out


def load(bbox, tmp="/tmp/cudem_local"):
    os.makedirs(tmp, exist_ok=True)
    W, H = round((bbox[2] - bbox[0]) / RES), round((bbox[3] - bbox[1]) / RES)
    Z = np.full((H, W), np.nan, np.float32)
    for u in tiles_for(bbox):
        fn = os.path.join(tmp, u.split("/")[-1])
        if not os.path.exists(fn):
            subprocess.run(["curl", "-s", "--retry", "3", "-m", "900", "-o", fn, u], check=True)
        with rasterio.open(fn) as s:
            b = s.bounds
            l, r = max(bbox[0], b.left), min(bbox[2], b.right)
            lo, hi = max(bbox[1], b.bottom), min(bbox[3], b.top)
            if l >= r or lo >= hi:
                continue
            a = s.read(1, window=from_bounds(l, lo, r, hi, s.transform)).astype(np.float32)
            a[a < -9000] = np.nan
            c0, r0 = round((l - bbox[0]) / RES), round((bbox[3] - hi) / RES)
            h, w = min(a.shape[0], H - r0), min(a.shape[1], W - c0)
            Z[r0:r0 + h, c0:c0 + w] = a[:h, :w]
    return Z


def build(bbox, out):
    os.makedirs(out, exist_ok=True)
    Z = load(bbox)
    lat = (bbox[1] + bbox[3]) / 2
    dy = RES * 110540
    dx = RES * 111320 * math.cos(math.radians(lat))
    zf = np.nan_to_num(Z, nan=0)
    rough = np.sqrt(np.clip(nd.uniform_filter((zf - nd.gaussian_filter(zf, (3, 4))) ** 2, (5, 7)), 0, None))
    rel = zf - nd.gaussian_filter(zf, (18, 25))
    s = 2
    z, ro, re = Z[::s, ::s], rough[::s, ::s], rel[::s, ::s]
    H, W = z.shape
    d = -z
    gy, gx = np.gradient(z * np.where(z < 0, 4.0, 1.5), dy * s, dx * s)
    az, alt = math.radians(315), math.radians(40)
    sl, asp = np.arctan(np.hypot(gx, gy)), np.arctan2(-gx, gy)
    hs = np.clip(math.sin(alt) * np.cos(sl) + math.cos(alt) * np.sin(sl) * np.cos(az - asp), 0, 1)
    wc = LinearSegmentedColormap.from_list("w", [(0, "#d6f1f2"), (5 / 120, "#93d5e2"), (15 / 120, "#4fa6cb"),
                                                 (30 / 120, "#2c72aa"), (60 / 120, "#1c4883"), (1, "#0d2250")])
    lc = LinearSegmentedColormap.from_list("l", [(0, "#e3dcb8"), (0.06, "#c2c58f"), (0.3, "#8ea267"), (1, "#5c6c47")])
    rgb = np.where((z < 0)[..., None], wc(np.clip(d / 120, 0, 1))[..., :3], lc(np.clip(z / 500, 0, 1))[..., :3])
    Image.fromarray((np.clip(rgb * (0.35 + 0.65 * hs)[..., None], 0, 1) * 255).astype(np.uint8)).save(f"{out}/relief.jpg", quality=86)

    def blobs(mask, min_px):
        lab, n = nd.label(mask)
        sizes = nd.sum(mask, lab, range(1, n + 1))
        return np.isin(lab, np.where(sizes >= min_px)[0] + 1)

    rock = blobs(nd.binary_opening((ro > 0.12 + 0.2 * np.exp(-np.clip(d, 0, None) / 5)) & (d > 0.3) & (d < 60)), 12)
    img = np.zeros((H, W, 4), np.uint8); img[rock] = (255, 122, 26, 150)
    Image.fromarray(img).save(f"{out}/rock.png")
    high = blobs(nd.binary_opening((re > 0.8) & (d > 1) & (d < 40)), 8)
    edge = high & ~nd.binary_erosion(high, iterations=2)
    img = np.zeros((H, W, 4), np.uint8); img[high] = (255, 236, 90, 70); img[edge] = (255, 236, 90, 235)
    Image.fromarray(img).save(f"{out}/highs.png")
    fig = plt.figure(figsize=(W / 100, H / 100), dpi=100); ax = fig.add_axes([0, 0, 1, 1]); ax.axis("off")
    lv = [-80, -60, -40, -30, -20, -15, -10, -8, -6, -4, -2]
    cs = ax.contour(np.flipud(z), levels=lv, colors="white", linewidths=[0.6 if l % 10 else 1.1 for l in lv], alpha=0.75)
    ax.clabel(cs, fmt=lambda v: f"{-v:.0f} m", fontsize=7, inline=True)
    ax.set_xlim(0, W - 1); ax.set_ylim(0, H - 1)
    fig.savefig(f"{out}/contours.png", transparent=True, dpi=100)
    g = Z[::6, ::6]
    gi = np.where(np.isnan(g), -32768, np.round(g * 10)).astype("<i2")
    open(f"{out}/depth.txt", "w").write(base64.b64encode(gi.tobytes()).decode())
    json.dump({"bounds": bbox, "grid": {"nx": g.shape[1], "ny": g.shape[0], "dlon": (bbox[2] - bbox[0]) / g.shape[1],
               "dlat": (bbox[3] - bbox[1]) / g.shape[0], "scale": 0.1}, "img": [W, H]}, open(f"{out}/meta.json", "w"))
    print("done", out, z.shape, "rock km2", round(rock.sum() * dx * dy * s * s / 1e6, 2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--bbox", nargs=4, type=float, required=True, metavar=("W", "S", "E", "N"))
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    build(tuple(a.bbox), a.out)
