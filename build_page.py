"""Build site/index.html: inlines coastline (for drawing), spot geometry, refraction table and model.js."""
import json, os
from shapely.geometry import Polygon, box
from shapely.ops import unary_union

land = unary_union([Polygon(p).buffer(0) for p in json.load(open("data/coast.json"))])
sea = box(-124.6, 44.3, -123.78, 46.2).difference(land).intersection(box(-124.5, 44.6, -123.78, 45.9)).simplify(0.0003)
coast = []
for g in getattr(sea, "geoms", [sea]):
    if g.area < 1e-6:
        continue
    coast.append([[round(x, 4), round(y, 4)] for x, y in g.exterior.coords])
    coast += [[[round(x, 4), round(y, 4)] for x, y in r.coords] for r in g.interiors]
keep = ["id", "name", "type", "slope", "side", "lineup_lat", "lineup_lon", "shore_lat", "shore_lon", "facing",
        "window_land_m", "wind_land_m", "slope_measured", "bar_fraction", "profile_30m", "lineup_depth_m"]
spots = [{k: s[k] for k in keep if k in s} for s in json.load(open("data/geometry.json"))]
ref = json.load(open("data/refraction.json")) if os.path.exists("data/refraction.json") else None
if ref:
    ref = {k: ref[k] for k in ("periods", "dirs", "kr2")}
data = json.dumps({"coast": coast, "spots": spots, "refraction": ref}, separators=(",", ":"))
model = open("model.js").read().replace("if (typeof module !== 'undefined') module.exports = SM;", "")
html = open("page_template.html").read().replace("/*DATA*/", data).replace("/*MODEL*/", model)
os.makedirs("site", exist_ok=True)
open("site/index.html", "w").write(html)
print("site/index.html", len(html), "bytes")
