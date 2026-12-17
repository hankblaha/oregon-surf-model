"""Extract GSHHS full-resolution coastline (~100 m) for the Oregon study region."""
from mpl_toolkits.basemap import Basemap
import json, sys
def extract(out="data/coast.json", bbox=(-124.75, 43.8, -123.6, 46.6)):
    m = Basemap(llcrnrlon=bbox[0], llcrnrlat=bbox[1], urcrnrlon=bbox[2], urcrnrlat=bbox[3],
                resolution="f", projection="cyl")
    polys = [[[round(x, 5), round(y, 5)] for x, y in zip(*p)] for p in m.coastpolygons]
    json.dump(polys, open(out, "w"))
    return polys
if __name__ == "__main__":
    p = extract(*sys.argv[1:2]); print(len(p), "polygons")
