"""Surf spot scoring: swell window, direction quality, multi-swell and wind.

Inputs are deep-water swell components (height ft, period s, direction FROM deg)
and wind (direction FROM deg, speed kt). Reads data/geometry.json.

Physics used (version 2):
  * refraction from backward ray tracing over NOAA CUDEM 2025 bathymetry
    (data/refraction.json, from refraction.py); falls back to the version 1
    coastline-only estimate below for spots without traced data
  * surf-zone slope measured from the 3 m bathymetry (slope_measured)

Version 1 fallback (coastline-only):
  * swell window: rays from the lineup; land blocks, distant land blocks less,
    long-period swell wraps further around headlands (diffraction heuristic)
  * refraction over straight, parallel contours (Snell): energy x cos(angle to shore)
  * breaking height: Komar & Gaughan  Hb = 0.39 g^0.2 (T H0^2)^0.4
  * wave shape: Iribarren number  xi = tan(beta) / sqrt(Hb / L0)
"""
import json, math, argparse, os

G = 9.81
FT = 0.3048


def interp(x, pts):
    if x <= pts[0][0]:
        return pts[0][1]
    for (x0, y0), (x1, y1) in zip(pts, pts[1:]):
        if x <= x1:
            return y0 + (y1 - y0) * (x - x0) / (x1 - x0)
    return pts[-1][1]


def angdiff(a, b):
    """Signed a-b in (-180, 180]."""
    return (a - b + 180) % 360 - 180


# ---- tunable tables (edit these as you learn your spots) -------------------
SIZE_FT = {   # face height at the spot -> size suitability
    "beach":   [(0, 0), (1.5, 0), (3, 0.8), (4, 1), (7, 1), (10, 0.5), (14, 0.2), (20, 0.05)],
    "jetty":   [(0, 0), (1.5, 0), (3, 0.85), (4, 1), (8, 1), (12, 0.45), (16, 0.15)],
    "lee":     [(0, 0), (1.5, 0), (3, 0.85), (4, 1), (9, 1), (13, 0.5), (18, 0.15)],
    "bigreef": [(0, 0), (12, 0), (18, 0.8), (22, 1), (45, 1), (60, 0.6)],
}
# Iribarren number from the MEAN 1-5 m surf-zone slope (flatter than a bar face, so thresholds
# sit lower than textbook plunging values). Oregon beaches mostly fall between 0.08 and 0.3.
SHAPE_XI = [(0, 0.45), (0.08, 0.55), (0.15, 0.8), (0.25, 1), (1.5, 1), (3.3, 0.6), (5, 0.3)]
WIND_K = [(0, 0), (45, 0), (70, 0.1), (100, 0.45), (135, 0.7), (180, 0.85)]


def dir_quality(kind, alpha, side):
    """alpha = swell dir minus beach facing (deg). side = +1/-1 headland side, 0 none."""
    a = abs(alpha)
    if kind in ("beach", "jetty"):
        q = interp(a, [(0, 1), (20, 1), (60, 0.55), (90, 0.3), (180, 0.3)])
        return min(1.0, q + (0.05 if kind == "jetty" else 0))
    if kind == "bigreef":
        return interp(a, [(0, 1), (25, 1), (60, 0.5), (90, 0.25), (180, 0.25)])
    # lee / point: best when swell comes from the headland side and wraps in
    w = alpha * (side or 1)
    return interp(w, [(-90, 0.3), (-60, 0.45), (-20, 0.75), (0, 0.85), (15, 1), (45, 1), (70, 0.6), (90, 0.3)])


def headland_side(spot):
    """+1 if more of the window is blocked on the clockwise side of facing, -1 if anticlockwise."""
    if "side" in spot:                                    # manual override from spots.json
        return spot["side"]
    f, win = spot["facing"], spot["window_land_m"]
    near = lambda d: d is not None and d < 5000          # a nearby headland, not distant coast
    cw = sum(1 for k in range(20, 91) if near(win[int(round(f + k)) % 360]))
    ccw = sum(1 for k in range(20, 91) if near(win[int(round(f - k)) % 360]))
    if abs(cw - ccw) < 5:
        return 0
    return 1 if cw > ccw else -1


def ray_open(dist):
    if dist is None:
        return 1.0
    return min(0.8, dist / 50_000)       # a far headland shades less than a near one


REFRACTION = None


def load_refraction(path=os.path.join(os.path.dirname(os.path.abspath(__file__)), "data/refraction.json")):
    global REFRACTION
    if REFRACTION is None and os.path.exists(path):
        REFRACTION = json.load(open(path))
    return REFRACTION


def energy_factor(spot, theta, period):
    """Share of deep-water wave energy reaching the lineup (refraction, shadowing, spreading)."""
    R = load_refraction()
    if R and spot["id"] in R["kr2"]:
        return traced_factor(R, spot["id"], theta, period)
    return geometric_factor(spot, theta, period)


def traced_factor(R, sid, theta, period):
    P, D, K = R["periods"], R["dirs"], R["kr2"][sid]
    t = min(max(period, P[0]), P[-1])
    i = max(0, min(len(P) - 2, next((k for k in range(len(P) - 1) if t <= P[k + 1]), len(P) - 2)))
    ft = (t - P[i]) / (P[i + 1] - P[i])
    th = theta % 360
    fade = 1.0
    if th < D[0] or th > D[-1]:                      # outside 170-350: fade from the nearest edge
        edge = D[0] if abs(angdiff(th, D[0])) < abs(angdiff(th, D[-1])) else D[-1]
        fade = math.exp(-((angdiff(th, edge) / 15) ** 2))
        th = edge
    step = D[1] - D[0]
    j = min(len(D) - 2, int((th - D[0]) // step))
    fd = (th - D[j]) / step
    v = lambda p: K[p][j] * (1 - fd) + K[p][j + 1] * fd
    return fade * (v(i) * (1 - ft) + v(i + 1) * ft)


def geometric_factor(spot, theta, period):
    """Version 1 estimate from coastline only (straight contours + window + wrap)."""
    win = spot["window_land_m"]
    base = [ray_open(d) for d in win]
    sig_w = max(2.0, 2 + 1.0 * (period - 8))           # wrap width grows with period
    reach = 3 * int(sig_w) + 1
    wrapped = [max(base[(d + k) % 360] * math.exp(-(k / sig_w) ** 2) for k in range(-reach, reach + 1))
               for d in range(360)]
    sig_s = min(30.0, max(8.0, 30 - 1.5 * (period - 6)))   # directional spread
    num = den = 0.0
    for k in range(-int(2.5 * sig_s), int(2.5 * sig_s) + 1):
        d = theta + k
        g = math.exp(-0.5 * (k / sig_s) ** 2)
        a = math.radians(angdiff(d, spot["facing"]))
        num += g * wrapped[int(round(d)) % 360] * max(math.cos(a), 0.0)
        den += g
    return num / den


def breaking_height_m(h0_m, period):
    return 0.39 * G ** 0.2 * (period * h0_m ** 2) ** 0.4 if h0_m > 0 else 0.0


def wind_factor(spot, wdir, wspd):
    if wspd is None or wspd <= 0:
        return 1.0, "calm", 1.0
    offshore_from = (spot["facing"] + 180) % 360
    delta = abs(angdiff(wdir, offshore_from))
    shelter = 1.0
    if delta > 60:
        ds = [spot["wind_land_m"][int(round((wdir + k) / 5)) % 72] for k in (-5, 0, 5)]
        ds = [d for d in ds if d is not None]
        if ds:
            d = min(ds)
            shelter = 0.35 if d < 1000 else 0.55 if d < 2500 else 0.75 if d < 4000 else 1.0
    seff = wspd * shelter
    k = interp(delta, WIND_K)
    f = 1 - k * min(1.0, max(0.0, (seff - 4) / 16))
    if delta <= 60 and seff > 18:
        f *= max(0.7, 1 - (seff - 18) / 40)
    label = ("offshore" if delta <= 45 else "cross-offshore" if delta <= 80 else
             "cross-shore" if delta <= 110 else "cross-onshore" if delta <= 145 else "onshore")
    if seff < 4:
        label = "light " + label
    if shelter < 1:
        label += " (sheltered)"
    return f, label, shelter


def score_spot(spot, swells, wind=(None, 0)):
    """swells: list of (height_ft, period_s, dir_from_deg). Returns dict."""
    side = headland_side(spot)
    comps = []
    for hft, per, th in swells:
        if hft <= 0:
            continue
        F = energy_factor(spot, th, per)
        hb = breaking_height_m(hft * FT * math.sqrt(F), per)
        L0 = G * per ** 2 / (2 * math.pi)
        slope = spot.get("slope_measured") or spot["slope"]
        xi = slope / math.sqrt(hb / L0) if hb > 0 else 0
        alpha = angdiff(th, spot["facing"])
        comps.append(dict(h_ft=hft, period=per, dir=th, energy_factor=F, hb_m=hb,
                          xi=xi, alpha=alpha, q_dir=dir_quality(spot["type"], alpha, side),
                          q_shape=interp(xi, SHAPE_XI)))
    if not comps:
        return dict(score=0, face_ft=0, components=[], wind_label="", notes=["flat"])
    E = sum(c["hb_m"] ** 2 for c in comps) or 1e-9
    hb_tot = math.sqrt(E)
    face_ft = hb_tot / FT
    for c in comps:
        c["share"] = c["hb_m"] ** 2 / E
    q = sum(c["share"] * c["q_dir"] * c["q_shape"] for c in comps)
    # multi-swell interaction relative to the dominant component
    dom = max(comps, key=lambda c: c["share"])
    inter = 1.0
    notes = []
    for c in comps:
        if c is dom or c["share"] < 0.1:
            continue
        cross = abs(angdiff(c["dir"], dom["dir"]))
        if spot["type"] in ("beach", "jetty"):
            if 20 <= cross <= 80:
                inter += 0.25 * c["share"]
                notes.append(f"combo swell ({cross:.0f}° apart) adds peaks")
        else:
            pen = 0.4 * c["share"] * min(cross, 60) / 60
            inter -= pen
            if pen > 0.03:
                notes.append(f"cross swell ({cross:.0f}° apart) makes lines lumpy")
    inter = min(inter, 1.15)
    size = interp(face_ft, SIZE_FT[spot["type"]])
    wf, wlabel, shelter = wind_factor(spot, *wind)
    score = 10 * size * q * inter * wf
    return dict(score=round(min(score, 10), 2), face_ft=round(face_ft, 1), size_q=round(size, 2),
                dir_shape_q=round(q, 2), interaction=round(inter, 2), wind_q=round(wf, 2),
                wind_label=wlabel, headland_side=side, components=comps, notes=notes)


def category(score):
    return ("Best" if score >= 7 else "Good" if score >= 5 else "Fair" if score >= 3
            else "Poor" if score >= 1 else "Flat / blocked")


def direction_table(spot, h_ft=8, period=14, dirs=range(180, 345, 5)):
    rows = []
    for d in dirs:
        r = score_spot(spot, [(h_ft, period, d)])
        rows.append(dict(dir=d, score=r["score"], face_ft=r["face_ft"], category=category(r["score"])))
    return rows


def load(path="data/geometry.json"):
    return json.load(open(path))


def rank(spots, swells, wind=(None, 0)):
    out = [(s, score_spot(s, swells, wind)) for s in spots]
    return sorted(out, key=lambda t: -t[1]["score"])


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="Rank Oregon spots for given swells and wind")
    ap.add_argument("--swell", action="append", required=True,
                    help="height_ft,period_s,dir_deg  (repeat for multi-swell)")
    ap.add_argument("--wind", default="0,0", help="dir_deg,speed_kt")
    a = ap.parse_args()
    sw = [tuple(float(v) for v in s.split(",")) for s in a.swell]
    wd = tuple(float(v) for v in a.wind.split(","))
    for s, r in rank(load(), sw, wd):
        print(f"{r['score']:5.1f} {category(r['score']):14s} {s['name']:30s} ~{r['face_ft']:4.1f} ft  "
              f"wind: {r['wind_label']:28s} {'; '.join(r['notes'])}")
