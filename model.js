// JavaScript port of model.py (keep the two in sync; test_parity.py checks them).
const SM = (() => {
  const G = 9.81, FT = 0.3048;
  const interp = (x, p) => {
    if (x <= p[0][0]) return p[0][1];
    for (let i = 1; i < p.length; i++) if (x <= p[i][0]) {
      const [x0, y0] = p[i - 1], [x1, y1] = p[i];
      return y0 + (y1 - y0) * (x - x0) / (x1 - x0);
    }
    return p[p.length - 1][1];
  };
  const mod = (a, n) => ((a % n) + n) % n;
  const angdiff = (a, b) => mod(a - b + 180, 360) - 180;
  const pyRound = x => { const f = Math.floor(x), d = x - f; return d > 0.5 ? f + 1 : d < 0.5 ? f : (f % 2 === 0 ? f : f + 1); };
  const SIZE_FT = {
    beach: [[0, 0], [1.5, 0], [3, 0.8], [4, 1], [7, 1], [10, 0.5], [14, 0.2], [20, 0.05]],
    jetty: [[0, 0], [1.5, 0], [3, 0.85], [4, 1], [8, 1], [12, 0.45], [16, 0.15]],
    lee: [[0, 0], [1.5, 0], [3, 0.85], [4, 1], [9, 1], [13, 0.5], [18, 0.15]],
    bigreef: [[0, 0], [12, 0], [18, 0.8], [22, 1], [45, 1], [60, 0.6]],
  };
  const SHAPE_XI = [[0, 0.45], [0.08, 0.55], [0.15, 0.8], [0.25, 1], [1.5, 1], [3.3, 0.6], [5, 0.3]];
  const WIND_K = [[0, 0], [45, 0], [70, 0.1], [100, 0.45], [135, 0.7], [180, 0.85]];

  function dirQuality(kind, alpha, side) {
    const a = Math.abs(alpha);
    if (kind === 'beach' || kind === 'jetty') {
      const q = interp(a, [[0, 1], [20, 1], [60, 0.55], [90, 0.3], [180, 0.3]]);
      return Math.min(1, q + (kind === 'jetty' ? 0.05 : 0));
    }
    if (kind === 'bigreef') return interp(a, [[0, 1], [25, 1], [60, 0.5], [90, 0.25], [180, 0.25]]);
    const w = alpha * (side || 1);
    return interp(w, [[-90, 0.3], [-60, 0.45], [-20, 0.75], [0, 0.85], [15, 1], [45, 1], [70, 0.6], [90, 0.3]]);
  }
  function headlandSide(s) {
    if ('side' in s) return s.side;
    const f = s.facing, win = s.window_land_m, near = d => d !== null && d < 5000;
    let cw = 0, ccw = 0;
    for (let k = 20; k <= 90; k++) {
      if (near(win[mod(pyRound(f + k), 360)])) cw++;
      if (near(win[mod(pyRound(f - k), 360)])) ccw++;
    }
    if (Math.abs(cw - ccw) < 5) return 0;
    return cw > ccw ? 1 : -1;
  }
  const rayOpen = d => d === null ? 1 : Math.min(0.8, d / 50000);
  const wrapCache = new Map();
  function wrapped(s, period) {
    const key = s.id + '|' + period;
    if (wrapCache.has(key)) return wrapCache.get(key);
    const base = s.window_land_m.map(rayOpen);
    const sig = Math.max(2, 2 + (period - 8)), reach = 3 * Math.trunc(sig) + 1;
    const out = [];
    for (let d = 0; d < 360; d++) {
      let m = 0;
      for (let k = -reach; k <= reach; k++) m = Math.max(m, base[mod(d + k, 360)] * Math.exp(-((k / sig) ** 2)));
      out.push(m);
    }
    wrapCache.set(key, out);
    return out;
  }
  let REF = null;
  const setRefraction = r => { REF = r; };
  function tracedFactor(sid, theta, period) {
    const P = REF.periods, D = REF.dirs, K = REF.kr2[sid];
    const t = Math.min(Math.max(period, P[0]), P[P.length - 1]);
    let i = P.length - 2;
    for (let k = 0; k < P.length - 1; k++) if (t <= P[k + 1]) { i = k; break; }
    i = Math.max(0, Math.min(P.length - 2, i));
    const ft = (t - P[i]) / (P[i + 1] - P[i]);
    let th = mod(theta, 360), fade = 1;
    if (th < D[0] || th > D[D.length - 1]) {
      const edge = Math.abs(angdiff(th, D[0])) < Math.abs(angdiff(th, D[D.length - 1])) ? D[0] : D[D.length - 1];
      fade = Math.exp(-((angdiff(th, edge) / 15) ** 2));
      th = edge;
    }
    const step = D[1] - D[0];
    const j = Math.min(D.length - 2, Math.floor((th - D[0]) / step));
    const fd = (th - D[j]) / step;
    const v = p => K[p][j] * (1 - fd) + K[p][j + 1] * fd;
    return fade * (v(i) * (1 - ft) + v(i + 1) * ft);
  }
  function energyFactor(s, theta, period) {
    if (REF && REF.kr2[s.id]) return tracedFactor(s.id, theta, period);
    const w = wrapped(s, period);
    const sig = Math.min(30, Math.max(8, 30 - 1.5 * (period - 6)));
    const K = Math.trunc(2.5 * sig);
    let num = 0, den = 0;
    for (let k = -K; k <= K; k++) {
      const d = theta + k, g = Math.exp(-0.5 * (k / sig) ** 2);
      const a = angdiff(d, s.facing) * Math.PI / 180;
      num += g * w[mod(pyRound(d), 360)] * Math.max(Math.cos(a), 0);
      den += g;
    }
    return num / den;
  }
  const breakingHeight = (h0, T) => h0 > 0 ? 0.39 * G ** 0.2 * (T * h0 * h0) ** 0.4 : 0;

  function windFactor(s, wdir, wspd) {
    if (wspd == null || wspd <= 0) return { f: 1, label: 'calm', shelter: 1 };
    const offFrom = mod(s.facing + 180, 360);
    const delta = Math.abs(angdiff(wdir, offFrom));
    let shelter = 1;
    if (delta > 60) {
      const ds = [-5, 0, 5].map(k => s.wind_land_m[mod(pyRound((wdir + k) / 5), 72)]).filter(d => d !== null);
      if (ds.length) {
        const d = Math.min(...ds);
        shelter = d < 1000 ? 0.35 : d < 2500 ? 0.55 : d < 4000 ? 0.75 : 1;
      }
    }
    const seff = wspd * shelter;
    let f = 1 - interp(delta, WIND_K) * Math.min(1, Math.max(0, (seff - 4) / 16));
    if (delta <= 60 && seff > 18) f *= Math.max(0.7, 1 - (seff - 18) / 40);
    let label = delta <= 45 ? 'offshore' : delta <= 80 ? 'cross-offshore' : delta <= 110 ? 'cross-shore' : delta <= 145 ? 'cross-onshore' : 'onshore';
    if (seff < 4) label = 'light ' + label;
    if (shelter < 1) label += ' (sheltered)';
    return { f, label, shelter };
  }

  function scoreSpot(s, swells, wind = [null, 0]) {
    const side = headlandSide(s), comps = [];
    for (const [hft, per, th] of swells) {
      if (!(hft > 0)) continue;
      const F = energyFactor(s, th, per);
      const hb = breakingHeight(hft * FT * Math.sqrt(F), per);
      const L0 = G * per * per / (2 * Math.PI);
      const slope = s.slope_measured || s.slope;
      const xi = hb > 0 ? slope / Math.sqrt(hb / L0) : 0;
      const alpha = angdiff(th, s.facing);
      comps.push({ h_ft: hft, period: per, dir: th, energy_factor: F, hb_m: hb, xi, alpha,
        q_dir: dirQuality(s.type, alpha, side), q_shape: interp(xi, SHAPE_XI) });
    }
    if (!comps.length) return { score: 0, face_ft: 0, components: [], wind_label: '', notes: ['flat'] };
    const E = comps.reduce((a, c) => a + c.hb_m ** 2, 0) || 1e-9;
    const face = Math.sqrt(E) / FT;
    comps.forEach(c => c.share = c.hb_m ** 2 / E);
    const q = comps.reduce((a, c) => a + c.share * c.q_dir * c.q_shape, 0);
    let dom = comps[0];
    for (const c of comps) if (c.share > dom.share) dom = c;
    let inter = 1;
    const notes = [];
    for (const c of comps) {
      if (c === dom || c.share < 0.1) continue;
      const cross = Math.abs(angdiff(c.dir, dom.dir));
      if (s.type === 'beach' || s.type === 'jetty') {
        if (cross >= 20 && cross <= 80) { inter += 0.25 * c.share; notes.push(`combo swell (${cross.toFixed(0)}° apart) adds peaks`); }
      } else {
        const pen = 0.4 * c.share * Math.min(cross, 60) / 60;
        inter -= pen;
        if (pen > 0.03) notes.push(`cross swell (${cross.toFixed(0)}° apart) makes lines lumpy`);
      }
    }
    inter = Math.min(inter, 1.15);
    const size = interp(face, SIZE_FT[s.type]);
    const w = windFactor(s, wind[0], wind[1]);
    const score = Math.min(10 * size * q * inter * w.f, 10);
    return { score, face_ft: face, size_q: size, dir_shape_q: q, interaction: inter, wind_q: w.f,
      wind_label: w.label, headland_side: side, components: comps, notes };
  }
  const category = x => x >= 7 ? 'Best' : x >= 5 ? 'Good' : x >= 3 ? 'Fair' : x >= 1 ? 'Poor' : 'Flat / blocked';
  return { scoreSpot, category, energyFactor, headlandSide, windFactor, angdiff, setRefraction };
})();
if (typeof module !== 'undefined') module.exports = SM;
