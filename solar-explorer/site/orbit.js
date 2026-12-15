/* Two-body orbit maths shared by the page and the node tests.
   Frame: heliocentric ecliptic J2000, au, days (TT ~ UTC + 69 s, ignored below 1'). */
(function (G) {
  'use strict';
  const D2R = Math.PI / 180, K = 0.01720209895; // Gaussian gravitational constant (rad/day)
  const KDEG = K / D2R;                          // 0.98560768 deg/day
  const OBL = 23.4392911 * D2R;                  // obliquity of the ecliptic, J2000
  const J2000 = 2451545.0;

  // JPL "Approximate positions of the planets" (Standish), valid 1800-2050.
  // a(au) e I(deg) L(deg) varpi(deg) Omega(deg), then rates per Julian century.
  const PLANETS = [
    ['Mercury', [0.38709927, 0.20563593, 7.00497902, 252.25032350, 77.45779628, 48.33076593], [0.00000037, 0.00001906, -0.00594749, 149472.67411175, 0.16047689, -0.12534081], '#b9b1a6'],
    ['Venus', [0.72333566, 0.00677672, 3.39467605, 181.97909950, 131.60246718, 76.67984255], [0.00000390, -0.00004107, -0.00078890, 58517.81538729, 0.00268329, -0.27769418], '#e8cf9a'],
    ['Earth', [1.00000261, 0.01671123, -0.00001531, 100.46457166, 102.93768193, 0.0], [0.00000562, -0.00004392, -0.01294668, 35999.37244981, 0.32327364, 0.0], '#5fa8ff'],
    ['Mars', [1.52371034, 0.09339410, 1.84969142, -4.55343205, -23.94362959, 49.55953891], [0.00001847, 0.00007882, -0.00813131, 19140.30268499, 0.44441088, -0.29257343], '#e2643c'],
    ['Jupiter', [5.20288700, 0.04838624, 1.30439695, 34.39644051, 14.72847983, 100.47390909], [-0.00011607, -0.00013253, -0.00183714, 3034.74612775, 0.21252668, 0.20469106], '#d8b48a'],
    ['Saturn', [9.53667594, 0.05386179, 2.48599187, 49.95424423, 92.59887831, 113.66242448], [-0.00125060, -0.00050991, 0.00193609, 1222.49362201, -0.41897216, -0.28867794], '#ecd9a6'],
    ['Uranus', [19.18916464, 0.04725744, 0.77263783, 313.23810451, 170.95427630, 74.01692503], [-0.00196176, -0.00004397, -0.00242939, 428.48202785, 0.40805281, 0.04240589], '#9fe3e8'],
    ['Neptune', [30.06992276, 0.00859048, 1.77004347, -55.12002969, 44.96476227, 131.78422574], [0.00026291, 0.00005105, 0.00035372, 218.45945325, -0.32241464, -0.01262724], '#5b7cff'],
  ];

  function kepE(M, e) { // elliptic Kepler equation, M in rad
    M = M % (2 * Math.PI); if (M > Math.PI) M -= 2 * Math.PI; if (M < -Math.PI) M += 2 * Math.PI;
    let E = e < 0.8 ? M : (M >= 0 ? Math.PI : -Math.PI);
    for (let k = 0; k < 30; k++) {
      const d = (E - e * Math.sin(E) - M) / (1 - e * Math.cos(E));
      E -= d; if (Math.abs(d) < 1e-12) break;
    }
    return E;
  }

  // perifocal (x, y) -> ecliptic, angles in rad
  function rot(x, y, i, node, w, out, o) {
    const cw = Math.cos(w), sw = Math.sin(w), cn = Math.cos(node), sn = Math.sin(node), ci = Math.cos(i), si = Math.sin(i);
    out[o] = x * (cw * cn - sw * sn * ci) - y * (sw * cn + cw * sn * ci);
    out[o + 1] = x * (cw * sn + sw * cn * ci) + y * (cw * cn * ci - sw * sn);
    out[o + 2] = x * (sw * si) + y * (cw * si);
    return out;
  }

  // elliptic elements with mean anomaly M0 (rad) at epoch T0
  function posEll(a, e, i, node, w, M0, T0, t, out = [0, 0, 0], o = 0) {
    const n = K / Math.pow(a, 1.5);
    const E = kepE(M0 + n * (t - T0), e);
    return rot(a * (Math.cos(E) - e), a * Math.sqrt(1 - e * e) * Math.sin(E), i, node, w, out, o);
  }

  // perihelion-form elements (comets): q, e, tp; any e
  function posPeri(q, e, i, node, w, tp, t, out = [0, 0, 0], o = 0) {
    const dt = t - tp;
    let x, y;
    if (e < 0.98) {
      const a = q / (1 - e), M = K / Math.pow(a, 1.5) * dt, E = kepE(M, e);
      x = a * (Math.cos(E) - e); y = a * Math.sqrt(1 - e * e) * Math.sin(E);
    } else if (e > 1.02) {
      const a = q / (e - 1), M = K / Math.pow(a, 1.5) * dt;
      let H = Math.asinh(M / e);
      for (let k = 0; k < 50; k++) { const d = (e * Math.sinh(H) - H - M) / (e * Math.cosh(H) - 1); H -= d; if (Math.abs(d) < 1e-12) break; }
      x = a * (e - Math.cosh(H)); y = a * Math.sqrt(e * e - 1) * Math.sinh(H);
    } else { // near-parabolic: Barker's equation (parabolic approximation)
      const W = 3 * K * Math.sqrt(1 / (2 * q * q * q)) * dt;
      const Y = Math.cbrt(W / 2 + Math.sqrt(W * W / 4 + 1));
      const s = Y - 1 / Y; // tan(nu/2)
      const nu = 2 * Math.atan(s), r = q * (1 + s * s);
      x = r * Math.cos(nu); y = r * Math.sin(nu);
    }
    return rot(x, y, i, node, w, out, o);
  }

  function planetEl(p, t) {
    const T = (t - J2000) / 36525, e0 = p[1], r = p[2], el = e0.map((v, k) => v + r[k] * T);
    const [a, e, I, L, varpi, node] = el;
    return { a, e, i: I * D2R, node: node * D2R, w: (varpi - node) * D2R, M: (L - varpi) * D2R };
  }
  function planetPos(p, t, out = [0, 0, 0]) {
    const q = planetEl(p, t);
    const E = kepE(q.M, q.e);
    return rot(q.a * (Math.cos(E) - q.e), q.a * Math.sqrt(1 - q.e * q.e) * Math.sin(E), q.i, q.node, q.w, out, 0);
  }
  const earthPos = (t, out) => planetPos(PLANETS[2], t, out);

  function eclToEq(v) {
    const c = Math.cos(OBL), s = Math.sin(OBL);
    return [v[0], v[1] * c - v[2] * s, v[1] * s + v[2] * c];
  }
  function eqToEcl(v) {
    const c = Math.cos(OBL), s = Math.sin(OBL);
    return [v[0], v[1] * c + v[2] * s, -v[1] * s + v[2] * c];
  }
  function radec(v) { // equatorial vector -> [ra deg, dec deg]
    const r = Math.hypot(v[0], v[1], v[2]);
    let ra = Math.atan2(v[1], v[0]) / D2R; if (ra < 0) ra += 360;
    return [ra, Math.asin(v[2] / r) / D2R];
  }
  function sep(ra1, d1, ra2, d2) { // degrees
    const a = Math.sin((d2 - d1) * D2R / 2) ** 2 + Math.cos(d1 * D2R) * Math.cos(d2 * D2R) * Math.sin((ra2 - ra1) * D2R / 2) ** 2;
    return 2 * Math.asin(Math.min(1, Math.sqrt(a))) / D2R;
  }
  // H,G apparent magnitude
  function vmag(H, G, r, delta, earthSunDist) {
    const cosph = (r * r + delta * delta - earthSunDist * earthSunDist) / (2 * r * delta);
    const ph = Math.acos(Math.max(-1, Math.min(1, cosph)));
    const t = Math.tan(ph / 2);
    const p1 = Math.exp(-3.33 * Math.pow(t, 0.63)), p2 = Math.exp(-1.87 * Math.pow(t, 1.22));
    return H + 5 * Math.log10(r * delta) - 2.5 * Math.log10((1 - G) * p1 + G * p2);
  }
  // calendar <-> JD (UTC treated as TT)
  function jdFromDate(d) { return d.getTime() / 86400000 + 2440587.5; }
  function dateFromJd(jd) { return new Date((jd - 2440587.5) * 86400000); }

  // Distance from sky motion, assuming a circular orbit seen at opposition (au, au).
  // rate("/hr) = 147.9 (1 - r^-1/2) / (r - 1)
  function distFromRate(rateArcsecHr) {
    if (!(rateArcsecHr > 0)) return null;
    let lo = 1.02, hi = 5000;
    const f = r => 147.9 * (1 - 1 / Math.sqrt(r)) / (r - 1) - rateArcsecHr;
    if (f(lo) < 0) return lo; if (f(hi) > 0) return hi;
    for (let k = 0; k < 80; k++) { const m = Math.sqrt(lo * hi); if (f(m) > 0) lo = m; else hi = m; }
    return Math.sqrt(lo * hi);
  }

  G.Orbit = { D2R, K, KDEG, OBL, J2000, PLANETS, kepE, rot, posEll, posPeri, planetEl, planetPos, earthPos,
    eclToEq, eqToEcl, radec, sep, vmag, jdFromDate, dateFromJd, distFromRate };
})(typeof globalThis !== 'undefined' ? globalThis : this);
