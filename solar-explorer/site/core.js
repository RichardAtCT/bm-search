/* Shared science code: used by the page, its worker, and the GitHub issue checker (node).
   Needs Orbit (orbit.js) loaded first. */
(function (G) {
'use strict';
const O = G.Orbit, D2R = O.D2R, TAU = Math.PI * 2;
let C = [], EPOCH = 0, COMETS = [];
const ras = ra => { const h = ra / 15, H = Math.floor(h), m = (h - H) * 60, M = Math.floor(m); return `${String(H).padStart(2, '0')}h ${String(M).padStart(2, '0')}m ${((m - M) * 60).toFixed(0).padStart(2, '0')}s`; };
const COLS = [4, 4, 4, 2, 2, 2, 1, 1, 1, 1];
function unshuffle(src, N) {
  const out = new Uint8Array(src.length); let off = 0;
  for (const k of COLS) {
    if (k === 1) out.set(src.subarray(off, off + N), off);
    else for (let b = 0; b < k; b++) { const base = off + b * N; for (let j = 0; j < N; j++) out[off + j * k + b] = src[base + j]; }
    off += k * N;
  }
  return out.buffer;
}
// raw IDAT stream of our greyscale PNGs; the caller inflates it (DecompressionStream in browsers, zlib in node)
function pngIdat(buf) {
  const dv = new DataView(buf.buffer, buf.byteOffset, buf.byteLength), idat = []; let p = 8, w = 0, h = 0;
  while (p < buf.length) {
    const len = dv.getUint32(p), type = String.fromCharCode(buf[p + 4], buf[p + 5], buf[p + 6], buf[p + 7]);
    if (type === 'IHDR') { w = dv.getUint32(p + 8); h = dv.getUint32(p + 12); } else if (type === 'IDAT') idat.push(buf.subarray(p + 8, p + 8 + len)); else if (type === 'IEND') break;
    p += 12 + len;
  }
  return { w, h, idat };
}
function unfilter(raw, w, h, rawLen) {
  const out = new Uint8Array(rawLen);
  for (let r = 0, o = 0; r < h && o < rawLen; r++) { const n = Math.min(w, rawLen - o); out.set(raw.subarray(r * (w + 1) + 1, r * (w + 1) + 1 + n), o); o += n; }
  return out;
}
function view(buf, N) {
  return { n: N, a: new Float32Array(buf, 0, N), e: new Float32Array(buf, 4 * N, N), M: new Float32Array(buf, 8 * N, N),
    i: new Uint16Array(buf, 12 * N, N), node: new Uint16Array(buf, 14 * N, N), peri: new Uint16Array(buf, 16 * N, N),
    H: new Uint8Array(buf, 18 * N, N), cls: new Uint8Array(buf, 19 * N, N) };
}
function posOf(c, j, t, out) {
  return O.posEll(c.a[j], c.e[j], c.i[j] / 65535 * Math.PI, c.node[j] / 65535 * TAU, c.peri[j] / 65535 * TAU, c.M[j] * D2R, EPOCH, t, out);
}
function cometPos(k, t, out) { const c = COMETS[k]; return O.posPeri(c.q, c.e, c.i * D2R, c.node * D2R, c.w * D2R, c.tp, t, out); }
function passes(c, j, f) {
  const cl = c.cls[j]; if (!((f.mask >> (cl & 31)) & 1)) return false;
  const H = c.H[j] / 8 - 2; if (H < f.hlo || H > f.hhi) return false;
  const a = c.a[j], la = Math.log10(a); if (la < f.alo || la > f.ahi) return false;
  const e = c.e[j]; if (a * (1 - e) < f.qlo || e > f.emax) return false;
  if (c.i[j] / 65535 * 180 > f.imax) return false;
  return (cl & f.req) === f.req && (cl & f.forbid) === 0;
}

function cone(m) { // m: {t (JD UTC), ra, dec (deg), r (arcmin), vmax}
  const tt = m.t + 69.184 / 86400, E = O.earthPos(tt), rE = Math.hypot(...E), out = [], p = [0, 0, 0];
  const at = (pos) => { const g = [pos[0] - E[0], pos[1] - E[1], pos[2] - E[2]], [r1, d1] = O.radec(O.eclToEq(g)); return { s: O.sep(m.ra, m.dec, r1, d1) * 60, g, ra: r1, dec: d1 }; };
  const consider = (posAt, H, info) => {
    posAt(tt, p); let c = at(p); if (c.s > m.r + 120) return;
    const delta = Math.hypot(...c.g); posAt(tt - delta * 0.0057755183, p); c = at(p); if (c.s > m.r) return;
    const r = Math.hypot(...p), V = H == null ? NaN : O.vmag(H, 0.15, r, delta, rE); if (V > m.vmax) return;
    const c2 = at(posAt(tt + 1 / 24 - delta * 0.0057755183, [0, 0, 0]));
    const rate = O.sep(c.ra, c.dec, c2.ra, c2.dec) * 3600;
    let pa = Math.atan2((c2.ra - c.ra) * Math.cos(c.dec * D2R), c2.dec - c.dec) / D2R; if (pa < 0) pa += 360;
    out.push({ ...info, sep: c.s, V, r, delta, rate, pa });
  };
  C.forEach((c, ci) => { for (let j = 0; j < c.n; j++) consider((t2, o) => posOf(c, j, t2, o), c.H[j] / 8 - 2, { type: 'mp', ci, j, a: c.a[j], key: 'm' + ci + '_' + j }); });
  COMETS.forEach((cm, k) => consider((t2, o) => cometPos(k, t2, o), cm.H, { type: 'comet', k, a: COMETS[k].e < 1 ? COMETS[k].q / (1 - COMETS[k].e) : 1e4, key: 'c' + k }));
  return out.sort((a, b) => a.sep - b.sep);
}

function parseAngle(s, isRA) {
  s = String(s).trim(); if (!s) return NaN;
  if (/[:\sh]/.test(s)) {
    const neg = /^-|^−/.test(s), p = s.replace(/^[-+−]/, '').split(/[:\shdms°'"′″]+/).filter(Boolean).map(Number);
    const v = (p[0] || 0) + (p[1] || 0) / 60 + (p[2] || 0) / 3600; return (neg ? -v : v) * (isRA ? 15 : 1);
  }
  return Number(s.replace('−', '-'));
}
// returns objects within radius (arcmin) of ra/dec at time t (JD UTC)
function parseObs(text) {
  const dets = [], bad = [];
  for (const raw of text.split(/\r?\n/)) {
    const L = raw.replace(/\s+$/, ''); if (!L.trim()) continue;
    if (L.length >= 77 && /^\d{4} \d\d \d\d\.\d+$/.test(L.slice(15, 32).trim())) { // MPC 80-column
      const y = +L.slice(15, 19), mo = +L.slice(20, 22), dd = +L.slice(23, 32);
      const jd = O.jdFromDate(new Date(Date.UTC(y, mo - 1, 1))) + dd - 1;
      dets.push({ jd, ra: parseAngle(L.slice(32, 44), true), dec: parseAngle(L.slice(44, 56), false), mag: parseFloat(L.slice(65, 70)) || null, band: L.slice(70, 71).trim(), code: L.slice(77, 80).trim() });
      continue;
    }
    const tk = L.trim().split(/\s+/); let jd, rest;
    if (/^\d{7}(\.\d+)?$/.test(tk[0])) { jd = +tk[0]; rest = tk.slice(1); }
    else if (/^\d{4}-\d\d-\d\d[T ]?/.test(tk[0])) {
      let ds = tk[0]; rest = tk.slice(1); if (!ds.includes('T') && rest[0] && /^\d\d:\d\d/.test(rest[0])) ds += 'T' + rest.shift();
      if (!ds.includes('T')) ds += 'T00:00:00'; jd = O.jdFromDate(new Date(ds.replace(/Z?$/, 'Z')));
    } else { bad.push(raw); continue; }
    const ra = parseAngle(rest[0], /:/.test(rest[0] || '')) , dec = parseAngle(rest[1], false);
    if (!Number.isFinite(jd) || !Number.isFinite(ra) || !Number.isFinite(dec)) { bad.push(raw); continue; }
    dets.push({ jd, ra, dec, mag: rest[2] ? parseFloat(rest[2]) : null });
  }
  dets.sort((a, b) => a.jd - b.jd);
  return { dets, bad };
}
function motion(dets) {
  const a = dets[0], b = dets[dets.length - 1], hrs = (b.jd - a.jd) * 24;
  const rate = O.sep(a.ra, a.dec, b.ra, b.dec) * 3600 / hrs;
  let pa = Math.atan2(((b.ra - a.ra + 540) % 360 - 180) * Math.cos(a.dec * D2R), b.dec - a.dec) / D2R; if (pa < 0) pa += 360;
  const E = O.earthPos(a.jd), sunG = O.eclToEq([-E[0], -E[1], -E[2]]), [sra, sdec] = O.radec(sunG);
  const elong = O.sep(a.ra, a.dec, sra, sdec);
  const r = O.distFromRate(rate);
  return { rate, pa, hrs, elong, r };
}
function mpc80(dets, code, band, tmp = 'ORRY001') {
  const p2 = n => String(n).padStart(2, '0');
  return dets.map(d => {
    const dt = O.dateFromJd(d.jd), day = dt.getUTCDate() + (dt.getUTCHours() * 3600 + dt.getUTCMinutes() * 60 + dt.getUTCSeconds() + dt.getUTCMilliseconds() / 1000) / 86400;
    const rs = Math.round(((d.ra % 360 + 360) % 360) / 15 * 3600 * 1000) / 1000, H = Math.floor(rs / 3600) % 24, M = Math.floor(rs % 3600 / 60), s = rs % 60;
    const as = Math.round(Math.abs(d.dec) * 3600 * 100) / 100, D = Math.floor(as / 3600), DM = Math.floor(as % 3600 / 60), ds = as % 60;
    const date = `${dt.getUTCFullYear()} ${p2(dt.getUTCMonth() + 1)} ${day.toFixed(6).padStart(9, '0')}`;
    const ra = `${p2(H)} ${p2(M)} ${s.toFixed(3).padStart(6, '0')}`, de = `${d.dec < 0 ? '-' : '+'}${p2(D)} ${p2(DM)} ${ds.toFixed(2).padStart(5, '0')}`;
    const mag = d.mag ? d.mag.toFixed(1).padStart(5) : '     ';
    return `     ${tmp.padEnd(7)}  C${date} ${ra} ${de}         ${mag}${(band || ' ').slice(0, 1)}      ${(code || '500').padEnd(3).slice(0, 3)}`;
  }).join('\n');
}

// Does a tracklet match a known object? h1/h2: cone results at the first and last detection.
function judge(dets, h1, h2) {
  const m = motion(dets), yrs = Math.abs(dets[0].jd - EPOCH) / 365.25;
  const tol = h => 2 + yrs * (h.a < 6 ? 6 : 0.5); // arcmin: two-body drift grows with time from epoch
  const both = h1.map(h => ({ h, h2: h2.find(x => x.key === h.key) })).filter(x => x.h2);
  const match = both.find(x => x.h.sep < tol(x.h) && x.h2.sep < tol(x.h) && Math.abs(x.h.rate - m.rate) < Math.max(0.3, 0.3 * m.rate) && Math.abs(((x.h.pa - m.pa + 540) % 360) - 180) < 25);
  const close = h1.find(h => h.sep < Math.min(2, tol(h)));
  return { m, yrs, rad: yrs > 1.5 ? 30 : 10, match: match ? match.h : null, close: !match && close ? close : null };
}
const init = (epoch, comets) => { EPOCH = epoch; COMETS = comets; };
const addChunk = (ci, buf, n) => { C[ci] = view(buf, n); };
G.Core = { unshuffle, pngIdat, unfilter, view, posOf, cometPos, passes, cone, parseAngle, parseObs, motion, mpc80, judge, init, addChunk, chunks: () => C };
})(typeof globalThis !== 'undefined' ? globalThis : this);
