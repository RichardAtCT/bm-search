/* Background worker: the two jobs that touch every orbit on the CPU (picking a clicked object,
   and the "Is it known?" cone search), kept off the page's main thread. */
importScripts('orbit.js');
const O = self.Orbit, D2R = O.D2R, TAU = Math.PI * 2;
let C = [], EPOCH = 0, COMETS = [];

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

function pick(m) {
  const p = [0, 0, 0], E = m.E, asp = m.W / m.H, R = Math.hypot(...E); let best = null, bd = m.bd;
  for (let ci = 0; ci < C.length; ci++) {
    const c = C[ci];
    for (let j = 0; j < c.n; j++) {
      if (!passes(c, j, m.f)) continue;
      posOf(c, j, m.t, p);
      let sx, sy;
      if (m.sky) {
        const g = [p[0] - E[0], p[1] - E[1], p[2] - E[2]], [ra, dec] = O.radec(O.eclToEq(g));
        let dra = (ra * D2R - m.sra) % TAU; if (dra > Math.PI) dra -= TAU; if (dra < -Math.PI) dra += TAU;
        sx = (-dra * m.sscale / asp * 0.5 + 0.5) * m.W; sy = (0.5 - (dec * D2R - m.sdec) * m.sscale * 0.5) * m.H;
      } else {
        const M = m.MVP, w = M[3] * p[0] + M[7] * p[1] + M[11] * p[2] + M[15]; if (w <= 0) continue;
        sx = ((M[0] * p[0] + M[4] * p[1] + M[8] * p[2] + M[12]) / w * 0.5 + 0.5) * m.W;
        sy = (0.5 - (M[1] * p[0] + M[5] * p[1] + M[9] * p[2] + M[13]) / w * 0.5) * m.H;
      }
      const d = (sx - m.x) ** 2 + (sy - m.y) ** 2; if (d >= bd) continue;
      if (m.sky) { const D = Math.hypot(p[0] - E[0], p[1] - E[1], p[2] - E[2]); if (O.vmag(c.H[j] / 8 - 2, 0.15, Math.hypot(...p), D, R) > m.f.vmax) continue; }
      bd = d; best = { ci, j };
    }
  }
  return best && { ...best, d: bd };
}

function cone(m) {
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
  C.forEach((c, ci) => { for (let j = 0; j < c.n; j++) consider((t2, o) => posOf(c, j, t2, o), c.H[j] / 8 - 2, { type: 'mp', ci, j }); });
  COMETS.forEach((cm, k) => consider((t2, o) => cometPos(k, t2, o), cm.H, { type: 'comet', k }));
  return out.sort((a, b) => a.sep - b.sep);
}

onmessage = ({ data: m }) => {
  if (m.op === 'init') { EPOCH = m.epoch; COMETS = m.comets; return; }
  if (m.op === 'chunk') { C[m.ci] = view(m.buf, m.n); return; }
  const res = m.op === 'pick' ? pick(m) : m.op === 'cone' ? cone(m) : null;
  postMessage({ id: m.id, res });
};
