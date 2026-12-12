/* Background worker: the two jobs that touch every orbit on the CPU (picking a clicked object,
   and the "Is it known?" cone search), kept off the page's main thread. */
importScripts('orbit.js', 'core.js');
const O = self.Orbit, K = self.Core, D2R = O.D2R, TAU = Math.PI * 2;
function pick(m) {
  const p = [0, 0, 0], E = m.E, asp = m.W / m.H, R = Math.hypot(...E); let best = null, bd = m.bd;
  for (let ci = 0; ci < K.chunks().length; ci++) {
    const c = K.chunks()[ci];
    for (let j = 0; j < c.n; j++) {
      if (!K.passes(c, j, m.f)) continue;
      K.posOf(c, j, m.t, p);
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

onmessage = ({ data: m }) => {
  if (m.op === 'init') { K.init(m.epoch, m.comets); return; }
  if (m.op === 'chunk') { K.addChunk(m.ci, m.buf, m.n); return; }
  const res = m.op === 'pick' ? pick(m) : m.op === 'cone' ? K.cone(m) : null;
  postMessage({ id: m.id, res });
};
