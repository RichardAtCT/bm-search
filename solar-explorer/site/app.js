{
'use strict';
const O = globalThis.Orbit, D2R = O.D2R, TAU = Math.PI * 2;
const $ = id => document.getElementById(id);
const esc = s => String(s).replace(/[&<>"']/g, c => ({ '&': '&amp;', '<': '&lt;', '>': '&gt;', '"': '&quot;', "'": '&#39;' }[c]));
const fmt = (x, d = 2) => Number.isFinite(x) ? x.toFixed(d) : '–';
const num = x => x.toLocaleString('en-US');

const PAL = ['#ff6b5b', '#ff9f43', '#f6d55c', '#7cc4ff', '#4f8cff', '#7b6cff', '#c77dff', '#3ddc97', '#ff8fc8', '#5ee7ff', '#a3e85a', '#ffffff', '#8a8f9c'];
const hex3 = h => [1, 3, 5].map(k => parseInt(h.slice(k, k + 2), 16) / 255);

// ---------- state ----------
const S = {
  meta: null, chunks: [], comets: [], total: 0,
  t: O.jdFromDate(new Date()), rate: 7, dir: 1, playing: true,
  mask: 0x1fff, hlo: -2, hhi: 30, alo: -0.5, ahi: 4, qlo: 0, emax: 1, imax: 180,
  pha: false, hide1: false, only1: false, cmode: 0, psize: 1, glow: 1, auto: 1,
  showPlanets: true, showComets: true, showLabels: true, showCands: true,
  cam: { tx: 0, ty: 0, tz: 0, yaw: -1.2, pitch: 0.75, dist: 9 }, fly: null,
  sel: null, follow: false, cands: [], namesReady: false,
  sky: false, sra: 0, sdec: 0, sscale: 1 / Math.PI, vmax: 22,
};

// ---------- WebGL ----------
const cv = $('gl');
const gl = cv.getContext('webgl2', { antialias: true, alpha: false, preserveDrawingBuffer: false });
const GLOK = !!gl; // without WebGL 2 the 3D view is off, but search, checks and candidates still work
if (!GLOK) $('p-explore').insertAdjacentHTML('afterbegin', '<p class="note warn">This browser has no WebGL 2, so the 3D view is off. Search, Is it known? and candidates still work.</p>');

function shader(type, src) {
  const s = gl.createShader(type); gl.shaderSource(s, src); gl.compileShader(s);
  if (!gl.getShaderParameter(s, gl.COMPILE_STATUS)) throw new Error(gl.getShaderInfoLog(s));
  return s;
}
function program(vs, fs) {
  const p = gl.createProgram();
  gl.attachShader(p, shader(gl.VERTEX_SHADER, vs)); gl.attachShader(p, shader(gl.FRAGMENT_SHADER, fs)); gl.linkProgram(p);
  if (!gl.getProgramParameter(p, gl.LINK_STATUS)) throw new Error(gl.getProgramInfoLog(p));
  const u = {}; const n = gl.getProgramParameter(p, gl.ACTIVE_UNIFORMS);
  for (let k = 0; k < n; k++) { const inf = gl.getActiveUniform(p, k); u[inf.name.replace('[0]', '')] = gl.getUniformLocation(p, inf.name); }
  return { p, u };
}

const VS_AST = `#version 300 es
precision highp float; precision highp int;
layout(location=0) in float aA; layout(location=1) in float aE; layout(location=2) in float aM;
layout(location=3) in float aI; layout(location=4) in float aNode; layout(location=5) in float aPeri;
layout(location=6) in float aH; layout(location=7) in uint aCls;
uniform mat4 uMVP; uniform float uDt; uniform uint uMask, uReq, uForbid;
uniform vec2 uH, uLogA; uniform float uQlo, uEmax, uImax, uSize, uGlow, uPx; uniform int uMode;
uniform vec3 uPal[13];
uniform int uSky; uniform vec3 uEarth; uniform vec4 uSkyV; uniform float uVmax; // ra0, dec0 (rad), scale, aspect
out vec4 vCol;
const float PI = 3.14159265359, TAU = 6.28318530718;
vec3 ramp(float t){ t = clamp(t,0.,1.); return clamp(vec3(1.6-abs(4.*t-3.2), 1.4-abs(4.*t-2.), 1.6-abs(4.*t-0.6)), 0., 1.)*0.85+0.15; }
void main(){
  uint c = aCls & 31u;
  float H = aH/8.0 - 2.0;
  float la = log(aA)*0.4342944819;
  float incl = aI*PI;
  bool ok = ((uMask >> c) & 1u) == 1u && H >= uH.x && H <= uH.y && la >= uLogA.x && la <= uLogA.y
    && aA*(1.0-aE) >= uQlo && aE <= uEmax && incl <= uImax && (aCls & uReq) == uReq && (aCls & uForbid) == 0u;
  if (!ok) { gl_Position = vec4(2.,2.,2.,1.); gl_PointSize = 0.; vCol = vec4(0.); return; }
  float n = 0.01720209895/(aA*sqrt(aA));
  float M = mod(radians(aM) + n*uDt, TAU); if (M > PI) M -= TAU;
  float e = aE;
  float E = e < 0.8 ? M : (M >= 0. ? PI : -PI);
  for (int k = 0; k < 10; k++) E -= (E - e*sin(E) - M)/(1.0 - e*cos(E));
  float x = aA*(cos(E)-e), y = aA*sqrt(max(0.,1.0-e*e))*sin(E);
  float W = aPeri*TAU, Nd = aNode*TAU;
  float cw = cos(W), sw = sin(W), cn = cos(Nd), sn = sin(Nd), ci = cos(incl), si = sin(incl);
  vec3 P = vec3(x*(cw*cn - sw*sn*ci) - y*(sw*cn + cw*sn*ci),
                x*(cw*sn + sw*cn*ci) + y*(cw*cn*ci - sw*sn),
                x*(sw*si) + y*(cw*si));
  float sz = 3.4 - (H-10.)*0.13;
  if (uSky == 1) {
    vec3 g = P - uEarth; float D = length(g), r = length(P), R = length(uEarth);
    const float co = 0.917482062, so = 0.397777156;
    vec3 q = vec3(g.x, g.y*co - g.z*so, g.y*so + g.z*co);
    float ra = atan(q.y, q.x), dec = asin(q.z/D);
    float cph = clamp((r*r + D*D - R*R)/(2.*r*D), -1., 1.), t = tan(acos(cph)*0.5);
    float V = H + 5.*log(r*D)*0.4342944819 - 2.5*log(0.85*exp(-3.33*pow(t,0.63)) + 0.15*exp(-1.87*pow(t,1.22)))*0.4342944819;
    if (V > uVmax) { gl_Position = vec4(2.,2.,2.,1.); gl_PointSize = 0.; vCol = vec4(0.); return; }
    float dra = mod(ra - uSkyV.x + 3.0*PI, TAU) - PI;
    gl_Position = vec4(-dra*uSkyV.z/uSkyV.w, (dec - uSkyV.y)*uSkyV.z, 0., 1.);
    sz = 1.6 + (uVmax - V)*0.35;
  } else gl_Position = uMVP*vec4(P,1.0);
  gl_PointSize = uSize*uPx*clamp(sz, 1.2, 7.0);
  vec3 col = uMode==0 ? uPal[c] : uMode==1 ? ramp(incl/(PI/3.)) : uMode==2 ? ramp(e/0.6) : ramp((H-4.)/20.);
  float al = uGlow*clamp(1.5 - (H-8.)*0.06, 0.35, 1.0);
  vCol = vec4(col, al);
}`;
const FS_PT = `#version 300 es
precision mediump float; in vec4 vCol; out vec4 o;
void main(){ vec2 p = gl_PointCoord*2.-1.; float r = dot(p,p); if (r > 1.) discard; o = vec4(vCol.rgb*vCol.a*(1.-r*0.7), 1.); }`;

const VS_SPR = `#version 300 es
precision highp float;
layout(location=0) in vec3 aP; layout(location=1) in vec4 aC; layout(location=2) in float aS;
uniform mat4 uMVP; uniform float uPx; out vec4 vCol; flat out float vS;
void main(){ gl_Position = uMVP*vec4(aP,1.); gl_PointSize = aS*uPx; vCol = aC; vS = aS; }`;
const FS_SPR = `#version 300 es
precision mediump float; in vec4 vCol; flat in float vS; uniform int uRing; out vec4 o;
void main(){ vec2 p = gl_PointCoord*2.-1.; float r = length(p); if (r > 1.) discard;
  float a = uRing==1 ? smoothstep(0.62,0.72,r)*(1.-smoothstep(0.88,1.,r)) : (1.-smoothstep(0.75,1.,r));
  o = vec4(vCol.rgb, vCol.a*a); }`;

const VS_LINE = `#version 300 es
precision highp float; layout(location=0) in vec3 aP; uniform mat4 uMVP; void main(){ gl_Position = uMVP*vec4(aP,1.); }`;
const FS_LINE = `#version 300 es
precision mediump float; uniform vec4 uCol; out vec4 o; void main(){ o = uCol; }`;

const PA = GLOK && program(VS_AST, FS_PT), PS = GLOK && program(VS_SPR, FS_SPR), PL = GLOK && program(VS_LINE, FS_LINE);
const PT = GLOK && program(`#version 300 es
void main(){ vec2 p = vec2(float((gl_VertexID<<1)&2), float(gl_VertexID&2)); gl_Position = vec4(p*2.-1., 0., 1.); }`, `#version 300 es
precision highp float; uniform sampler2D uTex; uniform float uExp; uniform vec3 uBg; out vec4 o;
void main(){ vec3 c = texelFetch(uTex, ivec2(gl_FragCoord.xy), 0).rgb; float L = max(max(c.r,c.g),c.b);
  vec3 t = L > 0. ? c*(1.-exp(-uExp*L))/L : vec3(0.);
  o = vec4(uBg + (1.-uBg)*t, 1.); }`);
const HDR = { ok: GLOK && !!gl.getExtension('EXT_color_buffer_float'), fb: null, tex: null, w: 0, h: 0 };
function hdrTarget(w, h) {
  if (!HDR.ok) return null;
  if (HDR.w !== w || HDR.h !== h) {
    if (HDR.tex) gl.deleteTexture(HDR.tex); if (HDR.fb) gl.deleteFramebuffer(HDR.fb);
    HDR.tex = gl.createTexture(); gl.bindTexture(gl.TEXTURE_2D, HDR.tex);
    gl.texImage2D(gl.TEXTURE_2D, 0, gl.RGBA16F, w, h, 0, gl.RGBA, gl.HALF_FLOAT, null);
    gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MIN_FILTER, gl.NEAREST); gl.texParameteri(gl.TEXTURE_2D, gl.TEXTURE_MAG_FILTER, gl.NEAREST);
    HDR.fb = gl.createFramebuffer(); gl.bindFramebuffer(gl.FRAMEBUFFER, HDR.fb);
    gl.framebufferTexture2D(gl.FRAMEBUFFER, gl.COLOR_ATTACHMENT0, gl.TEXTURE_2D, HDR.tex, 0);
    if (gl.checkFramebufferStatus(gl.FRAMEBUFFER) !== gl.FRAMEBUFFER_COMPLETE) { HDR.ok = false; gl.bindFramebuffer(gl.FRAMEBUFFER, null); return null; }
    gl.bindFramebuffer(gl.FRAMEBUFFER, null); HDR.w = w; HDR.h = h;
  }
  return HDR.fb;
}

// dynamic sprite buffer: pos3 col4 size1 = 8 floats
const spr = { vao: GLOK && gl.createVertexArray(), buf: GLOK && gl.createBuffer(), data: new Float32Array(8 * 4096), n: 0 };
const line = { vao: GLOK && gl.createVertexArray(), buf: GLOK && gl.createBuffer() };
if (GLOK) {
gl.bindVertexArray(spr.vao); gl.bindBuffer(gl.ARRAY_BUFFER, spr.buf); gl.bufferData(gl.ARRAY_BUFFER, spr.data.byteLength, gl.DYNAMIC_DRAW);
gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 32, 0);
gl.enableVertexAttribArray(1); gl.vertexAttribPointer(1, 4, gl.FLOAT, false, 32, 12);
gl.enableVertexAttribArray(2); gl.vertexAttribPointer(2, 1, gl.FLOAT, false, 32, 28);
gl.bindVertexArray(line.vao); gl.bindBuffer(gl.ARRAY_BUFFER, line.buf);
gl.enableVertexAttribArray(0); gl.vertexAttribPointer(0, 3, gl.FLOAT, false, 0, 0);
gl.bindVertexArray(null);
}

function makeChunk(meta, buf, start) {
  const N = meta.n, c = { n: N, start, buf };
  c.a = new Float32Array(buf, 0, N); c.e = new Float32Array(buf, 4 * N, N); c.M = new Float32Array(buf, 8 * N, N);
  c.i = new Uint16Array(buf, 12 * N, N); c.node = new Uint16Array(buf, 14 * N, N); c.peri = new Uint16Array(buf, 16 * N, N);
  c.H = new Uint8Array(buf, 18 * N, N); c.cls = new Uint8Array(buf, 19 * N, N); c.U = new Uint8Array(buf, 20 * N, N); c.nopp = new Uint8Array(buf, 21 * N, N);
  if (!GLOK) return c;
  c.vao = gl.createVertexArray(); gl.bindVertexArray(c.vao);
  const b = gl.createBuffer(); gl.bindBuffer(gl.ARRAY_BUFFER, b); gl.bufferData(gl.ARRAY_BUFFER, new Uint8Array(buf), gl.STATIC_DRAW);
  const fl = [[0, 0], [1, 4], [2, 8]]; fl.forEach(([l, o]) => { gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, 1, gl.FLOAT, false, 0, o * N); });
  [[3, 12], [4, 14], [5, 16]].forEach(([l, o]) => { gl.enableVertexAttribArray(l); gl.vertexAttribPointer(l, 1, gl.UNSIGNED_SHORT, true, 0, o * N); });
  gl.enableVertexAttribArray(6); gl.vertexAttribPointer(6, 1, gl.UNSIGNED_BYTE, false, 0, 18 * N);
  gl.enableVertexAttribArray(7); gl.vertexAttribIPointer(7, 1, gl.UNSIGNED_BYTE, 0, 19 * N);
  gl.bindVertexArray(null);
  return c;
}

// ---------- matrices ----------
function persp(fov, asp, n, f) { const t = 1 / Math.tan(fov / 2); return [t / asp, 0, 0, 0, 0, t, 0, 0, 0, 0, (f + n) / (n - f), -1, 0, 0, 2 * f * n / (n - f), 0]; }
function lookAt(e, c, u) {
  let z = [e[0] - c[0], e[1] - c[1], e[2] - c[2]], l = Math.hypot(...z); z = z.map(v => v / l);
  let x = [u[1] * z[2] - u[2] * z[1], u[2] * z[0] - u[0] * z[2], u[0] * z[1] - u[1] * z[0]]; l = Math.hypot(...x); x = x.map(v => v / l);
  const y = [z[1] * x[2] - z[2] * x[1], z[2] * x[0] - z[0] * x[2], z[0] * x[1] - z[1] * x[0]];
  return [x[0], y[0], z[0], 0, x[1], y[1], z[1], 0, x[2], y[2], z[2], 0, -(x[0] * e[0] + x[1] * e[1] + x[2] * e[2]), -(y[0] * e[0] + y[1] * e[1] + y[2] * e[2]), -(z[0] * e[0] + z[1] * e[1] + z[2] * e[2]), 1];
}
function mul(a, b) { const o = new Array(16); for (let i = 0; i < 4; i++) for (let j = 0; j < 4; j++) { let s = 0; for (let k = 0; k < 4; k++) s += a[k * 4 + j] * b[i * 4 + k]; o[i * 4 + j] = s; } return o; }
let MVP = null, W = 1, Hh = 1, DPR = 1;
function camEye() { const c = S.cam, cp = Math.cos(c.pitch); return [c.tx + c.dist * cp * Math.cos(c.yaw), c.ty + c.dist * cp * Math.sin(c.yaw), c.tz + c.dist * Math.sin(c.pitch)]; }
function skyClip(p) { // heliocentric ecliptic point -> sky-view clip coords
  const E = S.E || O.earthPos(S.t), [ra, dec] = O.radec(O.eclToEq([p[0] - E[0], p[1] - E[1], p[2] - E[2]]));
  let dra = (ra * D2R - S.sra) % TAU; if (dra > Math.PI) dra -= TAU; if (dra < -Math.PI) dra += TAU;
  return [-dra * S.sscale / (W / Hh), (dec * D2R - S.sdec) * S.sscale];
}
function project(p) {
  if (S.sky) { const c = skyClip(p); return [(c[0] * 0.5 + 0.5) * W, (0.5 - c[1] * 0.5) * Hh]; }
  const m = MVP, x = m[0] * p[0] + m[4] * p[1] + m[8] * p[2] + m[12], y = m[1] * p[0] + m[5] * p[1] + m[9] * p[2] + m[13], w = m[3] * p[0] + m[7] * p[1] + m[11] * p[2] + m[15];
  if (w <= 0) return null; return [(x / w * 0.5 + 0.5) * W, (0.5 - y / w * 0.5) * Hh];
}

// ---------- filters (same logic as shader) ----------
function reqForbid() {
  let req = 0, forbid = 0;
  if (S.pha) req |= 32; if (S.only1) req |= 128; if (S.hide1) forbid |= 128;
  return [req, forbid];
}
function passes(c, j, req, forbid) {
  const cl = c.cls[j], k = cl & 31; if (!((S.mask >> k) & 1)) return false;
  const H = c.H[j] / 8 - 2; if (H < S.hlo || H > S.hhi) return false;
  const a = c.a[j], la = Math.log10(a); if (la < S.alo || la > S.ahi) return false;
  const e = c.e[j]; if (a * (1 - e) < S.qlo || e > S.emax) return false;
  if (c.i[j] / 65535 * 180 > S.imax) return false;
  return (cl & req) === req && (cl & forbid) === 0;
}
function elOf(c, j) { return { a: c.a[j], e: c.e[j], M: c.M[j] * D2R, i: c.i[j] / 65535 * Math.PI, node: c.node[j] / 65535 * TAU, w: c.peri[j] / 65535 * TAU }; }
function posOf(c, j, t, out) { const el = elOf(c, j); return O.posEll(el.a, el.e, el.i, el.node, el.w, el.M, S.meta.epoch_jd, t, out); }
function cometPos(k, t, out) { const c = S.comets[k]; return O.posPeri(c.q, c.e, c.i * D2R, c.node * D2R, c.w * D2R, c.tp, t, out); }

let countTimer = 0;
function recount() {
  clearTimeout(countTimer);
  countTimer = setTimeout(() => {
    const [req, forbid] = reqForbid(); let n = 0;
    for (const c of S.chunks) for (let j = 0; j < c.n; j++) if (passes(c, j, req, forbid)) n++;
    $('nshow').textContent = num(n); S.auto = Math.max(0.3, Math.min(12, Math.sqrt(1.5e5 / Math.max(n, 1))));
    $('nof').textContent = `of ${num(S.total)} minor planets shown`;
  }, 60);
}

// ---------- loading ----------
async function fetchBytes(url, onProg) {
  const r = await fetch(url); if (!r.ok) throw new Error(url + ' ' + r.status);
  if (!r.body || !r.body.getReader) { const b = await r.arrayBuffer(); onProg(b.byteLength); return b; }
  const rd = r.body.getReader(), parts = []; let got = 0;
  for (;;) { const { done, value } = await rd.read(); if (done) break; parts.push(value); got += value.length; onProg(value.length); }
  const out = new Uint8Array(got); let o = 0; for (const p of parts) { out.set(p, o); o += p.length; } return out.buffer;
}
// ---------- background worker (picking, cone search) ----------
let WK = null; const WKP = new Map(); let wkId = 0;
try { WK = new Worker('worker.js'); WK.onmessage = e => { const r = WKP.get(e.data.id); if (r) { WKP.delete(e.data.id); r(e.data.res); } }; WK.onerror = () => { WK = null; WKP.forEach(r => r(undefined)); WKP.clear(); }; } catch { WK = null; }
function work(msg) { return new Promise(res => { if (!WK) return res(undefined); const id = ++wkId; WKP.set(id, res); WK.postMessage({ ...msg, id }); }); }
function filt() { const [req, forbid] = reqForbid(); return { mask: S.mask, hlo: S.hlo, hhi: S.hhi, alo: S.alo, ahi: S.ahi, qlo: S.qlo, emax: S.emax, imax: S.imax, req, forbid, vmax: S.vmax }; }
async function coneAsync(t, ra, dec, r, vmax = 99) {
  const res = await work({ op: 'cone', t, ra, dec, r, vmax });
  if (res === undefined) return conesearch(t, ra, dec, r, vmax);
  return res.map(h => h.type === 'mp' ? { ...h, c: S.chunks[h.ci] } : h);
}

// Data ships as greyscale PNGs (the host serves images, not .bin); inflate IDAT ourselves, never via a canvas.
async function pngBytes(url, onProg, rawLen) {
  const buf = new Uint8Array(await fetchBytes(url, onProg)), dv = new DataView(buf.buffer), idat = [];
  let p = 8, w = 0, h = 0;
  while (p < buf.length) {
    const len = dv.getUint32(p), type = String.fromCharCode(buf[p + 4], buf[p + 5], buf[p + 6], buf[p + 7]);
    if (type === 'IHDR') { w = dv.getUint32(p + 8); h = dv.getUint32(p + 12); }
    else if (type === 'IDAT') idat.push(buf.subarray(p + 8, p + 8 + len));
    else if (type === 'IEND') break;
    p += 12 + len;
  }
  const raw = new Uint8Array(await new Response(new Blob(idat).stream().pipeThrough(new DecompressionStream('deflate'))).arrayBuffer());
  const out = new Uint8Array(rawLen);
  for (let r = 0, o = 0; r < h && o < rawLen; r++) { const n = Math.min(w, rawLen - o); out.set(raw.subarray(r * (w + 1) + 1, r * (w + 1) + 1 + n), o); o += n; }
  return out;
}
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
async function load() {
  S.meta = await (await fetch('data/meta.json')).json();
  const m = S.meta, totalB = m.chunks.reduce((s, c) => s + c.orb_png, 0); let gotB = 0;
  S.comets = await (await fetch('data/comets.json')).json();
  WK?.postMessage({ op: 'init', epoch: m.epoch_jd, comets: S.comets });
  $('ncom').textContent = num(S.comets.length);
  buildClassList(); recount();
  $('src').textContent = `Orbits: ${m.source}, fetched ${m.fetched || 'recently'}. Positions are two-body orbits from the epoch ${O.dateFromJd(m.epoch_jd).toISOString().slice(0, 10)}, accurate to about 1′ within a year of it and drifting by degrees decades away.`;
  let start = 0;
  for (const ch of m.chunks) {
    const raw = await pngBytes('data/' + ch.orb, n => { gotB += n; $('loadb').style.width = (100 * gotB / totalB).toFixed(1) + '%'; $('loadn').textContent = `${(gotB / 1e6).toFixed(1)} of ${(totalB / 1e6).toFixed(1)} MB`; }, ch.bytes);
    const buf = unshuffle(raw, ch.n);
    S.chunks.push(makeChunk(ch, buf, start)); start += ch.n; S.total = start;
    if (WK) { const cp = buf.slice(0); WK.postMessage({ op: 'chunk', ci: S.chunks.length - 1, n: ch.n, buf: cp }, [cp]); }
    $('loadt').textContent = `${num(S.total)} orbits loaded`;
    recount();
  }
  $('load').style.display = 'none'; S.t = O.jdFromDate(new Date());
  if (location.hash.length > 1) openHash();
}
let namesP = null;
function loadNames() { return namesP || (namesP = loadNames1()); } // names (~10 MB) only when someone needs them
async function loadNames1() {
  for (let ci = 0; ci < S.chunks.length; ci++) {
    const mc = S.meta.chunks[ci], txt = new TextDecoder().decode(await pngBytes('data/' + mc.names, () => {}, mc.names_bytes));
    const c = S.chunks[ci], off = new Int32Array(c.n + 1); let k = 0; off[0] = 0;
    for (let p = txt.indexOf('\n'); p >= 0 && k < c.n; p = txt.indexOf('\n', p + 1)) off[++k] = p + 1;
    c.txt = txt; c.low = txt.toLowerCase(); c.off = off;
    if (S.sel?.type === 'mp' && S.sel.c === c) { showInfo(); setHash(); }
  }
  S.namesReady = true; if ($('q').value) search();
  if (S.sel) showInfo();
}
const nameOf = (c, j) => c.txt ? c.txt.slice(c.off[j], c.off[j + 1] - 1) : `object #${c.start + j + 1}`;
function locate(g) { for (const c of S.chunks) if (g < c.start + c.n) return [c, g - c.start]; return [null, -1]; }

// ---------- UI: classes, presets, sliders ----------
function buildClassList() {
  $('classes').innerHTML = S.meta.classes.map((c, k) => `<button class="cls" data-k="${k}" aria-pressed="true"><i style="background:${PAL[k]}"></i><span>${esc(c.label)}</span><span>${num(c.count)}</span></button>`).join('');
  $('classes').onclick = e => { const b = e.target.closest('.cls'); if (!b) return; S.mask ^= 1 << +b.dataset.k; syncClasses(); recount(); };
}
function syncClasses() { document.querySelectorAll('.cls').forEach(b => { const on = (S.mask >> +b.dataset.k) & 1; b.classList.toggle('off', !on); b.setAttribute('aria-pressed', on ? 'true' : 'false'); }); }
$('all').onclick = () => { S.mask = 0x1fff; syncClasses(); recount(); };
$('none').onclick = () => { S.mask = 0; syncClasses(); recount(); };

const SL = {
  hlo: [v => S.hlo = v, v => v.toFixed(1)], hhi: [v => S.hhi = v, v => v.toFixed(1)],
  alo: [v => S.alo = v, v => fmtA(10 ** v)], ahi: [v => S.ahi = v, v => fmtA(10 ** v)],
  qlo: [v => S.qlo = v, v => v ? v + ' au' : 'any'], emax: [v => S.emax = v, v => v.toFixed(2)], imax: [v => S.imax = v, v => v + '°'],
  vmax: [v => S.vmax = v, v => 'V ' + v.toFixed(1)],
  psize: [v => S.psize = v, v => v.toFixed(1) + '×'], glow: [v => S.glow = v, v => v.toFixed(2) + '×'],
};
function fmtA(a) { return a < 10 ? a.toFixed(2) + ' au' : Math.round(a) + ' au'; }
for (const [id, [set, show]] of Object.entries(SL)) {
  const el = $(id), upd = () => { set(+el.value); $('o-' + id).textContent = show(+el.value); if (!['psize', 'glow', 'vmax'].includes(id)) recount(); };
  el.oninput = upd; set(+el.value); $('o-' + id).textContent = show(+el.value);
}
function setSlider(id, v) { $(id).value = v; $(id).oninput(); }
$('f-pha').onchange = e => { S.pha = e.target.checked; recount(); };
$('f-1opp').onchange = e => { S.hide1 = e.target.checked; if (S.hide1) { S.only1 = false; $('f-only1opp').checked = false; } recount(); };
$('f-only1opp').onchange = e => { S.only1 = e.target.checked; if (S.only1) { S.hide1 = false; $('f-1opp').checked = false; } recount(); };
$('cmode').onchange = e => S.cmode = +e.target.value;
$('d-planets').onchange = e => S.showPlanets = e.target.checked;
$('d-comets').onchange = e => S.showComets = e.target.checked;
$('d-labels').onchange = e => S.showLabels = e.target.checked;
$('d-cands').onchange = e => S.showCands = e.target.checked;

const ALL = 0x1fff, bit = k => 1 << k;
const PRESETS = [
  ['Everything', { mask: ALL }, 9],
  ['Inner system', { mask: ALL, ahi: Math.log10(6) }, 4],
  ['Near-Earth', { mask: bit(0) }, 3],
  ['Hazardous', { mask: bit(0), pha: true }, 3],
  ['Main belt', { mask: bit(3) | bit(4) | bit(5) | bit(2) }, 6],
  ['Trojans and Hildas', { mask: bit(6) | bit(7) }, 11],
  ['Centaurs', { mask: bit(8) }, 45],
  ['Kuiper belt', { mask: bit(9) | bit(10) | bit(11) }, 110],
  ['Sednoid zone', { mask: ALL, qlo: 50 }, 600],
  ['Single-opposition', { mask: ALL, only1: true }, 9],
];
$('presets').innerHTML = PRESETS.map((p, k) => `<button data-k="${k}">${p[0]}</button>`).join('');
$('presets').onclick = e => {
  const b = e.target.closest('button'); if (!b) return; const k = +b.dataset.k, [, p, dist] = PRESETS[k];
  S.showComets = k === 0 || k === 1; $('d-comets').checked = S.showComets;
  S.mask = p.mask; S.pha = !!p.pha; S.only1 = !!p.only1; S.hide1 = false;
  $('f-pha').checked = S.pha; $('f-only1opp').checked = S.only1; $('f-1opp').checked = false;
  setSlider('hlo', -2); setSlider('hhi', 30); setSlider('alo', -0.5); setSlider('ahi', p.ahi ?? 4); setSlider('qlo', p.qlo ?? 0); setSlider('emax', 1); setSlider('imax', 180);
  syncClasses(); recount(); S.follow = false; flyTo([0, 0, 0], dist);
  document.querySelectorAll('#presets button').forEach(x => x.classList.toggle('on', x === b));
};

document.querySelectorAll('#tabs button').forEach(b => b.onclick = () => {
  document.querySelectorAll('#tabs button').forEach(x => x.classList.toggle('on', x === b));
  document.querySelectorAll('.pane').forEach(p => p.classList.toggle('show', p.id === 'p-' + b.dataset.t));
});
$('view').onclick = () => {
  S.sky = !S.sky; $('view').textContent = S.sky ? '3D view' : 'Sky view'; $('vrow').style.display = S.sky ? '' : 'none';
  if (S.sky) { const E = O.earthPos(S.t), [ra, dec] = O.radec(O.eclToEq([-E[0], -E[1], -E[2]])); S.sra = ((ra + 180) % 360) * D2R; S.sdec = 0; S.sscale = (W / Hh) / Math.PI; } // start centred on the opposition point
};
$('menu').onclick = () => $('panel').classList.toggle('open');

// ---------- time ----------
$('play').onclick = () => { S.playing = !S.playing; $('play').textContent = S.playing ? '❚❚' : '▶'; $('play').classList.toggle('on', S.playing); };
$('rev').onclick = () => { S.dir *= -1; $('rev').textContent = S.dir > 0 ? '◀' : '▶▶'; $('rev').setAttribute('aria-label', S.dir > 0 ? 'Reverse' : 'Forward'); };
$('speed').onchange = e => S.rate = +e.target.value;
S.rate = +$('speed').value;
$('now').onclick = () => { S.t = O.jdFromDate(new Date()); };
$('jump').onchange = e => { if (e.target.value) S.t = O.jdFromDate(new Date(e.target.value + 'T00:00:00Z')); };

// ---------- camera input ----------
const ptrs = new Map(); let downAt = null, moved = 0, pinch0 = 0;
cv.addEventListener('pointerdown', e => { cv.setPointerCapture(e.pointerId); ptrs.set(e.pointerId, [e.clientX, e.clientY]); downAt = [e.clientX, e.clientY]; moved = 0; cv.classList.add('drag');
  if (ptrs.size === 2) { const [a, b] = [...ptrs.values()]; pinch0 = Math.hypot(a[0] - b[0], a[1] - b[1]); } });
cv.addEventListener('pointermove', e => {
  if (!ptrs.has(e.pointerId)) return; const p = ptrs.get(e.pointerId), dx = e.clientX - p[0], dy = e.clientY - p[1];
  ptrs.set(e.pointerId, [e.clientX, e.clientY]); moved += Math.abs(dx) + Math.abs(dy); S.fly = null;
  if (ptrs.size === 2) { const [a, b] = [...ptrs.values()], d = Math.hypot(a[0] - b[0], a[1] - b[1]); if (pinch0) { if (S.sky) S.sscale = Math.max(0.25, Math.min(2000, S.sscale * d / pinch0)); else S.cam.dist *= pinch0 / d; } pinch0 = d; clampCam(); return; }
  if (e.shiftKey || e.buttons === 2 || e.buttons === 4) { pan(dx, dy); return; }
  if (S.sky) { S.sra += dx * 2 / W * (W / Hh) / S.sscale; S.sdec = Math.max(-1.5, Math.min(1.5, S.sdec + dy * 2 / Hh / S.sscale)); return; }
  S.cam.yaw -= dx * 0.005; S.cam.pitch = Math.max(-1.55, Math.min(1.55, S.cam.pitch + dy * 0.005));
});
const up = e => { ptrs.delete(e.pointerId); cv.classList.remove('drag'); if (ptrs.size < 2) pinch0 = 0; if (downAt && moved < 6 && e.type === 'pointerup') pick(e.clientX, e.clientY); downAt = null; };
cv.addEventListener('pointerup', up); cv.addEventListener('pointercancel', up);
cv.addEventListener('contextmenu', e => e.preventDefault());
cv.addEventListener('wheel', e => { e.preventDefault(); S.fly = null; if (S.sky) { skyZoom(e.clientX, e.clientY, Math.exp(-e.deltaY * 0.0012)); return; } S.cam.dist *= Math.exp(e.deltaY * 0.0012); clampCam(); }, { passive: false });
function skyZoom(px, py, f) { // zoom the sky map about the cursor
  const r = cv.getBoundingClientRect(), cx = (px - r.left) / W * 2 - 1, cy = 1 - (py - r.top) / Hh * 2, asp = W / Hh;
  const ra = S.sra - cx * asp / S.sscale, dec = S.sdec + cy / S.sscale;
  S.sscale = Math.max(asp / Math.PI * 0.8, Math.min(3000, S.sscale * f));
  S.sra = ra + cx * asp / S.sscale; S.sdec = Math.max(-1.5, Math.min(1.5, dec - cy / S.sscale));
}
function clampCam() { S.cam.dist = Math.max(0.002, Math.min(5000, S.cam.dist)); }
function pan(dx, dy) {
  S.follow = false; const c = S.cam, k = c.dist * 0.0018, sy = Math.sin(c.yaw), cy = Math.cos(c.yaw), sp = Math.sin(c.pitch);
  c.tx += (-sy * -dx + -cy * sp * dy) * k; c.ty += (cy * -dx + -sy * sp * dy) * k; c.tz += Math.cos(c.pitch) * dy * k;
}
function focus(p, dist) { // centre the current view on a heliocentric point
  if (!S.sky) return flyTo(p, dist);
  const E = O.earthPos(S.t), [ra, dec] = O.radec(O.eclToEq([p[0] - E[0], p[1] - E[1], p[2] - E[2]]));
  S.sra = ra * D2R; S.sdec = dec * D2R; S.sscale = Math.max(S.sscale, 12);
}
function flyTo(p, dist) { S.fly = { from: [S.cam.tx, S.cam.ty, S.cam.tz, S.cam.dist], to: [p[0], p[1], p[2], dist ?? S.cam.dist], t0: performance.now() }; }
addEventListener('keydown', e => {
  if (e.target.closest('input,textarea,select')) return;
  if (e.key === ' ') { e.preventDefault(); $('play').click(); }
  if (e.key === 'Escape') select(null);
});

// ---------- picking ----------
const tmp = [0, 0, 0];
let picking = false;
async function pick(x, y) {
  if (!MVP || picking) return; let best = null, bd = 14 * 14;
  const test = (p, item) => { const s = project(p); if (!s) return; const d = (s[0] - x) ** 2 + (s[1] - y) ** 2; if (d < bd) { bd = d; best = item; } };
  if (S.showCands) S.cands.forEach((c, k) => { if (c.pos) test(c.pos, { type: 'cand', k }); });
  if (S.showComets) for (let k = 0; k < S.comets.length; k++) test(cometPos(k, S.t, tmp), { type: 'comet', k });
  picking = true; cv.style.cursor = 'progress';
  const r = await work({ op: 'pick', t: S.t, sky: S.sky, E: S.E || O.earthPos(S.t), sra: S.sra, sdec: S.sdec, sscale: S.sscale, W, H: Hh, MVP, x, y, bd, f: filt() });
  picking = false; cv.style.cursor = '';
  if (r !== undefined) { if (r) best = { type: 'mp', c: S.chunks[r.ci], j: r.j }; select(best); return; }
  const [req, forbid] = reqForbid();
  const vOK = (c, j, p) => { if (!S.sky) return true; const E = S.E, D = Math.hypot(p[0] - E[0], p[1] - E[1], p[2] - E[2]); return O.vmag(c.H[j] / 8 - 2, 0.15, Math.hypot(...p), D, Math.hypot(...E)) <= S.vmax; };
  for (const c of S.chunks) for (let j = 0; j < c.n; j++) { if (!passes(c, j, req, forbid)) continue; const p = posOf(c, j, S.t, tmp), sc = project(p); if (!sc || (sc[0] - x) ** 2 + (sc[1] - y) ** 2 >= bd || !vOK(c, j, p)) continue; test(p, { type: 'mp', c, j }); }
  select(best);
}
function select(item) {
  S.sel = item; S.follow = false; $('info').classList.toggle('show', !!item);
  if (item) { showInfo(); if (item.type === 'mp' && !S.namesReady) loadNames().then(() => { if (S.sel === item) { showInfo(); setHash(); } }); }
  setHash();
}
// shareable links: #sedna, #2012-vp113, #c-2023-a3
const slug = n => n.replace(/^\((\d+)\)\s*/, '').normalize('NFKD').replace(/[^\x00-\x7f]/g, '').toLowerCase().replace(/[^a-z0-9]+/g, '-').replace(/^-|-$/g, '');
function setHash() {
  const s = S.sel; let h = '';
  if (s?.type === 'mp' && s.c.txt) h = slug(nameOf(s.c, s.j)); else if (s?.type === 'comet') h = slug(S.comets[s.k].n);
  if (('#' + h) !== location.hash && (h || location.hash)) history.replaceState(null, '', h ? '#' + h : location.pathname + location.search);
}
async function openHash() {
  const h = decodeURIComponent(location.hash.slice(1)).toLowerCase(); if (!h || (S.sel && setHashName() === h)) return;
  const ck = S.comets.findIndex(c => slug(c.n) === h);
  if (ck >= 0) { select({ type: 'comet', k: ck }); const p = selPos(); if (p) focus(p, Math.max(0.3, Math.hypot(...p) * 0.8)); return; }
  await loadNames(); const q = h.replace(/-/g, ' ');
  for (const c of S.chunks) {
    for (let p = c.low.indexOf(q); p >= 0; p = c.low.indexOf(q, p + 1)) {
      let lo = 0, hi = c.n; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (c.off[m] <= p) lo = m; else hi = m - 1; }
      if (slug(nameOf(c, lo)) === h) { const k = c.cls[lo] & 31; if (!((S.mask >> k) & 1)) { S.mask |= 1 << k; syncClasses(); recount(); }
        select({ type: 'mp', c, j: lo }); const pp = selPos(); if (pp) { focus(pp, Math.max(0.3, Math.hypot(...pp) * 0.8)); S.follow = !S.sky; } return; }
    }
  }
}
function setHashName() { const s = S.sel; return s?.type === 'mp' && S.namesReady ? slug(nameOf(s.c, s.j)) : s?.type === 'comet' ? slug(S.comets[s.k].n) : ''; }
addEventListener('hashchange', () => { if (S.chunks.length === S.meta?.chunks.length) openHash(); });

function selPos(t = S.t) {
  const s = S.sel; if (!s) return null;
  if (s.type === 'mp') return posOf(s.c, s.j, t, [0, 0, 0]);
  if (s.type === 'comet') return cometPos(s.k, t, [0, 0, 0]);
  if (s.type === 'cand') return S.cands[s.k]?.pos || null;
  return null;
}
function geo(p, t) { // geocentric RA/Dec, distance, V
  const E = O.earthPos(t), g = [p[0] - E[0], p[1] - E[1], p[2] - E[2]];
  const [ra, dec] = O.radec(O.eclToEq(g));
  return { ra, dec, delta: Math.hypot(...g), r: Math.hypot(...p), rE: Math.hypot(...E) };
}
const ras = ra => { const h = ra / 15, H = Math.floor(h), m = (h - H) * 60, M = Math.floor(m); return `${String(H).padStart(2, '0')}h ${String(M).padStart(2, '0')}m ${((m - M) * 60).toFixed(0).padStart(2, '0')}s`; };
const decs = d => { const s = d < 0 ? '−' : '+', a = Math.abs(d), D = Math.floor(a), m = (a - D) * 60; return `${s}${String(D).padStart(2, '0')}° ${m.toFixed(0).padStart(2, '0')}′`; };
function sbdbKey(name) { const m = name.match(/^\((\d+)\)/); return m ? m[1] : name; }

function showInfo() {
  const s = S.sel, box = $('info'); if (!s) return;
  let h = '<button class="x" id="ix" aria-label="Close">×</button>';
  if (s.type === 'mp') {
    const { c, j } = s, el = elOf(c, j), name = nameOf(c, j), cl = c.cls[j], H = c.H[j] / 8 - 2;
    const q = el.a * (1 - el.e), Q = el.a * (1 + el.e), p = posOf(c, j, S.t, [0, 0, 0]), g = geo(p, S.t);
    const V = O.vmag(H, 0.15, g.r, g.delta, g.rE);
    const dmin = 1329 / Math.sqrt(0.25) * 10 ** (-H / 5), dmax = 1329 / Math.sqrt(0.05) * 10 ** (-H / 5);
    const dstr = dmax < 1 ? `${Math.round(dmin * 1000)}–${Math.round(dmax * 1000)} m` : `${fmt(dmin, dmin < 10 ? 1 : 0)}–${fmt(dmax, dmax < 10 ? 1 : 0)} km`;
    const U = c.U[j], key = sbdbKey(name);
    h += `<h2>${esc(name)}</h2><div><span class="tag" style="background:${PAL[cl & 31]};color:#111">${esc(S.meta.classes[cl & 31].label)}</span>${cl & 32 ? '<span class="tag pha">Potentially hazardous</span>' : ''}${cl & 128 ? '<span class="tag">Single opposition</span>' : ''}</div>
    <dl><dt>Semimajor axis</dt><dd>${fmt(el.a, el.a < 10 ? 3 : 1)} au</dd><dt>Perihelion / aphelion</dt><dd>${fmt(q, q < 10 ? 3 : 1)} / ${fmt(Q, Q < 10 ? 2 : 0)} au</dd>
    <dt>Eccentricity</dt><dd>${fmt(el.e, 3)}</dd><dt>Inclination</dt><dd>${fmt(el.i / D2R, 1)}°</dd><dt>Period</dt><dd>${fmt(el.a ** 1.5, el.a < 10 ? 2 : 0)} yr</dd>
    <dt>Absolute mag H</dt><dd>${fmt(H, 1)}</dd><dt>Size (albedo 0.05–0.25)</dt><dd>${dstr}</dd>
    <dt>From Sun now</dt><dd>${fmt(g.r, 2)} au</dd><dt>From Earth now</dt><dd>${fmt(g.delta, 2)} au</dd>
    <dt>Sky position</dt><dd>${ras(g.ra)} ${decs(g.dec)}</dd><dt>Predicted V</dt><dd>${fmt(V, 1)}</dd>
    <dt>Orbit quality</dt><dd>${U <= 9 ? 'U = ' + U : 'U not given'} · ${c.nopp[j]} opposition${c.nopp[j] === 1 ? '' : 's'}</dd></dl>
    <div class="row"><button id="ic">Centre</button><button id="if">Follow</button></div>
    <p><small><a href="https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=${encodeURIComponent(key)}">JPL Small-Body Database</a> · <a href="https://minorplanetcenter.net/db_search/show_object?object_id=${encodeURIComponent(key)}">MPC record</a></small></p>`;
  } else if (s.type === 'comet') {
    const c = S.comets[s.k], p = cometPos(s.k, S.t, [0, 0, 0]), g = geo(p, S.t);
    h += `<h2>${esc(c.n)}</h2><span class="tag">Comet</span><dl><dt>Perihelion</dt><dd>${fmt(c.q, 3)} au</dd><dt>Eccentricity</dt><dd>${fmt(c.e, 4)}</dd><dt>Inclination</dt><dd>${fmt(c.i, 1)}°</dd>
    <dt>Perihelion date</dt><dd>${O.dateFromJd(c.tp).toISOString().slice(0, 10)}</dd>${c.e < 1 ? `<dt>Period</dt><dd>${fmt((c.q / (1 - c.e)) ** 1.5, 1)} yr</dd>` : ''}
    <dt>From Sun now</dt><dd>${fmt(g.r, 2)} au</dd><dt>Sky position</dt><dd>${ras(g.ra)} ${decs(g.dec)}</dd></dl>
    <div class="row"><button id="ic">Centre</button><button id="if">Follow</button></div>
    <p><small><a href="https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=${encodeURIComponent(c.n.replace(/\s*\(.*\)$/, ''))}">JPL Small-Body Database</a></small></p>`;
  } else if (s.type === 'cand') {
    const c = S.cands[s.k]; h += candCard(c);
  }
  box.innerHTML = h;
  $('ix').onclick = () => select(null);
  if ($('cdel')) $('cdel').onclick = () => removeCand(S.cands[s.k]);
  if ($('ic')) $('ic').onclick = () => { const p = selPos(); if (p) focus(p, Math.max(0.05, Math.min(S.cam.dist, Math.hypot(...p) * 0.6))); };
  if ($('if')) $('if').onclick = () => { S.follow = !S.follow; $('if').classList.toggle('on', S.follow); };
}

// ---------- search ----------
let qTimer = 0;
$('q').onfocus = () => loadNames();
$('q').oninput = () => { clearTimeout(qTimer); qTimer = setTimeout(search, 150); };
function search() {
  const q = $('q').value.trim().toLowerCase(), out = $('qres');
  if (q.length < 2) { out.innerHTML = ''; return; }
  if (!S.namesReady) { out.innerHTML = '<small>Loading 1.6 million names…</small>'; loadNames(); return; }
  const hits = [];
  // comets
  S.comets.forEach((c, k) => { if (c.n.toLowerCase().includes(q)) hits.push({ type: 'comet', k, name: c.n, score: 1 }); });
  for (const c of S.chunks) {
    let p = c.low.indexOf(q);
    while (p >= 0 && hits.length < 400) {
      let lo = 0, hi = c.n; while (lo < hi) { const m = (lo + hi + 1) >> 1; if (c.off[m] <= p) lo = m; else hi = m - 1; }
      const nm = nameOf(c, lo), l = nm.toLowerCase();
      const score = l === q || l.endsWith(') ' + q) || l === '(' + q + ')' ? 0 : (l.startsWith(q) || l.includes(') ' + q)) ? 1 : 2;
      hits.push({ type: 'mp', c, j: lo, name: nm, score });
      p = c.low.indexOf(q, c.off[lo + 1]);
    }
  }
  hits.sort((a, b) => a.score - b.score);
  const top = hits.slice(0, 30); S.qhits = top;
  out.innerHTML = top.length ? top.map((h, k) => `<button data-k="${k}"><span>${esc(h.name)}</span><small>${h.type === 'comet' ? 'comet' : esc(S.meta.classes[h.c.cls[h.j] & 31].label)}</small></button>`).join('') : '<small>No match.</small>';
}
$('qres').onclick = e => {
  const b = e.target.closest('button'); if (!b) return; const h = S.qhits[+b.dataset.k];
  if (h.type === 'mp') { const k = h.c.cls[h.j] & 31; if (!((S.mask >> k) & 1)) { S.mask |= 1 << k; syncClasses(); recount(); } }
  select(h); const p = selPos(); if (p) { focus(p, Math.max(0.3, Math.hypot(...p) * 0.8)); S.follow = !S.sky; showInfo(); $('if')?.classList.add('on'); }
  if (innerWidth < 820) $('panel').classList.remove('open');
};

// ---------- "is it known?" ----------
function parseAngle(s, isRA) {
  s = String(s).trim(); if (!s) return NaN;
  if (/[:\sh]/.test(s)) {
    const neg = /^-|^−/.test(s), p = s.replace(/^[-+−]/, '').split(/[:\shdms°'"′″]+/).filter(Boolean).map(Number);
    const v = (p[0] || 0) + (p[1] || 0) / 60 + (p[2] || 0) / 3600; return (neg ? -v : v) * (isRA ? 15 : 1);
  }
  return Number(s.replace('−', '-'));
}
// returns objects within radius (arcmin) of ra/dec at time t (JD UTC)
function conesearch(t, ra, dec, rArc, vmax = 99) {
  const tt = t + 69.184 / 86400, E = O.earthPos(tt), rE = Math.hypot(...E), out = [], p = [0, 0, 0];
  const cand = (pos, lt, info) => {
    const g = [pos[0] - E[0], pos[1] - E[1], pos[2] - E[2]], [r1, d1] = O.radec(O.eclToEq(g));
    return { s: O.sep(ra, dec, r1, d1) * 60, g, ra: r1, dec: d1 };
  };
  const consider = (posAt, H, G, info) => {
    posAt(tt, p); let c = cand(p); if (c.s > rArc + 120) return;
    const delta = Math.hypot(...c.g); posAt(tt - delta * 0.0057755183, p); c = cand(p); if (c.s > rArc) return;
    const r = Math.hypot(...p), V = H == null ? NaN : O.vmag(H, G, r, delta, rE); if (V > vmax) return;
    const p2 = posAt(tt + 1 / 24 - delta * 0.0057755183, [0, 0, 0]), c2 = cand(p2);
    const rate = O.sep(c.ra, c.dec, c2.ra, c2.dec) * 3600;
    let pa = Math.atan2((c2.ra - c.ra) * Math.cos(c.dec * D2R), c2.dec - c.dec) / D2R; if (pa < 0) pa += 360;
    out.push({ ...info, sep: c.s, V, r, delta, rate, pa });
  };
  for (const c of S.chunks) for (let j = 0; j < c.n; j++) consider((t2, o) => posOf(c, j, t2, o), c.H[j] / 8 - 2, 0.15, { type: 'mp', c, j });
  S.comets.forEach((cm, k) => consider((t2, o) => cometPos(k, t2, o), cm.H, 0.15, { type: 'comet', k }));
  return out.sort((a, b) => a.sep - b.sep);
}
function itemName(h) { return h.type === 'mp' ? nameOf(h.c, h.j) : S.comets[h.k].n; }
function checkLinks(t, ra, dec, rArc, code = '500') {
  const d = O.dateFromJd(t), day = d.getUTCDate() + (d.getUTCHours() * 3600 + d.getUTCMinutes() * 60 + d.getUTCSeconds()) / 86400;
  const hms = ras(ra).replace(/[hms]/g, '').trim().split(/\s+/).join('+'), a = Math.abs(dec), D = Math.floor(a), m = (a - D) * 60, M = Math.floor(m);
  const dms = `${dec < 0 ? '-' : '%2B'}${String(D).padStart(2, '0')}+${String(M).padStart(2, '0')}+${((m - M) * 60).toFixed(0).padStart(2, '0')}`;
  const mpc = `https://minorplanetcenter.net/cgi-bin/checkmp.cgi?year=${d.getUTCFullYear()}&month=${String(d.getUTCMonth() + 1).padStart(2, '0')}&day=${day.toFixed(2)}&which=pos&ra=${hms}&decl=${dms}&TextArea=&radius=${Math.round(rArc)}&limit=26.0&oc=${encodeURIComponent(code)}&sort=d&mot=h&tmot=s&pdes=u&needed=f&ps=n&type=p`;
  const sky = `https://ssp.imcce.fr/webservices/skybot/api/conesearch.php?-ep=${t.toFixed(5)}&-ra=${ra.toFixed(5)}&-dec=${dec.toFixed(5)}&-rd=${(rArc / 60).toFixed(3)}&-mime=html&-output=object&-loc=${encodeURIComponent(code)}`;
  return `<a href="${mpc}">MPChecker</a> · <a href="${sky}">SkyBoT</a>`;
}
function driftNote(t) {
  const yrs = Math.abs(t - S.meta.epoch_jd) / 365.25;
  return yrs > 1.5 ? `<div class="note warn">This time is ${yrs.toFixed(0)} years from the orbit epoch. Two-body positions here can be off by several arcminutes or more, so widen the radius and confirm with MPChecker or SkyBoT.</div>` : '';
}
(() => { const d = new Date(); d.setSeconds(0, 0); $('k-t').value = d.toISOString().slice(0, 16); })();
$('k-go').onclick = () => {
  const t = O.jdFromDate(new Date($('k-t').value + 'Z')), ra = parseAngle($('k-ra').value, true), dec = parseAngle($('k-dec').value, false), r = +$('k-r').value || 15;
  if (!Number.isFinite(t) || !Number.isFinite(ra) || !Number.isFinite(dec)) { $('kres').innerHTML = '<div class="note warn">Give a time, an RA and a Dec.</div>'; return; }
  $('kres').innerHTML = '<small>Moving 1.6 million orbits to that moment…</small>';
  setTimeout(async () => {
    await loadNames(); const t0 = performance.now(), hits = await coneAsync(t, ra, dec, r, +$('k-v').value || 99), ms = performance.now() - t0;
    S.khits = hits.slice(0, 50);
    $('kres').innerHTML = driftNote(t) + `<p><small>${hits.length} known object${hits.length === 1 ? '' : 's'} within ${r}′ (${Math.round(ms)} ms). Confirm with ${checkLinks(t, ra, dec, r)}.</small></p>` +
      (hits.length ? `<div class="scroll"><table><tr><th>Object</th><th>Offset</th><th>V</th><th>Rate</th></tr>${S.khits.map((h, k) => `<tr><td><a href="#" data-k="${k}">${esc(itemName(h))}</a></td><td>${fmt(h.sep, 1)}′</td><td>${fmt(h.V, 1)}</td><td>${fmt(h.rate, 1)}″/h</td></tr>`).join('')}</table></div>` : '');
  }, 20);
};
$('kres').onclick = e => { const a = e.target.closest('a[data-k]'); if (!a) return; e.preventDefault(); const h = S.khits[+a.dataset.k]; select(h); const p = selPos(); if (p) focus(p, Math.max(0.3, Math.hypot(...p) * 0.8)); };

// ---------- candidates ----------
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
function candPos(c) { // rough heliocentric position: distance from rate, direction from first detection
  if (!c.r) return null; const d = c.dets[0], E = O.earthPos(d.jd), delta = Math.max(0.05, c.r - 1);
  const u = O.eqToEcl([Math.cos(d.dec * D2R) * Math.cos(d.ra * D2R), Math.cos(d.dec * D2R) * Math.sin(d.ra * D2R), Math.sin(d.dec * D2R)]);
  return [E[0] + u[0] * delta, E[1] + u[1] * delta, E[2] + u[2] * delta];
}
async function checkCandidate(dets) {
  const m = motion(dets), first = dets[0], last = dets[dets.length - 1], yrs = Math.abs(first.jd - S.meta.epoch_jd) / 365.25, rad = yrs > 1.5 ? 30 : 10;
  const [h1, h2] = await Promise.all([coneAsync(first.jd, first.ra, first.dec, rad), coneAsync(last.jd, last.ra, last.dec, rad)]);
  const key = h => h.type === 'mp' ? 'm' + (h.c.start + h.j) : 'c' + h.k;
  const tol = h => 2 + yrs * ((h.type === 'mp' ? h.c.a[h.j] : 3) < 6 ? 6 : 0.5); // arcmin: 2-body drift grows with time from epoch
  const both = h1.map(h => ({ h, h2: h2.find(x => key(x) === key(h)) })).filter(x => x.h2);
  const ok = x => x.h.sep < tol(x.h) && x.h2.sep < tol(x.h) && Math.abs(x.h.rate - m.rate) < Math.max(0.3, 0.3 * m.rate) && Math.abs(((x.h.pa - m.pa + 540) % 360) - 180) < 25;
  const match = both.find(ok);
  const close = h1.find(h => h.sep < Math.min(2, tol(h)));
  return { m, rad, near: h1.slice(0, 3).map(h => ({ name: itemName(h), sep: +h.sep.toFixed(2), rate: +h.rate.toFixed(2), V: Number.isFinite(h.V) ? +h.V.toFixed(1) : null })),
    match: match ? itemName(match.h) : null, matchSep: match ? +match.h.sep.toFixed(2) : null, close: !match && close ? { name: itemName(close), sep: +close.sep.toFixed(2), rate: +close.rate.toFixed(2) } : null };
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
let pending = null;
$('s-check').onclick = () => {
  const { dets, bad } = parseObs($('s-obs').value);
  if (dets.length < 2) { $('sres').innerHTML = `<div class="note warn">I could read ${dets.length} detection${dets.length === 1 ? '' : 's'}. Give at least two, with times at least 15 minutes apart.${bad.length ? ' Lines not understood: ' + bad.length + '.' : ''}</div>`; $('s-go').disabled = true; return; }
  $('sres').innerHTML = '<small>Checking against every known orbit…</small>';
  setTimeout(async () => {
    await loadNames(); const chk = await checkCandidate(dets), m = chk.m;
    pending = { dets, code: $('s-code').value.trim() || '500', band: $('s-band').value.trim(), credit: $('s-credit').value.trim(), src: $('s-src').value.trim(),
      link: /^https:\/\//.test($('s-link').value.trim()) ? $('s-link').value.trim() : '', rate: +m.rate.toFixed(3), pa: +m.pa.toFixed(1), elong: +m.elong.toFixed(1), r: m.r ? +m.r.toFixed(1) : null,
      near: chk.near, match: chk.match, close: chk.close, status: chk.match ? 'known' : 'lead', created: Date.now() };
    const mpc = mpc80(dets, pending.code, pending.band);
    $('sres').innerHTML = `${chk.match ? `<div class="note">This matches <b>${esc(chk.match)}</b> (${chk.matchSep}′ away, same motion), a known object. It will be listed as a recovery of a known body.</div>` : chk.close ? `<div class="note warn"><b>${esc(chk.close.name)}</b> is only ${chk.close.sep}′ away but moves at ${chk.close.rate}″/h. Check your times and positions: it may be the same object.</div>` : `<div class="note">No known object fits both position and motion. That makes it a lead worth a second look, not a discovery.</div>`}
      <table><tr><th>Motion</th><td>${fmt(m.rate, 2)}″/h at PA ${fmt(m.pa, 0)}° over ${fmt(m.hrs, 1)} h</td></tr>
      <tr><th>Solar elongation</th><td>${fmt(m.elong, 0)}°</td></tr>
      <tr><th>Distance if at opposition</th><td>${m.r ? '~' + fmt(m.r, m.r < 10 ? 1 : 0) + ' au from the Sun' : '–'}${m.elong < 150 ? ' (rough: far from opposition)' : ''}</td></tr>
      <tr><th>Nearest known</th><td>${chk.near.length ? chk.near.map(n => `${esc(n.name)} ${n.sep}′`).join(', ') : 'none'}</td></tr></table>
      ${driftNote(dets[0].jd)}
      <p><small>Confirm with ${checkLinks(dets[0].jd, dets[0].ra, dets[0].dec, 15, pending.code)}.</small></p>
      <h3>MPC 80-column draft</h3><pre style="font-size:11px;background:rgba(0,0,0,.4);padding:8px;border-radius:8px">${esc(mpc)}</pre>
      <p class="row"><button id="s-copy">Copy MPC lines</button></p>
      <p><small>Check the columns against the MPC format before you send anything. The MPC now prefers ADES. Only detections on two or more nights are likely to be accepted.</small></p>`;
    $('s-copy').onclick = async () => { try { await navigator.clipboard.writeText(mpc); $('s-copy').textContent = 'Copied'; } catch { $('s-copy').textContent = 'Copy refused: select the text instead'; } };
    $('s-go').disabled = !DB.db;
    if (!DB.db) $('sres').insertAdjacentHTML('beforeend', '<div class="note warn">Sharing candidates needs the page opened on claude.ai while signed in.</div>');
  }, 20);
};

const DB = { db: null, user: null, uid: null, owner: false, unsub: null };
$('s-go').onclick = async () => {
  if (!pending || !DB.db || !DB.uid) return;
  $('s-go').disabled = true; $('s-go').textContent = 'Submitting…';
  try {
    const ref = DB.db.doc('cands/' + DB.uid); const snap = await ref.get();
    const items = snap.exists ? [...(snap.data().items || [])] : [];
    items.push({ ...pending, id: 'C' + Date.now().toString(36).toUpperCase().slice(-6), by: DB.uid });
    await ref.set({ by: DB.uid, items: items.slice(-50) });
    $('sres').innerHTML = '<div class="note">Submitted. It now appears in the list above for everyone who can open this page.</div>'; pending = null;
  } catch (err) { $('sres').insertAdjacentHTML('beforeend', `<div class="note warn">That did not save: ${esc(err.message || err)}. You may only have view access to this page.</div>`); }
  $('s-go').textContent = 'Submit as candidate';
};
function candCard(c) {
  const d = c.dets[0], st = c.status === 'known' ? `Matches ${c.match}` : c.status === 'reviewed' ? (c.review || 'Reviewed') : 'Unconfirmed lead';
  return `<h2>${c.status === 'known' ? 'Recovered known object' : 'Candidate ' + esc(c.id || '')}</h2><span class="tag cand">${esc(st)}</span>
    <dl><dt>First seen</dt><dd>${O.dateFromJd(d.jd).toISOString().slice(0, 16).replace('T', ' ')} UTC</dd><dt>Position</dt><dd>${fmt(d.ra, 4)} ${fmt(d.dec, 4)}</dd>
    <dt>Detections</dt><dd>${c.dets.length} over ${fmt((c.dets[c.dets.length - 1].jd - d.jd) * 24, 1)} h</dd><dt>Motion</dt><dd>${fmt(c.rate, 2)}″/h, PA ${fmt(c.pa, 0)}°</dd>
    <dt>Distance guess</dt><dd>${c.r ? '~' + fmt(c.r, c.r < 10 ? 1 : 0) + ' au' : '–'}</dd><dt>Credit</dt><dd>${esc(c.credit || 'Anonymous')}</dd>
    ${c.src ? `<dt>Method</dt><dd>${esc(c.src)}</dd>` : ''}<dt>Nearest known</dt><dd>${(c.near || []).map(n => esc(n.name) + ' ' + n.sep + '′').join(', ') || 'none'}</dd></dl>
    ${c.link && /^https:\/\//.test(c.link) ? `<p><a href="${esc(c.link)}">Images</a></p>` : ''}
    <p><small>Check now: ${checkLinks(d.jd, d.ra, d.dec, 15, c.code || '500')}</small></p>
    <p><small>Placed in 3D at a distance guessed from its motion, so its position is rough.</small></p>
    ${DB.db && (c.by === DB.uid || DB.owner) ? '<p><button id="cdel">Remove this candidate</button></p>' : ''}`;
}
async function removeCand(c) {
  const b = $('cdel'); if (!c || !DB.db) return;
  if (b.dataset.sure !== '1') { b.dataset.sure = '1'; b.textContent = 'Press again to remove'; return; }
  b.disabled = true;
  try {
    const ref = DB.db.doc('cands/' + c.by), snap = await ref.get(); if (!snap.exists) return;
    const d = snap.data(); await ref.set({ ...d, items: (d.items || []).filter(it => it.id !== c.id) });
    select(null);
  } catch (err) { b.textContent = 'Could not remove: ' + (err.message || err); }
}
function renderCands() {
  const box = $('clist');
  if (!DB.db) { box.innerHTML = '<small>The shared list appears when this page is opened on claude.ai while signed in.</small>'; return; }
  if (!S.cands.length) { box.innerHTML = '<small>No candidates yet. Be the first: use the form below.</small>'; return; }
  box.innerHTML = '<div class="list">' + S.cands.map((c, k) => `<button data-k="${k}"><span>${c.status === 'known' ? esc(c.match) + ' (known)' : 'Lead ' + esc(c.id || '')}${c.credit ? ' · ' + esc(c.credit) : ''}</span><small>${O.dateFromJd(c.dets[0].jd).toISOString().slice(0, 10)}${c.r ? ' · ~' + Math.round(c.r) + ' au' : ''}</small></button>`).join('') + '</div>';
}
$('clist').onclick = e => { const b = e.target.closest('button[data-k]'); if (!b) return; const k = +b.dataset.k; select({ type: 'cand', k }); const p = S.cands[k].pos; if (p) focus(p, Math.max(0.5, Math.hypot(...p) * 0.7)); };
async function initDB() {
  try {
    if (!globalThis.claude?.use) { renderCands(); return; }
    const [db, user] = await Promise.all([claude.use('db'), claude.use('user')]);
    DB.db = db; DB.user = user;
    if (user) { try { DB.uid = await user.id(); DB.owner = (await user.isOwner()) ?? false; } catch {} }
    if (!db) { renderCands(); return; }
    const t = setTimeout(() => { if (!S.cands.length) $('clist').innerHTML = '<small>The shared list is slow to answer. It will appear when it loads.</small>'; }, 10000);
    db.collection('cands').onSnapshot(snap => {
      clearTimeout(t); const all = [];
      snap.docs.forEach(d => (d.data().items || []).forEach(it => { if (Array.isArray(it.dets) && it.dets.length) all.push({ ...it }); }));
      all.sort((a, b) => (b.created || 0) - (a.created || 0));
      all.forEach(c => c.pos = candPos(c)); S.cands = all; renderCands();
    }, err => { clearTimeout(t); $('clist').innerHTML = `<small>Could not read the shared list: ${esc(err.message || err)}</small>`; });
  } catch (err) { renderCands(); }
}

// ---------- hunt steps ----------
const STEPS = [
  'Pick a field away from the Milky Way and at least 8° from the ecliptic, where many exposures were taken on one night (a deep survey or a variable-star program).',
  'Download the calibrated images from a public archive (for DECam: the NOIRLab Astro Data Archive) and keep each night together.',
  'Build a template of the static sky from the earliest and latest frames, and subtract it so only changing things remain.',
  'For each trial motion (rate and direction for distances from 30 to 1,000 au), shift every difference image and stack. Search each stack for 5σ peaks.',
  'Plant fake moving objects of known brightness first. Recovering them tells you how faint you can really see.',
  'Link detections across nights. A real body moves consistently and its motion fits a bound orbit.',
  'Run every link through Is it known? here and MPChecker or SkyBoT, then share what is left as a candidate.',
];
$('steps').innerHTML = STEPS.map(s => `<li>${esc(s)}</li>`).join('');

// ---------- render loop ----------
const palFlat = new Float32Array(PAL.flatMap(hex3));
let planetLines = null, last = performance.now();
function buildPlanetLines() {
  const pts = []; planetLines = O.PLANETS.map(pl => {
    const el = O.planetEl(pl[1] ? pl : pl, S.t), start = pts.length / 3, n = 256;
    for (let k = 0; k <= n; k++) { const E = k / n * TAU, v = O.rot(el.a * (Math.cos(E) - el.e), el.a * Math.sqrt(1 - el.e * el.e) * Math.sin(E), el.i, el.node, el.w, [0, 0, 0], 0); pts.push(...v); }
    return { start, n: n + 1, col: [...hex3(pl[3]), 0.35] };
  });
  planetLines.data = new Float32Array(pts);
}
function orbitPts(sel) {
  const pts = [], n = 512;
  if (sel.type === 'mp') { const el = elOf(sel.c, sel.j); for (let k = 0; k <= n; k++) { const E = k / n * TAU; pts.push(...O.rot(el.a * (Math.cos(E) - el.e), el.a * Math.sqrt(1 - el.e * el.e) * Math.sin(E), el.i, el.node, el.w, [0, 0, 0], 0)); } }
  else if (sel.type === 'comet') { const c = S.comets[sel.k]; const span = c.e < 1 ? (c.q / (1 - c.e)) ** 1.5 * 365.25 : 3650; for (let k = 0; k <= n; k++) pts.push(...cometPos(sel.k, c.tp - span / 2 + span * k / n, [0, 0, 0])); }
  return new Float32Array(pts);
}
const IDENT = [1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1];
// project a list of 3D points to sky clip space, breaking the strip where it wraps round the map edge
function skyStrips(pts3, col) {
  const out = [], segs = []; let start = 0, prev = null;
  for (let k = 0; k < pts3.length; k += 3) {
    const c = skyClip([pts3[k], pts3[k + 1], pts3[k + 2]]);
    if (prev && Math.abs(c[0] - prev[0]) > 0.5 * S.sscale * 2) { if (out.length / 3 - start > 1) segs.push({ start, n: out.length / 3 - start, col }); start = out.length / 3; }
    out.push(c[0], c[1], 0); prev = c;
  }
  if (out.length / 3 - start > 1) segs.push({ start, n: out.length / 3 - start, col });
  return { data: new Float32Array(out), segs };
}
function drawLines(data, segs) {
  gl.useProgram(PL.p); gl.uniformMatrix4fv(PL.u.uMVP, false, S.sky ? IDENT : MVP);
  gl.bindVertexArray(line.vao); gl.bindBuffer(gl.ARRAY_BUFFER, line.buf); gl.bufferData(gl.ARRAY_BUFFER, data, gl.DYNAMIC_DRAW);
  for (const s of segs) { gl.uniform4fv(PL.u.uCol, s.col); gl.drawArrays(gl.LINE_STRIP, s.start, s.n); }
}
function sprites(list, ring) {
  if (!list.length) return; const d = spr.data; let n = 0;
  for (const s of list) { if (n >= 4096) break; const p = S.sky ? [...skyClip(s.p), 0] : s.p; d.set([p[0], p[1], p[2], s.c[0], s.c[1], s.c[2], s.c[3], s.s], n * 8); n++; }
  gl.useProgram(PS.p); gl.uniformMatrix4fv(PS.u.uMVP, false, S.sky ? IDENT : MVP); gl.uniform1f(PS.u.uPx, DPR); gl.uniform1i(PS.u.uRing, ring ? 1 : 0);
  gl.bindVertexArray(spr.vao); gl.bindBuffer(gl.ARRAY_BUFFER, spr.buf); gl.bufferSubData(gl.ARRAY_BUFFER, 0, d.subarray(0, n * 8)); gl.drawArrays(gl.POINTS, 0, n);
}
const LBL = $('labels'), lblPool = [];
function labels(list) {
  let k = 0;
  if (S.showLabels) for (const l of list) {
    const s = project(l.p); if (!s || s[0] < -50 || s[0] > W + 50 || s[1] < 0 || s[1] > Hh) continue;
    let el = lblPool[k]; if (!el) { el = document.createElement('div'); LBL.appendChild(el); lblPool.push(el); }
    if (el.textContent !== l.t) el.textContent = l.t; el.className = l.k || ''; el.style.left = s[0] + 'px'; el.style.top = s[1] + 'px'; el.style.display = ''; k++;
  }
  for (; k < lblPool.length; k++) lblPool[k].style.display = 'none';
}
let gridCache = null;
function skyGrid(lab) {
  const E = S.E, far = 1e4, dir = (ra, dec) => { const u = O.eqToEcl([Math.cos(dec * D2R) * Math.cos(ra * D2R), Math.cos(dec * D2R) * Math.sin(ra * D2R), Math.sin(dec * D2R)]); return [E[0] + far * u[0], E[1] + far * u[1], E[2] + far * u[2]]; };
  const strips = [];
  for (let ra = 0; ra < 360; ra += 30) { const pts = []; for (let d = -88; d <= 88; d += 4) pts.push(...dir(ra, d)); strips.push(skyStrips(pts, [0.6, 0.7, 0.9, ra === 0 ? 0.35 : 0.14])); }
  for (let d = -60; d <= 60; d += 30) { const pts = []; for (let ra = 0; ra <= 360; ra += 3) pts.push(...dir(ra, d)); strips.push(skyStrips(pts, [0.6, 0.7, 0.9, d === 0 ? 0.35 : 0.14])); }
  const ecl = []; for (let l = 0; l <= 360; l += 3) ecl.push(E[0] + far * Math.cos(l * D2R), E[1] + far * Math.sin(l * D2R), E[2]); strips.push(skyStrips(ecl, [1, 0.88, 0.3, 0.45]));
  for (const st of strips) drawLines(st.data, st.segs);
  for (let h = 0; h < 24; h += 2) lab.push({ p: dir(h * 15, 0), t: h + 'h', k: 'g' });
  for (const d of [-60, -30, 30, 60]) lab.push({ p: dir(S.sra / D2R, d), t: (d > 0 ? '+' : '') + d + '°', k: 'g' });
  lab.push({ p: [E[0] + far * Math.cos((S.sra / D2R + 15) * D2R), E[1] + far * Math.sin((S.sra / D2R + 15) * D2R), E[2]], t: 'ecliptic', k: 'g' });
}
let lastInfo = 0;
function frame(now) {
  const dt = Math.min(0.1, (now - last) / 1000); last = now;
  if (S.playing) S.t += S.rate * S.dir * dt;
  if (S.fly) { const f = S.fly, u = Math.min(1, (now - f.t0) / 900), k = u < 0.5 ? 2 * u * u : 1 - (-2 * u + 2) ** 2 / 2;
    S.cam.tx = f.from[0] + (f.to[0] - f.from[0]) * k; S.cam.ty = f.from[1] + (f.to[1] - f.from[1]) * k; S.cam.tz = f.from[2] + (f.to[2] - f.from[2]) * k;
    S.cam.dist = Math.exp(Math.log(f.from[3]) + (Math.log(f.to[3]) - Math.log(f.from[3])) * k); if (u >= 1) S.fly = null; }
  else if (S.follow) { const p = selPos(); if (p) { if (S.sky) { const E = O.earthPos(S.t), [ra, dec] = O.radec(O.eclToEq([p[0] - E[0], p[1] - E[1], p[2] - E[2]])); S.sra = ra * D2R; S.sdec = dec * D2R; } else { S.cam.tx = p[0]; S.cam.ty = p[1]; S.cam.tz = p[2]; } } }
  if (!GLOK) { $('date').textContent = O.dateFromJd(S.t).toISOString().slice(0, 16).replace('T', ' ') + ' UTC'; requestAnimationFrame(frame); return; }
  DPR = Math.min(devicePixelRatio || 1, 2); W = cv.clientWidth; Hh = cv.clientHeight;
  if (cv.width !== Math.round(W * DPR) || cv.height !== Math.round(Hh * DPR)) { cv.width = Math.round(W * DPR); cv.height = Math.round(Hh * DPR); }
  gl.viewport(0, 0, cv.width, cv.height);
  const fb = hdrTarget(cv.width, cv.height);
  gl.bindFramebuffer(gl.FRAMEBUFFER, fb); if (fb) gl.clearColor(0, 0, 0, 1); else gl.clearColor(0.012, 0.02, 0.043, 1); gl.clear(gl.COLOR_BUFFER_BIT);
  const c = S.cam; MVP = mul(persp(45 * D2R, W / Hh, c.dist * 1e-4, c.dist * 1e4 + 3000), lookAt(camEye(), [c.tx, c.ty, c.tz], [0, 0, 1]));
  gl.enable(gl.BLEND);

  // asteroids: additive
  gl.blendFunc(gl.ONE, gl.ONE);
  gl.useProgram(PA.p); const u = PA.u;
  gl.uniformMatrix4fv(u.uMVP, false, MVP); gl.uniform1f(u.uDt, S.t + 69.184 / 86400 - (S.meta?.epoch_jd || 0));
  const [req, forbid] = reqForbid();
  gl.uniform1ui(u.uMask, S.mask); gl.uniform1ui(u.uReq, req); gl.uniform1ui(u.uForbid, forbid);
  gl.uniform2f(u.uH, S.hlo, S.hhi); gl.uniform2f(u.uLogA, S.alo, S.ahi); gl.uniform1f(u.uQlo, S.qlo); gl.uniform1f(u.uEmax, S.emax); gl.uniform1f(u.uImax, S.imax * D2R + 1e-6);
  S.E = O.earthPos(S.t);
  gl.uniform1i(u.uSky, S.sky ? 1 : 0); gl.uniform3fv(u.uEarth, S.E); gl.uniform4f(u.uSkyV, S.sra, S.sdec, S.sscale, W / Hh); gl.uniform1f(u.uVmax, S.vmax);
  gl.uniform1f(u.uSize, S.psize); gl.uniform1f(u.uGlow, fb ? 1 : Math.min(1, S.glow * S.auto * 0.25)); gl.uniform1f(u.uPx, DPR); gl.uniform1i(u.uMode, S.cmode); gl.uniform3fv(u.uPal, palFlat);
  for (const ch of S.chunks) { gl.bindVertexArray(ch.vao); gl.drawArrays(gl.POINTS, 0, ch.n); }
  if (fb) {
    gl.bindFramebuffer(gl.FRAMEBUFFER, null); gl.disable(gl.BLEND); gl.useProgram(PT.p);
    gl.activeTexture(gl.TEXTURE0); gl.bindTexture(gl.TEXTURE_2D, HDR.tex); gl.uniform1i(PT.u.uTex, 0);
    gl.uniform1f(PT.u.uExp, S.glow * S.auto); gl.uniform3f(PT.u.uBg, 0.012, 0.02, 0.043);
    gl.bindVertexArray(null); gl.drawArrays(gl.TRIANGLES, 0, 3); gl.enable(gl.BLEND);
  }

  gl.blendFunc(gl.SRC_ALPHA, gl.ONE_MINUS_SRC_ALPHA);
  const lab = [];
  if (S.sky) skyGrid(lab);
  if (S.showPlanets) {
    if (!planetLines) buildPlanetLines();
    if (!S.sky) drawLines(planetLines.data, planetLines);
    const sp = [{ p: [0, 0, 0], c: [1, 0.93, 0.75, 1], s: 14 }];
    O.PLANETS.forEach(pl => { const p = O.planetPos(pl, S.t); sp.push({ p, c: [...hex3(pl[3]), 1], s: 8 }); lab.push({ p, t: pl[0], k: 'p' }); });
    lab.push({ p: [0, 0, 0], t: 'Sun', k: 'p' });
    if (S.sky) sp.splice(3, 1), lab.splice(lab.findIndex(l => l.t === 'Earth'), 1);
    sprites(sp, false);
  }
  if (S.sel && S.sel.type !== 'cand') {
    if (!S.sky) drawLines(orbitPts(S.sel), [{ start: 0, n: 513, col: [1, 0.88, 0.3, 0.85] }]);
    else { // sky track over +-90 days, as seen from where Earth is now (approximate)
      const pts = []; for (let k = -90; k <= 90; k += 2) { const p = selPos(S.t + k), E = O.earthPos(S.t + k); pts.push(p[0] - E[0] + S.E[0], p[1] - E[1] + S.E[1], p[2] - E[2] + S.E[2]); }
      const st = skyStrips(pts, [1, 0.88, 0.3, 0.7]); drawLines(st.data, st.segs);
    }
  }
  if (S.showComets && S.comets.length) {
    const cs = []; for (let k = 0; k < S.comets.length; k++) { const p = cometPos(k, S.t, [0, 0, 0]); const r = Math.hypot(...p); cs.push({ p, c: [0.55, 1, 0.95, r < 6 ? 0.9 : 0.3], s: r < 6 ? 4 : 2 }); }
    sprites(cs, false);
  }
  if (S.meta && S.chunks.length === S.meta.chunks.length) {
    for (const f of S.meta.famous) { const [ch, j] = locate(f.g); if (!ch) continue; const [rq, fb] = [req, forbid]; if (!passes(ch, j, rq, fb)) continue; lab.push({ p: posOf(ch, j, S.t, [0, 0, 0]), t: f.name.replace(/^\(\d+\)\s*/, '') }); }
  }
  if (S.showCands) { const cs = S.cands.filter(c => c.pos).map(c => ({ p: c.pos, c: [1, 0.88, 0.3, 1], s: 16 })); sprites(cs, true); S.cands.forEach(c => c.pos && lab.push({ p: c.pos, t: c.status === 'known' ? c.match : 'Lead ' + (c.id || ''), k: 'c' })); }
  if (S.sel) { const p = selPos(); if (p) { sprites([{ p, c: [1, 0.88, 0.3, 1], s: 22 }], true); } }
  labels(lab);

  const d = O.dateFromJd(S.t); $('date').textContent = d.toISOString().slice(0, 16).replace('T', ' ') + ' UTC';
  if (S.meta) { const yrs = (S.t - S.meta.epoch_jd) / 365.25; $('acc').textContent = Math.abs(yrs) < 1.5 ? 'Positions accurate to about 1′' : `${Math.abs(yrs).toFixed(0)} yr from orbit epoch: positions approximate`; }
  if (S.sel && now - lastInfo > 1000 && S.playing) { lastInfo = now; if (!$('info').contains(document.activeElement)) showInfo(); }
  requestAnimationFrame(frame);
}
requestAnimationFrame(frame);
globalThis.__orrery = { S, conesearch, coneAsync, project, posOf, locate, nameOf, itemName, parseObs, checkCandidate, mpc80 };
load().catch(err => { $('loadt').textContent = 'Could not load the orbit data: ' + err.message; });
initDB();
}
