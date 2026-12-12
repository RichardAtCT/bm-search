// Node helpers shared by the GitHub Actions scripts: load the orbit data, parse issue-form bodies, check a tracklet.
const fs = require('fs'), path = require('path'), zlib = require('zlib');
require('../site/orbit.js'); require('../site/core.js');
const O = globalThis.Orbit, K = globalThis.Core;

function loadData(dir) {
  const meta = JSON.parse(fs.readFileSync(path.join(dir, 'meta.json'), 'utf8'));
  const comets = JSON.parse(fs.readFileSync(path.join(dir, 'comets.json'), 'utf8'));
  K.init(meta.epoch_jd, comets);
  const png = (f, len) => { const { w, h, idat } = K.pngIdat(new Uint8Array(fs.readFileSync(path.join(dir, f)))); return K.unfilter(zlib.inflateSync(Buffer.concat(idat.map(b => Buffer.from(b)))), w, h, len); };
  const names = [];
  meta.chunks.forEach((c, ci) => {
    K.addChunk(ci, K.unshuffle(png(c.orb, c.bytes), c.n), c.n);
    names[ci] = Buffer.from(png(c.names, c.names_bytes)).toString('utf8').split('\n');
  });
  const nameOf = h => h.type === 'mp' ? names[h.ci][h.j] : comets[h.k].n;
  return { meta, comets, nameOf };
}

// GitHub issue forms render each field as "### Label\n\nvalue"
function parseIssueForm(body) {
  const out = {}; const parts = String(body || '').split(/^### /m).slice(1);
  for (const p of parts) {
    const nl = p.indexOf('\n'), label = p.slice(0, nl).trim().toLowerCase();
    let v = p.slice(nl + 1).trim().replace(/^```[a-z]*\n?|```$/g, '').trim(); if (v === '_No response_') v = '';
    out[label] = v;
  }
  return { detections: out['detections'] || '', code: (out['observatory code'] || '500').slice(0, 3), band: (out['band'] || '').slice(0, 4),
    credit: (out['credit as'] || '').slice(0, 60), method: (out['data source and method'] || '').slice(0, 200), link: /^https:\/\/\S+$/.test(out['link to images (https)'] || '') ? out['link to images (https)'].slice(0, 300) : '' };
}

function check(D, form) {
  const { dets, bad } = K.parseObs(form.detections);
  if (dets.length < 2) return { ok: false, dets, bad };
  const first = dets[0], last = dets[dets.length - 1], rad = Math.abs(first.jd - D.meta.epoch_jd) > 550 ? 30 : 10;
  const h1 = K.cone({ t: first.jd, ra: first.ra, dec: first.dec, r: rad, vmax: 99 }), h2 = K.cone({ t: last.jd, ra: last.ra, dec: last.dec, r: rad, vmax: 99 });
  const J = K.judge(dets, h1, h2);
  return { ok: true, dets, bad, rad, m: J.m, match: J.match && D.nameOf(J.match), matchSep: J.match && J.match.sep,
    close: J.close && { name: D.nameOf(J.close), sep: J.close.sep, rate: J.close.rate }, near: h1.slice(0, 5).map(h => ({ name: D.nameOf(h), sep: h.sep, rate: h.rate, V: h.V })) };
}

// text from an issue is untrusted: keep it inert in Markdown (no mentions, links or HTML)
const inert = s => '`' + String(s).replace(/`/g, "'").replace(/[\r\n]+/g, ' ').slice(0, 200) + '`';
module.exports = { O, K, loadData, parseIssueForm, check, inert };
