// Compare the page's 2-body positions against JPL Horizons (astrometric RA/Dec, geocentre).
// usage: node test/accuracy.js DATA_DIR CACHE_DIR
const fs = require('fs'), path = require('path'), { execFileSync } = require('child_process');
require('../site/orbit.js'); const O = globalThis.Orbit;
const [DATA, CACHE] = process.argv.slice(2);
const meta = JSON.parse(fs.readFileSync(path.join(DATA, 'meta.json')));
const WANT = { '(1) Ceres': '1;', '(4) Vesta': '4;', '(99942) Apophis': '99942;', '(433) Eros': '433;',
  '(134340) Pluto': '134340;', '(90377) Sedna': '90377;', '(624) Hektor': '624;', '(3200) Phaethon': '3200;', '(2060) Chiron': '2060;' };
const found = {};
meta.chunks.forEach((c, ci) => {
  const names = fs.readFileSync(path.join(DATA, c.names), 'utf8').split('\n');
  const buf = fs.readFileSync(path.join(DATA, c.orb)); const N = c.n;
  names.forEach((nm, j) => { if (WANT[nm]) {
    const f32 = new Float32Array(buf.buffer.slice(buf.byteOffset, buf.byteOffset + 4 * N));
    const f = (k) => buf.readFloatLE(4 * N * k + 4 * j), u16 = (k) => buf.readUInt16LE(12 * N + 2 * N * k + 2 * j);
    found[nm] = { a: f(0), e: f(1), M: f(2), i: u16(0) / 65535 * 180, node: u16(1) / 65536 * 360, w: u16(2) / 65536 * 360 };
  } });
});
const dates = ['2026-12-12', '2027-06-12', '2028-12-12', '2016-01-01'];
fs.mkdirSync(CACHE, { recursive: true });
function horizons(cmd, date) {
  const f = path.join(CACHE, `${cmd.replace(/\W/g, '')}_${date}.txt`);
  if (!fs.existsSync(f)) {
    const q = new URLSearchParams({ format: 'text', COMMAND: `'${cmd}'`, OBJ_DATA: 'NO', EPHEM_TYPE: 'OBSERVER', CENTER: "'500@399'",
      TLIST: `'${O.jdFromDate(new Date(date + 'T00:00:00Z'))}'`, QUANTITIES: "'1'", ANG_FORMAT: 'DEG', EXTRA_PREC: 'YES' });
    fs.writeFileSync(f, execFileSync('curl', ['-s', 'https://ssd.jpl.nasa.gov/api/horizons.api?' + q]));
  }
  const t = fs.readFileSync(f, 'utf8'); const s = t.slice(t.indexOf('$$SOE') + 5, t.indexOf('$$EOE')).trim().split(/\s+/);
  const k = s.findIndex(x => /^\d+\.\d+$/.test(x) && +x <= 360 && s[s.indexOf(x) + 1] && /^[-+]?\d+\.\d+$/.test(s[s.indexOf(x) + 1]) && x.includes('.') && x.length > 6);
  return [+s[k], +s[k + 1]];
}
let worst = 0;
for (const [nm, el] of Object.entries(found)) {
  for (const d of dates) {
    const t = O.jdFromDate(new Date(d + 'T00:00:00Z')) + 69.184 / 86400;
    const E = O.earthPos(t); let p = O.posEll(el.a, el.e, el.i * O.D2R, el.node * O.D2R, el.w * O.D2R, el.M * O.D2R, meta.epoch_jd, t);
    let g = [p[0] - E[0], p[1] - E[1], p[2] - E[2]]; const lt = Math.hypot(...g) * 0.0057755183;
    p = O.posEll(el.a, el.e, el.i * O.D2R, el.node * O.D2R, el.w * O.D2R, el.M * O.D2R, meta.epoch_jd, t - lt); g = [p[0] - E[0], p[1] - E[1], p[2] - E[2]];
    const [ra, dec] = O.radec(O.eclToEq(g)); const [hra, hdec] = horizons(WANT[nm], d);
    const s = O.sep(ra, dec, hra, hdec) * 60; if (d.startsWith('2026') || d.startsWith('2027')) worst = Math.max(worst, s);
    console.log(nm.padEnd(18), d, `ours ${ra.toFixed(3)} ${dec.toFixed(3)}  JPL ${hra.toFixed(3)} ${hdec.toFixed(3)}  off ${s.toFixed(2)}'`);
  }
}
console.log('worst within 6 months of epoch:', worst.toFixed(2), 'arcmin');
