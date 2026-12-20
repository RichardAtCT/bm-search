// usage: node tools/check_issue.js EVENT_JSON DATA_DIR OUT_DIR  -> OUT_DIR/comment.md, OUT_DIR/labels.json
const fs = require('fs'), path = require('path');
const { O, loadData, parseIssueForm, check, inert } = require('./lib.js');
const [evPath, dataDir, outDir] = process.argv.slice(2);
const ev = JSON.parse(fs.readFileSync(evPath, 'utf8')), form = parseIssueForm(ev.issue.body);
fs.mkdirSync(outDir, { recursive: true });
const D = loadData(dataDir), r = check(D, form), f = (x, d = 2) => Number.isFinite(x) ? x.toFixed(d) : '–';
let md, labels;
if (!r.ok) {
  md = `I could read ${r.dets.length} detection${r.dets.length === 1 ? '' : 's'}; at least two are needed, at different times.${r.bad.length ? ` ${r.bad.length} line(s) were not understood.` : ''} Please edit the issue and I'll check again.`;
  labels = ['needs-info'];
} else {
  const m = r.m, d0 = r.dets[0];
  const verdict = r.match ? `**Matches a known object:** ${inert(r.match)} (${f(r.matchSep)}′ away, same motion). This looks like a recovery of a known body.`
    : r.close ? `**Close to a known object:** ${inert(r.close.name)} is ${f(r.close.sep)}′ away but moves at ${f(r.close.rate)}″/h. Please check your times and positions.`
    : `**No known object fits both position and motion.** This is an unconfirmed lead. A maintainer can label it \`accepted\` to list it on the site.`;
  md = [verdict, '',
    `| | |`, `|---|---|`,
    `| Detections | ${r.dets.length} over ${f(m.hrs, 1)} h, first ${O.dateFromJd(d0.jd).toISOString().slice(0, 16).replace('T', ' ')} UTC |`,
    `| Motion | ${f(m.rate)}″/h at PA ${f(m.pa, 0)}° |`,
    `| Solar elongation | ${f(m.elong, 0)}° |`,
    `| Distance if at opposition | ${m.r ? '~' + f(m.r, m.r < 10 ? 1 : 0) + ' au' : '–'}${m.elong < 150 ? ' (rough: far from opposition)' : ''} |`,
    `| Nearest known (first detection, ${r.rad}′ search) | ${r.near.length ? r.near.map(n => `${inert(n.name)} ${f(n.sep, 1)}′`).join(', ') : 'none'} |`,
    '', `Orbits: MPC file of ${D.meta.fetched || 'unknown date'}, moved with two-body motion (good to about 1′ within a year of the orbit epoch). Confirm with MPChecker or SkyBoT before reporting anything to the MPC.`,
    '', '<sub>Automatic check by the Everything Orrery bot.</sub>'].join('\n');
  labels = [r.match ? 'known' : r.close ? 'needs-check' : 'lead'];
}
fs.writeFileSync(path.join(outDir, 'comment.md'), md);
fs.writeFileSync(path.join(outDir, 'labels.json'), JSON.stringify({ labels }));
console.log(labels[0]);
