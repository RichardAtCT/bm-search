// usage: GH_TOKEN=... GITHUB_REPOSITORY=owner/repo node tools/export_candidates.js DATA_DIR
// Writes DATA_DIR/candidates.json from open or closed issues labelled both "candidate" and "accepted".
const fs = require('fs'), path = require('path');
const { loadData, parseIssueForm, check } = require('./lib.js');
(async () => {
  const dir = process.argv[2], repo = process.env.GITHUB_REPOSITORY, out = [];
  if (repo) {
    const D = loadData(dir);
    for (let page = 1; page < 20; page++) {
      const r = await fetch(`https://api.github.com/repos/${repo}/issues?labels=candidate,accepted&state=all&per_page=100&page=${page}`,
        { headers: { Authorization: `Bearer ${process.env.GH_TOKEN}`, Accept: 'application/vnd.github+json' } });
      const items = await r.json(); if (!Array.isArray(items) || !items.length) break;
      for (const it of items) {
        if (it.pull_request) continue;
        const form = parseIssueForm(it.body), c = check(D, form); if (!c.ok) continue;
        const status = it.labels.some(l => l.name === 'known') || c.match ? 'known' : 'lead';
        out.push({ id: '#' + it.number, url: it.html_url, created: Date.parse(it.created_at), credit: form.credit, src: form.method, link: form.link,
          code: form.code, band: form.band, dets: c.dets.map(d => ({ jd: d.jd, ra: d.ra, dec: d.dec, mag: d.mag })),
          rate: +c.m.rate.toFixed(3), pa: +c.m.pa.toFixed(1), elong: +c.m.elong.toFixed(1), r: c.m.r ? +c.m.r.toFixed(1) : null,
          near: c.near.slice(0, 3).map(n => ({ name: n.name, sep: +n.sep.toFixed(2) })), match: c.match || null, status });
      }
    }
  }
  fs.mkdirSync(dir, { recursive: true }); fs.writeFileSync(path.join(dir, 'candidates.json'), JSON.stringify(out));
  console.log(out.length, 'accepted candidates');
})();
