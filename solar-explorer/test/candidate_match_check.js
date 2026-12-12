const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch({ args: ['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader'] });
  const p = await b.newPage({ viewport: { width: 800, height: 600 } });
  await p.goto('http://localhost:8765/index.html');
  await p.waitForFunction(() => document.getElementById('load').style.display === 'none', null, { timeout: 180000 }); await p.evaluate(() => __orrery.loadNames());
  const r = await p.evaluate(async () => {
    const O = Orbit, X = __orrery;
    const h = X.conesearch(2461386.5, 80, 23, 15)[4]; // a numbered object
    // SkyBoT gave (20671) at 05 19 54.0661 +23 07 03.197 at JD 2461386.5; use 2 h later from our own prediction
    const later = X.conesearch(2461386.5 + 2/24, 80, 23, 20).find(x => X.itemName(x) === X.itemName(h));
    // reconstruct its sky position at both times by searching tiny cones is circular; instead use SkyBoT pos for t0 and rate/PA for t1
    const ra0 = (5 + 19/60 + 54.0661/3600) * 15, de0 = 23 + 7/60 + 3.197/3600;
    const dra = h.rate * 2 / 3600 * Math.sin(h.pa * O.D2R) / Math.cos(de0 * O.D2R), dde = h.rate * 2 / 3600 * Math.cos(h.pa * O.D2R);
    const dets = [{ jd: 2461386.5, ra: ra0, dec: de0 }, { jd: 2461386.5 + 2/24, ra: ra0 + dra, dec: de0 + dde }];
    const c = await X.checkCandidate(dets);
    return { name: X.itemName(h), rate: h.rate, match: c.match, matchSep: c.matchSep, close: c.close };
  });
  console.log(JSON.stringify(r)); await b.close();
})();
