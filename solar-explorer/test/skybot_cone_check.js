const { chromium } = require('playwright');
(async () => {
  const b = await chromium.launch({ args: ['--use-gl=angle','--use-angle=swiftshader','--enable-unsafe-swiftshader'] });
  const p = await b.newPage({ viewport: { width: 800, height: 600 } });
  await p.goto('http://localhost:8765/index.html');
  await p.waitForFunction(() => document.getElementById('load').style.display === 'none', null, { timeout: 180000 }); await p.evaluate(() => __orrery.loadNames());
  const r = await p.evaluate(() => __orrery.conesearch(2461386.5, 80, 23, 15).map(h => [__orrery.itemName(h), h.sep.toFixed(2), h.V.toFixed(1)]));
  console.log(r.length); r.forEach(x => console.log(x.join(' | ')));
  await b.close();
})();
