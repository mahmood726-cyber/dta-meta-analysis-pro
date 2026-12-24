import { test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { fileURLToPath, pathToFileURL } from 'node:url';
import path from 'node:path';

// The page's own functions, run in headless Chromium with the CDNs blocked (as tests/r-parity does).
const require = createRequire(import.meta.url);
const { chromium } = require('playwright');
const root = fileURLToPath(new URL('../', import.meta.url));
let browser, page;
before(async () => {
  browser = await chromium.launch();
  page = await browser.newPage();
  await page.route(/^https?:\/\//, route => route.abort());
  await page.goto(pathToFileURL(path.join(root, 'dta-pro.html')).href);
});
after(async () => { await browser?.close(); });
const fit = (studies) => page.evaluate((st) => {
  const r = bivariateGLMM(transformStudyData(st), { bootstrap: false, confLevel: 0.95 });
  return { summary: r.summary, heterogeneity: r.heterogeneity, warnings: r.warnings, converged: r.converged };
}, studies);

test('a correlation that stops at the search limit of 0.99 is reported as a boundary estimate', async () => {
  const r = await fit([{ name: 'A', tp: 47, fn: 9, fp: 101, tn: 738 }, { name: 'B', tp: 126, fn: 51, fp: 272, tn: 1543 }]);
  assert.equal(Math.abs(r.heterogeneity.rho), 0.99);
  assert.ok(r.warnings.some(w => /correlation/i.test(w) && /0\.99/.test(w) && /limit|boundary/i.test(w)), JSON.stringify(r.warnings));
});

test('no boundary warning when the correlation is inside the limits', async () => {
  const st = [[47,9,101,738],[126,51,272,1543],[19,10,12,192],[36,3,78,276],[130,19,211,959],[84,2,68,89],[68,3,112,423],[59,5,55,136]]
    .map((c, i) => ({ name: 'S' + i, tp: c[0], fn: c[1], fp: c[2], tn: c[3] }));
  const r = await fit(st);
  if (Math.abs(r.heterogeneity.rho) < 0.99) assert.ok(!r.warnings.some(w => /search limit/i.test(w)));
});
