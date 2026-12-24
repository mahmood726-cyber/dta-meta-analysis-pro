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

const base = [[47,9,101,738],[126,51,272,1543],[19,10,12,192],[36,3,78,276],[130,19,211,959]].map((c, i) => ({ name: 'S' + (i + 1), tp: c[0], fn: c[1], fp: c[2], tn: c[3] }));

test('a study with no diseased participants is named in a warning (its sensitivity enters as 0.5)', async () => {
  const r = await fit(base.concat([{ name: 'Empty', tp: 0, fn: 0, fp: 4, tn: 20 }]));
  assert.ok(r.warnings.some(w => /Empty/.test(w) && /no diseased/i.test(w) && /0\.5/.test(w)), JSON.stringify(r.warnings));
});

test('a study with no non-diseased participants is named likewise; ordinary zero cells are not', async () => {
  const r = await fit(base.concat([{ name: 'OnlyCases', tp: 12, fn: 3, fp: 0, tn: 0 }]));
  assert.ok(r.warnings.some(w => /OnlyCases/.test(w) && /no non-diseased/i.test(w)), JSON.stringify(r.warnings));
  const z = await fit(base.concat([{ name: 'ZeroCell', tp: 12, fn: 0, fp: 3, tn: 30 }]));
  assert.ok(!z.warnings.some(w => /no diseased|no non-diseased/i.test(w)), JSON.stringify(z.warnings));
});
