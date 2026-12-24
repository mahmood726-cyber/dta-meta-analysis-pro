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

const logit = (p) => Math.log(p / (1 - p));

test('ten identical very large studies: the interval of pooled sensitivity is as narrow as the data', async () => {
  const st = Array.from({ length: 10 }, (_, i) => ({ name: 'S' + i, tp: 800000, fn: 200000, fp: 100000, tn: 900000 }));
  const r = await fit(st);
  // tau2 = 0, so SE(logit sens) = sqrt((1/tp + 1/fn) / 10) = 0.00079; with t(8) the half-width is 0.0018 on the logit scale
  const se = Math.sqrt((1 / 800000 + 1 / 200000) / 10), half = 2.306 * se;
  assert.ok(Math.abs(r.summary.sens - 0.8) < 1e-9);
  assert.ok(Math.abs(logit(r.summary.sensCI[0]) - (logit(0.8) - half)) < 1e-4, 'lower ' + r.summary.sensCI[0]);
  assert.ok(Math.abs(logit(r.summary.sensCI[1]) - (logit(0.8) + half)) < 1e-4, 'upper ' + r.summary.sensCI[1]);
  assert.ok(r.summary.plrCI[0] > 7.97 && r.summary.plrCI[1] < 8.03, 'LR+ interval ' + r.summary.plrCI);
});

test('multiplying every count by 1000 divides the standard error by sqrt(1000) when the studies agree', async () => {
  const base = Array.from({ length: 8 }, (_, i) => ({ name: 'S' + i, tp: 80, fn: 20, fp: 10, tn: 90 }));
  const a = await fit(base), b = await fit(base.map(s => ({ name: s.name, tp: s.tp * 1000, fn: s.fn * 1000, fp: s.fp * 1000, tn: s.tn * 1000 })));
  const w = (r) => logit(r.summary.sensCI[1]) - logit(r.summary.sensCI[0]);
  assert.ok(Math.abs(w(a) / w(b) - Math.sqrt(1000)) < 0.01 * Math.sqrt(1000), 'ratio of widths ' + w(a) / w(b));
});
