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

const logit = (p) => Math.log(p / (1 - p)), expit = (x) => 1 / (1 + Math.exp(-x));
const mk = (k) => Array.from({ length: k }, (_, i) => ({ name: 'S' + i, tp: 60 + (i * 7) % 25, fn: 12 + (i * 5) % 14, fp: 9 + (i * 3) % 11, tn: 80 + (i * 11) % 30 }));

test('the result says which quantile its intervals use, and gives the normal-quantile interval (as mada) beside it', async () => {
  const r29 = await fit(mk(29)), r30 = await fit(mk(30));
  assert.match(r29.summary.ciQuantile, /^t\(27\)/); assert.match(r30.summary.ciQuantile, /^normal/);
  // t(27) quantile 2.0518: SE recovered from the displayed interval, normal interval rebuilt by hand
  const mu = logit(r29.summary.sens), se = (logit(r29.summary.sensCI[1]) - logit(r29.summary.sensCI[0])) / (2 * 2.0518305);
  assert.ok(Math.abs(r29.summary.sensCI_normal[0] - expit(mu - 1.959964 * se)) < 1e-6 && Math.abs(r29.summary.sensCI_normal[1] - expit(mu + 1.959964 * se)) < 1e-6);
  assert.ok(r29.summary.sensCI_normal[0] > r29.summary.sensCI[0] && r29.summary.specCI_normal[1] < r29.summary.specCI[1]);
  // from 30 studies both are the same interval
  assert.deepEqual(r30.summary.sensCI_normal, r30.summary.sensCI);
});
