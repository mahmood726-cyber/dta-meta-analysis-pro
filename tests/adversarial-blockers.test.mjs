import { test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { readFileSync, mkdirSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import path from 'node:path';

const require = createRequire(import.meta.url);
const { chromium } = require('playwright');
const root = fileURLToPath(new URL('../', import.meta.url));
const reference = JSON.parse(readFileSync(path.join(root, 'tests/r-parity/reference.json'), 'utf8'));
const rows = name => reference.datasets.find(d => d.name === name).rows.map((r, i) => ({
  name: `S${i + 1}`, tp: r.TP, fp: r.FP, fn: r.FN, tn: r.TN
}));
let browser, page;
const pageErrors = [];
before(async () => {
  mkdirSync(path.join(root, '.codex-scratch'), { recursive: true });
  process.chdir(path.join(root, '.codex-scratch'));
  browser = await chromium.launch();
  page = await browser.newPage();
  page.on('pageerror', error => pageErrors.push(String(error)));
  await page.route(/^https?:\/\//, route => route.abort());
  await page.goto(pathToFileURL(path.join(root, 'dta-pro.html')).href);
});
after(async () => { await browser?.close(); });

test('network AUC ranking excludes unavailable estimates and orders the estimable tests', async () => {
  const result = await page.evaluate(({ skin, iaq }) => {
    loadDemoData();
    const demo = studies.map(s => ({ ...s }));
    loadNetworkExample();
    const render = groups => {
      document.getElementById('networkDataInput').value = [
        'Test,Study,TP,FP,FN,TN',
        ...groups.flatMap(([name, data]) => data.map((s, i) =>
          [name, `S${i + 1}`, s.tp, s.fp, s.fn, s.tn].join(',')))
      ].join('\n');
      runNetworkDTA();
      const panel = document.getElementById('networkDTAResults');
      return {
        ranked: [...panel.querySelectorAll('ol li strong')].map(el => el.textContent),
        individual: [...panel.querySelectorAll('table:first-of-type tbody tr')].map(el => el.textContent),
        text: panel.textContent
      };
    };
    return {
      mixed: render([['Skin', skin], ['Demo', demo], ['IAQ', iaq]]),
      unavailable: render([['Demo', demo]])
    };
  }, { skin: rows('skin_tests'), iaq: rows('IAQ') });
  assert.deepEqual(result.mixed.ranked, ['IAQ', 'Skin']);
  assert.equal(result.mixed.individual.length, 3);
  assert.match(result.mixed.individual[1], /Demo[\s\S]*not estimable/i);
  assert.deepEqual(result.unavailable.ranked, []);
  assert.match(result.unavailable.text, /no estimable AUC/i);
});

test('BMA gives one probability mass to the equivalent bivariate and HSROC fit', async () => {
  const result = await page.evaluate(data => {
    const s = transformStudyData(data);
    const biv = bivariateGLMM(s, { maxIter: 50, bootstrap: false });
    const hsroc = hsrocModel(s);
    return { bma: bayesianModelAveraging(s),
      bivBIC: biv.BIC, hsrocBIC: hsroc.BIC };
  }, rows('skin_tests'));
  assert.equal(result.bivBIC, result.hsrocBIC);
  const fixed = result.bma.models.find(m => m.name === 'Fixed Effects');
  // Numerical parity with independent R fits is covered in bma-fixed-effects.test.mjs.
  // This heterogeneous fixture must not give the same fit to both candidates.
  assert.ok(Math.abs(fixed.spec - result.bma.models[0].spec) > 0.01);
  assert.deepEqual(result.bma.models.map(m => m.name), ['Bivariate RE', 'Fixed Effects']);
  assert.ok(Math.abs(result.bma.models.reduce((sum, m) => sum + m.posteriorProb, 0) - 1) < 1e-12);
});

test('Auto assigns a single weight to the bivariate/HSROC model family', async () => {
  const result = await page.evaluate(data => {
    const fit = runAutoStackedModel(transformStudyData(data), { tryProfileCI: false });
    loadDemoData();
    document.getElementById('modelType').value = 'auto';
    generateMethodsSection();
    return { auto: fit.autoStacked, methods: document.getElementById('methodsResults').textContent,
      guidance: document.getElementById('modelHelp').textContent };
  }, rows('skin_tests'));
  assert.deepEqual(result.auto.weights, { bivariate: 1 });
  assert.notEqual(result.auto.mode, 'model_averaged');
  assert.doesNotMatch(result.methods, /combining bivariate GLMM and HSROC candidates/);
  assert.match(result.methods, /reparameteri[sz]ation/i);
  assert.doesNotMatch(result.guidance, /averages when no single model dominates/);
  assert.match(result.guidance, /one model weight/);
});

test('adversarial offline workflows produce no page errors', () => {
  assert.deepEqual(pageErrors, []);
});
