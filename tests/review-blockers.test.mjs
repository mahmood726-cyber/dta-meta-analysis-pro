import { test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { readFileSync, mkdirSync, mkdtempSync, copyFileSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import path from 'node:path';
import { spawnSync } from 'node:child_process';

// Like the existing parity runner, exercise the page's functions with CDNs blocked.
const require = createRequire(import.meta.url);
const { chromium } = require('playwright');
const root = fileURLToPath(new URL('../', import.meta.url));
const reference = JSON.parse(readFileSync(path.join(root, 'tests/r-parity/reference.json'), 'utf8'));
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

test('constant log DOR with zero residual variance leaves Deeks p undefined', async () => {
  const result = await page.evaluate(() => deeksTest(transformStudyData(
    [10, 20, 30].map(n => ({ name: `S${n}`, tp: n, fp: n, fn: n, tn: n }))
  )));
  assert.equal(result.slope, 0);
  assert.equal(result.seSlope, 0);
  assert.ok(Number.isNaN(result.t));
  assert.ok(Number.isNaN(result.pValue), `p = ${result.pValue}`);
});

test('offline Student t CDF preserves NaN and infinite tail limits', async () => {
  const values = await page.evaluate(() => [pt(NaN, 5), pt(Infinity, 5), pt(-Infinity, 5)]);
  assert.ok(Number.isNaN(values[0]));
  assert.deepEqual(values.slice(1), [1, 0]);
});

test('demo unavailable AUC survives analysis aliases and Summary/SROC exports', async () => {
  await page.evaluate(() => {
    loadDemoData();
    document.getElementById('modelType').value = 'bivariate';
    runAnalysis();
  });
  await page.waitForFunction(() => State.results?.pooled);
  const result = await page.evaluate(() => {
    document.getElementById('incSummary').checked = true;
    document.getElementById('incSROC').checked = true;
    return {
      auc: State.results.summary.auc, pooled: State.results.pooled.auc,
      sections: generateReportContent('Regression', '', '').sections
    };
  });
  assert.ok(Number.isNaN(result.auc), 'demo must exercise the unavailable-curve case');
  assert.ok(Number.isNaN(result.pooled), `pooled AUC = ${result.pooled}`);
  for (const title of ['Summary Statistics', 'SROC Curve']) {
    const section = result.sections.find(s => s.title === title);
    assert.match(section.content, /AUC[^\n]*[Nn]ot estimable/);
    assert.doesNotMatch(section.content, /0\.998/);
  }
});

test('skin_tests partial AUC integrates the plotted Rutter-Gatsonis curve', async () => {
  const expected = reference.datasets.find(d => d.name === 'skin_tests').expected;
  const result = await page.evaluate(e => {
    const r = {
      summary: { sens: e.sens, spec: e.spec },
      heterogeneity: { tau2_sens: e.tau2_sens, tau2_spec: e.tau2_fpr,
        rho: -e.cov_sens_fpr / Math.sqrt(e.tau2_sens * e.tau2_fpr) }
    };
    const h = hsrocFromBivariate(logit(e.sens), logit(e.spec), e.tau2_sens, e.tau2_fpr, r.heterogeneity.rho);
    const curve = generateSROCCurve(r);
    const points = [];
    for (let x = 0.001; x <= 0.2; x += 0.002) points.push({ x, y: srocRGSens(h, x) });
    let area = 0;
    for (let i = 1; i < points.length; i++) {
      area += (points[i].x - points[i - 1].x) * (points[i].y + points[i - 1].y) / 2;
    }
    return { actual: calculatePartialAUC([], r).pAUC, area,
      plotMatches: curve.y.every((y, i) => y === srocRGSens(h, curve.x[i])) };
  }, expected);
  assert.ok(result.plotMatches);
  assert.ok(Math.abs(result.actual - result.area) < 1e-12,
    `partial AUC = ${result.actual}; plotted curve on same grid = ${result.area}`);
});

test('partial AUC is unavailable when the SROC shape is undefined', async () => {
  const result = await page.evaluate(() => calculatePartialAUC([], {
    summary: { sens: 0.8, spec: 0.9 },
    heterogeneity: { tau2_sens: 0, tau2_spec: 0, rho: 0 }
  }));
  assert.match(result.error || '', /not estimable/i);
});

test('partial AUC panel clears a previous estimate when the curve is unavailable', async () => {
  const text = await page.evaluate(() => {
    const partial = calculatePartialAUC([], {
      summary: { sens: 0.8, spec: 0.9 },
      heterogeneity: { tau2_sens: 0, tau2_spec: 0, rho: 0 }
    });
    document.getElementById('paucResults').textContent = 'Previous partial AUC';
    updateAdvancedUI({ advanced: { pAUC: partial } });
    return document.getElementById('paucResults').textContent;
  });
  assert.match(text, /not estimable/i);
  assert.doesNotMatch(text, /Previous partial AUC/);
});

test('HSROC generated methods describe parameters from the bivariate ML fit', async () => {
  const html = await page.evaluate(() => {
    loadDemoData();
    document.getElementById('modelType').value = 'hsroc';
    generateMethodsSection();
    return document.getElementById('methodsResults').innerHTML;
  });
  assert.doesNotMatch(html, /DerSimonian|Laird/);
  assert.match(html, /bivariate.*maximum likelihood/i);
  assert.match(html, /Harbord/);
});

test('offline t quantile brackets extreme tails beyond 1000', async () => {
  const values = await page.evaluate(() => [qt(0.99995, 1), qt(0.00005, 1)]);
  // df=1 is Cauchy: this is an independent analytic reference for both tails.
  for (const [i, p] of [0.99995, 0.00005].entries()) {
    const expected = Math.tan(Math.PI * (p - 0.5));
    assert.ok(Math.abs(values[i] - expected) < 1e-5, `${values[i]} vs ${expected}`);
  }
});

test('R reference generator runs without integer overflow and reproduces committed values', () => {
  mkdirSync(path.join(root, '.codex-scratch'), { recursive: true });
  const scratch = mkdtempSync(path.join(root, '.codex-scratch/r-reference-'));
  for (const name of ['make_reference.R', 'reference.json']) {
    copyFileSync(path.join(root, 'tests/r-parity', name), path.join(scratch, name));
  }
  const r = spawnSync(process.env.RSCRIPT || 'Rscript', [path.join(scratch, 'make_reference.R')],
    { cwd: scratch, encoding: 'utf8', timeout: 120000 });
  assert.ifError(r.error);
  assert.equal(r.status, 0, r.stdout + r.stderr);
  assert.doesNotMatch(r.stderr, /integer overflow/i);
  const regenerated = JSON.parse(readFileSync(path.join(scratch, 'reference.json'), 'utf8'));
  for (const group of ['datasets', 'deeks']) {
    assert.equal(regenerated[group].length, reference[group].length);
    for (const [i, original] of reference[group].entries()) {
      const actual = regenerated[group][i];
      assert.equal(actual.name ?? actual.id, original.name ?? original.id);
      assert.deepEqual(actual.rows, original.rows);
      assert.equal(actual.estimable, original.estimable);
      for (const [key, value] of Object.entries(original.expected || {})) {
        // Relative tolerance: closeEstimable is ill-conditioned (slope ~ -2.5e7), so an absolute
        // 1e-6 asks for 4e-14 relative agreement, below what differs between R builds and BLAS.
        const tol = 1e-6 * Math.max(1, Math.abs(value));
        assert.ok(Math.abs(actual.expected[key] - value) <= tol,
          `${group}[${i}].${key}: regenerated ${actual.expected[key]} vs committed ${value}`);
      }
    }
  }
});

test('offline regression workflows produce no page errors', () => {
  assert.deepEqual(pageErrors, []);
});
