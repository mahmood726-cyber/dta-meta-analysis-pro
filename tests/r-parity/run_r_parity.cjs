#!/usr/bin/env node
// R-parity check for DTA Meta-Analysis Pro.
// Loads dta-pro.html in headless Chromium (Playwright), runs the page's own
// estimation functions on the six datasets that ship with the R package mada,
// and compares them with mada 0.5.12 (reference.json). Also checks Deeks' test
// against R's weighted lm(). Exits non-zero on any failure.
//
// Usage: node tests/r-parity/run_r_parity.cjs [path/to/dta-pro.html] [--json out.json]
// External scripts (Plotly, Math.js, jStat CDNs) are blocked so the check runs offline.

const path = require('path');
const fs = require('fs');
const { chromium } = require('playwright');

const args = process.argv.slice(2);
const jsonIdx = args.indexOf('--json');
const jsonOut = jsonIdx >= 0 ? args[jsonIdx + 1] : null;
const htmlArg = args.find((a, i) => !a.startsWith('--') && (jsonIdx < 0 || i !== jsonIdx + 1));
const html = path.resolve(htmlArg || path.join(__dirname, '..', '..', 'dta-pro.html'));
const ref = JSON.parse(fs.readFileSync(path.join(__dirname, 'reference.json'), 'utf8'));

const TOL = { est: 1e-4, var: 1e-3, hsroc: 1e-3, auc: 1e-3, deeks: 1e-4 };

(async () => {
  const browser = await chromium.launch();
  const page = await browser.newPage();
  const pageErrors = [];
  page.on('pageerror', e => pageErrors.push(String(e)));
  await page.route(/^https?:\/\//, r => r.abort());
  await page.goto('file://' + html, { waitUntil: 'load' });

  const checks = [];
  const check = (group, name, app, r, tol) => {
    const ok = Number.isFinite(app) && Number.isFinite(r) && Math.abs(app - r) <= tol;
    checks.push({ group, name, app, r, diff: Math.abs(app - r), tol, ok });
  };

  if (pageErrors.length) {
    checks.push({ group: 'page', name: 'script loads without errors', ok: false, detail: pageErrors.slice(0, 3) });
  }

  for (const ds of ref.datasets) {
    const studies = ds.rows.map((r, i) => ({ name: 'S' + (i + 1), tp: r.TP, fp: r.FP, fn: r.FN, tn: r.TN }));
    const out = await page.evaluate((st) => {
      const s = transformStudyData(st);
      const b = bivariateGLMM(s, { bootstrap: false });
      const h = hsrocModel(s, {});
      return {
        sens: b.summary.sens, spec: b.summary.spec, auc: b.summary.auc,
        tau2_sens: b.heterogeneity.tau2_sens, tau2_spec: b.heterogeneity.tau2_spec, rho: b.heterogeneity.rho,
        h: {
          Lambda: h.heterogeneity.Lambda, Theta: h.heterogeneity.Theta, beta: h.heterogeneity.beta,
          sigma2theta: h.heterogeneity.sigma2_theta, sigma2alpha: h.heterogeneity.sigma2_alpha,
          sens: h.summary.sens, spec: h.summary.spec, auc: h.summary.auc
        }
      };
    }, studies);
    const e = ds.expected;
    const g = ds.name;
    check(g, 'pooled sensitivity', out.sens, e.sens, TOL.est);
    check(g, 'pooled specificity', out.spec, e.spec, TOL.est);
    check(g, 'tau2 logit sensitivity', out.tau2_sens, e.tau2_sens, TOL.var);
    check(g, 'tau2 logit specificity', out.tau2_spec, e.tau2_fpr, TOL.var);
    // mada's covariance is between logit sens and logit FPR; the app's rho is sens vs spec.
    check(g, 'between-study covariance', -out.rho * Math.sqrt(out.tau2_sens * out.tau2_spec), e.cov_sens_fpr, TOL.var);
    check(g, 'AUC (bivariate tab)', out.auc, e.auc, TOL.auc);
    check(g, 'HSROC Lambda', out.h.Lambda, e.Lambda, TOL.hsroc);
    check(g, 'HSROC Theta', out.h.Theta, e.Theta, TOL.hsroc);
    check(g, 'HSROC beta', out.h.beta, e.beta, TOL.hsroc);
    check(g, 'HSROC sigma2 theta', out.h.sigma2theta, e.sigma2theta, TOL.hsroc);
    check(g, 'HSROC sigma2 alpha', out.h.sigma2alpha, e.sigma2alpha, TOL.hsroc);
    check(g, 'HSROC tab sensitivity', out.h.sens, e.sens, TOL.est);
    check(g, 'HSROC tab specificity', out.h.spec, e.spec, TOL.est);
    check(g, 'AUC (HSROC tab)', out.h.auc, e.auc, TOL.auc);
  }

  for (const c of ref.deeks) {
    const out = await page.evaluate((rows) => {
      const d = deeksTest(transformStudyData(rows.map((r, i) => ({ name: 'S' + (i + 1), ...r }))));
      return { slope: d.slope, intercept: d.intercept, t: d.t, p: d.pValue };
    }, c.rows);
    const g = 'Deeks ' + c.id;
    if (c.estimable) {
      check(g, 'slope', out.slope / Math.max(1, Math.abs(c.expected.slope)), c.expected.slope / Math.max(1, Math.abs(c.expected.slope)), TOL.deeks);
      check(g, 'intercept', out.intercept, c.expected.intercept, TOL.deeks * Math.max(1, Math.abs(c.expected.intercept)));
      check(g, 't statistic', out.t, c.expected.t, TOL.deeks);
      check(g, 'p value', out.p, c.expected.p, TOL.deeks);
    } else {
      // R reports the slope as aliased: the app must not report a p value.
      checks.push({ group: g, name: 'no p value when slope is not estimable', app: out.p, r: null, ok: !Number.isFinite(out.p) });
    }
  }

  await browser.close();
  const failed = checks.filter(c => !c.ok);
  for (const c of checks) {
    const v = c.app === undefined ? '' : ` app=${c.app} R=${c.r}`;
    console.log(`${c.ok ? 'PASS' : 'FAIL'}  ${c.group}: ${c.name}${v}`);
  }
  console.log(`\n${checks.length - failed.length}/${checks.length} checks passed`);
  if (jsonOut) fs.writeFileSync(jsonOut, JSON.stringify({ html: path.basename(html), checks }, null, 1));
  process.exit(failed.length ? 1 : 0);
})().catch(e => { console.error(e); process.exit(2); });
