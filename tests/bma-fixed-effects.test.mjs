import { test, before, after } from 'node:test';
import assert from 'node:assert/strict';
import { createRequire } from 'node:module';
import { readFileSync, mkdirSync, mkdtempSync, writeFileSync } from 'node:fs';
import { fileURLToPath, pathToFileURL } from 'node:url';
import { spawnSync } from 'node:child_process';
import path from 'node:path';

const require = createRequire(import.meta.url);
const { chromium } = require('playwright');
const root = fileURLToPath(new URL('../', import.meta.url));
const reference = JSON.parse(readFileSync(path.join(root, 'tests/r-parity/reference.json'), 'utf8'));
let browser, page, expected;

before(async () => {
  mkdirSync(path.join(root, '.codex-scratch'), { recursive: true });
  const scratch = mkdtempSync(path.join(root, '.codex-scratch/bma-reference-'));
  // Independent fits from the committed rows, not the app's own likelihood or BIC.
  const script = path.join(scratch, 'reference.R');
  writeFileSync(script, `
suppressPackageStartupMessages({library(mada); library(jsonlite)})
datasets <- fromJSON(commandArgs(TRUE)[1], simplifyVector=FALSE)$datasets
out <- lapply(datasets, function(ds) {
  d <- do.call(rbind, lapply(ds$rows, as.data.frame))
  fe <- reitsma(d, method='fixed', correction=0.5, correction.control='single')
  re <- reitsma(d, method='ml', correction=0.5, correction.control='single')
  z <- apply(d == 0, 1, any); d[z,] <- d[z,] + 0.5
  y <- cbind(log(d$TP/d$FN), log(d$FP/d$TN))
  v <- cbind(1/d$TP+1/d$FN, 1/d$FP+1/d$TN)
  # Use the same Gaussian likelihood convention as the app (omit -k*log(2*pi)).
  # Evaluate it independently from R coefficients/covariances. mada's generic
  # BIC counts five parameters even for method='fixed'; this constraint has two.
  loglik <- function(fit, psi) sum(vapply(seq_len(nrow(d)), function(i) {
    V <- diag(v[i,]) + psi
    e <- y[i,] - as.numeric(coef(fit))
    -0.5 * (log(det(V)) + drop(t(e) %*% solve(V, e)))
  }, numeric(1)))
  lf <- loglik(fe, matrix(0,2,2)); lr <- loglik(re, re$Psi)
  bf <- -2*lf + 2*log(nrow(d)); br <- -2*lr + 5*log(nrow(d))
  lw <- -0.5 * (c(br,bf)-min(br,bf))
  list(name=ds$name, sens=plogis(coef(fe)[1]), spec=1-plogis(coef(fe)[2]),
       logLik=lf, bic=bf, logWeight=lw[2]-log(sum(exp(lw))))
})
cat(toJSON(out, auto_unbox=TRUE, digits=NA))
`, 'utf8');
  const r = spawnSync(process.env.RSCRIPT || 'Rscript',
    [script, path.join(root, 'tests/r-parity/reference.json')],
    { cwd: scratch, encoding: 'utf8', timeout: 120000 });
  assert.ifError(r.error);
  assert.equal(r.status, 0, r.stdout + r.stderr);
  expected = JSON.parse(r.stdout);
  process.chdir(scratch);
  browser = await chromium.launch();
  page = await browser.newPage();
  await page.route(/^https?:\/\//, route => route.abort());
  await page.goto(pathToFileURL(path.join(root, 'dta-pro.html')).href);
});
after(async () => { await browser?.close(); });

for (const ds of reference.datasets) {
  test(`BMA fixed-effects candidate matches independent R fit: ${ds.name}`, async () => {
    const result = await page.evaluate(rows => bayesianModelAveraging(transformStudyData(
      rows.map((r, i) => ({ name: `S${i + 1}`, tp: r.TP, fp: r.FP, fn: r.FN, tn: r.TN }))
    )), ds.rows);
    const e = expected.find(e => e.name === ds.name);
    assert.deepEqual(result.models.map(m => m.name), ['Bivariate RE', 'Fixed Effects']);
    const fixed = result.models[1];
    assert.equal(fixed.nParams, 2);
    for (const key of ['sens', 'spec', 'logLik', 'bic']) {
      assert.ok(Math.abs(fixed[key] - e[key]) < 1e-6,
        `${key}: app ${fixed[key]}, R ${e[key]}`);
    }
    // Compare log weights so an erroneous zero cannot pass an absolute tolerance
    // when the reference probability is tiny. AuditC underflows even in R.
    if (Math.exp(e.logWeight) === 0) {
      assert.equal(fixed.posteriorProb, 0);
      const lw = result.models.map(m => -0.5 * (m.bic - Math.min(...result.models.map(m => m.bic))));
      const logWeight = lw[1] - Math.log(lw.reduce((sum, w) => sum + Math.exp(w), 0));
      assert.ok(Math.abs(logWeight - e.logWeight) < 1e-6);
    } else {
      assert.ok(Math.abs(Math.log(fixed.posteriorProb) - e.logWeight) < 1e-6,
        `log weight: app ${Math.log(fixed.posteriorProb)}, R ${e.logWeight}`);
    }
    assert.ok(Math.abs(result.models.reduce((sum, m) => sum + m.posteriorProb, 0) - 1) < 1e-12);
  });
}
