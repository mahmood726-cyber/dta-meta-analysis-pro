# R-parity check

`run_r_parity.cjs` opens `dta-pro.html` in headless Chromium (Playwright), blocks the CDN
libraries so the page runs as it would offline, and calls the page's own functions:

- `bivariateGLMM`: pooled sensitivity and specificity, both between-study variances, the
  between-study covariance, and the area under the summary ROC curve;
- `hsrocModel`: Λ, Θ, β, σ²θ, σ²α and the pooled estimates on the HSROC tab;
- `deeksTest`: slope, intercept, *t* and *p*.

It compares them with R (`reference.json`): mada 0.5.12 on the six datasets mada ships
(AuditC, Dementia, IAQ, SAQ, skin_tests, smoking) with `reitsma(method = "ml")` and 0.5 added
only to studies with a zero cell (the app's defaults), and R's weighted `lm()` for Deeks' test.

```
node tests/r-parity/run_r_parity.cjs            # exit code 0 = all checks pass
node tests/r-parity/run_r_parity.cjs --json out.json
Rscript tests/r-parity/make_reference.R         # regenerate reference.json from R
```

Tolerances: 1e-4 for pooled estimates and Deeks' statistics, 1e-3 for variance
components, HSROC parameters and AUC.

The reference values were first taken from the archived mada run of the allmeta DTA SROC
validation (Zenodo 10.5281/zenodo.23516341) and the allmeta Deeks fixture (R 4.6.0).

## Review regression checks

`node --test tests/review-blockers.test.mjs` exercises the offline page in Chromium
and regenerates the R references in `.codex-scratch/`. It requires the same
Playwright dependency as the parity runner, plus locally installed mada and
jsonlite. Set `RSCRIPT` to the Rscript executable if it is not on PATH.

These checks cover undefined Deeks p values, unavailable AUC in Summary/SROC
reports, partial AUC using the plotted Rutter-Gatsonis curve, HSROC methods text,
extreme Student t quantiles, and overflow-free R reference regeneration.
When the SROC shape is undefined, AUC is reported as "not estimable"; it is not
replaced with a DOR approximation. HSROC parameters come from the bivariate ML
fit (Harbord et al., 2007).

Historical regression evidence: the original ten-test `tests/review-blockers.test.mjs`
suite produces **9 failures and 1 pass** against copied `a78ada3` application and
R-reference files, and **10 passes and 0 failures** on `bc790f5`. The earlier
PR-description claim of eight failures should read nine failures.

`node --test tests/adversarial-blockers.test.mjs` additionally checks network AUC
ranking with an unavailable estimate, BMA weights over distinct model families,
and Auto selection without double-counting the equivalent bivariate/HSROC fit.
It uses the committed mada fixtures and the built-in demo with network requests
blocked. Unavailable AUCs remain in the individual-results table but receive no
numbered rank; bivariate and HSROC receive only one model weight.

The earlier BMA regression reused the random-effects fit to calculate its expected
fixed-effects weight; that was not independent validation. BMA now compares the
bivariate random-effects fit with a Gaussian fixed-effects fit whose two
between-study variances and covariance are exactly zero. Its means use
inverse-variance pooling, and its own likelihood receives a two-parameter BIC
penalty. HSROC remains excluded as a duplicate of the random-effects model.

`node --test tests/bma-fixed-effects.test.mjs` independently fits all six committed
datasets with R `mada::reitsma(method = "fixed")` and `method = "ml"`. It checks
fixed-effects sensitivity, specificity, log likelihood, BIC, and BIC weights at
1e-6 tolerance (weights on the log scale, including an underflow case). The test
evaluates Gaussian likelihoods from the R fits with the app's omitted common
constant and explicitly counts two fixed-effects parameters; mada's generic BIC
counts five even for `method = "fixed"`. For `skin_tests`, fixed-effects
specificity is 0.8973975 and its BIC weight is approximately 1.268668e-45.

The GitHub workflow runs the parity runner and all three regression suites,
installing R, mada, and jsonlite for the independent reference checks.
