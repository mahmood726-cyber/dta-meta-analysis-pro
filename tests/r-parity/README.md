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
