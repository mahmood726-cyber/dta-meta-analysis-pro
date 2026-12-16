# Regenerates reference.json for run_r_parity.cjs from the R package mada.
# Usage: Rscript tests/r-parity/make_reference.R   (needs mada >= 0.5.12, jsonlite)
# Bivariate fits use the app's estimator and zero-cell rule:
#   reitsma(method = "ml", correction = 0.5, correction.control = "single").
# HSROC parameters: mada's calc_hsroc_coef (Harbord et al. 2007).
# AUC: AUC.reitsma(sroc.type = "ruttergatsonis").
# Deeks: lm(log DOR ~ 1/sqrt(ESS), weights = ESS), 0.5 added only to rows with a zero cell.
suppressPackageStartupMessages({ library(mada); library(jsonlite) })
here <- dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
old <- fromJSON(file.path(here, "reference.json"), simplifyVector = FALSE)
sets <- c("AuditC", "Dementia", "IAQ", "SAQ", "skin_tests", "smoking")
datasets <- lapply(sets, function(nm) {
  e <- new.env(); data(list = nm, package = "mada", envir = e); d <- get(nm, envir = e)
  f <- reitsma(d, method = "ml", correction = 0.5, correction.control = "single")
  cf <- coef(f); P <- f$Psi; h <- mada:::calc_hsroc_coef(f)
  list(name = nm, k = nrow(d),
       rows = lapply(seq_len(nrow(d)), function(i) as.list(d[i, c("TP", "FP", "FN", "TN")])),
       expected = list(sens = plogis(cf[[1]]), spec = 1 - plogis(cf[[2]]),
                       tau2_sens = P[1, 1], tau2_fpr = P[2, 2], cov_sens_fpr = P[1, 2],
                       Lambda = h$Lambda, Theta = h$Theta, beta = h$beta,
                       sigma2theta = h$sigma2theta, sigma2alpha = h$sigma2alpha,
                       auc = AUC(f, sroc.type = "ruttergatsonis")$AUC))
})
deeks <- lapply(old$deeks, function(c) {
  r <- do.call(rbind, lapply(c$rows, as.data.frame))
  r[] <- lapply(r, as.double)
  z <- apply(r == 0, 1, any); r[z, ] <- r[z, ] + 0.5
  n1 <- r$tp + r$fn; n0 <- r$fp + r$tn; ess <- 4 * n1 * n0 / (n1 + n0)
  y <- log(r$tp * r$tn / (r$fp * r$fn)); x <- 1 / sqrt(ess)
  m <- lm(y ~ x, weights = ess, tol = 1e-7)
  if (m$rank < 2) return(list(id = c$id, rows = c$rows, estimable = FALSE, expected = NULL))
  s <- summary(m)$coefficients
  list(id = c$id, rows = c$rows, estimable = TRUE,
       expected = list(slope = s[2, 1], intercept = s[1, 1], t = s[2, 3], df = m$df.residual, p = s[2, 4]))
})
out <- list(provenance = list(
  bivariate = sprintf("mada %s, %s", packageVersion("mada"), R.version.string),
  deeks = sprintf("stats::lm, %s", R.version.string)), datasets = datasets, deeks = deeks)
write_json(out, file.path(here, "reference.json"), auto_unbox = TRUE, digits = NA, pretty = TRUE, null = "null")
cat("wrote reference.json\n")
