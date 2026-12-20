# Figure 2 and Supplementary Tables 1-7: weight change, incident dementia and AD, and cognitive decline.
# Input : results/cohort/*.rds; data/cognition_long.csv (repeated cognitive scores of HRS, ELSA, SHARE and CHARLS);
#         data/cohorts/SCHS.csv
# Output: results/figure2/results.rds
source("analysis/utils.R")
load_outcome <- function(outcome) sapply(OUTCOME_COHORTS[[outcome]], function(k)
  read_result("cohort", sprintf("%s_%s.rds", k, outcome)), simplify = FALSE)

associations <- list(); five_category <- list(); heterogeneity <- list(); curves <- list(); spline_tests <- list()
risks <- list()
for (outcome in names(OUTCOME_COHORTS)) {
  per_cohort <- load_outcome(outcome)
  pooled <- pool_cohorts(per_cohort)

  # ---------------- Part 1: one-stage, cohort-specific and meta-analytic hazard ratios (Fig. 2a) ----------------
  for (exposure in c("wc3", "slopes", "wc5")) {
    cohort_rows <- rbind_list(lapply(names(per_cohort), function(k)
      cbind(cohort = k, fit_firth(per_cohort[[k]], COVARIATES[[k]], exposure))))
    rows <- rbind_list(list(
      cbind(analysis = "One-stage", fit_pooled(pooled, EXPOSURES[[exposure]]$rhs, EXPOSURES[[exposure]]$terms)),
      cbind(analysis = "Random-effects meta-analysis", meta_pool(cohort_rows)),
      cbind(analysis = "Cohort-specific (Firth)", cohort_rows)))
    rows <- exp_ci(cbind(outcome = outcome, exposure = exposure, rows))
    if (exposure == "wc5") five_category[[outcome]] <- rows else associations[[length(associations) + 1]] <- rows
  }

  # ---------------- Part 2: heterogeneity, exposure x cohort interaction in the one-stage model ----------------
  pooled_x <- lapply(pooled, function(d) {
    d[, `:=`(loss_c = as.numeric(wc3 == "Loss"), gain_c = as.numeric(wc3 == "Gain"))]
    for (v in c("loss_c", "gain_c", "loss5", "gain5")) for (k in names(per_cohort)[-1])
      d[, (paste0(v, "_x_", k)) := get(v) * (cohort == k)]
    d
  })
  for (rhs in list(wc3 = c("loss_c", "gain_c"), slopes = c("loss5", "gain5")))
    heterogeneity[[length(heterogeneity) + 1]] <- data.table(outcome = outcome, exposure_terms = paste(rhs, collapse = "+"),
      p_exposure_by_cohort = d1_test(pooled_x, rhs, c(rhs, as.vector(outer(rhs, names(per_cohort)[-1], paste, sep = "_x_")))))

  # ---------------- Part 3: dose-response, restricted cubic spline (Fig. 2b,c) ----------------
  # Weight change on the gain scale (negative = loss); knots at the 5th, 35th, 65th and 95th percentiles; reference 0%.
  x_all <- -pooled[[1]]$loss_pct
  knots <- quantile(x_all, SPLINE_KNOTS)
  basis <- function(x) `colnames<-`(Hmisc::rcspline.eval(x, knots = knots, inclx = TRUE), paste0("rcs", seq_along(knots[-1])))
  spline_terms <- colnames(basis(x_all))
  f <- model_formula("Surv(time, event)", c(spline_terms, pooled_covariates(pooled[[1]]), "strata(cohort)"))
  fits <- lapply(pooled, function(d) coxph(f, data = cbind(d, basis(-d$loss_pct))))
  spline <- rubin_matrix(lapply(fits, function(m) coef(m)[spline_terms]), lapply(fits, function(m) vcov(m)[spline_terms, spline_terms]))
  grid <- seq(quantile(x_all, 0.01), quantile(x_all, 0.99), length.out = 200)
  contrast <- sweep(basis(grid), 2, basis(0), "-")
  lp <- drop(contrast %*% spline$coef); se <- sqrt(rowSums((contrast %*% spline$vcov) * contrast))
  curves[[outcome]] <- data.table(outcome = outcome, weight_change = grid, HR = exp(lp), HR_lower = exp(lp - 1.96 * se),
                                  HR_upper = exp(lp + 1.96 * se))
  wald <- function(idx) { b <- spline$coef[idx]; pchisq(drop(t(b) %*% solve(spline$vcov[idx, idx]) %*% b), length(idx), lower.tail = FALSE) }
  spline_tests[[outcome]] <- data.table(outcome = outcome, p_overall = wald(spline_terms), p_nonlinear = wald(spline_terms[-1]))

  # ---------------- Part 4: standardized cumulative incidence at 5 and 10 years (Fig. 2d) ----------------
  # Predicted from the one-stage model as if all participants had lost >=5% of their weight or had remained weight
  # stable, with each cohort's baseline hazard, and averaged over the observed covariates. Each horizon includes
  # cohorts followed for at least that long. CIs: bootstrap within cohorts (imputation 1) combined with the
  # between-imputation variance.
  standardized_risk <- function(d, h) {
    covs <- pooled_covariates(d)
    fit <- coxph(model_formula("Surv(time, event)", c("wc3", covs, "strata(cohort)")), data = d)
    bh <- as.data.table(basehaz(fit, centered = FALSE))[, cohort := sub("^cohort=", "", strata)]
    H0 <- bh[time <= h, .(H = max(hazard)), by = cohort]
    target <- d[cohort %in% names(which(tapply(d$time, d$cohort, max) >= h))]
    b <- coef(fit); names(b) <- gsub("`", "", names(b)); b[is.na(b)] <- 0
    lp <- drop(as.matrix(target[, gsub("`", "", covs), with = FALSE]) %*% b[gsub("`", "", covs)])
    r <- sapply(c(Stable = 0, Loss = b[["wc3Loss"]]), function(beta)
      100 * mean(1 - exp(-H0$H[match(target$cohort, H0$cohort)] * exp(lp + beta))))
    c(r, difference = r[["Loss"]] - r[["Stable"]])
  }
  for (h in RISK_HORIZONS) {
    est <- sapply(pooled, standardized_risk, h = h)
    idx <- split(seq_len(nrow(pooled[[1]])), pooled[[1]]$cohort)
    set.seed(SEED)
    boot <- simplify2array(par_map(seq_len(BOOT_RISK), function(b, d, idx, h) {
      set.seed(SEED + b); standardized_risk(d[unlist(lapply(idx, function(i) sample(i, length(i), replace = TRUE)))], h)
    }, d = pooled[[1]], idx = idx, h = h))
    se <- sqrt(apply(boot, 1, var) + (1 + 1 / ncol(est)) * apply(est, 1, var))
    risks[[length(risks) + 1]] <- data.table(outcome = outcome, horizon = h, quantity = rownames(est),
                                             estimate = rowMeans(est), lower = rowMeans(est) - 1.96 * se,
                                             upper = rowMeans(est) + 1.96 * se)
  }
}

# ---------------- Part 5: cognitive trajectories (Fig. 2e) ----------------
# HRS, ELSA, SHARE and CHARLS: dementia analytic samples linked to all cognitive assessments from the start of
# follow-up; participants with a score at the start and >=1 later score. Global cognition: 27-point scale in HRS;
# mean of standardized memory, orientation and executive scores in the other cohorts; standardized to the mean
# and SD at the start of follow-up. Linear mixed model with a random intercept and slope; the exposure x years
# interaction is the difference in annual change.
z_start <- function(x, years) (x - mean(x[years == 0], na.rm = TRUE)) / sd(x[years == 0], na.rm = TRUE)
cognition <- fread(data_path("cognition_long.csv"))[years >= 0]
cognition[, global_z := if (cohort[1] == "HRS") z_start(global, years) else
  (z_start(memory, years) + z_start(orientation, years) + z_start(executive, years)) / 3, by = cohort]
RESTRICTIONS <- c("main", "exclude_dementia", "exclude_low_cognition")
restrict <- function(d, r, cut) switch(r, main = d, exclude_dementia = d[event == 0],
                                       exclude_low_cognition = d[is.na(cognition_start) | cognition_start >= cut])
trajectory <- function(k, exposure, r) {
  imps <- read_result("cohort", sprintf("%s_dementia.rds", k))
  cut <- quantile(imps[[1]]$cognition_start, LOW_COG_QUANTILE, na.rm = TRUE)
  long <- lapply(imps, function(d) {
    x <- merge(restrict(d, r, cut), cognition[cohort == k, .(id, years, global_z)], by = "id")[!is.na(global_z)]
    x[id %in% x[, .(start = any(years == 0), n = .N), by = id][start & n >= 2, id]]
  })
  f <- model_formula("global_z", c(sprintf("(%s) * years", paste(EXPOSURES[[exposure]]$rhs, collapse = " + ")),
                                   COVARIATES[[k]], "(1 + years | id)"))
  fits <- par_map(long, function(d, f) {
    m <- lme4::lmer(f, data = d, REML = FALSE); list(coef = lme4::fixef(m), vcov = as.matrix(vcov(m)))
  }, f = f)
  terms <- paste0(EXPOSURES[[exposure]]$terms, ":years")
  cbind(cohort = k, rubin(lapply(fits, `[[`, "coef"), lapply(fits, `[[`, "vcov"), terms), n = uniqueN(long[[1]]$id))
}
# SCHS (two assessments): annualized change in the standardized SM-MMSE score, adjusted for the first score
schs <- add_exposures(fread(data_path("cohorts", "SCHS.csv"))[!is.na(weight_1) & !is.na(weight_2)][
  , loss_pct := (weight_1 - weight_2) / weight_1 * 100][abs(loss_pct) <= MAX_CHANGE])
schs[, `:=`(z1 = (cognition_start - mean(cognition_start)) / sd(cognition_start),
            z2 = (cognition_end - mean(cognition_start)) / sd(cognition_start))]
schs[, `:=`(annual_change = (z2 - z1) / interval_years, cognition_start = z1)]
schs_trajectory <- function(exposure, r) {
  d <- switch(r, main = schs, exclude_dementia = schs[cognitive_impairment_end == 0],
              exclude_low_cognition = schs[cognition_start >= quantile(cognition_start, LOW_COG_QUANTILE)])
  m <- lm(model_formula("annual_change", c(EXPOSURES[[exposure]]$rhs, SCHS_COVARIATES)), data = d)
  out <- rubin(list(coef(m)), list(vcov(m)), EXPOSURES[[exposure]]$terms)[, term := paste0(term, ":years")]
  cbind(cohort = "SCHS", out, n = nobs(m))
}
cognitive <- rbind_list(lapply(RESTRICTIONS, function(r) rbind_list(lapply(c("wc3", "slopes"), function(exposure) {
  rows <- rbind_list(c(lapply(c("HRS", "ELSA", "SHARE", "CHARLS"), trajectory, exposure = exposure, r = r),
                       list(schs_trajectory(exposure, r))))
  rows <- rbind_list(list(cbind(analysis = "Random-effects meta-analysis", meta_pool(rows)),
                          cbind(analysis = "Cohort-specific", rows)))
  # Difference in change over 10 years (SD)
  rows[, c("estimate", "lower", "upper") := lapply(.SD, `*`, 10), .SDcols = c("estimate", "lower", "upper")]
  cbind(restriction = r, exposure = exposure, rows)
}))))

saveRDS(list(associations = rbind_list(associations), five_category = rbind_list(five_category),
             heterogeneity = rbind_list(heterogeneity), curves = rbind_list(curves), spline_tests = rbind_list(spline_tests),
             cumulative_incidence = rbind_list(risks), cognitive = cognitive),
        result_path("figure2", "results.rds"))
