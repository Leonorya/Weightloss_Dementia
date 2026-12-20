# Shared settings and helper functions sourced by every analysis script.
# Run all scripts from the repository root, e.g. `Rscript analysis/00_cohort_data.R`.
suppressPackageStartupMessages({library(data.table); library(survival)})

# ---------------- Part 1: settings ----------------
DATA_DIR        <- "data"
RESULTS_DIR     <- "results"
N_CORES         <- 10                 # maximum number of parallel workers
SEED            <- 20261010
N_IMPUTATIONS   <- 10
MAX_CHANGE      <- 25                 # |weight change| above 25% excluded
LOSS_CUT        <- 5                  # weight loss >=5%, stable within +-5%, gain >=5%
LARGE_CUT       <- 10                 # further split of loss and gain at 10%
PER_PCT         <- 5                  # continuous slopes per 5% of body weight
BOOT_RISK       <- 200                # bootstrap samples, standardized cumulative incidence
RISK_HORIZONS   <- c(5, 10)           # years
FIRST_WAVE_UKB  <- 3                  # years; UKB has no survey waves
PERIOD_CUT      <- 4                  # years; follow-up split for early and later events
LOW_COG_QUANTILE <- 0.10              # lowest 10% of cognition at the start of follow-up
SPLINE_KNOTS    <- c(0.05, 0.35, 0.65, 0.95)

COHORTS  <- c("UKB", "HRS", "ELSA", "SHARE", "CHARLS")
OUTCOME_COHORTS <- list(dementia = COHORTS, AD = c("UKB", "HRS", "ELSA"))
SELF_REPORTED_WEIGHT <- c("SHARE", "SCHS")
REGION <- c(UKB = "Western", HRS = "Western", ELSA = "Western", SHARE = "Western", CHARLS = "Asian")
BMI_CUTS <- list(default = c(25, 30), CHARLS = c(24, 28))   # kg/m2, baseline BMI categories

# Covariates of each cohort's model (Methods, Covariates; Supplementary Table 19)
SURVEY_COVARIATES <- c("age", "sex", "ethnicity", "marital", "education", "residence", "wealth", "employment",
                       "bmi", "smoking", "drinking", "physical_activity", "interval_years")
COVARIATES <- list(
  UKB    = c("age", "sex", "ethnicity", "townsend", "education", "employment", "bmi", "smoking", "drinking",
             "physical_activity", "sleep_duration", "diet_score", "apoe4", "interval_years"),
  HRS    = SURVEY_COVARIATES,      # ethnicity: race
  ELSA   = SURVEY_COVARIATES,      # ethnicity: race
  SHARE  = SURVEY_COVARIATES,      # ethnicity: country
  CHARLS = SURVEY_COVARIATES)      # ethnicity: ethnic group
SCHS_COVARIATES <- c("cognition_start", "age", "sex", "dialect", "education", "marital", "physical_activity", "smoking",
                     "drinking", "sleep_duration", "hypertension", "diabetes", "coronary_heart_disease", "stroke",
                     "interval_years")

# ---------------- Part 2: input/output ----------------
data_path <- function(...) file.path(DATA_DIR, ...)
result_path <- function(...) {
  path <- file.path(RESULTS_DIR, ...)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  path
}
read_result <- function(...) readRDS(file.path(RESULTS_DIR, ...))
rbind_list <- function(x) rbindlist(x, fill = TRUE)

# ---------------- Part 3: weight change ----------------
# loss_pct: weight loss as a percentage of the first weight (positive = loss, negative = gain)
add_exposures <- function(d) {
  d[, wc3 := factor(fifelse(loss_pct >= LOSS_CUT, "Loss", fifelse(loss_pct <= -LOSS_CUT, "Gain", "Stable")),
                    c("Stable", "Loss", "Gain"))]
  d[, wc5 := factor(fifelse(loss_pct >= LARGE_CUT, "Loss10", fifelse(loss_pct >= LOSS_CUT, "Loss5",
                    fifelse(loss_pct <= -LARGE_CUT, "Gain10", fifelse(loss_pct <= -LOSS_CUT, "Gain5", "Stable")))),
                    c("Stable", "Loss5", "Loss10", "Gain5", "Gain10"))]
  d[, `:=`(loss5 = pmax(loss_pct, 0) / PER_PCT, gain5 = pmax(-loss_pct, 0) / PER_PCT, change5 = loss_pct / PER_PCT)]
  d[]
}
# Exposure codings: three categories, five categories, separate linear slopes for loss and gain (cohort outcomes),
# and one linear term per 5% weight change, positive = loss (UK Biobank biomarkers and brain structure)
EXPOSURES <- list(wc3 = list(rhs = "wc3", terms = c("wc3Loss", "wc3Gain")),
                  wc5 = list(rhs = "wc5", terms = c("wc5Loss5", "wc5Loss10", "wc5Gain5", "wc5Gain10")),
                  slopes = list(rhs = c("loss5", "gain5"), terms = c("loss5", "gain5")),
                  linear = list(rhs = "change5", terms = "change5"))

# ---------------- Part 4: multiple imputation and Rubin's rules ----------------
# Chained equations within each cohort and outcome sample; the event indicator, its Nelson-Aalen cumulative
# hazard and weight change are auxiliary variables and are not imputed.
impute_covariates <- function(d, covariates, m = N_IMPUTATIONS, seed = SEED) {
  aux <- data.frame(d[, ..covariates], loss_pct = d$loss_pct, event = d$event,
                    cumhaz = mice::nelsonaalen(as.data.frame(d), time, event))
  imp <- mice::mice(aux, m = m, seed = seed, printFlag = FALSE)
  lapply(seq_len(m), function(i) { x <- copy(d); x[, (covariates) := mice::complete(imp, i)[covariates]]; x })
}
rubin <- function(coefs, vcovs, terms) {
  m <- length(coefs)
  Q <- matrix(sapply(coefs, function(b) b[terms]), nrow = length(terms))
  U <- matrix(sapply(vcovs, function(v) diag(v)[terms]), nrow = length(terms))
  qbar <- rowMeans(Q); ubar <- rowMeans(U); b <- if (m > 1) apply(Q, 1, var) else 0
  total <- ubar + (1 + 1 / m) * b
  df <- ifelse(b > 0, (m - 1) * (1 + ubar / ((1 + 1 / m) * b))^2, Inf)
  se <- sqrt(total); crit <- qt(0.975, df)
  data.table(term = terms, estimate = qbar, se = se, lower = qbar - crit * se, upper = qbar + crit * se,
             p = 2 * pt(-abs(qbar / se), df))
}
# Rubin's rules for a coefficient vector with its full covariance (spline curves)
rubin_matrix <- function(coefs, vcovs) {
  m <- length(coefs); Q <- do.call(cbind, coefs)
  list(coef = rowMeans(Q), vcov = Reduce(`+`, vcovs) / m + (1 + 1 / m) * (if (m > 1) cov(t(Q)) else 0))
}
exp_ci <- function(x) x[, `:=`(HR = exp(estimate), HR_lower = exp(lower), HR_upper = exp(upper))][]

# ---------------- Part 5: Cox models ----------------
model_formula <- function(lhs, rhs) as.formula(paste(lhs, "~", paste(rhs, collapse = " + ")))

# Cohort-specific Firth-penalized Cox model, pooled over imputations
fit_firth <- function(imps, covariates, exposure, extra = NULL) {
  f <- model_formula("Surv(time, event)", c(EXPOSURES[[exposure]]$rhs, covariates, extra))
  fits <- lapply(imps, function(d) {
    m <- coxphf::coxphf(f, data = as.data.frame(d), pl = FALSE)
    list(coef = m$coefficients, vcov = `dimnames<-`(m$var, list(names(m$coefficients), names(m$coefficients))))
  })
  cbind(rubin(lapply(fits, `[[`, "coef"), lapply(fits, `[[`, "vcov"), EXPOSURES[[exposure]]$terms),
        events = sum(imps[[1]]$event), n = nrow(imps[[1]]))
}

# One-stage data: imputation i of every cohort is combined into pooled dataset i. Covariates enter as
# cohort-specific columns (zero in the other cohorts), so that each cohort keeps its own covariate coefficients.
pool_cohorts <- function(per_cohort, extra = NULL) {
  m <- min(lengths(per_cohort))
  lapply(seq_len(m), function(i) {
    pooled <- rbind_list(lapply(names(per_cohort), function(k) {
      d <- per_cohort[[k]][[i]]
      x <- model.matrix(reformulate(c(COVARIATES[[k]], extra)), data = d)[, -1, drop = FALSE]
      colnames(x) <- paste0(k, "__", make.names(colnames(x)))
      cbind(d[, setdiff(names(d), c(COVARIATES[[k]], extra)), with = FALSE], as.data.table(x))
    }))
    cols <- grep("__", names(pooled), value = TRUE)
    for (v in cols) set(pooled, which(is.na(pooled[[v]])), v, 0)
    pooled
  })
}
pooled_covariates <- function(d) {
  cols <- grep("__", names(d), value = TRUE)
  paste0("`", cols[vapply(cols, function(v) uniqueN(d[[v]]) > 1, logical(1))], "`")
}
# One-stage Cox model stratified by cohort, pooled over imputations
fit_pooled <- function(pooled, rhs, terms, start = NULL) {
  lhs <- if (is.null(start)) "Surv(time, event)" else sprintf("Surv(%s, time, event)", start)
  f <- model_formula(lhs, c(rhs, pooled_covariates(pooled[[1]]), "strata(cohort)"))
  fits <- lapply(pooled, function(d) coxph(f, data = d))
  cbind(rubin(lapply(fits, coef), lapply(fits, vcov), terms), events = sum(pooled[[1]]$event), n = nrow(pooled[[1]]))
}
# Pooled Wald (D1) test comparing nested one-stage models
d1_test <- function(pooled, rhs_base, rhs_full) {
  fits <- lapply(list(rhs_full, rhs_base), function(rhs) {
    f <- model_formula("Surv(time, event)", c(rhs, pooled_covariates(pooled[[1]]), "strata(cohort)"))
    mice::as.mira(lapply(pooled, function(d) coxph(f, data = d)))
  })
  mice::D1(fits[[1]], fits[[2]])$result[1, "P(>F)"]
}

# ---------------- Part 6: meta-analysis ----------------
# Random-effects meta-analysis (REML, Hartung-Knapp) of cohort-specific log hazard ratios or differences
meta_pool <- function(rows) rbind_list(lapply(split(rows, rows$term), function(x) {
  if (nrow(x) < 2) return(NULL)
  fit <- metafor::rma(yi = x$estimate, sei = x$se, method = "REML", test = "knha")
  data.table(term = x$term[1], k = nrow(x), estimate = as.numeric(fit$b), se = fit$se, lower = fit$ci.lb,
             upper = fit$ci.ub, p = fit$pval, I2 = fit$I2, tau2 = fit$tau2)
}))

# ---------------- Part 7: parallel map ----------------
par_map <- function(x, fun, ...) {
  cl <- parallel::makeCluster(min(N_CORES, parallel::detectCores()))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl, function() suppressPackageStartupMessages({library(data.table); library(survival)}))
  shared <- Filter(function(n) is.function(get(n, globalenv())) || grepl("^[A-Z_0-9]+$", n), ls(globalenv()))
  parallel::clusterExport(cl, shared, envir = globalenv())
  parallel::parLapply(cl, x, fun, ...)
}
