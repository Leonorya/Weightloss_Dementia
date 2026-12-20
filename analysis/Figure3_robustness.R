# Figure 3 and Supplementary Tables 8-9: reverse causation, health status, confounding and subgroups.
# Input : results/cohort/*.rds; data/ukb_visits01.csv (weight change between the first two UKB visits);
#         data/ukb_negative_controls.csv (benign skin neoplasms and glaucoma)
# Output: results/figure3/results.rds
source("analysis/utils.R")
load_outcome <- function(outcome) sapply(OUTCOME_COHORTS[[outcome]], function(k)
  read_result("cohort", sprintf("%s_%s.rds", k, outcome)), simplify = FALSE)

# Cohort-specific (Firth), random-effects meta-analysis and one-stage estimates of one analysis
estimate_all <- function(per_cohort, extra = NULL, exposures = c("wc3", "slopes")) rbind_list(lapply(exposures, function(e) {
  rows <- rbind_list(lapply(names(per_cohort), function(k) cbind(cohort = k, fit_firth(per_cohort[[k]], COVARIATES[[k]], e, extra))))
  pooled <- pool_cohorts(per_cohort, extra)
  exp_ci(cbind(exposure = e, rbind_list(list(
    cbind(analysis = "One-stage", fit_pooled(pooled, EXPOSURES[[e]]$rhs, EXPOSURES[[e]]$terms)),
    cbind(analysis = "Random-effects meta-analysis", meta_pool(rows)),
    cbind(analysis = "Cohort-specific (Firth)", rows)))))
}))

# ---------------- Part 1: sensitivity analyses, each applied on its own to the main sample (Fig. 3a) ----------------
# first_wave        events identified at the first follow-up wave excluded (UKB: follow-up from year 3)
# low_cognition     lowest 10% of cognition at the start of follow-up excluded (within cohort)
# adjust_cognition  adjusted for cognition at the start of follow-up
# adl               difficulty in >=1 basic activity of daily living excluded (not assessed in UKB)
# new_disease       major disease newly diagnosed early in follow-up excluded (survey cohorts: cancer, heart
#                   disease, stroke or chronic lung disease at the first follow-up wave; UKB: cancer, cardiovascular
#                   disease, digestive disease or depression within 2 years)
# frailty           adjusted for the frailty index at the first weight measurement
# per_year          weight change per year (per 1% of body weight per year)
# measured_weight   cohorts with measured weight only
SENSITIVITY <- list(
  first_wave = function(d, k) if (k == "UKB") d[time > FIRST_WAVE_UKB][, time := time - FIRST_WAVE_UKB][] else d[!(first_wave %in% 1)],
  low_cognition = function(d, k) d[is.na(cognition_start) | cognition_start >= quantile(cognition_start, LOW_COG_QUANTILE, na.rm = TRUE)],
  adjust_cognition = function(d, k) d[!is.na(cognition_start)],
  adl = function(d, k) if (k == "UKB") NULL else d[!(adl_difficulty %in% 1)],
  new_disease = function(d, k) d[!(new_disease_early %in% 1)],
  frailty = function(d, k) d[!is.na(frailty_index)])
EXTRA <- list(adjust_cognition = "cognition_start", frailty = "frailty_index")

sensitivity <- list(); competing <- list(); period <- list(); bmi <- list(); subgroups <- list(); evalues <- list()
for (outcome in names(OUTCOME_COHORTS)) {
  per_cohort <- load_outcome(outcome)
  for (s in names(SENSITIVITY)) {
    # Cohorts without the measure (activities of daily living in UKB) are left out of that analysis
    subset <- Filter(Negate(is.null), sapply(names(per_cohort), function(k) {
      x <- lapply(per_cohort[[k]], SENSITIVITY[[s]], k = k); if (is.null(x[[1]])) NULL else x }, simplify = FALSE))
    sensitivity[[length(sensitivity) + 1]] <- cbind(outcome = outcome, sensitivity = s, estimate_all(subset, EXTRA[[s]]))
  }
  # Annual weight change: separate slopes per 1%/year of loss and of gain
  per_year <- lapply(per_cohort, function(imps) lapply(imps, function(d)
    copy(d)[, `:=`(loss5 = pmax(loss_pct / interval_years, 0), gain5 = pmax(-loss_pct / interval_years, 0))]))
  sensitivity[[length(sensitivity) + 1]] <- cbind(outcome = outcome, sensitivity = "per_year", estimate_all(per_year, exposures = "slopes"))
  measured <- per_cohort[setdiff(names(per_cohort), SELF_REPORTED_WEIGHT)]
  sensitivity[[length(sensitivity) + 1]] <- cbind(outcome = outcome, sensitivity = "measured_weight", estimate_all(measured))

  # ---------------- Part 2: competing risk of death, one-stage Fine-Gray model ----------------
  # Death without the outcome is a competing event; the weighted data of each cohort are stratified by cohort.
  fg_data <- lapply(seq_len(N_IMPUTATIONS), function(i) rbind_list(lapply(names(per_cohort), function(k) {
    d <- copy(per_cohort[[k]][[i]])
    died <- d$event == 0 & !is.na(d$death_time) & d$death_time > 0 & (k != "UKB" | d$death_time <= d$time + 0.01)
    d[, `:=`(status = factor(fifelse(event == 1, 1, fifelse(died, 2, 0)), 0:2), time = fifelse(died, pmax(time, death_time), time))]
    x <- model.matrix(reformulate(COVARIATES[[k]]), data = d)[, -1, drop = FALSE]
    colnames(x) <- paste0(k, "__", make.names(colnames(x)))
    fg <- finegray(Surv(time, status) ~ ., data = cbind(d[, .(cohort, wc3, loss5, gain5, time, status)], x), etype = 1)
    as.data.table(fg)
  })))
  for (v in grep("__", names(fg_data[[1]]), value = TRUE)) for (d in fg_data) set(d, which(is.na(d[[v]])), v, 0)
  for (e in c("wc3", "slopes")) {
    f <- model_formula("Surv(fgstart, fgstop, fgstatus)", c(EXPOSURES[[e]]$rhs, pooled_covariates(fg_data[[1]]), "strata(cohort)"))
    fits <- lapply(fg_data, function(d) coxph(f, data = d, weights = fgwt))
    competing[[length(competing) + 1]] <- exp_ci(cbind(outcome = outcome, exposure = e,
      rubin(lapply(fits, coef), lapply(fits, vcov), EXPOSURES[[e]]$terms)))
  }

  # ---------------- Part 3: follow-up within 4 years and thereafter (Fig. 3b) ----------------
  pooled <- pool_cohorts(per_cohort)
  split <- lapply(pooled, function(d) {
    s <- as.data.table(survSplit(Surv(time, event) ~ ., data = d, cut = PERIOD_CUT, episode = "period"))[time > tstart]
    s[, `:=`(early = as.numeric(period == 1), loss_c = as.numeric(wc3 == "Loss"), gain_c = as.numeric(wc3 == "Gain"))]
    for (v in c("loss_c", "gain_c", "loss5", "gain5"))
      s[, (paste0(v, c("_early", "_late"))) := list(get(v) * early, get(v) * (1 - early))]
    s
  })
  for (stems in list(c("loss_c", "gain_c"), c("loss5", "gain5"))) {
    terms <- as.vector(outer(stems, c("_early", "_late"), paste0))
    period[[length(period) + 1]] <- exp_ci(cbind(outcome = outcome, fit_pooled(split, terms, terms, start = "tstart")))
  }

  # ---------------- Part 4: baseline BMI categories and linear trend across categories (Fig. 3c) ----------------
  bmi_data <- lapply(pooled, function(d) {
    d <- copy(d)
    d[, bmi3 := fifelse(bmi_start < fifelse(cohort == "CHARLS", BMI_CUTS$CHARLS[1], BMI_CUTS$default[1]), 0,
                 fifelse(bmi_start < fifelse(cohort == "CHARLS", BMI_CUTS$CHARLS[2], BMI_CUTS$default[2]), 1, 2))]
    d[, `:=`(loss_c = as.numeric(wc3 == "Loss"), gain_c = as.numeric(wc3 == "Gain"),
             bmi_1 = as.numeric(bmi3 == 1), bmi_2 = as.numeric(bmi3 == 2))]
    for (g in 0:2) d[, (paste0(c("loss_c_in_", "gain_c_in_"), g)) := list(loss_c * (bmi3 == g), gain_c * (bmi3 == g))]
    d[, `:=`(loss_c_x_bmi = loss_c * bmi3, gain_c_x_bmi = gain_c * bmi3)]
  })
  by_group <- as.vector(outer(c("loss_c", "gain_c"), 0:2, paste, sep = "_in_"))
  bmi[[outcome]] <- list(
    estimates = exp_ci(cbind(outcome = outcome, fit_pooled(bmi_data, c(by_group, "bmi_1", "bmi_2"), by_group))),
    trend = cbind(outcome = outcome, fit_pooled(bmi_data, c("loss_c", "gain_c", "loss_c_x_bmi", "gain_c_x_bmi", "bmi_1", "bmi_2"),
                                                c("loss_c_x_bmi", "gain_c_x_bmi"))))

  # ---------------- Part 5: subgroups by age, sex, education and socioeconomic status (Supplementary Table 9) ----------------
  # age_landmark: <65 or >=65 years; education_higher and ses_group are defined within each cohort (README).
  pooled_sub <- lapply(pooled, function(d) d[, `:=`(age_group = factor(age_landmark >= 65), sex_group = factor(sex_group),
                                                    education_group = factor(education_higher), ses = factor(ses_group))])
  for (g in c("age_group", "sex_group", "education_group", "ses")) {
    for (level in levels(pooled_sub[[1]][[g]])) subgroups[[length(subgroups) + 1]] <- exp_ci(cbind(outcome = outcome,
      subgroup = g, level = level, fit_pooled(lapply(pooled_sub, function(d) d[get(g) == level]), "wc3", EXPOSURES$wc3$terms)))
    subgroups[[length(subgroups) + 1]] <- data.table(outcome = outcome, subgroup = g, level = "P for interaction",
      p = d1_test(pooled_sub, c("wc3", g), c("wc3", g, paste0("wc3:", g))))
  }
  # AD in participants younger than 65 years (few events): Firth-penalized Cox models in each cohort with >=1 event,
  # combined by random-effects meta-analysis
  if (outcome == "AD") {
    young <- lapply(per_cohort, function(imps) lapply(imps, function(d) d[age_landmark < 65]))
    young <- Filter(function(imps) sum(imps[[1]]$event) > 0, young)
    rows <- rbind_list(lapply(names(young), function(k) fit_firth(young[[k]], COVARIATES[[k]], "wc3")))
    firth_young <- exp_ci(cbind(outcome = outcome, subgroup = "age_group", level = "FALSE", meta_pool(rows)))
    subgroups <- c(Filter(function(x) !(x$outcome[1] == "AD" && x$subgroup[1] == "age_group" && x$level[1] == "FALSE"),
                          subgroups), list(firth_young))
  }
}

# ---------------- Part 6: region, subgroup meta-analysis of cohort-specific estimates (dementia) ----------------
main <- rbind_list(sensitivity)
cohort_main <- rbind_list(lapply(COHORTS, function(k) cbind(cohort = k,
  fit_firth(read_result("cohort", sprintf("%s_dementia.rds", k)), COVARIATES[[k]], "wc3"))))[, region := REGION[cohort]]
region <- rbind_list(lapply(split(cohort_main, cohort_main$term), function(x)
  data.table(term = x$term[1], p_between_regions = metafor::rma(yi = estimate, sei = se, mods = ~ region, data = x,
                                                                method = "REML", test = "knha")$QMp)))

# ---------------- Part 7: E-values for the main one-stage estimates ----------------
main_pooled <- read_result("figure2", "results.rds")$associations[analysis == "One-stage" & term == "wc3Loss"]
evalues <- main_pooled[, .(outcome, HR, HR_lower, E_value = mapply(function(h, l, u)
  EValue::evalues.HR(h, l, u, rare = TRUE)["E-values", "point"], HR, HR_lower, HR_upper),
  E_value_CI = mapply(function(h, l, u) EValue::evalues.HR(h, l, u, rare = TRUE)["E-values", "lower"], HR, HR_lower, HR_upper))]

# ---------------- Part 8: UK Biobank analyses (Fig. 3a) ----------------
ukb <- list()
for (outcome in names(OUTCOME_COHORTS)) {
  imps <- read_result("cohort", sprintf("UKB_%s.rds", outcome))
  # Participants who reported a major dietary change in the previous 5 years because of illness excluded
  no_illness_diet <- lapply(imps, function(d) d[!(diet_change_illness %in% 1)])
  ukb[[length(ukb) + 1]] <- exp_ci(cbind(outcome = outcome, analysis = "Excluding dietary change because of illness",
                                         fit_firth(no_illness_diet, COVARIATES$UKB, "wc3")))
}
# Weight change between the baseline and first repeat visits; follow-up from the repeat visit; covariates at
# baseline; exclusions as in the main analysis
v01 <- add_exposures(fread(data_path("ukb_visits01.csv"))[prevalent_disease == 0][, loss_pct := (weight_1 - weight_2) / weight_1 * 100][
  abs(loss_pct) <= MAX_CHANGE])
for (outcome in names(OUTCOME_COHORTS)) {
  cols <- if (outcome == "dementia") c("dementia_time", "dementia_event") else c("ad_time", "ad_event")
  d <- copy(v01)[, `:=`(time = get(cols[1]), event = get(cols[2]))][time > 0]
  ukb[[length(ukb) + 1]] <- exp_ci(cbind(outcome = outcome, analysis = "Weight change between the first two visits",
    fit_firth(impute_covariates(d, COVARIATES$UKB), COVARIATES$UKB, "wc3"), median_followup = median(d$time)))
}
# Negative-control outcomes: participants with the outcome before the start of follow-up excluded; standard Cox models
nc <- fread(data_path("ukb_negative_controls.csv"))
imps <- read_result("cohort", "UKB_dementia.rds")
for (k in unique(nc$outcome)) {
  x <- nc[outcome == k]
  data_k <- lapply(imps, function(d) {
    d <- merge(d[, !c("time", "event")], x[, .(id, time, event, prevalent)], by = "id"); d[prevalent == 0 & time > 0] })
  f <- model_formula("Surv(time, event)", c("wc3", COVARIATES$UKB))
  fits <- lapply(data_k, function(d) coxph(f, data = d))
  ukb[[length(ukb) + 1]] <- exp_ci(cbind(outcome = k, analysis = "Negative control",
    rubin(lapply(fits, coef), lapply(fits, vcov), EXPOSURES$wc3$terms), events = sum(data_k[[1]]$event)))
}

saveRDS(list(sensitivity = main, competing_risk = rbind_list(competing), period = rbind_list(period),
             bmi = bmi, subgroups = rbind_list(subgroups), region = region, evalues = evalues, ukb = rbind_list(ukb)),
        result_path("figure3", "results.rds"))
