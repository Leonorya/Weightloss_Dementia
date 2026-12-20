# Analytic samples of the cohorts and multiple imputation of covariates.
# Input : data/cohorts/<cohort>.csv for UKB, HRS, ELSA, SHARE and CHARLS (one row per participant; see README)
# Output: results/cohort/<cohort>_<outcome>.rds (list of imputed datasets)
source("analysis/utils.R")

OUTCOME_COLUMNS <- list(dementia = c("dementia_time", "dementia_event", "first_wave_dementia"),
                        AD = c("ad_time", "ad_event", "first_wave_ad"))
FACTORS <- c("sex", "ethnicity", "marital", "education", "residence", "wealth", "employment", "smoking", "drinking",
             "physical_activity", "apoe4")

for (k in COHORTS) {
  raw <- fread(data_path("cohorts", paste0(k, ".csv")))
  fac <- intersect(FACTORS, names(raw)); raw[, (fac) := lapply(.SD, factor), .SDcols = fac]

  # ---------------- Part 1: analytic sample ----------------
  # Valid weight at both measurements; no dementia, depression, cardiovascular disease, diabetes or cancer by the
  # second measurement (and no digestive disease in UKB); weight change within +-25%.
  d <- raw[!is.na(weight_1) & !is.na(weight_2) & prevalent_disease == 0]
  d[, loss_pct := (weight_1 - weight_2) / weight_1 * 100]
  d <- add_exposures(d[abs(loss_pct) <= MAX_CHANGE])
  # Copies kept outside the cohort-specific covariate columns for subgroup analyses
  d[, `:=`(bmi_start = bmi, sex_group = sex)]

  # ---------------- Part 2: outcome samples and imputation ----------------
  # Follow-up starts at the second weight measurement. first_wave: event identified at the first follow-up wave.
  for (outcome in names(OUTCOME_COLUMNS)) {
    if (!k %in% OUTCOME_COHORTS[[outcome]]) next
    cols <- OUTCOME_COLUMNS[[outcome]]
    # In UKB, which has no survey waves, early events are defined by time (Figure3_robustness.R).
    s <- copy(d)[, `:=`(cohort = k, time = get(cols[1]), event = get(cols[2]),
                        first_wave = if (k == "UKB") NA_integer_ else get(cols[3]))]
    s <- s[!is.na(time) & time > 0]
    saveRDS(impute_covariates(s, COVARIATES[[k]]), result_path("cohort", sprintf("%s_%s.rds", k, outcome)))
  }
}
