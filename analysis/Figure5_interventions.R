# Figure 5, Supplementary Figure 1 and Supplementary Tables 12-14, 16-18: plasma biomarkers and protein scores
# during weight loss in the two energy-restricted diet (ERD) studies.
# Input : data/erd_visits.csv (study, id, visit in weeks, weight, age, sex, diet group, BMI, clinical measures);
#         data/erd_proteins.csv (study, id, visit, mass-spectrometry intensities, one column per protein named by gene
#         symbol); data/erd1_biomarkers.csv (ERD study 1: id, visit 0 or 24, plasma biomarkers, APOE genotype);
#         data/candidate_proteins.txt; results/protein_scores/*.rds
# Output: results/figure5/results.rds
source("analysis/utils.R")
suppressPackageStartupMessages({library(lmerTest)})

# ---------------- Part 1: settings ----------------
VISITS <- list(`1` = c(0, 1, 12, 24), `2` = c(0, 1, 4, 12))            # weeks; proteins and weight
CLINICAL_VISITS <- list(`1` = c(0, 12, 24), `2` = c(0, 4, 12))
CLINICAL_MEASURES <- c("weight", "bmi", "waist", "hip", "waist_hip_ratio", "body_fat_pct", "muscle_pct", "liver_fat",
                       "pancreatic_fat", "hba1c", "fasting_glucose", "sbp", "dbp", "total_chol", "ldl_chol", "hdl_chol",
                       "triglycerides")
MAX_MISSING <- 0.5                  # proteins with >=50% missing values excluded
N_RANDOM <- 1000                    # random seven-protein scores
MARKERS <- c("NfL", "GFAP", "pTau181", "pTau217", "TotalTau", "Abeta40", "Abeta42")
set.seed(20261011)

visits <- fread(data_path("erd_visits.csv"))[, `:=`(sex = factor(sex), group = factor(group))]
visits[, `:=`(weight_0 = weight[visit == 0], bmi_0 = bmi[visit == 0]), by = .(study, id)]
visits[, dW := (weight_0 - weight) / weight_0 * 100 / PER_PCT]          # weight loss from baseline, per 5%
ad_w <- read_result("protein_scores", "AD.rds")$weights
cmd_w <- read_result("protein_scores", "CMD.rds")$weights
candidates <- toupper(readLines(data_path("candidate_proteins.txt")))

# ---------------- Part 2: protein levels and scores ----------------
# Values <=0 are missing; proteins with >=50% missing values are excluded; missing values are replaced by the
# minimum observed value; levels are log2-transformed and standardized to the baseline mean and SD within each study.
ms <- fread(data_path("erd_proteins.csv"))
protein_z <- function(s) {
  d <- ms[study == s]; cols <- setdiff(names(d), c("study", "id", "visit"))
  keep <- cols[vapply(cols, function(p) mean(is.na(d[[p]]) | d[[p]] <= 0) < MAX_MISSING, logical(1))]
  for (p in keep) {
    x <- d[[p]]; x[is.na(x) | x <= 0] <- min(x[!is.na(x) & x > 0]); x <- log2(x)
    set(d, j = p, value = (x - mean(x[d$visit == 0])) / sd(x[d$visit == 0]))
  }
  d[, c("study", "id", "visit", keep), with = FALSE]
}
# Each score is the sum of protein levels weighted by the UK Biobank coefficients (proteins that passed the
# missingness filter), standardized to its baseline mean and SD within each study.
add_score <- function(d, w, name) {
  w <- w[protein %in% names(d)]
  raw <- drop(as.matrix(d[, w$protein, with = FALSE]) %*% w$weight)
  d[, (name) := (raw - mean(raw[visit == 0])) / sd(raw[visit == 0])]
}
z <- rbind_list(lapply(names(VISITS), function(s) {
  d <- protein_z(s); add_score(d, ad_w, "ad_score"); add_score(d, cmd_w, "cmd_score"); d
}))

# Clinical cardiometabolic score: mean of baseline-standardized HbA1c, systolic blood pressure and non-HDL cholesterol;
# higher values indicate poorer cardiometabolic status.
visits[, non_hdl := total_chol - hdl_chol]
visits[, clinical_score := rowMeans(sapply(c("hba1c", "sbp", "non_hdl"), function(v)
  (get(v) - mean(get(v)[visit == 0], na.rm = TRUE)) / sd(get(v)[visit == 0], na.rm = TRUE))), by = study]
d_all <- merge(visits, z, by = c("study", "id", "visit"), all.x = TRUE)

# ---------------- Part 3: changes over visits (Fig. 5c; Supplementary Tables 12 and 16) ----------------
# Linear mixed model with a random intercept: value ~ visit + age + sex + diet group (+ baseline BMI for clinical
# measures). Overall change: F test of visit; each visit is compared with baseline. Clinical measures are compared
# between baseline and the end of the intervention (week 24 in study 1, week 12 in study 2).
visit_change <- function(d, y, extra = NULL) {
  d <- d[!is.na(get(y))][, visit_f := factor(visit)]
  m <- lmer(model_formula(y, c("visit_f", "age", "sex", "group", extra, "(1 | id)")), data = d)
  co <- summary(m)$coefficients[grep("^visit_f", rownames(summary(m)$coefficients)), , drop = FALSE]
  rbind_list(list(data.table(term = "overall", F = anova(m)["visit_f", "F value"], p = anova(m)["visit_f", "Pr(>F)"]),
                  data.table(term = rownames(co), estimate = co[, 1], lower = co[, 1] - 1.96 * co[, 2],
                             upper = co[, 1] + 1.96 * co[, 2], p = co[, 5])))[, n := uniqueN(d$id)][]
}
changes <- rbind_list(lapply(names(VISITS), function(s) rbind_list(c(
  lapply(c("ad_score", "cmd_score"), function(y) cbind(study = s, outcome = y,
    visit_change(d_all[study == s & visit %in% VISITS[[s]]], y))),
  list(cbind(study = s, outcome = "clinical_score", visit_change(d_all[study == s & visit %in% CLINICAL_VISITS[[s]]],
                                                                 "clinical_score"))),
  lapply(CLINICAL_MEASURES, function(y) cbind(study = s, outcome = y,
    visit_change(d_all[study == s & visit %in% range(VISITS[[s]])], y, "bmi_0")))))))

# ---------------- Part 4: within-person weight loss and the scores (Fig. 5d; Supplementary Table 17) ----------------
# Weight loss at each visit is separated into the participant's mean and the deviation from that mean; the
# coefficient for the deviation is the within-person association.
within_formula <- function(y) model_formula(y, c("dW_within", "dW_between", "factor(visit)", "age", "sex", "group", "(1 | id)"))
add_within <- function(d) d[, dW_between := mean(dW), by = id][, dW_within := dW - dW_between][]
within_row <- function(m) {
  co <- summary(m)$coefficients["dW_within", ]
  data.table(estimate = co[[1]], lower = co[[1]] - 1.96 * co[[2]], upper = co[[1]] + 1.96 * co[[2]], p = co[[5]])
}
score_data <- lapply(setNames(names(VISITS), names(VISITS)), function(s)
  add_within(d_all[study == s & visit %in% VISITS[[s]] & !is.na(ad_score) & !is.na(dW)]))
clinical_data <- lapply(setNames(names(VISITS), names(VISITS)), function(s)
  add_within(d_all[study == s & visit %in% CLINICAL_VISITS[[s]] & !is.na(clinical_score) & !is.na(dW)]))
within <- rbind_list(lapply(names(VISITS), function(s) rbind_list(list(
  cbind(study = s, outcome = "ad_score", within_row(lmer(within_formula("ad_score"), data = score_data[[s]]))),
  cbind(study = s, outcome = "cmd_score", within_row(lmer(within_formula("cmd_score"), data = score_data[[s]]))),
  cbind(study = s, outcome = "clinical_score", within_row(lmer(within_formula("clinical_score"), data = clinical_data[[s]])))))))

# Contribution of each protein: its weighted level divided by the baseline SD of the raw score, fitted with the same
# model; contributions sum to the score coefficient (Supplementary Fig. 1d; Supplementary Table 18).
contributions <- rbind_list(lapply(names(VISITS), function(s) {
  d <- copy(score_data[[s]]); w <- ad_w[protein %in% names(d)]
  raw <- drop(as.matrix(d[, w$protein, with = FALSE]) %*% w$weight)
  sd0 <- sd(raw[d$visit == 0])
  rbind_list(lapply(seq_len(nrow(w)), function(i) {
    d[, contribution := w$weight[i] * get(w$protein[i]) / sd0]
    cbind(study = s, protein = w$protein[i], within_row(lmer(within_formula("contribution"), data = d)))
  }))[, share := estimate / sum(estimate)]
}))

# Random scores: seven proteins drawn from the candidate proteins measured in the study, with the coefficients of
# the AD protein score permuted across them; one-sided empirical P value (Supplementary Fig. 1b,c).
random_scores <- rbind_list(lapply(names(VISITS), function(s) {
  d <- copy(score_data[[s]]); w <- ad_w[protein %in% names(d)]; pool <- intersect(candidates, names(d))
  observed <- within[study == s & outcome == "ad_score", estimate]
  draws <- vapply(seq_len(N_RANDOM), function(r) {
    raw <- drop(as.matrix(d[, sample(pool, nrow(w)), with = FALSE]) %*% sample(w$weight))
    d[, random_score := (raw - mean(raw[visit == 0])) / sd(raw[visit == 0])]
    lme4::fixef(suppressMessages(lmer(within_formula("random_score"), data = d)))[["dW_within"]]
  }, numeric(1))
  data.table(study = s, observed = observed, draw = draws, p_one_sided = (1 + sum(draws >= observed)) / (N_RANDOM + 1))
}))

# Leave-one-out: within-person association refitted with each participant left out in turn
loo_score <- rbind_list(lapply(names(VISITS), function(s) rbind_list(lapply(unique(score_data[[s]]$id), function(i)
  cbind(study = s, left_out = i, within_row(lmer(within_formula("ad_score"), data = score_data[[s]][id != i])))))))

# ---------------- Part 5: plasma biomarkers in ERD study 1, baseline to week 24 (Fig. 5a,b; Supplementary Tables 13-14) ----------------
# Change = 100 x (log week 24 - log baseline), approximately % change; regressed on weight loss per 5% with
# adjustment for age, sex, diet group, baseline BMI and APOE genotype; FDR across the seven biomarkers.
# Hemodilution: blood volume from the Nadler formula (height from baseline weight and BMI); the expected change in
# concentration, 100 x (blood volume at baseline / blood volume at week 24 - 1), is subtracted and the analysis repeated.
nadler <- function(h, w, male) ifelse(male, 0.3669 * h^3 + 0.03219 * w + 0.6041, 0.3561 * h^3 + 0.03308 * w + 0.1833)
erd1 <- visits[study == 1 & visit %in% c(0, 24)]
erd1 <- dcast(erd1, id + age + sex + group + bmi_0 ~ visit, value.var = "weight")
setnames(erd1, c("0", "24"), c("w0", "w24"))
erd1[, `:=`(wl5 = (w0 - w24) / w0 * 100 / PER_PCT, height = sqrt(w0 / bmi_0), male = sex == "1")]
erd1[, expected := 100 * (nadler(height, w0, male) / nadler(height, w24, male) - 1)]
bm <- fread(data_path("erd1_biomarkers.csv"))
bm <- dcast(melt(bm, id.vars = c("id", "visit", "apoe"), measure.vars = MARKERS, variable.name = "marker"),
            id + apoe + marker ~ visit, value.var = "value")
bm <- merge(bm[, .(id, apoe = factor(apoe), marker, change = 100 * (log(`24`) - log(`0`)))], erd1, by = "id")[is.finite(change)]
bm_model <- function(d, y) {
  m <- lm(model_formula(y, c("wl5", "age", "sex", "group", "bmi_0", "apoe")), data = d)
  co <- summary(m)$coefficients["wl5", ]; ci <- confint(m)["wl5", ]
  data.table(estimate = co[[1]], lower = ci[[1]], upper = ci[[2]], p = co[[4]], n = nobs(m))
}
biomarkers <- rbind_list(lapply(MARKERS, function(k) {
  d <- bm[marker == k][, beyond := change - expected]
  cbind(marker = k, bm_model(d, "change"), bm_model(d, "beyond")[, .(beyond_estimate = estimate, beyond_p = p)])
}))[, p_fdr := p.adjust(p, "fdr")]
loo_biomarkers <- rbind_list(lapply(MARKERS, function(k) {
  d <- bm[marker == k]
  rbind_list(lapply(d$id, function(i) cbind(marker = k, left_out = i, bm_model(d[id != i], "change"))))
}))

# Individual-level values for the scatter plots (Fig. 5b,d) and weight change (Supplementary Fig. 1a)
points <- list(nfl = bm[marker == "NfL"], score = rbind_list(lapply(names(VISITS), function(s) cbind(study = s, score_data[[s]]))),
               weight = visits[, .(study, id, visit, weight_change = -dW * PER_PCT)])
saveRDS(list(changes = changes, within = within, contributions = contributions, random_scores = random_scores,
             loo_score = loo_score, biomarkers = biomarkers, loo_biomarkers = loo_biomarkers, points = points),
        result_path("figure5", "results.rds"))
