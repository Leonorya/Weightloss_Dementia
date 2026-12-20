# AD and cardiometabolic disease protein scores trained in UK Biobank (Methods, Protein and clinical scores;
# Supplementary Table 15).
# Input : data/ukb_proteomics.csv (baseline Olink NPX after quality control and imputation, one column per protein
#         named by gene symbol); data/ukb_protein_outcomes.csv (AD and cardiometabolic disease from baseline, baseline
#         covariates); data/candidate_proteins.txt (proteins measured in UK Biobank and in both interventions)
# Output: results/protein_scores/<AD|CMD>.rds (weights, out-of-fold predictions, discrimination)
source("analysis/utils.R")
suppressPackageStartupMessages({library(glmnet); library(riskRegression); library(prodlim)})

# ---------------- Part 1: settings ----------------
PROTEIN_SEED <- 123
OUTER_FOLDS <- 10
EARLY_YEARS <- 3                       # cases diagnosed within 3 years of baseline excluded
AUC_YEARS <- 15
SCREEN_COVARIATES <- c("age", "sex", "ethnicity", "education", "townsend", "employment", "bmi", "smoking", "drinking",
                       "physical_activity", "sleep_duration", "diet_score", "apoe4")
# AD; cardiometabolic disease (CMD): first of type 2 diabetes, coronary heart disease or stroke

proteins <- fread(data_path("ukb_proteomics.csv"))
outcomes <- fread(data_path("ukb_protein_outcomes.csv"))
for (v in c("sex", "ethnicity", "education", "employment", "smoking", "drinking", "apoe4")) outcomes[, (v) := factor(get(v))]
candidates <- intersect(toupper(readLines(data_path("candidate_proteins.txt"))), names(proteins))
proteins[, (candidates) := lapply(.SD, function(x) as.numeric(scale(x))), .SDcols = candidates]

# ---------------- Part 2: two-step selection: single-protein Cox screening (FDR < 0.05), then Cox-LASSO ----------------
screen <- function(d, pool) {
  p <- vapply(pool, function(x) {
    m <- coxph(model_formula("Surv(time, event)", c(x, SCREEN_COVARIATES)), data = d)
    summary(m)$coefficients[x, "Pr(>|z|)"]
  }, numeric(1))
  pool[p.adjust(p, "fdr") < 0.05]
}
# APOE e4 carrier status is an unpenalized term and is not part of the score
lasso <- function(d, selected) {
  x <- cbind(as.matrix(d[, ..selected]), apoe4 = as.numeric(as.character(d$apoe4)))
  fit <- cv.glmnet(x, Surv(d$time, d$event), family = "cox", alpha = 1, penalty.factor = c(rep(1, length(selected)), 0))
  coef(fit, s = "lambda.min")[selected, 1]
}
score_of <- function(d, w) drop(as.matrix(d[, names(w), with = FALSE]) %*% w)

train_score <- function(outcome, exclude = character()) {
  d <- merge(outcomes[, c("id", SCREEN_COVARIATES, paste0(tolower(outcome), c("_time", "_event"))), with = FALSE], proteins, by = "id")
  setnames(d, paste0(tolower(outcome), c("_time", "_event")), c("time", "event"))
  d <- d[time > 0 & !(event == 1 & time < EARLY_YEARS)]
  d <- d[complete.cases(d[, c("time", "event", SCREEN_COVARIATES), with = FALSE])]
  pool <- setdiff(candidates, exclude)

  # ---------------- Part 3: 10-fold cross-validation (Supplementary Table 15) ----------------
  # Proteins are selected and weighted in nine folds and the score is calculated in the remaining fold.
  set.seed(PROTEIN_SEED)
  folds <- caret::createFolds(factor(d$event), k = OUTER_FOLDS)
  base_f <- model_formula("Surv(time, event)", SCREEN_COVARIATES)
  oof <- rbind_list(par_map(seq_along(folds), function(i, d, folds, pool) {
    suppressPackageStartupMessages(library(glmnet))
    train <- d[-folds[[i]]]; test <- d[folds[[i]]]
    w <- lasso(train, screen(train, pool)); w <- w[w != 0]
    train[, score := score_of(train, w)]; test[, score := score_of(test, w)]
    base <- coxph(base_f, data = train)
    full <- coxph(update(base_f, . ~ . + score), data = train)
    test[, .(id, time, event, fold = i, score, base_lp = predict(base, test, type = "lp"), full_lp = predict(full, test, type = "lp"))]
  }, d = d, folds = folds, pool = pool))

  # 15-year AUC of the model with covariates and the score (and of the covariate-only model)
  m_base <- coxph(Surv(time, event) ~ base_lp, data = oof, x = TRUE)
  m_full <- coxph(Surv(time, event) ~ full_lp, data = oof, x = TRUE)
  auc <- Score(list(covariates = m_base, covariates_and_score = m_full), formula = Hist(time, event) ~ 1, data = oof,
               times = AUC_YEARS, metrics = "auc", contrasts = TRUE)$AUC
  # HR per SD of the score and for quartiles 2-3 and 4 versus 1 (score standardized and grouped within each fold),
  # adjusted for the covariates through their out-of-fold linear predictor
  oof[, `:=`(score_z = (score - mean(score)) / sd(score), quartile = cut(frank(score) / .N, c(0, 0.25, 0.75, 1),
             labels = c("Q1", "Q2-3", "Q4"))), by = fold]
  hr <- rbind_list(lapply(list(per_sd = "score_z", group = "quartile"), function(x) {
    m <- coxph(model_formula("Surv(time, event)", c(x, "base_lp")), data = oof)
    s <- summary(m)$conf.int; data.table(term = rownames(s), HR = s[, 1], HR_lower = s[, 3], HR_upper = s[, 4],
                                         p = summary(m)$coefficients[, 5])[term != "base_lp"]
  }))

  # ---------------- Part 4: final score applied to the interventions ----------------
  # Same two steps in all participants; weights are the LASSO coefficients of the selected proteins.
  w <- lasso(d, screen(d, pool)); w <- w[w != 0]
  list(weights = data.table(protein = names(w), weight = unname(w)), n = nrow(d), events = sum(d$event),
       auc = auc, hr = hr, oof = oof[, .(id, fold, score)])
}

ad <- train_score("AD")
saveRDS(ad, result_path("protein_scores", "AD.rds"))
# Cardiometabolic disease score without the proteins of the AD protein score
saveRDS(train_score("CMD", exclude = ad$weights$protein), result_path("protein_scores", "CMD.rds"))
