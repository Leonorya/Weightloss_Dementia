# Figure 4 and Supplementary Tables 10-11: weight change, plasma biomarkers and brain structure in UK Biobank.
# Input : results/cohort/UKB_dementia.rds; data/ukb_biomarkers.csv (imaging-visit plasma biomarkers, baseline
#         creatinine and cystatin C); data/ukb_brain.csv (imaging centre, volumetric scaling factor, FreeSurfer
#         regional volumes `volume_<region>_<left|right>` and cortical thickness `thickness_<region>_<left|right>`)
# Output: results/figure4/results.rds
source("analysis/utils.R")
imps <- read_result("cohort", "UKB_dementia.rds")

# ---------------- Part 1: settings ----------------
MARKERS <- c("NfL", "GFAP", "pTau181", "Abeta40", "Abeta42")
DEMENTIA_FREE_YEARS <- 3
SIGNATURES <- list(   # AD-signature regions (Desikan-Killiany-Tourville atlas; bilateral means)
  Dickerson = c("entorhinal", "parahippocampal", "inferiortemporal", "inferiorparietal", "supramarginal", "precuneus",
                "superiorparietal", "superiorfrontal"),
  Jack = c("entorhinal", "inferiortemporal", "middletemporal", "fusiform"))
z <- function(x) as.numeric(scale(x))

# Linear regression of each outcome on weight change (per 5%, positive = loss, and >=5% loss vs stable), pooled
# over imputations; FDR across the outcomes of one family
fit_linear <- function(data_list, outcomes, covariates) rbind_list(lapply(c("linear", "wc3"), function(e) {
  rows <- rbind_list(lapply(outcomes, function(y) {
    d_list <- lapply(data_list, function(d) d[!is.na(get(y))])
    fits <- lapply(d_list, function(d) lm(model_formula(y, c(EXPOSURES[[e]]$rhs, covariates)), data = d))
    cbind(outcome = y, rubin(lapply(fits, coef), lapply(fits, vcov), EXPOSURES[[e]]$terms), n = nobs(fits[[1]]))
  }))
  rows[, p_fdr := p.adjust(p, "fdr"), by = term][, exposure := e][]
}))

# ---------------- Part 2: plasma biomarkers (Fig. 4a) ----------------
# Log-transformed concentrations (coefficient x 100 ~ % difference), additionally adjusted for estimated glomerular
# filtration rate (CKD-EPI 2021 creatinine-cystatin C equation) for kidney function.
egfr <- function(scr_umol, scys, age, female) {
  scr <- scr_umol / 88.4; k <- ifelse(female, 0.7, 0.9); a <- ifelse(female, -0.219, -0.144)
  135 * pmin(scr / k, 1)^a * pmax(scr / k, 1)^-0.544 * pmin(scys / 0.8, 1)^-0.323 * pmax(scys / 0.8, 1)^-0.778 *
    0.9961^age * ifelse(female, 0.963, 1)
}
bio <- fread(data_path("ukb_biomarkers.csv"))
bio <- bio[complete.cases(bio[, ..MARKERS]) & rowSums(bio[, ..MARKERS] <= 0) == 0]
bio[, (MARKERS) := lapply(.SD, function(x) 100 * log(x)), .SDcols = MARKERS]
bio_data <- lapply(imps, function(d) {
  x <- merge(d, bio, by = "id")
  x[, egfr := egfr(creatinine, cystatin_c, age, female == 1)][is.finite(egfr)]
})
biomarkers <- fit_linear(bio_data, MARKERS, c(COVARIATES$UKB, "egfr"))

# ---------------- Part 3: brain structure (Fig. 4b,c) ----------------
# Volumes multiplied by the volumetric scaling factor (head size) and standardized; hippocampal volume is the
# bilateral sum. Cortical thickness of each AD signature is the mean of the bilateral regional means. Models are
# additionally adjusted for imaging centre.
brain <- fread(data_path("ukb_brain.csv"))
regions <- grep("^volume_", names(brain), value = TRUE)
brain <- brain[complete.cases(brain[, c(regions, "scaling_factor"), with = FALSE])]
brain[, hippocampus := z((volume_hippocampus_left + volume_hippocampus_right) * scaling_factor)]
brain[, (regions) := lapply(.SD, function(x) z(x * scaling_factor)), .SDcols = regions]
thickness <- function(r) (brain[[paste0("thickness_", r, "_left")]] + brain[[paste0("thickness_", r, "_right")]]) / 2
for (s in names(SIGNATURES)) brain[, (paste0("thickness_", s)) := z(rowMeans(sapply(SIGNATURES[[s]], thickness)))]
brain[, imaging_centre := factor(imaging_centre)]
brain_data <- lapply(imps, function(d) merge(d, brain, by = "id"))
STRUCTURE <- c("hippocampus", paste0("thickness_", names(SIGNATURES)))
structure <- rbind_list(list(
  cbind(sample = "All participants", fit_linear(brain_data, STRUCTURE, c(COVARIATES$UKB, "imaging_centre"))),
  cbind(sample = ">=3 years of dementia-free follow-up", fit_linear(lapply(brain_data, function(d)
    d[event == 0 & time >= DEMENTIA_FREE_YEARS]), STRUCTURE, c(COVARIATES$UKB, "imaging_centre")))))
# 98 regional volumes, FDR across regions
regional <- fit_linear(brain_data, regions, c(COVARIATES$UKB, "imaging_centre"))

saveRDS(list(biomarkers = biomarkers, structure = structure, regional = regional), result_path("figure4", "results.rds"))
