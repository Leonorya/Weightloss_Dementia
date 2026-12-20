# Figure 3: robustness of the associations of weight loss with dementia and cognitive decline.
source("plotting/plot_utils.R")
res <- read_result("figure3", "results.rds")
main <- read_result("figure2", "results.rds")

# ---------------- Panel a: sensitivity analyses, weight loss >=5% vs stable weight ----------------
LABELS <- c(main = "Main analysis", first_wave = "Excluding events at the first follow-up wave",
            low_cognition = "Excluding low cognition", adjust_cognition = "Adjusting for cognition",
            adl = "Excluding difficulty in daily activities", new_disease = "Excluding newly diagnosed disease",
            frailty = "Adjusting for the frailty index", competing = "Competing risk of death",
            diet = "Excluding illness-related diet change (UKB)", visits01 = "Weight change between the first two visits (UKB)")
rows <- rbind_list(list(
  main$associations[analysis == "One-stage" & term == "wc3Loss", .(outcome, key = "main", HR, HR_lower, HR_upper, p)],
  res$sensitivity[analysis == "One-stage" & term == "wc3Loss" & sensitivity %in% names(LABELS),
                  .(outcome, key = sensitivity, HR, HR_lower, HR_upper, p)],
  res$competing_risk[term == "wc3Loss", .(outcome, key = "competing", HR, HR_lower, HR_upper, p)],
  res$ukb[term == "wc3Loss" & outcome %in% names(OUTCOME_LABELS),
          .(outcome, key = fifelse(grepl("illness", analysis), "diet", "visits01"), HR, HR_lower, HR_upper, p)]))
rows[, label := paste(OUTCOME_LABELS[outcome], LABELS[key], sep = " | ")]
p_a <- forest_panel(rows, "label", "HR", "HR_lower", "HR_upper", "p")

# ---------------- Panels b,c: follow-up period and baseline BMI ----------------
period <- res$period[grepl("^loss_c", term)][, label := paste(OUTCOME_LABELS[outcome],
                                                               fifelse(grepl("early", term), "Within 4 years", "After 4 years"), sep = " | ")]
p_b <- forest_panel(period, "label", "HR", "HR_lower", "HR_upper", "p")
bmi <- rbind_list(lapply(res$bmi, `[[`, "estimates"))[grepl("^loss_c", term)]
bmi[, label := paste(OUTCOME_LABELS[outcome], c("Normal", "Overweight", "Obesity")[as.integer(sub(".*_in_", "", term)) + 1], sep = " | ")]
p_c <- forest_panel(bmi, "label", "HR", "HR_lower", "HR_upper", "p")

# ---------------- Panel d: cognitive decline after excluding low cognition or incident dementia ----------------
cog <- main$cognitive[exposure == "wc3" & term == "wc3Loss:years" & analysis == "Random-effects meta-analysis"]
p_d <- forest_panel(cog, "restriction", "estimate", "lower", "upper", "p", ref = 0, log_scale = FALSE,
                    xlab = "Difference in 10-year change (SD)")

figure <- (p_a | (p_b / p_c / p_d)) + plot_annotation(tag_levels = "a")
save_figure(figure, "Figure3", 183, 170)
