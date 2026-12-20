# Figure 2: weight loss, incident dementia and AD, and cognitive decline in the cohorts.
source("plotting/plot_utils.R")
res <- read_result("figure2", "results.rds")

# ---------------- Panel a: hazard ratios, weight loss >=5% vs stable weight ----------------
hr <- res$associations[exposure == "wc3" & term == "wc3Loss" & analysis != "Random-effects meta-analysis"]
hr[, label := paste(OUTCOME_LABELS[outcome], fifelse(analysis == "One-stage", "Pooled", cohort), sep = " | ")]
hr[, text := paste(format_ci(HR, HR_lower, HR_upper), format_p(p), sep = "   ")]
p_a <- forest_panel(hr, "label", "HR", "HR_lower", "HR_upper", "p") + text_panel(hr, "label", "text", "HR (95% CI)   P") +
  plot_layout(widths = c(2, 1.4))

# ---------------- Panels b,c: dose-response ----------------
p_bc <- ggplot(res$curves, aes(weight_change, HR)) +
  geom_hline(yintercept = 1, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
  geom_ribbon(aes(ymin = HR_lower, ymax = HR_upper), fill = COL_LOSS, alpha = 0.2) + geom_line(colour = COL_LOSS) +
  scale_y_log10() + facet_wrap(~ OUTCOME_LABELS[outcome], scales = "free_y") +
  labs(x = "Weight change (%; negative = loss)", y = "Hazard ratio (95% CI)") + theme_figure()

# ---------------- Panel d: standardized 10-year cumulative incidence ----------------
ci <- res$cumulative_incidence[horizon == 10 & quantity %in% c("Stable", "Loss")]
p_d <- ggplot(ci, aes(quantity, estimate, fill = quantity)) + geom_col(width = 0.6) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.15, linewidth = 0.3) +
  scale_fill_manual(values = c(Stable = COL_STABLE, Loss = COL_LOSS)) + facet_wrap(~ OUTCOME_LABELS[outcome]) +
  labs(x = NULL, y = "Standardized 10-year cumulative incidence (%)") + theme_figure()

# ---------------- Panel e: difference in 10-year change in global cognition ----------------
cog <- res$cognitive[restriction == "main" & exposure == "wc3" & term == "wc3Loss:years"]
cog[, label := fifelse(analysis == "Cohort-specific", cohort, "Meta-analysis")]
p_e <- forest_panel(cog, "label", "estimate", "lower", "upper", "p", ref = 0, log_scale = FALSE,
                    xlab = "Difference in 10-year change (SD)")

figure <- (wrap_elements(full = p_a) | p_bc) / (p_d | p_e) + plot_annotation(tag_levels = "a")
save_figure(figure, "Figure2", 183, 160)
