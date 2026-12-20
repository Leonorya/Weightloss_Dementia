# Figure 5: weight loss, plasma biomarkers and the AD protein score in two energy-restricted diet studies.
source("plotting/plot_utils.R")
res <- read_result("figure5", "results.rds")

# ---------------- Panel a: change in plasma biomarkers per 5% weight loss, ERD study 1 (FDR-adjusted P) ----------------
p_a <- forest_panel(res$biomarkers, "marker", "estimate", "lower", "upper", "p_fdr", ref = 0, log_scale = FALSE,
                    xlab = "Difference in change per 5% weight loss (%)")

# ---------------- Panel b: weight loss and change in NfL, adjusted to mean covariate values ----------------
nfl <- res$points$nfl
m <- lm(change ~ wl5 + age + sex + group + bmi_0 + apoe, data = nfl)
nfl[, adjusted := mean(change) + residuals(m) + coef(m)[["wl5"]] * (wl5 - mean(wl5))]
p_b <- ggplot(nfl, aes(wl5 * PER_PCT, adjusted)) + geom_point(size = 1, colour = COL_STUDY[["1"]]) +
  geom_smooth(method = "lm", formula = y ~ x, colour = COL_LOSS, linewidth = 0.5) +
  labs(x = "Weight loss at week 24 (%)", y = "Change in NfL (%)") + theme_figure()

# ---------------- Panel c: AD protein score relative to baseline ----------------
ch <- res$changes[outcome == "ad_score" & term != "overall"][, week := as.numeric(sub("visit_f", "", term))]
ch <- rbind_list(list(ch, data.table(study = c("1", "2"), week = 0, estimate = 0, lower = 0, upper = 0)))
p_c <- ggplot(ch, aes(week, estimate, colour = study)) + geom_hline(yintercept = 0, linetype = "dashed", linewidth = 0.3) +
  geom_pointrange(aes(ymin = lower, ymax = upper), size = 0.2) + geom_line() + scale_colour_manual(values = COL_STUDY) +
  facet_wrap(~ STUDY_LABELS[study], scales = "free_x") + labs(x = "Week", y = "AD protein score vs baseline (SD)") + theme_figure()

# ---------------- Panel d: within-person weight loss and the AD protein score ----------------
# Points: visits after removal of participant and visit means
sc <- res$points$score
sc[, `:=`(x = dW_within * PER_PCT, y = ad_score - mean(ad_score)), by = .(study, id)][, y := y - mean(y), by = .(study, visit)]
p_d <- ggplot(sc, aes(x, y, colour = study)) + geom_point(size = 0.8) +
  geom_smooth(method = "lm", formula = y ~ x, linewidth = 0.5) + scale_colour_manual(values = COL_STUDY) +
  facet_wrap(~ STUDY_LABELS[study]) + labs(x = "Within-person weight loss (%)", y = "AD protein score (SD)") + theme_figure()

figure <- (p_a | p_b) / (p_c | p_d) + plot_annotation(tag_levels = "a")
save_figure(figure, "Figure5", 183, 150)
