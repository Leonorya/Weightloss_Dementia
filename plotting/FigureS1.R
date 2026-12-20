# Supplementary Figure 1: weight change and the AD protein score in two energy-restricted diet studies.
source("plotting/plot_utils.R")
res <- read_result("figure5", "results.rds")

# ---------------- Panel a: mean weight change from baseline ----------------
w <- res$points$weight[, .(mean = mean(weight_change, na.rm = TRUE), se = sd(weight_change, na.rm = TRUE) / sqrt(sum(!is.na(weight_change)))),
                       by = .(study = as.character(study), visit)]
p_a <- ggplot(w, aes(visit, mean, colour = study)) + geom_line() +
  geom_pointrange(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), size = 0.2) +
  scale_colour_manual(values = COL_STUDY) + labs(x = "Week", y = "Weight change (%)") + theme_figure()

# ---------------- Panels b,c: AD protein score vs 1000 random seven-protein scores ----------------
p_bc <- ggplot(res$random_scores, aes(draw)) + geom_histogram(bins = 40, fill = "grey75") +
  geom_vline(aes(xintercept = observed, colour = study)) + scale_colour_manual(values = COL_STUDY) +
  geom_text(data = unique(res$random_scores[, .(study, observed, p_one_sided)]),
            aes(x = observed, y = Inf, label = paste0("P = ", format_p(p_one_sided))), vjust = 1.5, hjust = -0.1, size = 2.2) +
  facet_wrap(~ STUDY_LABELS[study], scales = "free") +
  labs(x = "Within-person association per 5% weight loss (SD)", y = "Random scores") + theme_figure()

# ---------------- Panel d: contribution of each protein ----------------
ct <- rbind_list(list(res$contributions, res$within[outcome == "ad_score"][, protein := "AD protein score"]))
ct[, label := paste(STUDY_LABELS[study], protein, sep = " | ")]
p_d <- forest_panel(ct, "label", "estimate", "lower", "upper", "p", ref = 0, log_scale = FALSE,
                    xlab = "Contribution per 5% weight loss (SD)")

figure <- (p_a | p_bc) / p_d + plot_annotation(tag_levels = "a")
save_figure(figure, "FigureS1", 183, 160)
