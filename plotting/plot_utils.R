# Palette, theme and shared panels of the figures.
source("analysis/utils.R")
suppressPackageStartupMessages({library(ggplot2); library(patchwork)})

FIGURES_DIR <- "figures"
COL_LOSS <- "#C0504D"; COL_STABLE <- "#7F7F7F"; COL_STUDY <- c(`1` = "#2F6FA6", `2` = "#D08C3B")
OUTCOME_LABELS <- c(dementia = "All-cause dementia", AD = "Alzheimer's disease")
STUDY_LABELS <- c(`1` = "ERD study 1", `2` = "ERD study 2")

theme_figure <- function() theme_classic(base_size = 7) +
  theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "none",
        axis.line = element_line(linewidth = 0.3), axis.ticks = element_line(linewidth = 0.3))
format_ci <- function(x, l, u, digits = 2) sprintf(paste0("%.", digits, "f (%.", digits, "f to %.", digits, "f)"), x, l, u)
format_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

# Forest panel: one row per label; estimate with 95% CI; filled when P < 0.05; log scale for ratios
forest_panel <- function(d, label, est, lo, hi, p, ref = 1, log_scale = TRUE, xlab = "Hazard ratio (95% CI)",
                         colour = COL_LOSS) {
  d <- as.data.frame(d); d$row <- factor(d[[label]], rev(unique(d[[label]])))
  d$fill <- ifelse(d[[p]] < 0.05, colour, COL_STABLE)
  g <- ggplot(d, aes(x = .data[[est]], y = row)) +
    geom_vline(xintercept = ref, linetype = "dashed", linewidth = 0.3, colour = "grey50") +
    geom_errorbarh(aes(xmin = .data[[lo]], xmax = .data[[hi]]), height = 0, linewidth = 0.4) +
    geom_point(aes(colour = fill), shape = 15, size = 1.8) + scale_colour_identity() +
    labs(x = xlab, y = NULL) + theme_figure()
  if (log_scale) g + scale_x_log10() else g
}
# Text column aligned with a forest panel
text_panel <- function(d, label, text, title) {
  d <- as.data.frame(d); d$row <- factor(d[[label]], rev(unique(d[[label]])))
  ggplot(d, aes(x = 0, y = row, label = .data[[text]])) + geom_text(size = 2.2, hjust = 0) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + labs(title = title, x = NULL, y = NULL) +
    theme_void(base_size = 7) + theme(plot.title = element_text(size = 6.5, face = "bold"))
}
save_figure <- function(plot, name, width_mm, height_mm) {
  dir.create(FIGURES_DIR, showWarnings = FALSE)
  ggsave(file.path(FIGURES_DIR, paste0(name, ".pdf")), plot, width = width_mm, height = height_mm, units = "mm")
}
