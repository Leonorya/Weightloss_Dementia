# Figure 4: weight loss, plasma biomarkers and brain structure in UK Biobank.
source("plotting/plot_utils.R")
suppressPackageStartupMessages({library(ggseg)})
res <- read_result("figure4", "results.rds")

# ---------------- Panel a: plasma biomarkers per 5% weight loss (FDR-adjusted P) ----------------
p_a <- forest_panel(res$biomarkers[exposure == "linear"], "outcome", "estimate", "lower", "upper", "p_fdr", ref = 0,
                    log_scale = FALSE, xlab = "Difference per 5% weight loss (%)")

# ---------------- Panel b: hippocampal volume and AD-signature cortical thickness ----------------
s <- res$structure[exposure == "linear"][, label := paste(sample, outcome, sep = " | ")]
p_b <- forest_panel(s, "label", "estimate", "lower", "upper", "p", ref = 0, log_scale = FALSE,
                    xlab = "Difference per 5% weight loss (SD)")

# ---------------- Panel c: regional volumes smaller with greater weight loss ----------------
# Colour: -log10 P of regions with smaller volumes and P < 0.05; labels in the manuscript mark FDR-adjusted P < 0.05.
# Region names in data/ukb_brain.csv follow the labels of the ggseg dk and aseg atlases.
r <- res$regional[exposure == "linear"]
r[, `:=`(region = sub("^volume_(.*)_(left|right)$", "\\1", outcome), hemi = sub(".*_", "", outcome),
         logp = fifelse(estimate < 0 & p < 0.05, -log10(p), NA_real_))]
map <- function(atlas) ggplot(r) + geom_brain(atlas = atlas, aes(fill = logp), colour = "grey70", linewidth = 0.1) +
  scale_fill_gradient(low = "#F7B7A3", high = "#861C26", na.value = "#F3ECE5", name = "-log10 P") + theme_void(base_size = 7)
p_c <- map(dk) / map(aseg)

figure <- (p_a | p_b) / p_c + plot_annotation(tag_levels = "a")
save_figure(figure, "Figure4", 183, 170)
