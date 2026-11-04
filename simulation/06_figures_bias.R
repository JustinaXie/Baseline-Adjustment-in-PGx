# =============================================================================
# 06_figures_bias.R
#
# Draws the effect size bias heatmaps, one per true beta_GC:
#
#   Figure 5                 bias at beta_GC = 0     (the null)
#   Supplementary Figure 3   bias at beta_GC = 0.1
#   Supplementary Figure 4   bias at beta_GC = 0.25
#   Supplementary Figure 5   bias at beta_GC = 0.5
#
# Bias is the mean estimated genotype effect minus the true beta_G, plotted as
# filled contours over the beta_G0 x beta_Y0 grid, for the baseline-adjusted
# model (top row) and the baseline-unadjusted model (bottom row).
#
# Input:  results/simulation/summary_metrics.Rdata
# Output: figures/
#
# Usage:
#   Rscript simulation/06_figures_bias.R
# =============================================================================

source("config.R")

library(dplyr)
library(ggplot2)
library(RColorBrewer)

if (!file.exists(SIM_SUMMARY_FILE)) {
  stop("Summary file not found: ", SIM_SUMMARY_FILE,
       ". Run simulation/04_summarize_to_metrics.R first.", call. = FALSE)
}
load(SIM_SUMMARY_FILE)   # beta_summary, T1E, power_by_betaG

ensure_dir(FIGURE_DIR)

# Manuscript figure number for each beta_GC value
BIAS_FIG_LABEL <- c("0" = "Fig5", "0.1" = "SuppFig3",
                    "0.25" = "SuppFig4", "0.5" = "SuppFig5")

# -----------------------------------------------------------------------------
# Legend labels: print both ends of each contour bin with 2 decimals
# -----------------------------------------------------------------------------
two_dec_range_labels <- function(lv) {
  sapply(lv, function(x) {
    nums  <- gsub("\\[|\\]|\\(|\\)", "", x)
    parts <- strsplit(nums, ",")[[1]]
    sprintf("(%.2f, %.2f]", as.numeric(parts[1]), as.numeric(parts[2]))
  })
}

# -----------------------------------------------------------------------------
# Bias of the genotype effect estimate, for one true beta_G
# -----------------------------------------------------------------------------
beta_summary$ymin <- beta_summary$Mean - 1.96 * beta_summary$SE
beta_summary$ymax <- beta_summary$Mean + 1.96 * beta_summary$SE

make_bias_df <- function(value) {
  beta_summary %>%
    filter(betaG == value) %>%
    mutate(
      biasG_raw     = Mean - betaG,
      bias_ymin_raw = ymin - betaG,
      bias_ymax_raw = ymax - betaG,
      # relative bias is undefined at the null
      relbiasG_raw     = ifelse(betaG == 0, NA_real_, (Mean - betaG) / betaG),
      relbias_ymin_raw = ifelse(betaG == 0, NA_real_, (ymin - betaG) / betaG),
      relbias_ymax_raw = ifelse(betaG == 0, NA_real_, (ymax - betaG) / betaG)
    ) %>%
    group_by(SampleSize, betaY0, betaG0, Model) %>%
    summarise(
      biasG        = round(mean(biasG_raw), 2),
      bias_ymin    = round(mean(bias_ymin_raw), 2),
      bias_ymax    = round(mean(bias_ymax_raw), 2),
      # kept numeric for contouring
      relbiasG     = mean(relbiasG_raw,     na.rm = TRUE),
      relbias_ymin = mean(relbias_ymin_raw, na.rm = TRUE),
      relbias_ymax = mean(relbias_ymax_raw, na.rm = TRUE),
      .groups      = "drop"
    ) %>%
    mutate(
      Model = recode(Model, "Madj" = LAB_ADJ, "Munadj" = LAB_UNADJ),
      # explicit levels, so the adjusted model is the top row regardless of locale
      Model = factor(Model, levels = c(LAB_ADJ, LAB_UNADJ)),
      SampleSize = factor(SampleSize, levels = SS_LEVELS, labels = SS_LABELS)
    )
}

plot_bias <- function(bias_df) {
  ggplot(bias_df, aes(x = betaG0, y = betaY0, z = biasG)) +
    geom_contour_filled(bins = 10) +
    facet_grid(Model ~ SampleSize) +
    scale_y_continuous(breaks = sort(unique(bias_df$betaY0))) +
    scale_fill_brewer(
      name      = "Bias",
      palette   = "RdBu",
      direction = -1,
      labels    = two_dec_range_labels
    ) +
    labs(x = expression(beta[G[0]]), y = expression(beta[Y[0]])) +
    coord_equal() +
    theme_bw() +
    theme(panel.grid = element_blank())
}

for (value in sort(unique(beta_summary$betaG))) {
  tag   <- as.character(value)
  label <- if (tag %in% names(BIAS_FIG_LABEL)) BIAS_FIG_LABEL[[tag]] else "Bias"

  p <- plot_bias(make_bias_df(value))

  out_file <- file.path(FIGURE_DIR, paste0(label, "_Bias_betaGC_", tag, ".tiff"))
  ggsave(out_file, p,
         dpi = FIG_DPI, compression = "lzw",
         width = 10, height = 8, units = "in", bg = FIG_BG)
  message("Wrote ", out_file)
}
