# =============================================================================
# 05_figures_t1e_power.R
#
# Draws the type I error and power heatmaps:
#
#   Figure 3                 type I error, log10(T1E / alpha)
#   Figure 4                 power at beta_GC = 0.1   (3 rows, see below)
#   Supplementary Figure 1   power at beta_GC = 0.25
#   Supplementary Figure 2   power at beta_GC = 0.5
#
# The power figures have three rows: the baseline-adjusted model, the
# baseline-unadjusted model, and the baseline-unadjusted model again with the
# grid points whose type I error exceeds the nominal level by more than
# INFLATION_CUTOFF shown in grey. Grey has no legend key by design; it is
# defined in the figure caption.
#
# Input:  results/simulation/summary_metrics.Rdata
# Output: figures/
#
# Usage:
#   Rscript simulation/05_figures_t1e_power.R
# =============================================================================

source("config.R")

library(dplyr)
library(ggplot2)
library(RColorBrewer)
library(scales)

if (!file.exists(SIM_SUMMARY_FILE)) {
  stop("Summary file not found: ", SIM_SUMMARY_FILE,
       ". Run simulation/04_summarize_to_metrics.R first.", call. = FALSE)
}
load(SIM_SUMMARY_FILE)   # beta_summary, T1E, power_by_betaG

ensure_dir(FIGURE_DIR)

# Manuscript figure number for each beta_GC value
POWER_FIG_LABEL <- c("0.1" = "Fig4", "0.25" = "SuppFig1", "0.5" = "SuppFig2")

# -----------------------------------------------------------------------------
# Shared recoding: model codes to row labels, sample size to panel strips
# -----------------------------------------------------------------------------
recode_common <- function(df) {
  df %>%
    mutate(
      Model = recode(Model, "Madj" = LAB_ADJ, "Munadj" = LAB_UNADJ),
      Model = factor(Model, levels = c(LAB_ADJ, LAB_UNADJ)),
      SampleSize = factor(SampleSize, levels = SS_LEVELS, labels = SS_LABELS)
    )
}

theme_heat <- function() {
  theme_bw() +
    theme(
      panel.grid   = element_blank(),
      axis.text.x  = element_text(angle = 45, hjust = 1),
      axis.text.y  = element_text(angle = 45, hjust = 1),
      strip.text.y = element_text(size = rel(0.85))  # room for the 2-line row 3
    )
}

# =============================================================================
# Figure 3 -- type I error on the log10(T1E / alpha) scale
# =============================================================================
t1e_plot <- T1E %>%
  recode_common() %>%
  mutate(
    z   = log10(T1E / ALPHA_NOMINAL),
    x_f = factor(betaG0, levels = sort(unique(betaG0))),
    y_f = factor(betaY0, levels = sort(unique(betaY0)))
  )

defl_limit <- -1.2   # lower log10 bound (stronger deflation)
infl_limit <-  0.8   # upper log10 bound (compresses extreme inflation)

# Diverging blue -> white -> red, with the lightest tones dropped so that zero
# is the only white
blues      <- brewer.pal(9, "Blues")[3:9]
reds       <- brewer.pal(9, "Reds")[3:9]
div_colors <- c(rev(blues), "white", reds)

alpha_expo <- floor(log10(ALPHA_NOMINAL))
alpha_mant <- signif(ALPHA_NOMINAL / 10^alpha_expo, 3)
legend_lab <- bquote(
  atop(log[10](T1E / alpha),
       alpha == .(alpha_mant) %*% 10^.(alpha_expo))
)

fig_t1e <- ggplot(t1e_plot, aes(x = x_f, y = y_f, fill = z)) +
  geom_tile() +
  facet_grid(Model ~ SampleSize) +
  scale_fill_gradientn(
    colours = div_colors,
    values  = scales::rescale(c(defl_limit, 0, infl_limit)),
    limits  = c(defl_limit, infl_limit),
    oob     = squish,
    name    = legend_lab
  ) +
  labs(x = expression(beta[G[0]]), y = expression(beta[Y[0]])) +
  theme_heat()

t1e_file <- file.path(FIGURE_DIR, "Fig3_TypeIerror_logscale.tiff")
ggsave(t1e_file, fig_t1e,
       dpi = FIG_DPI, compression = "lzw",
       width = 10, height = 6, units = "in", bg = FIG_BG)
message("Wrote ", t1e_file)

# =============================================================================
# Figure 4 and Supplementary Figures 1-2 -- power
# =============================================================================

# Type I error inflation flag, on the same keys as the power tables
t1e_infl <- T1E %>%
  recode_common() %>%
  mutate(inflated = ((T1E - ALPHA_NOMINAL) / ALPHA_NOMINAL) > INFLATION_CUTOFF) %>%
  select(Model, SampleSize, betaG0, betaY0, inflated)

# Row 1 adjusted, row 2 unadjusted, row 3 unadjusted with inflated cells blanked
make_merged_df <- function(power_df) {
  d <- power_df %>%
    recode_common() %>%
    left_join(t1e_infl, by = c("Model", "SampleSize", "betaG0", "betaY0")) %>%
    mutate(
      inflated = ifelse(is.na(inflated), FALSE, inflated),
      betaG0_f = factor(betaG0, levels = sort(unique(betaG0))),
      betaY0_f = factor(betaY0, levels = sort(unique(betaY0)))
    )

  bind_rows(
    d %>% filter(Model == LAB_ADJ)   %>% mutate(Row = LAB_ADJ,   fill_val = Power),
    d %>% filter(Model == LAB_UNADJ) %>% mutate(Row = LAB_UNADJ, fill_val = Power),
    d %>% filter(Model == LAB_UNADJ) %>% mutate(Row = LAB_UNADJ_M,
                                                fill_val = ifelse(inflated, NA_real_, Power))
  ) %>%
    mutate(Row = factor(Row, levels = c(LAB_ADJ, LAB_UNADJ, LAB_UNADJ_M)))
}

plot_power_merged <- function(merged_df) {
  # Grey tiles belong to row 3 only, drawn after the power tiles so they sit on top
  grey_df <- merged_df %>% filter(Row == LAB_UNADJ_M, inflated)

  ggplot(merged_df, aes(x = betaG0_f, y = betaY0_f)) +
    geom_tile(aes(fill = fill_val)) +
    geom_tile(data = grey_df, fill = "grey85") +
    facet_grid(Row ~ SampleSize) +
    scale_fill_distiller(
      name      = "Power",
      palette   = "Reds",
      limits    = c(0, 1),
      direction = 1,
      na.value  = "white"
    ) +
    labs(x = expression(beta[G[0]]), y = expression(beta[Y[0]])) +
    theme_heat()
}

for (tag in names(power_by_betaG)) {
  label <- if (tag %in% names(POWER_FIG_LABEL)) POWER_FIG_LABEL[[tag]] else "Power"
  p <- plot_power_merged(make_merged_df(power_by_betaG[[tag]]))

  out_file <- file.path(FIGURE_DIR, paste0(label, "_Power_betaGC_", tag, ".tiff"))
  ggsave(out_file, p,
         dpi = FIG_DPI, compression = "lzw",
         # 3 rows, plus a wider right strip for the two-line row-3 label
         width = 10.5, height = 8.5, units = "in", bg = FIG_BG)
  message("Wrote ", out_file)
}
