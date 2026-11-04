# =============================================================================
# 04_summarize_to_metrics.R
#
# Collapses the partitioned replicate-level results into the three small tables
# the figures are drawn from:
#
#   beta_summary    mean and SD of the genotype effect size estimate, per grid
#                   point and model -> bias figures (06)
#   T1E             empirical type I error at alpha, from the beta_G = 0 cells
#                   -> type I error figure (05)
#   power_by_betaG  empirical power at alpha, one table per non-zero beta_G
#                   -> power figures (05)
#
# Empirical type I error and power are both the proportion of replicates with
# p < ALPHA_NOMINAL; they differ only in whether the truth is beta_G = 0.
#
# Input:  results/simulation/partitioned/*.csv
# Output: results/simulation/summary_metrics.Rdata
#
# Usage:
#   Rscript simulation/04_summarize_to_metrics.R
# =============================================================================

source("config.R")

library(data.table)
library(dplyr)
library(tidyr)

files <- list.files(SIM_PART_DIR, pattern = "\\.csv$", full.names = TRUE)
if (length(files) == 0) {
  stop("No .csv files in ", SIM_PART_DIR,
       ". Run simulation/03_partition_by_setting.R first.", call. = FALSE)
}
message("Summarizing ", length(files), " partition file(s)")

beta_summary_list <- list()
t1e_list          <- list()
# One accumulator per non-zero beta_G, keyed by its value as a string
power_lists       <- setNames(vector("list", length(BETA_G_GRID[BETA_G_GRID != 0])),
                              as.character(BETA_G_GRID[BETA_G_GRID != 0]))

# Proportion of replicates reaching significance, per grid point and model
rate_by_grid_point <- function(dt, value_name) {
  dt %>%
    as_tibble() %>%
    group_by(betaG0, betaY0, SampleSize) %>%
    summarise(
      Madj   = mean(pval_Madj   < ALPHA_NOMINAL),
      Munadj = mean(pval_Munadj < ALPHA_NOMINAL),
      .groups = "drop"
    ) %>%
    pivot_longer(c(Madj, Munadj), names_to = "Model", values_to = value_name)
}

for (f in files) {
  message("  ", basename(f))
  DT <- fread(f)

  # --- Effect size estimates, all beta_G values ---
  beta_summary_list[[length(beta_summary_list) + 1]] <- DT %>%
    as_tibble() %>%
    group_by(betaG0, betaY0, betaG, SampleSize) %>%
    summarise(
      Mean_Madj   = mean(beta_Madj,   na.rm = TRUE),
      Mean_Munadj = mean(beta_Munadj, na.rm = TRUE),
      SD_Madj     = sd(beta_Madj,     na.rm = TRUE),
      SD_Munadj   = sd(beta_Munadj,   na.rm = TRUE),
      n = n(),
      .groups = "drop"
    ) %>%
    pivot_longer(
      c(Mean_Madj, Mean_Munadj, SD_Madj, SD_Munadj),
      names_to     = c(".value", "Model"),
      names_pattern = "(Mean|SD)_(.*)"
    ) %>%
    mutate(SE = SD / sqrt(n))

  # --- Type I error, beta_G = 0 ---
  DT0 <- DT[betaG == 0]
  if (nrow(DT0) > 0) {
    t1e_list[[length(t1e_list) + 1]] <- rate_by_grid_point(DT0, "T1E")
  }

  # --- Power, each non-zero beta_G ---
  for (value in names(power_lists)) {
    DTg <- DT[betaG == as.numeric(value)]
    if (nrow(DTg) > 0) {
      power_lists[[value]][[length(power_lists[[value]]) + 1]] <-
        rate_by_grid_point(DTg, "Power")
    }
  }

  rm(DT, DT0)
  gc()
}

beta_summary   <- bind_rows(beta_summary_list)
T1E            <- bind_rows(t1e_list)
power_by_betaG <- lapply(power_lists, bind_rows)

ensure_dir(dirname(SIM_SUMMARY_FILE))
save(beta_summary, T1E, power_by_betaG, file = SIM_SUMMARY_FILE)

message("Wrote ", SIM_SUMMARY_FILE)
message("  beta_summary:   ", nrow(beta_summary), " rows")
message("  T1E:            ", nrow(T1E), " rows")
message("  power_by_betaG: beta_G = ", paste(names(power_by_betaG), collapse = ", "))
message("Next steps: simulation/05_figures_t1e_power.R and 06_figures_bias.R")
