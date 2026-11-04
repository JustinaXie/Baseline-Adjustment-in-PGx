# =============================================================================
# 03_partition_by_setting.R
#
# Reorganises the per-setting .Rdata files written by 01_simulate_one_setting.R
# into .csv files grouped by (sample size, beta_Y0). The parameter values are
# recovered from each file name and stored as columns.
#
# This step keeps 04_summarize_to_metrics.R within memory limits. The full grid
# holds 1,120 settings x 1e6 replicates and cannot be loaded at once; one
# (sample size, beta_Y0) group can.
#
# Input:  results/simulation/raw/*.Rdata
# Output: results/simulation/partitioned/SS_<n>__betaY0_<value>.csv
#
# Usage:
#   Rscript simulation/03_partition_by_setting.R
# =============================================================================

source("config.R")

library(data.table)
library(stringr)

ensure_dir(SIM_PART_DIR)

files <- list.files(SIM_RAW_DIR, pattern = "\\.Rdata$", full.names = TRUE)
if (length(files) == 0) {
  stop("No .Rdata files in ", SIM_RAW_DIR,
       ". Run simulation/01_simulate_one_setting.R first.", call. = FALSE)
}
message("Partitioning ", length(files), " setting(s) from ", SIM_RAW_DIR)

# Output is appended to, so clear any results from an earlier run first --
# otherwise replicates would be double counted.
old <- list.files(SIM_PART_DIR, pattern = "\\.csv$", full.names = TRUE)
if (length(old) > 0) {
  message("Removing ", length(old), " .csv file(s) from a previous run")
  file.remove(old)
}

# Extract a numeric field from a file name, e.g. get_num(fn, "betaY0_([-0-9.]+)")
get_num <- function(x, pattern) {
  m <- str_match(x, pattern)[, 2]
  if (is.na(m)) return(NA_real_)
  as.numeric(m)
}

# Tracks which output files already have a header written
written <- new.env(parent = emptyenv())

for (f in files) {
  e <- new.env(parent = emptyenv())
  load(f, envir = e)

  df_name <- names(e)[vapply(e, is.data.frame, logical(1))][1]
  if (is.na(df_name) || length(df_name) == 0) next

  dt <- as.data.table(e[[df_name]])
  fn <- basename(f)

  # "betaG_" matches only the third field: "betaG0_" is followed by a digit
  betaG0 <- get_num(fn, "betaG0_([-0-9.]+)")
  betaY0 <- get_num(fn, "betaY0_([-0-9.]+)")
  betaG  <- get_num(fn, "betaG_([-0-9.]+)")
  n      <- get_num(fn, "samplesize_([0-9]+)")

  dt[, `:=`(betaG0 = betaG0, betaY0 = betaY0, betaG = betaG, SampleSize = n)]

  keys <- unique(dt[, .(SampleSize, betaY0)])

  for (j in seq_len(nrow(keys))) {
    ss <- keys$SampleSize[j]
    y0 <- keys$betaY0[j]

    # Keep "-" and "." out of the file name: -0.25 becomes m0p25
    y0_str <- format(y0, scientific = FALSE, trim = TRUE)
    y0_str <- gsub("-", "m", y0_str)
    y0_str <- gsub("\\.", "p", y0_str)

    out_f <- file.path(SIM_PART_DIR, paste0("SS_", ss, "__betaY0_", y0_str, ".csv"))
    sub   <- dt[SampleSize == ss & betaY0 == y0]

    if (!exists(out_f, envir = written, inherits = FALSE)) {
      fwrite(sub, out_f)
      assign(out_f, TRUE, envir = written)
    } else {
      fwrite(sub, out_f, append = TRUE, col.names = FALSE)
    }
  }

  rm(dt, e)
  gc()
}

message("Wrote ", length(ls(written)), " partition file(s) to ", SIM_PART_DIR)
message("Next step: simulation/04_summarize_to_metrics.R")
