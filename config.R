# =============================================================================
# config.R -- paths and analysis constants for the example code
#
# Every other script starts with source("config.R"), so this is the only file
# that needs editing to run the code in a new location. All paths are relative
# to the package root; nothing here points outside it.
#
# Run all scripts with the package root as the working directory, e.g.
#   cd BaselineAdjustment_ExampleCode
#   Rscript simulation/01_simulate_one_setting.R 2000 0.1 0 0.25
# =============================================================================

if (!file.exists("config.R")) {
  stop("config.R not found in the working directory. Run the scripts from the ",
       "package root (the directory that contains config.R).", call. = FALSE)
}

EXAMPLE_ROOT <- normalizePath(getwd(), winslash = "/")

# --- Directories -------------------------------------------------------------
# results/ intermediate and final numeric output
# figures/ manuscript and supplementary figures
RESULTS_DIR     <- file.path(EXAMPLE_ROOT, "results")
FIGURE_DIR      <- file.path(EXAMPLE_ROOT, "figures")

# Simulation: one .Rdata per parameter setting -> partitioned .csv -> one summary
SIM_RAW_DIR     <- file.path(RESULTS_DIR, "simulation", "raw")
SIM_PART_DIR    <- file.path(RESULTS_DIR, "simulation", "partitioned")
SIM_SUMMARY_FILE <- file.path(RESULTS_DIR, "simulation", "summary_metrics.Rdata")

# Real data
REAL_DATA_RESULTS_DIR <- file.path(RESULTS_DIR, "real_data")

# Analysis dataset for real_data/07_table3_rs7412.R (not distributed). Set to
# the path of a .csv with the columns listed in that script's header.
INPUT_FILE <- NULL

# Stage-1 covariates for the real-data analysis, as model terms. Wrap
# categorical variables in factor(). The defaults follow Methods 3.3: age, sex,
# prior lipid-lowering therapy, early acute coronary syndrome (ACS) trial
# treatment, high-risk ACS diagnosis and the top five ancestry principal
# components. Rename them to match the columns of your input file.
COVARIATES <- c("age", "factor(sex)", "factor(prior_llt)", "factor(early_acs_tx)",
                "factor(high_risk_acs)", "PC1", "PC2", "PC3", "PC4", "PC5")

ensure_dir <- function(path) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

# --- Simulation design (Methods 3.2) -----------------------------------------
SAMPLE_SIZES  <- c(2000, 5000, 7500, 10000)
BETA_G0_GRID  <- c(-0.6, -0.3, -0.1, 0, 0.01, 0.025, 0.05, 0.1, 0.3, 0.6)
BETA_Y0_GRID  <- c(-0.5, -0.25, -0.1, 0, 0.1, 0.25, 0.5)
BETA_G_GRID   <- c(0, 0.1, 0.25, 0.5)

MAF           <- 0.1      # minor allele frequency of the simulated variant
BETA_X        <- -0.002   # effect of the continuous covariate X on CFB
SIM_SEED      <- 2026

# Replicates per parameter setting. The manuscript used 1e6. Override with the
# EXAMPLE_NSIM environment variable for a fast end-to-end check, e.g.
#   EXAMPLE_NSIM=200 Rscript simulation/01_simulate_one_setting.R 2000 0.1 0 0.25
N_REPLICATES  <- as.numeric(Sys.getenv("EXAMPLE_NSIM", unset = "1e6"))
if (is.na(N_REPLICATES) || N_REPLICATES < 1) {
  stop("EXAMPLE_NSIM must be a number >= 1, got: '",
       Sys.getenv("EXAMPLE_NSIM"), "'", call. = FALSE)
}

# --- Evaluation thresholds ---------------------------------------------------
ALPHA_NOMINAL     <- 1e-4  # nominal significance level for type I error / power
INFLATION_CUTOFF  <- 0.10  # relative type I error excess that greys out a cell

# --- Shared figure conventions ----------------------------------------------
# Defined once here so the type I error, power and bias figures cannot drift
# apart in their row labels or panel strips.
LAB_ADJ     <- "Baseline adjusted"
LAB_UNADJ   <- "Baseline unadjusted"
LAB_UNADJ_M <- "Baseline unadjusted,\nT1E-controlled settings only"

SS_LEVELS <- SAMPLE_SIZES
SS_LABELS <- paste0("N=", SAMPLE_SIZES)

# "white" avoids an alpha channel in the TIFFs, which some journals reject.
FIG_BG   <- "white"
FIG_DPI  <- 600
