# =============================================================================
# 01_simulate_one_setting.R
#
# Simulates one cell of the parameter grid described in Methods 3.2 and records,
# for every replicate, the genotype p-value and effect size estimate from the
# baseline-adjusted and baseline-unadjusted models.
#
# One job per parameter setting; 02_submit_all_settings.R submits the full grid.
#
# Usage:
#   Rscript simulation/01_simulate_one_setting.R <n> <beta_G0> <beta_G> <beta_Y0>
#
# Data-generating mechanism (mediator structure, Figure 1A):
#   ln Y0 = 2 + beta_G0 * G + e0
#   ln Y1 = ln Y0 + beta_Y0 * ln Y0 + beta_G * G + beta_X * X + e1
#   CFB   = ln Y1 - ln Y0
# with G ~ Binomial(2, MAF), X ~ Uniform(30, 100), e0, e1 ~ N(0, 1).
#
# Output: one .Rdata per setting in results/simulation/raw/, holding a data
# frame of p-values and effect size estimates with one row per replicate.
# =============================================================================

source("config.R")

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 4) {
  stop("Expected 4 arguments: <n> <beta_G0> <beta_G> <beta_Y0>", call. = FALSE)
}
n       <- as.integer(args[1])
beta_G0 <- as.numeric(args[2])
beta_G  <- as.numeric(args[3])
beta_Y0 <- as.numeric(args[4])

nsim <- N_REPLICATES
PROGRESS_EVERY <- 1e5

ensure_dir(SIM_RAW_DIR)

message(sprintf(
  "Simulating: n = %d, beta_G0 = %s, beta_Y0 = %s, beta_G = %s, replicates = %s",
  n, beta_G0, beta_Y0, beta_G, format(nsim, scientific = FALSE)))

# Storage: one entry per replicate, for each of the two models
pval_Madj   <- numeric(nsim)
pval_Munadj <- numeric(nsim)
beta_Madj   <- numeric(nsim)
beta_Munadj <- numeric(nsim)

# Seed set once outside the loop, so replicates within a setting are independent
set.seed(SIM_SEED)

for (i in 1:nsim) {
  if (i %% PROGRESS_EVERY == 0) message("  replicate ", i)

  g  <- rbinom(n, 2, MAF)
  x  <- runif(n, 30, 100)
  e0 <- rnorm(n)
  e1 <- rnorm(n)

  # Baseline and post-treatment values on the log scale
  ly0    <- 2 + beta_G0 * g + e0
  ly1    <- ly0 + beta_Y0 * ly0 + beta_G * g + BETA_X * x + e1
  logCFB <- ly1 - ly0

  # Both models are fitted in two stages: regress CFB on the covariates, then
  # test the genotype against the stage-1 residuals. The two differ only in
  # whether baseline (ly0) is among the stage-1 covariates.

  # Madj: baseline-adjusted
  res_adj <- resid(lm(logCFB ~ ly0 + x))
  fit_adj <- lm(res_adj ~ g)
  pval_Madj[i] <- summary(fit_adj)$coef["g", "Pr(>|t|)"]
  beta_Madj[i] <- coef(fit_adj)["g"]

  # Munadj: baseline-unadjusted
  res_unadj <- resid(lm(logCFB ~ x))
  fit_unadj <- lm(res_unadj ~ g)
  pval_Munadj[i] <- summary(fit_unadj)$coef["g", "Pr(>|t|)"]
  beta_Munadj[i] <- coef(fit_unadj)["g"]
}

output <- data.frame(pval_Madj, beta_Madj, pval_Munadj, beta_Munadj)

outfile <- file.path(
  SIM_RAW_DIR,
  paste0("pvals_betaG0_", beta_G0,
         "_betaY0_", beta_Y0,
         "_betaG_", beta_G,
         "_samplesize_", n, ".Rdata"))

save(output, file = outfile)
message("Wrote ", outfile)
