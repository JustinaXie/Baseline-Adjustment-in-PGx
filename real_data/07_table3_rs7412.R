# =============================================================================
# 07_table3_rs7412.R
#
# Table 3: the association of one variant (rs7412, APOE) with change from
# baseline, estimated in each treatment arm under three outcome scalings, using
# the baseline-adjusted and the baseline-unadjusted model.
#
# Per arm and scaling, four quantities are estimated, matching the columns of
# Table 3:
#
#   beta_G0   genotype effect on baseline
#             (baseline ~ G + covariates)
#   beta_Y0   dependence of change from baseline on baseline
#             (coefficient on baseline in the adjusted stage-1 model)
#   beta_GC   conditional genetic effect, baseline-ADJUSTED model
#   beta_GT   total genetic effect, baseline-UNADJUSTED model
#
# Both models are two-stage: regress the outcome on the covariates, then test
# the genotype against the stage-1 residuals. They differ only in whether
# baseline is among the stage-1 covariates.
#
# Scalings:
#   raw          outcome and baseline on their analysis scale
#   scaled       both standardised to mean 0, SD 1
#   scaled_inv   standardised, then a rank-based inverse normal transform (INV)
#                applied to the stage-1 residuals before the genotype test
#
# Input: INPUT_FILE (set in config.R), a .csv with one row per participant in
# the analysis set. Any exclusions are applied before this script is run.
# Required columns:
#
#   arm        treatment arm; each arm is analysed separately
#   g          genotype dosage, 0/1/2 copies of the effect allele
#   baseline   baseline outcome on the analysis scale (log LDL-C in the paper)
#   cfb        change from baseline (log fold change in the paper)
#   plus every variable named in COVARIATES (config.R)
#
# Output: results/real_data/table3_rs7412.csv
#
# Usage:
#   Rscript real_data/07_table3_rs7412.R
# =============================================================================

source("config.R")

SNP <- "rs7412"

ensure_dir(REAL_DATA_RESULTS_DIR)

# -----------------------------------------------------------------------------
# Rank-based inverse normal transform
# -----------------------------------------------------------------------------
inv_normal_transform <- function(x) {
  out <- rep(NA_real_, length(x))
  obs <- which(!is.na(x))
  if (length(obs) >= 1) {
    out[obs] <- qnorm((rank(x[obs]) - 0.5) / length(obs))
  }
  out
}

# -----------------------------------------------------------------------------
# Load and check input
# -----------------------------------------------------------------------------
REQUIRED_COLUMNS <- c("arm", "g", "baseline", "cfb",
                      unique(unlist(lapply(COVARIATES, function(v) all.vars(str2lang(v))))))

if (is.null(INPUT_FILE) || !file.exists(INPUT_FILE)) {
  stop("No input data. Set INPUT_FILE in config.R to a .csv with columns: ",
       paste(REQUIRED_COLUMNS, collapse = ", "), call. = FALSE)
}

data_all <- read.csv(INPUT_FILE, stringsAsFactors = FALSE)

missing_cols <- setdiff(REQUIRED_COLUMNS, names(data_all))
if (length(missing_cols) > 0) {
  stop("Input is missing required columns: ",
       paste(missing_cols, collapse = ", "), call. = FALSE)
}

data_all <- na.omit(data_all[, REQUIRED_COLUMNS])

message("Analysis set: ", nrow(data_all), " participants, arms: ",
        paste(sort(unique(data_all$arm)), collapse = ", "))

# -----------------------------------------------------------------------------
# One arm x one scaling
# -----------------------------------------------------------------------------
estimate_one <- function(d, transform) {

  if (transform %in% c("scaled", "scaled_inv")) {
    d$baseline <- as.numeric(scale(d$baseline))
    d$cfb      <- as.numeric(scale(d$cfb))
  }

  coef_of <- function(fit, term) {
    cf <- summary(fit)$coefficients
    c(estimate = cf[term, 1], pvalue = cf[term, 4])
  }

  # beta_G0: genotype effect on baseline
  fit_baseline <- lm(reformulate(c("g", COVARIATES), response = "baseline"), data = d)
  bG0 <- coef_of(fit_baseline, "g")

  # Baseline-ADJUSTED model. Stage 1 includes baseline, which also yields beta_Y0
  fit_adj_s1 <- lm(reformulate(c(COVARIATES, "baseline"), response = "cfb"), data = d)
  bY0 <- coef_of(fit_adj_s1, "baseline")

  d$resid_adj <- resid(fit_adj_s1)
  if (transform == "scaled_inv") d$resid_adj <- inv_normal_transform(d$resid_adj)
  bGC <- coef_of(lm(resid_adj ~ g, data = d), "g")

  # Baseline-UNADJUSTED model. Stage 1 omits baseline
  fit_unadj_s1 <- lm(reformulate(COVARIATES, response = "cfb"), data = d)
  d$resid_unadj <- resid(fit_unadj_s1)
  if (transform == "scaled_inv") d$resid_unadj <- inv_normal_transform(d$resid_unadj)
  bGT <- coef_of(lm(resid_unadj ~ g, data = d), "g")

  mediated <- bG0[["estimate"]] * bY0[["estimate"]]

  data.frame(
    Transformation  = transform,
    N               = nrow(d),
    betaG0          = bG0[["estimate"]],
    p_betaG0        = bG0[["pvalue"]],
    betaY0          = bY0[["estimate"]],
    p_betaY0        = bY0[["pvalue"]],
    betaG0_x_betaY0 = mediated,
    betaGC          = bGC[["estimate"]],
    p_betaGC        = bGC[["pvalue"]],
    betaGT          = bGT[["estimate"]],
    p_betaGT        = bGT[["pvalue"]],
    # Equation 6 check: beta_GT should equal beta_G0 * beta_Y0 + beta_GC
    betaGT_implied  = mediated + bGC[["estimate"]],
    eq6_difference  = bGT[["estimate"]] - (mediated + bGC[["estimate"]]),
    stringsAsFactors = FALSE
  )
}

# -----------------------------------------------------------------------------
# All arms x all scalings
# -----------------------------------------------------------------------------
results <- do.call(rbind, lapply(sort(unique(data_all$arm)), function(a) {
  d_arm <- data_all[data_all$arm == a, ]
  out <- do.call(rbind, lapply(c("raw", "scaled", "scaled_inv"),
                               function(tr) estimate_one(d_arm, tr)))
  cbind(SNP = SNP, Arm = a, out, stringsAsFactors = FALSE)
}))

out_file <- file.path(REAL_DATA_RESULTS_DIR, "table3_rs7412.csv")
write.csv(results, out_file, row.names = FALSE)

print(format(results, digits = 3))
message("\nWrote ", out_file)
