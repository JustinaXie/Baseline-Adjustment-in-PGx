# =============================================================================
# 02_submit_all_settings.R
# This is an example for parallel computing on HPC. All computations were 
# performed on a virtual machine in an institutional high-performance computing 
# environment (virtual CPUs on an Intel Xeon Gold 6240 2.60 GHz processor 
# and 62 GB RAM, 64-bit Linux). 
# please refer to core functions in 01_simulate_one_setting.R if you don't need 
# to set multiple settings.
# Submits one 01_simulate_one_setting.R job per cell of the parameter grid:
#   sample size x beta_G0 x beta_G x beta_Y0
# as defined in config.R. With the grid in the manuscript this is
# 4 x 10 x 4 x 7 = 1,120 jobs, each running the configured number of replicates.
#
# The scheduler call below is a TEMPLATE. It follows the SGE-style syntax used
# for the manuscript analyses; the queue names, resource flags and submission
# command are site-specific and must be adapted to the cluster in use (e.g.
# sbatch on Slurm). Jobs were given 16G of memory.
#
# DRY_RUN = TRUE (the default) prints the commands without submitting anything.
# Set it to FALSE, or pass --submit, once the template matches your scheduler.
#
# Usage:
#   Rscript simulation/02_submit_all_settings.R            # print only
#   Rscript simulation/02_submit_all_settings.R --submit   # actually submit
# =============================================================================

source("config.R")

DRY_RUN <- !("--submit" %in% commandArgs(trailingOnly = TRUE))

# --- Scheduler template (edit for your site) ---------------------------------
# Add your own queue/project flags as needed.
SUBMIT_PREFIX <- paste(
  "qsub",
  "-cwd",                 # run in the current working directory
  "-V",                   # pass the current environment to the job
  "-l mem_free=16G",
  "-l h_vmem=16G",
  "-b y"
)

WORKER_SCRIPT <- file.path("simulation", "01_simulate_one_setting.R")

if (DRY_RUN) {
  message("DRY RUN: printing commands only. Re-run with --submit to submit.\n")
}

n_jobs <- 0L
for (n in SAMPLE_SIZES) {
  for (g0 in BETA_G0_GRID) {
    for (g in BETA_G_GRID) {
      for (y0 in BETA_Y0_GRID) {

        r_command    <- paste("Rscript", WORKER_SCRIPT, n, g0, g, y0)
        full_command <- paste(SUBMIT_PREFIX, r_command)

        if (DRY_RUN) {
          cat(full_command, "\n")
        } else {
          system(full_command)
        }
        n_jobs <- n_jobs + 1L
      }
    }
  }
}

message(sprintf("\n%s %d jobs.", if (DRY_RUN) "Would submit" else "Submitted", n_jobs))
message("Next step: simulation/03_partition_by_setting.R")
