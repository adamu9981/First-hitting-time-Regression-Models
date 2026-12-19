# ==============================================================================
# Common setup: packages, run settings, output folders, logging, parallel helper
# Sourced at the top of every script in scripts/.
# ==============================================================================

for (pkg in c("survival", "penalized", "smcure")) {
  if (!requireNamespace(pkg, quietly = TRUE)) install.packages(pkg)
}
suppressPackageStartupMessages({
  library(survival)
  library(penalized)
  library(smcure)
  library(parallel)
})

source("R/fht_core.R")
source("R/fht_learners.R")

# ---- Run settings -------------------------------------------------------------
# The manuscript uses R_SIM = 1000 and R_CV = 20. Set the environment variable
# FHT_QUICK=1 for a fast smoke test (results will then NOT match the paper).
QUICK  <- identical(Sys.getenv("FHT_QUICK"), "1")
R_SIM  <- if (QUICK) 50L else 1000L   # Monte Carlo replicates per simulation cell
R_CV   <- if (QUICK) 2L  else 20L     # repetitions of stratified 5-fold CV (NKI)
B_BOOT <- 2000L                       # paired bootstrap resamples (E1684 IBS)
N_CORES <- max(1L, parallel::detectCores(logical = FALSE) - 1L)
# Every simulated data set and every CV repetition sets its own seed, so the
# results do not depend on the number of cores.

dir.create("results", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

# ---- Logging: console output is also written to results/log_<name>.txt -------
log_open <- function(name) {
  sink(file.path("results", paste0("log_", name, ".txt")), split = TRUE)
  cat(sprintf("== %s | %s | R %s | cores = %d | R_SIM = %d | R_CV = %d%s ==\n\n",
              name, format(Sys.time(), "%Y-%m-%d %H:%M"), getRversion(),
              N_CORES, R_SIM, R_CV, if (QUICK) " | QUICK MODE" else ""))
}
log_close <- function() {
  cat("\n")
  print(sessionInfo())
  sink()
}

# ---- Parallel cluster with the project functions loaded on every worker -------
start_cluster <- function(n = N_CORES) {
  cl <- makeCluster(n)
  clusterCall(cl, function(root) {
    setwd(root)
    suppressPackageStartupMessages({ library(survival); library(penalized) })
    source("R/fht_core.R")
    source("R/fht_learners.R")
    NULL
  }, getwd())
  cl
}
