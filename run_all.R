# ==============================================================================
# Reproduce every table, figure and number in the manuscript.
# Run from the repository folder:   Rscript run_all.R
# For a quick check that everything runs (results will NOT match the paper):
#   FHT_QUICK=1 Rscript run_all.R        (Linux/macOS)
# Each script runs in a fresh R process and writes to results/ and figures/.
# ==============================================================================
scripts <- c("scripts/01_simulation.R",    # Section 3: Tables 1-2, Online Resource 1
             "scripts/02_e1684.R",         # Section 4: Tables 3-4, inputs for Figs 1-2
             "scripts/03_nki_cv.R",        # Section 5: CV of six models, Table 6
             "scripts/04_nki_debin.R",     # Section 5: version (i), complete Table 5
             "scripts/05_nki_followup.R",  # Section 5: risk groups, full-cohort fit
             "scripts/06_figures.R")       # Figures 1-3

rscript <- file.path(R.home("bin"), "Rscript")
for (s in scripts) {
  cat("\n#### ", s, " ####\n", sep = "")
  t0 <- proc.time()[3]
  status <- system2(rscript, s)
  if (status != 0) stop("Script failed: ", s)
  cat(sprintf("#### finished %s in %.1f minutes\n", s, (proc.time()[3] - t0) / 60))
}
