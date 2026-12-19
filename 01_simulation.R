# ==============================================================================
# Section 3: simulation study
#   Table 1 (n = 400) and Online Resource 1 (n = 200, 800) -> results/table1_simulation.csv
#   Table 2 (size, power, % with lambda_hat = 0)          -> results/table2_boundary_test.csv
# Run time with R_SIM = 1000: several hours on one core (about 7 minutes for the
# n = 200, lambda = 0 cell; larger n and the lambda = 0.25 cells, which also compute
# profile likelihoods, take longer). Uses N_CORES workers if available.
# ==============================================================================
source("R/setup.R")
log_open("01_simulation")

true_g  <- c(-0.45, 0.00)           # gamma_0, gamma_AGE
true_b  <- c(-0.10, -0.20, 0.005)   # beta_0, beta_TRT, beta_AGE
crit_b  <- qchisq(0.90, df = 1)     # 2.706: 0.5 chi2_0 + 0.5 chi2_1 at alpha = 0.05
crit_pl <- qchisq(0.95, df = 1)     # 3.841: 95% profile-likelihood interval

# One simulated data set: generate, fit lambda = 0 and lambda >= 0, test, and
# (for lambda = 0.25) check profile-likelihood coverage for beta_0 and lambda.
sim_one_rep <- function(seed_id, n_sub, lam_true, compute_pl = FALSE) {
  set.seed(seed_id)
  trt <- rbinom(n_sub, 1, 0.5)
  age <- rnorm(n_sub, 0, 12)
  X1  <- cbind(1, age)
  X2  <- cbind(1, trt, age)

  y0 <- exp(as.vector(X1 %*% true_g))
  mu <- as.vector(X2 %*% true_b)
  U  <- r_fht_op(y0, mu)
  T_ev <- if (lam_true == 0) U else ifelse(U < 1 / lam_true, -log(1 - lam_true * U) / lam_true, Inf)
  C_t  <- runif(n_sub, 1.5, 10.0)
  t_ob <- pmin(T_ev, C_t)
  d_ob <- as.numeric(T_ev <= C_t)

  fits <- fit_gompertz_fht(X1, X2, t_ob, d_ob)
  f0 <- fits$fit0
  fg <- fits$fit_g
  lrt    <- max(0, 2 * (f0$value - fg$value))
  rej    <- as.numeric(lrt > crit_b)
  at_bnd <- as.numeric(fg$par[6] <= 1e-5)

  se <- rep(NA_real_, 6); pl_b0 <- NA_real_; pl_lam <- NA_real_
  if (lam_true == 0) {
    # Scenario A: estimates of the lambda = 0 model
    est  <- c(f0$par, NA_real_)
    conv <- as.numeric(f0$convergence == 0)
    H <- tryCatch(optimHess(f0$par, fht_nll_lam, X1 = X1, X2 = X2, t = t_ob, d = d_ob, fixed_lam = 0.0),
                  error = function(e) NULL)
    if (!is.null(H)) {
      V <- tryCatch(solve(H), error = function(e) NULL)
      if (!is.null(V) && all(diag(V) > 0)) se[1:5] <- sqrt(diag(V))
    }
  } else {
    # Scenario B: estimates of the lambda >= 0 model; Wald SEs only for interior fits
    est  <- fg$par
    conv <- as.numeric(fg$convergence == 0)
    if (!at_bnd) {
      H <- tryCatch(optimHess(fg$par, fht_nll_lam, X1 = X1, X2 = X2, t = t_ob, d = d_ob, fixed_lam = NULL),
                    error = function(e) NULL)
      if (!is.null(H)) {
        V <- tryCatch(solve(H), error = function(e) NULL)
        if (!is.null(V) && all(diag(V) > 0)) se <- sqrt(diag(V))
      }
    }
    if (compute_pl) {
      # true value inside the 95% profile interval <=> LR statistic at it <= 3.841
      r_pl_lam <- tryCatch(
        optim(fg$par[1:5], fht_nll_lam, X1 = X1, X2 = X2, t = t_ob, d = d_ob,
              fixed_lam = lam_true, method = "BFGS", control = list(maxit = 300)),
        error = function(e) NULL)
      if (!is.null(r_pl_lam) && is.finite(r_pl_lam$value))
        pl_lam <- as.numeric(2 * (r_pl_lam$value - fg$value) <= crit_pl)

      nll_fix_b0 <- function(q) {
        fht_nll_lam(c(q[1], q[2], true_b[1], q[3], q[4], q[5]),
                    X1 = X1, X2 = X2, t = t_ob, d = d_ob, fixed_lam = NULL)
      }
      r_pl_b0 <- tryCatch(
        optim(c(fg$par[1], fg$par[2], fg$par[4], fg$par[5], fg$par[6]), nll_fix_b0,
              method = "L-BFGS-B", lower = c(-Inf, -Inf, -Inf, -Inf, 0.0),
              upper = c(Inf, Inf, Inf, Inf, 5.0), control = list(maxit = 300)),
        error = function(e) NULL)
      if (!is.null(r_pl_b0) && is.finite(r_pl_b0$value))
        pl_b0 <- as.numeric(2 * (r_pl_b0$value - fg$value) <= crit_pl)
    }
  }
  c(est = est, se = se, cens = mean(1 - d_ob), rej = rej, at_bnd = at_bnd,
    conv = conv, pl_b0 = pl_b0, pl_lam = pl_lam)
}

# ---- Simulation grid ----------------------------------------------------------
# Cell c (in the loop order below) uses seeds 10000 + 5000 * (c - 1) + 1..R_SIM.
cells <- expand.grid(lambda = c(0.00, 0.05, 0.10, 0.25, 0.50), n = c(200L, 400L, 800L))
cells <- cells[, c("n", "lambda")]
cells$base_seed <- 10000L + 5000L * (seq_len(nrow(cells)) - 1L)
# Optional: run only some cells, e.g. FHT_SIM_CELLS=1,4 (seeds are unchanged)
sel_cells <- Sys.getenv("FHT_SIM_CELLS")
if (nzchar(sel_cells)) cells <- cells[as.integer(strsplit(sel_cells, ",")[[1]]), ]

cl <- if (N_CORES > 1L) start_cluster() else NULL
if (!is.null(cl)) clusterExport(cl, c("sim_one_rep", "true_g", "true_b", "crit_b", "crit_pl"))

pnames <- c("gamma_0", "gamma_AGE", "beta_0", "beta_TRT", "beta_AGE", "lambda")
tab1_rows <- list(); pow_rows <- list()

for (ci in seq_len(nrow(cells))) {
  n_sub <- cells$n[ci]; lam_v <- cells$lambda[ci]
  comp_pl <- (lam_v == 0.25)
  seeds <- cells$base_seed[ci] + seq_len(R_SIM)
  cat(sprintf("n = %3d, lambda = %.2f (R = %d) ...", n_sub, lam_v, R_SIM))
  t0 <- proc.time()[3]
  res <- if (is.null(cl)) {
    lapply(seeds, sim_one_rep, n_sub = n_sub, lam_true = lam_v, compute_pl = comp_pl)
  } else {
    parLapply(cl, seeds, sim_one_rep, n_sub = n_sub, lam_true = lam_v, compute_pl = comp_pl)
  }
  mat <- do.call(rbind, res)
  cat(sprintf(" %.0f s | rejection %.3f | lambda_hat = 0 in %.1f%%\n",
              proc.time()[3] - t0, mean(mat[, "rej"]), 100 * mean(mat[, "at_bnd"])))

  pow_rows[[ci]] <- data.frame(
    n = n_sub, lambda = lam_v, R = R_SIM,
    Mean_Cens_Pct     = round(100 * mean(mat[, "cens"]), 1),
    Rejection_Rate    = round(mean(mat[, "rej"]), 4),
    Boundary_Zero_Pct = round(100 * mean(mat[, "at_bnd"]), 1),
    NonConv_Pct       = round(100 * mean(1 - mat[, "conv"]), 2))

  if (lam_v %in% c(0.00, 0.25)) {
    truth <- c(true_g, true_b, lam_v)
    for (j in if (lam_v == 0) 1:5 else 1:6) {
      e_j <- mat[, j]; s_j <- mat[, 6 + j]
      ok_se <- is.finite(s_j) & s_j < 10
      pl_cov <- if (lam_v == 0.25 && j == 3) round(mean(mat[, "pl_b0"], na.rm = TRUE), 3)
                else if (lam_v == 0.25 && j == 6) round(mean(mat[, "pl_lam"], na.rm = TRUE), 3)
                else NA_real_
      tab1_rows[[length(tab1_rows) + 1L]] <- data.frame(
        n = n_sub, Scenario = ifelse(lam_v == 0, "A (lambda=0)", "B (lambda=0.25)"),
        Parameter = pnames[j], True = truth[j],
        Bias   = round(mean(e_j) - truth[j], 4),
        Emp_SD = round(sd(e_j), 4),
        Mod_SE = round(mean(s_j[ok_se]), 4),
        Wald_Cov95 = round(mean(abs(e_j[ok_se] - truth[j]) <= 1.959964 * s_j[ok_se]), 3),
        PL_Cov95 = pl_cov,
        Boundary_Zero_Pct = ifelse(lam_v == 0.25, round(100 * mean(mat[, "at_bnd"]), 1), NA),
        NonConv_Pct = round(100 * mean(1 - mat[, "conv"]), 2))
    }
  }
}
if (!is.null(cl)) stopCluster(cl)

tab1 <- do.call(rbind, tab1_rows)
tab2 <- do.call(rbind, pow_rows)
write.csv(tab1, "results/table1_simulation.csv", row.names = FALSE)
write.csv(tab2, "results/table2_boundary_test.csv", row.names = FALSE)

cat("\n--- Table 1 (n = 400); n = 200 and 800 are in Online Resource 1 ---\n")
print(subset(tab1, n == 400), row.names = FALSE)
cat("\n--- Table 2: rejection rate of the boundary LRT and % of fits with lambda_hat = 0 ---\n")
print(tab2, row.names = FALSE)
log_close()
