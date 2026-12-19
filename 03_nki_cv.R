# ==============================================================================
# Section 5.2: NKI 70-gene cohort (n = 144, p = 76)
#   boundary test of lambda in the clinical model, profile interval, lambda in R
#   20 x stratified 5-fold CV of: Kaplan-Meier (no covariates), clinical FHT,
#     l1-penalized Cox, GB-FHT (ii) cyclical with common M, GB-FHT (iii)
#     non-cyclical, NN-FHT                     -> results/nki_cv_per_repeat.csv
#   selection frequencies (Table 6)            -> results/table6_nki_selection.csv
#   paired differences, GB-FHT (ii) vs Cox     -> results/log_03_nki_cv.txt
# Version (i), the De Bin-Stikbakke algorithm, is run by 04_nki_debin.R.
# Run time with R_CV = 20: about 15 minutes on one core. Uses N_CORES workers if available.
# ==============================================================================
source("R/setup.R")
log_open("03_nki_cv")

invisible(list2env(prep_nki(), globalenv()))   # X_clin, X_raw, feat_names, t_nki, d_nki, n_nki, p_nki, t_eval, G_t0, G_Ti
cat(sprintf("n = %d, p = %d, events = %d (%.1f%%), max follow-up %.2f years\n\n",
            n_nki, p_nki, sum(d_nki), 100 * mean(d_nki), max(t_nki)))

# ---- Clinical model: boundary test of lambda = 0, profile interval, lambda in R --
Xc_std <- scale_clean(X_clin, colMeans(X_clin), apply(X_clin, 2, sd))
X1_c <- cbind(1, Xc_std); X2_c <- cbind(1, Xc_std)
clin_gomp <- fit_gompertz_fht(X1_c, X2_c, t_nki, d_nki)
lrt_nki <- max(0, 2 * (clin_gomp$fit0$value - clin_gomp$fit_g$value))
lam_grid <- seq(0, 0.50, by = 0.01)
prof_ll <- sapply(lam_grid, function(lg) {
  -optim(clin_gomp$fit0$par, fht_nll_lam, X1 = X1_c, X2 = X2_c, t = t_nki, d = d_nki,
         fixed_lam = lg, method = "BFGS")$value
})
in_ci <- lam_grid[2 * (max(prof_ll) - prof_ll) <= qchisq(0.95, 1)]
cat(sprintf("Clinical FHT, lambda >= 0: lambda_hat = %.4f, boundary LRT = %.3f, p = %.3f, 95%% profile interval [%.2f, %.2f]\n",
            tail(clin_gomp$fit_g$par, 1), lrt_nki, boundary_p(lrt_nki), min(in_ci), max(in_ci)))

best_nki <- NULL
for (l0 in c(-0.3, -0.1, 0, 0.1)) {
  r <- tryCatch(
    optim(c(clin_gomp$fit0$par, l0), fht_nll_lam, X1 = X1_c, X2 = X2_c,
          t = t_nki, d = d_nki, fixed_lam = NULL, method = "BFGS",
          hessian = TRUE, control = list(reltol = 1e-10, maxit = 1000)),
    error = function(e) NULL)
  if (!is.null(r) && (is.null(best_nki) || r$value < best_nki$value)) best_nki <- r
}
k_n <- length(best_nki$par)
lrt_nki_u <- max(0, 2 * (clin_gomp$fit0$value - best_nki$value))
cat(sprintf("Clinical FHT, lambda in R: lambda_hat = %.2f (SE %.2f), LRT = %.2f, p = %.2f\n\n",
            best_nki$par[k_n], sqrt(solve(best_nki$hessian)[k_n, k_n]),
            lrt_nki_u, pchisq(lrt_nki_u, 1, lower.tail = FALSE)))

# ---- One repetition of stratified 5-fold CV ------------------------------------
# All tuning is done inside the training folds. Each repetition sets its own seed,
# so the results do not depend on the number of cores.
run_one_cv_repeat <- function(rep_id) {
  set.seed(202600L + rep_id)
  folds <- integer(n_nki)
  folds[d_nki == 1] <- sample(rep(1:5, length.out = sum(d_nki == 1)))
  folds[d_nki == 0] <- sample(rep(1:5, length.out = sum(d_nki == 0)))

  mnames <- c("Kaplan-Meier", "Clin-FHT", "LASSO-Cox", "GB-FHT (cyclical)",
              "GB-FHT (non-cyclical)", "NN-FHT")
  S_oof <- setNames(lapply(mnames, function(x) matrix(NA, n_nki, length(t_eval))), mnames)
  R_oof <- setNames(lapply(mnames, function(x) numeric(n_nki)), mnames)
  sel_g_cyc <- numeric(p_nki); sel_b_cyc <- numeric(p_nki)
  sel_g_nc  <- numeric(p_nki); sel_b_nc  <- numeric(p_nki)
  m_cyc <- integer(5)

  for (k in 1:5) {
    tr <- which(folds != k); te <- which(folds == k)
    mu_x <- colMeans(X_raw[tr, , drop = FALSE])
    sd_x <- apply(X_raw[tr, , drop = FALSE], 2, sd)
    sd_x[is.na(sd_x) | sd_x < 1e-8] <- 1
    X_tr <- scale_clean(X_raw[tr, , drop = FALSE], mu_x, sd_x)
    X_te <- scale_clean(X_raw[te, , drop = FALSE], mu_x, sd_x)

    # 0. Reference without covariates: training-fold Kaplan-Meier (constant risk)
    km_tr <- survfit(Surv(t_nki[tr], d_nki[tr]) ~ 1)
    S_oof[["Kaplan-Meier"]][te, ] <- matrix(km_at(km_tr, t_eval), length(te), length(t_eval), byrow = TRUE)
    R_oof[["Kaplan-Meier"]][te]   <- 0

    # 1. Clinical Wiener FHT (six clinical columns in both components, ridge 1e-3)
    X1c_tr <- cbind(1, X_tr[, 1:6, drop = FALSE])
    X1c_te <- cbind(1, X_te[, 1:6, drop = FALSE])
    init_c <- fit_fht_null(t_nki[tr], d_nki[tr])
    p0_c   <- numeric(14); p0_c[1] <- init_c[1]; p0_c[8] <- init_c[2]
    opt_cl <- optim(p0_c, function(th) {
      -fht_ll_grad(as.vector(X1c_tr %*% th[1:7]), as.vector(X1c_tr %*% th[8:14]),
                   t_nki[tr], d_nki[tr])$ll + 1e-3 * sum(th^2)
    }, method = "BFGS")
    ec <- as.vector(X1c_te %*% opt_cl$par[1:7]); mc <- as.vector(X1c_te %*% opt_cl$par[8:14])
    S_oof[["Clin-FHT"]][te, ] <- sapply(t_eval, function(tt) fht_S_lam(tt, exp(ec), mc, 0))
    R_oof[["Clin-FHT"]][te]   <- 1 - fht_S_lam(5.0, exp(ec), mc, 0)

    # 2. l1-penalized Cox regression, penalty by inner 5-fold CV (optL1)
    opt_c <- tryCatch(
      optL1(Surv(t_nki[tr], d_nki[tr]), penalized = X_tr,
            minlambda1 = 1, fold = 5, standardize = FALSE, trace = FALSE),
      error = function(e) list(fullfit = penalized(Surv(t_nki[tr], d_nki[tr]), penalized = X_tr,
                                                   lambda1 = 5, standardize = FALSE, trace = FALSE)))
    b_cox <- numeric(p_nki); names(b_cox) <- colnames(X_tr)
    nz <- coef(opt_c$fullfit, "nonzero")
    if (length(nz) > 0) { keep <- intersect(names(nz), names(b_cox)); b_cox[keep] <- nz[keep] }
    lp_tr <- as.vector(X_tr %*% b_cox); lp_te <- as.vector(X_te %*% b_cox)
    R_oof[["LASSO-Cox"]][te]   <- lp_te
    S_oof[["LASSO-Cox"]][te, ] <- breslow_surv(t_nki[tr], d_nki[tr], lp_tr, lp_te, t_eval)

    # 3. GB-FHT (ii): cyclical, common stopping iteration M by inner 5-fold CV
    mod_cyc <- tune_and_fit_gb(X_tr, t_nki[tr], d_nki[tr], cyclical = TRUE, M_max = 120, nu = 0.05)
    m_cyc[k] <- mod_cyc$m_opt
    sel_g_cyc <- sel_g_cyc + as.numeric(abs(mod_cyc$gamma) > 0)
    sel_b_cyc <- sel_b_cyc + as.numeric(abs(mod_cyc$beta)  > 0)
    e_cy <- as.vector(mod_cyc$g0 + X_te %*% mod_cyc$gamma)
    m_cy <- as.vector(mod_cyc$b0 + X_te %*% mod_cyc$beta)
    S_oof[["GB-FHT (cyclical)"]][te, ] <- sapply(t_eval, function(tt) fht_S_lam(tt, exp(e_cy), m_cy, 0))
    R_oof[["GB-FHT (cyclical)"]][te]   <- 1 - fht_S_lam(5.0, exp(e_cy), m_cy, 0)

    # 4. GB-FHT (iii): non-cyclical (Thomas et al. 2018), M by inner 5-fold CV
    mod_nc <- tune_and_fit_gb(X_tr, t_nki[tr], d_nki[tr], cyclical = FALSE, M_max = 200, nu = 0.05)
    sel_g_nc <- sel_g_nc + as.numeric(abs(mod_nc$gamma) > 0)
    sel_b_nc <- sel_b_nc + as.numeric(abs(mod_nc$beta)  > 0)
    e_nc <- as.vector(mod_nc$g0 + X_te %*% mod_nc$gamma)
    m_nc <- as.vector(mod_nc$b0 + X_te %*% mod_nc$beta)
    S_oof[["GB-FHT (non-cyclical)"]][te, ] <- sapply(t_eval, function(tt) fht_S_lam(tt, exp(e_nc), m_nc, 0))
    R_oof[["GB-FHT (non-cyclical)"]][te]   <- 1 - fht_S_lam(5.0, exp(e_nc), m_nc, 0)

    # 5. NN-FHT: weight decay from {3, 6, 12} by inner 3-fold CV, then 3 random starts
    wd_grid <- c(3.0, 6.0, 12.0)
    in_f <- integer(length(tr))
    in_f[d_nki[tr] == 1] <- sample(rep(1:3, length.out = sum(d_nki[tr] == 1)))
    in_f[d_nki[tr] == 0] <- sample(rep(1:3, length.out = sum(d_nki[tr] == 0)))
    wd_ll <- sapply(wd_grid, function(wd_v) {
      sum(sapply(1:3, function(kf) {
        itr <- which(in_f != kf); iva <- which(in_f == kf)
        mn <- fit_nn_fht_multi(X_tr[itr, , drop = FALSE], t_nki[tr[itr]], d_nki[tr[itr]],
                               H = 6, wd = wd_v, n_starts = 1, base_seed = rep_id * 100 + kf)
        pn <- pred_nn_fht(mn, X_tr[iva, , drop = FALSE])
        fht_ll_grad(pn$eta, pn$mu, t_nki[tr[iva]], d_nki[tr[iva]])$ll
      }))
    })
    wd_opt <- wd_grid[which.max(wd_ll)]
    mod_nn <- fit_nn_fht_multi(X_tr, t_nki[tr], d_nki[tr], H = 6, wd = wd_opt,
                               n_starts = 3, base_seed = rep_id * 1000 + k)
    p_nn <- pred_nn_fht(mod_nn, X_te)
    S_oof[["NN-FHT"]][te, ] <- sapply(t_eval, function(tt) fht_S_lam(tt, exp(p_nn$eta), p_nn$mu, 0))
    R_oof[["NN-FHT"]][te]   <- 1 - fht_S_lam(5.0, exp(p_nn$eta), p_nn$mu, 0)
  }

  # Out-of-fold metrics: Harrell's C, Uno's C (tau = 10 years), IBS (0.5-10 years)
  metrics <- do.call(rbind, lapply(mnames, function(mn) {
    data.frame(Repeat = rep_id, Model = mn,
               Harrell_C = concordance(Surv(t_nki, d_nki) ~ I(-R_oof[[mn]]))$concordance,
               Uno_C     = uno_c_manual(t_nki, d_nki, R_oof[[mn]], tau = 10.0),
               IBS       = compute_ibs_nki(S_oof[[mn]]))
  }))
  list(metrics = metrics, m_cyc = m_cyc,
       sel_g_cyc = sel_g_cyc, sel_b_cyc = sel_b_cyc, sel_g_nc = sel_g_nc, sel_b_nc = sel_b_nc)
}

cat(sprintf("Running %d x stratified 5-fold CV (%d core(s)) ...\n", R_CV, N_CORES))
t0 <- proc.time()[3]
if (N_CORES > 1L) {
  cl <- start_cluster()
  clusterExport(cl, c("X_raw", "t_nki", "d_nki", "n_nki", "p_nki", "t_eval", "G_t0", "G_Ti",
                      "run_one_cv_repeat"))
  cv_out <- parLapply(cl, seq_len(R_CV), run_one_cv_repeat)
  stopCluster(cl)
} else {
  cv_out <- lapply(seq_len(R_CV), run_one_cv_repeat)
}
cat(sprintf("Done in %.1f minutes.\n\n", (proc.time()[3] - t0) / 60))

all_m <- do.call(rbind, lapply(cv_out, `[[`, "metrics"))
write.csv(all_m, "results/nki_cv_per_repeat.csv", row.names = FALSE)

summ <- do.call(rbind, lapply(unique(all_m$Model), function(mn) {
  s <- all_m[all_m$Model == mn, ]
  data.frame(Model = mn,
             Harrell_C = sprintf("%.3f (%.3f)", mean(s$Harrell_C), sd(s$Harrell_C)),
             Uno_C     = sprintf("%.3f (%.3f)", mean(s$Uno_C), sd(s$Uno_C)),
             IBS       = sprintf("%.3f (%.3f)", mean(s$IBS), sd(s$IBS)))
}))
cat("--- Table 5 rows, mean (SD) over repetitions (row (i) comes from 04_nki_debin.R) ---\n")
print(summ, row.names = FALSE)

# ---- Paired differences over repetitions: GB-FHT (ii) minus l1-penalized Cox ----
cat("\n--- Paired differences, GB-FHT (ii) cyclical minus l1-penalized Cox ---\n")
w <- reshape(all_m, idvar = "Repeat", timevar = "Model", direction = "wide")
for (met in c("Harrell_C", "Uno_C", "IBS")) {
  dif <- w[[paste0(met, ".GB-FHT (cyclical)")]] - w[[paste0(met, ".LASSO-Cox")]]
  better <- if (met == "IBS") sum(dif < 0) else sum(dif > 0)
  cat(sprintf("%-9s mean %+.4f (SD %.4f); GB-FHT better in %d of %d repetitions\n",
              met, mean(dif), sd(dif), better, length(dif)))
}

# ---- Table 6: selection frequencies over the R_CV x 5 training sets -------------
n_fits <- R_CV * 5
sel <- data.frame(
  Feature           = feat_names,
  Cyc_Margin_Pct    = round(100 * Reduce(`+`, lapply(cv_out, `[[`, "sel_g_cyc")) / n_fits, 1),
  Cyc_Drift_Pct     = round(100 * Reduce(`+`, lapply(cv_out, `[[`, "sel_b_cyc")) / n_fits, 1),
  NonCyc_Margin_Pct = round(100 * Reduce(`+`, lapply(cv_out, `[[`, "sel_g_nc"))  / n_fits, 1),
  NonCyc_Drift_Pct  = round(100 * Reduce(`+`, lapply(cv_out, `[[`, "sel_b_nc"))  / n_fits, 1))
sel <- sel[order(-pmax(sel$Cyc_Margin_Pct, sel$Cyc_Drift_Pct)), ]
write.csv(sel, "results/nki_selection_all.csv", row.names = FALSE)
tab6 <- subset(sel, pmax(Cyc_Margin_Pct, Cyc_Drift_Pct) >= 50)
write.csv(tab6, "results/table6_nki_selection.csv", row.names = FALSE)
cat("\n--- Table 6: features selected in >= 50% of training sets by the cyclical scheme ---\n")
print(tab6, row.names = FALSE)
log_close()
