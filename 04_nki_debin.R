# ==============================================================================
# Section 5.2: version (i), the boosting algorithm of De Bin and Stikbakke (2023),
# Algorithm 2, as published (cyclical, separate stopping iterations m_eta and m_mu
# by 10-fold CV on a 20 x 20 grid, nu = 0.1), on the same outer folds as
# 03_nki_cv.R (seed 202600 + repetition), so the results are paired.
#   per repetition                 -> results/nki_cv_debin_per_repeat.csv
#   Table 5 (all seven rows)       -> results/table5_nki_cv.csv
#   (i) vs (ii), selected stops    -> results/log_04_nki_debin.txt
# Needs results/nki_cv_per_repeat.csv from 03_nki_cv.R.
# Run time with R_CV = 20: about 45 minutes on one core.
# ==============================================================================
source("R/setup.R")
log_open("04_nki_debin")
invisible(list2env(prep_nki(), globalenv()))

run_debin_repeat <- function(rep_id) {
  set.seed(202600L + rep_id)                 # identical outer folds to 03_nki_cv.R
  folds <- integer(n_nki)
  folds[d_nki == 1] <- sample(rep(1:5, length.out = sum(d_nki == 1)))
  folds[d_nki == 0] <- sample(rep(1:5, length.out = sum(d_nki == 0)))
  S_oof <- matrix(NA, n_nki, length(t_eval)); R_oof <- numeric(n_nki)
  stops <- matrix(NA, 5, 2, dimnames = list(NULL, c("m_eta", "m_mu")))
  for (k in 1:5) {
    tr <- which(folds != k); te <- which(folds == k)
    mu_x <- colMeans(X_raw[tr, , drop = FALSE]); sd_x <- apply(X_raw[tr, , drop = FALSE], 2, sd)
    sd_x[is.na(sd_x) | sd_x < 1e-8] <- 1
    X_tr <- scale_clean(X_raw[tr, , drop = FALSE], mu_x, sd_x)
    X_te <- scale_clean(X_raw[te, , drop = FALSE], mu_x, sd_x)
    st  <- tune_two_stops(X_tr, t_nki[tr], d_nki[tr]); stops[k, ] <- st
    mod <- fit_two_stops(X_tr, t_nki[tr], d_nki[tr], st[1], st[2])
    e  <- as.vector(mod$g0 + X_te %*% mod$gamma)
    mm <- as.vector(mod$b0 + X_te %*% mod$beta)
    S_oof[te, ] <- sapply(t_eval, function(tt) fht_S_lam(tt, exp(e), mm, 0))
    R_oof[te]   <- 1 - fht_S_lam(5.0, exp(e), mm, 0)
  }
  list(metrics = data.frame(Repeat = rep_id, Model = "GB-FHT (De Bin-Stikbakke)",
                            Harrell_C = concordance(Surv(t_nki, d_nki) ~ I(-R_oof))$concordance,
                            Uno_C = uno_c_manual(t_nki, d_nki, R_oof, tau = 10.0),
                            IBS = compute_ibs_nki(S_oof)),
       stops = stops)
}

cat(sprintf("Running version (i), %d x 5-fold CV (%d core(s)) ...\n", R_CV, N_CORES))
t0 <- proc.time()[3]
if (N_CORES > 1L) {
  cl <- start_cluster()
  clusterExport(cl, c("X_raw", "t_nki", "d_nki", "n_nki", "p_nki", "t_eval", "G_t0", "G_Ti",
                      "run_debin_repeat"))
  db_out <- parLapply(cl, seq_len(R_CV), run_debin_repeat)
  stopCluster(cl)
} else {
  db_out <- lapply(seq_len(R_CV), run_debin_repeat)
}
cat(sprintf("Done in %.1f minutes.\n\n", (proc.time()[3] - t0) / 60))

db_m <- do.call(rbind, lapply(db_out, `[[`, "metrics"))
write.csv(db_m, "results/nki_cv_debin_per_repeat.csv", row.names = FALSE)

stops_all <- do.call(rbind, lapply(db_out, `[[`, "stops"))
cat(sprintf("Selected stopping iterations over %d folds: median m_eta = %.1f, median m_mu = %.1f\n",
            nrow(stops_all), median(stops_all[, "m_eta"]), median(stops_all[, "m_mu"])))
print(summary(stops_all))

# ---- Table 5 with all rows ---------------------------------------------------------
all_m <- read.csv("results/nki_cv_per_repeat.csv", check.names = FALSE)
both  <- rbind(all_m, db_m)
order_rows <- c("Kaplan-Meier", "Clin-FHT", "LASSO-Cox", "GB-FHT (De Bin-Stikbakke)",
                "GB-FHT (cyclical)", "GB-FHT (non-cyclical)", "NN-FHT")
labels <- c("Kaplan-Meier, no covariates", "Clinical FHT", "l1-penalized Cox",
            "GB-FHT (i), two stops", "GB-FHT (ii), cyclical, common M",
            "GB-FHT (iii), non-cyclical", "NN-FHT")
tab5 <- do.call(rbind, lapply(seq_along(order_rows), function(i) {
  s <- both[both$Model == order_rows[i], ]
  data.frame(Model = labels[i],
             Harrell_C_mean = round(mean(s$Harrell_C), 3), Harrell_C_sd = round(sd(s$Harrell_C), 3),
             Uno_C_mean = round(mean(s$Uno_C), 3), Uno_C_sd = round(sd(s$Uno_C), 3),
             IBS_mean = round(mean(s$IBS), 3), IBS_sd = round(sd(s$IBS), 3))
}))
write.csv(tab5, "results/table5_nki_cv.csv", row.names = FALSE)
cat("\n--- Table 5 ---\n"); print(tab5, row.names = FALSE)

# ---- Paired differences: (i) minus (ii), and (i) minus l1-penalized Cox ------------
cat("\n--- Paired differences over repetitions ---\n")
q <- db_m[order(db_m$Repeat), ]
for (ref in c("GB-FHT (cyclical)", "LASSO-Cox")) {
  r <- all_m[all_m$Model == ref, ]; r <- r[order(r$Repeat), ]
  for (met in c("Harrell_C", "Uno_C", "IBS")) {
    dif <- q[[met]] - r[[met]]
    better <- if (met == "IBS") sum(dif < 0) else sum(dif > 0)
    cat(sprintf("(i) minus %-18s %-9s mean %+.4f (SD %.4f); (i) better in %d of %d\n",
                ref, met, mean(dif), sd(dif), better, length(dif)))
  }
}
log_close()
