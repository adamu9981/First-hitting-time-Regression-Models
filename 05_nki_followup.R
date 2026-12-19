# ==============================================================================
# Section 5.2, after the cross-validation:
#   out-of-fold risk groups from the first CV repetition (Fig. 3a, log-rank test,
#   Kaplan-Meier at 15 years, selected M per fold)
#   full-cohort cyclical GB-FHT with CV-tuned M (Fig. 3b, signs of coefficients)
#                                         -> results/nki_fullcohort_coefs.csv
#   objects for Figure 3                  -> results/nki_fig3.rds
# Run time: about a minute.
# ==============================================================================
source("R/setup.R")
log_open("05_nki_followup")
invisible(list2env(prep_nki(), globalenv()))

# ---- Repetition 1: same outer folds as 03_nki_cv.R; GB-FHT (ii) in each fold ----
set.seed(202601L)
folds <- integer(n_nki)
folds[d_nki == 1] <- sample(rep(1:5, length.out = sum(d_nki == 1)))
folds[d_nki == 0] <- sample(rep(1:5, length.out = sum(d_nki == 0)))
risk_oof <- numeric(n_nki); m_used <- integer(5)
for (k in 1:5) {
  tr <- which(folds != k); te <- which(folds == k)
  mu_x <- colMeans(X_raw[tr, , drop = FALSE])
  sd_x <- apply(X_raw[tr, , drop = FALSE], 2, sd)
  sd_x[is.na(sd_x) | sd_x < 1e-8] <- 1
  X_tr <- scale_clean(X_raw[tr, , drop = FALSE], mu_x, sd_x)
  X_te <- scale_clean(X_raw[te, , drop = FALSE], mu_x, sd_x)
  m <- tune_and_fit_gb(X_tr, t_nki[tr], d_nki[tr], cyclical = TRUE, M_max = 120, nu = 0.05)
  m_used[k] <- m$m_opt
  e  <- as.vector(m$g0 + X_te %*% m$gamma)
  mm <- as.vector(m$b0 + X_te %*% m$beta)
  risk_oof[te] <- 1 - fht_S_lam(5, exp(e), mm, 0)
}
cat("Selected M per fold:", m_used, "(upper limit 120)\n")
grp <- factor(ifelse(risk_oof > median(risk_oof), "High risk", "Low risk"),
              levels = c("Low risk", "High risk"))
lr <- survdiff(Surv(t_nki, d_nki) ~ grp)
cat(sprintf("Log-rank chi2 = %.1f, p = %.3f\n", lr$chisq, pchisq(lr$chisq, 1, lower.tail = FALSE)))
km_grp <- survfit(Surv(t_nki, d_nki) ~ grp)
km15 <- summary(km_grp, times = 15, extend = TRUE)$surv
cat(sprintf("Kaplan-Meier at 15 years: low risk %.2f, high risk %.2f\n\n", km15[1], km15[2]))

# ---- Full cohort: cyclical GB-FHT with M by 5-fold CV ----------------------------
X_all <- scale_clean(X_raw, colMeans(X_raw), apply(X_raw, 2, sd))
set.seed(2027L)
full_cyc <- tune_and_fit_gb(X_all, t_nki, d_nki, cyclical = TRUE, M_max = 120, nu = 0.05)
coef_tab <- data.frame(Feature = feat_names,
                       margin = round(full_cyc$gamma, 4), drift = round(full_cyc$beta, 4))
coef_tab <- subset(coef_tab, margin != 0 | drift != 0)
coef_tab <- coef_tab[order(-pmax(abs(coef_tab$margin), abs(coef_tab$drift))), ]
write.csv(coef_tab, "results/nki_fullcohort_coefs.csv", row.names = FALSE)
cat(sprintf("Full cohort: M = %d; %d features in the margin, %d in the drift\n",
            full_cyc$m_opt, sum(coef_tab$margin != 0), sum(coef_tab$drift != 0)))
cat("(positive margin coefficient = larger initial margin; positive drift coefficient = drift toward the boundary)\n")
print(coef_tab, row.names = FALSE)

# Eight largest drift coefficients for Fig. 3b
dr <- subset(coef_tab, drift != 0)
dr <- head(dr[order(-abs(dr$drift)), ], 8)
dr <- dr[order(dr$drift), ]
dr$Feature[dr$Feature == "N1.3"] <- "N 1-3"

saveRDS(list(km_grp = km_grp, dr = dr), "results/nki_fig3.rds")
log_close()
