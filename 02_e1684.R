# ==============================================================================
# Section 4: ECOG trial E1684
#   Table 3 (Wiener FHT estimates)          -> results/table3_e1684_estimates.csv
#   Table 4 (model comparison)              -> results/table4_e1684_comparison.csv
#   numbers quoted in the text of Section 4 -> results/log_02_e1684.txt
#   fitted objects for Figures 1-2          -> results/e1684_fit.rds
# Run time: about a minute.
# ==============================================================================
source("R/setup.R")
log_open("02_e1684")

# ---- Data: E1684 as distributed with smcure (one record with a missing value removed)
data("e1684", package = "smcure")
ecog <- na.omit(e1684)
ecog$AGE <- ecog$AGE - mean(ecog$AGE)      # AGE is already centred in smcure; kept for safety
t_e <- ecog$FAILTIME; d_e <- ecog$FAILCENS
X1_e <- cbind(1, ecog$AGE, ecog$SEX)              # initial margin: ln y0
X2_e <- cbind(1, ecog$TRT, ecog$AGE, ecog$SEX)    # drift: mu
X_mc <- cbind(1, ecog$TRT, ecog$AGE, ecog$SEX)    # mixture cure model

cat(sprintf("n = %d (interferon %d, observation %d); relapses %d (%.1f%%); censored %d; max follow-up %.2f years\n\n",
            nrow(ecog), sum(ecog$TRT == 1), sum(ecog$TRT == 0), sum(d_e), 100 * mean(d_e),
            sum(1 - d_e), max(t_e)))

# ---- Grambsch-Therneau test of proportional hazards ----------------------------
cox_fit <- coxph(Surv(FAILTIME, FAILCENS) ~ TRT + AGE + SEX, data = ecog)
zph_res <- cox.zph(cox_fit)
cat("--- Grambsch-Therneau test (use the TRT row and GLOBAL) ---\n"); print(zph_res)

# ---- Wiener FHT model (lambda = 0): Table 3 -----------------------------------
fit_w <- optim(c(-0.46, 0, 0, -0.09, -0.19, 0, 0), fht_nll_lam,
               X1 = X1_e, X2 = X2_e, t = t_e, d = d_e, fixed_lam = 0.0,
               method = "BFGS", hessian = TRUE, control = list(reltol = 1e-12))
V_w  <- solve(fit_w$hessian)
ll_w <- -fit_w$value
se_w <- sqrt(diag(V_w))
tab3 <- data.frame(
  Component = c(rep("ln y0", 3), rep("mu", 4)),
  Parameter = c("gamma_0", "gamma_AGE", "gamma_SEX", "beta_0", "beta_TRT", "beta_AGE", "beta_SEX"),
  Estimate = round(fit_w$par, 4), SE = round(se_w, 4),
  z = round(fit_w$par / se_w, 2), p = signif(2 * pnorm(-abs(fit_w$par / se_w)), 3))
write.csv(tab3, "results/table3_e1684_estimates.csv", row.names = FALSE)
cat("\n--- Table 3 ---\n"); print(tab3, row.names = FALSE)
cat(sprintf("y0_hat = exp(gamma_0) = %.3f; mu_hat: observation %.3f, interferon %.3f (AGE = 0, SEX = 0)\n",
            exp(fit_w$par[1]), fit_w$par[4], fit_w$par[4] + fit_w$par[5]))

# ---- Likelihood ratio test of beta_TRT = 0 --------------------------------------
fit_notrt <- optim(c(-0.46, 0, 0, -0.18, 0, 0), fht_nll_lam,
                   X1 = X1_e, X2 = X1_e, t = t_e, d = d_e, fixed_lam = 0.0,
                   method = "BFGS", control = list(reltol = 1e-12))
lrt_trt <- 2 * (ll_w - (-fit_notrt$value))
cat(sprintf("\nLRT for beta_TRT = 0: %.2f, p = %.3f\n", lrt_trt, pchisq(lrt_trt, 1, lower.tail = FALSE)))

# ---- Boundary test of lambda = 0 against lambda > 0 (Section 2.4) -------------
gomp <- fit_gompertz_fht(X1_e, X2_e, t_e, d_e)
lam_hat_e <- tail(gomp$fit_g$par, 1)
lrt_lam_e <- max(0, 2 * (gomp$fit0$value - gomp$fit_g$value))
cat(sprintf("Gompertzian FHT (lambda >= 0): lambda_hat = %.4f, boundary LRT = %.3f, p = %.3f\n",
            lam_hat_e, lrt_lam_e, boundary_p(lrt_lam_e)))

# ---- Sensitivity analysis: lambda unrestricted, chi2_1 reference ---------------
best_u <- NULL
for (l0 in c(-0.4, -0.2, 0.0, 0.1)) {
  ru <- tryCatch(
    optim(c(fit_w$par, l0), fht_nll_lam, X1 = X1_e, X2 = X2_e, t = t_e, d = d_e,
          fixed_lam = NULL, method = "BFGS", hessian = TRUE, control = list(reltol = 1e-10)),
    error = function(e) NULL)
  if (!is.null(ru) && (is.null(best_u) || ru$value < best_u$value)) best_u <- ru
}
se_lam_u <- sqrt(diag(solve(best_u$hessian))[8])
lrt_u <- max(0, 2 * (-best_u$value - ll_w))
cat(sprintf("Unrestricted lambda: %.2f (SE %.2f), LRT = %.2f, p = %.3f\n",
            best_u$par[8], se_lam_u, lrt_u, pchisq(lrt_u, 1, lower.tail = FALSE)))

# ---- Cure fractions with logit-scale delta-method intervals (AGE = 0, SEX = 0) --
cure_ci_logit <- function(g0, mu, mu_idx) {
  y0 <- exp(g0)
  pi_hat <- 1 - exp(2 * mu * y0)
  grad <- numeric(7)
  grad[1] <- -2 * mu * y0 * exp(2 * mu * y0)        # d pi / d gamma_0 (chain rule through y0)
  grad[mu_idx] <- -2 * y0 * exp(2 * mu * y0)        # d pi / d mu
  se_pi <- sqrt(as.numeric(t(grad) %*% V_w %*% grad))
  se_lt <- se_pi / (pi_hat * (1 - pi_hat))
  lt <- qlogis(pi_hat)
  c(est = pi_hat, se = se_pi, lo = plogis(lt - 1.959964 * se_lt), hi = plogis(lt + 1.959964 * se_lt))
}
ci_obs <- cure_ci_logit(fit_w$par[1], fit_w$par[4], 4)
ci_ifn <- cure_ci_logit(fit_w$par[1], fit_w$par[4] + fit_w$par[5], c(4, 5))
cat("\n--- Cure fractions (95% CI, logit-scale delta method) ---\n")
print(round(rbind(observation = ci_obs, interferon = ci_ifn), 3))

# ---- Fitted survival of reference patients at 5 years and end of follow-up ----
y0_ref <- exp(fit_w$par[1])
S_ref <- rbind(observation = fht_S_lam(c(5, max(t_e)), y0_ref, fit_w$par[4], 0),
               interferon  = fht_S_lam(c(5, max(t_e)), y0_ref, fit_w$par[4] + fit_w$par[5], 0))
colnames(S_ref) <- c("S(5)", sprintf("S(%.2f)", max(t_e)))
cat("\n--- Model survival, reference patients ---\n"); print(round(S_ref, 3))

# ---- Weibull mixture cure model (logistic incidence, Weibull latency; k = 9) --
weib_mc_nll <- function(par) {
  a <- par[1:4]; b <- par[5:8]; sh <- exp(pmin(pmax(par[9], -5), 5))
  p_unc <- plogis(pmin(pmax(as.vector(X_mc %*% a), -30), 30))
  lsc   <- pmin(pmax(as.vector(X_mc %*% b), -20), 20)
  z     <- (t_e / exp(lsc))^sh
  S_u   <- exp(-pmin(z, 700))
  lf_u  <- log(sh) - lsc + (sh - 1) * (log(t_e) - lsc) - z
  S_pop <- (1 - p_unc) + p_unc * S_u
  ll    <- sum(d_e * (log(pmax(p_unc, 1e-15)) + lf_u) + (1 - d_e) * log(pmax(S_pop, 1e-15)))
  if (!is.finite(ll)) 1e12 else -ll
}
fit_wmc <- optim(c(1.2, -0.6, 0, 0, 0.2, 0.1, 0, 0, 0), weib_mc_nll, method = "BFGS",
                 control = list(maxit = 500, reltol = 1e-12))
aic_wmc <- 2 * 9 + 2 * fit_wmc$value

# ---- IPCW integrated Brier score, 0.1-8.0 years, per subject -------------------
t_ibs <- seq(0.1, 8.0, length.out = 200)
km_c  <- survfit(Surv(t_e, 1 - d_e) ~ 1)
G_t0e <- pmax(km_at(km_c, t_ibs), 1e-8)
G_Tie <- pmax(km_at(km_c, pmax(t_e - 1e-6, 0)), 1e-8)       # G(T_i-), in subject order
subj_ibs <- function(S_mat) {
  m_t <- ncol(S_mat)
  L <- matrix(0, nrow(S_mat), m_t)
  for (j in seq_len(m_t)) {
    ev <- as.numeric(t_e <= t_ibs[j] & d_e == 1)
    sv <- as.numeric(t_e > t_ibs[j])
    L[, j] <- (ev / G_Tie) * (0 - S_mat[, j])^2 + (sv / G_t0e[j]) * (1 - S_mat[, j])^2
  }
  as.vector(((L[, -m_t] + L[, -1]) / 2) %*% diff(t_ibs)) / (max(t_ibs) - min(t_ibs))
}

# ---- Predicted survival matrices (subjects x t_ibs) for all models -----------
aft_pred <- function(dist_nm) {
  m <- survreg(Surv(FAILTIME, FAILCENS) ~ TRT + AGE + SEX, data = ecog, dist = dist_nm)
  lp <- predict(m, type = "lp"); sc <- m$scale
  S_m <- sapply(t_ibs, function(tt) {
    z <- (log(tt) - lp) / sc
    if (dist_nm == "weibull") exp(-exp(z)) else if (dist_nm == "loglogistic") 1 / (1 + exp(z)) else pnorm(-z)
  })
  list(aic = AIC(m), S = S_m)
}
m_weib <- aft_pred("weibull"); m_llog <- aft_pred("loglogistic"); m_lnrm <- aft_pred("lognormal")

bh <- basehaz(cox_fit, centered = FALSE)                       # Cox, Breslow baseline
H0_ibs <- sapply(t_ibs, function(tt) { idx <- which(bh$time <= tt); if (length(idx)) max(bh$hazard[idx]) else 0 })
lp_cox <- as.vector(cbind(ecog$TRT, ecog$AGE, ecog$SEX) %*% coef(cox_fit))
S_cox  <- outer(exp(lp_cox), H0_ibs, function(r, H0) exp(-r * H0))

p_u_wmc <- plogis(as.vector(X_mc %*% fit_wmc$par[1:4]))       # Weibull mixture cure
sc_wmc  <- exp(as.vector(X_mc %*% fit_wmc$par[5:8])); sh_wmc <- exp(fit_wmc$par[9])
S_wmc   <- sapply(t_ibs, function(tt) (1 - p_u_wmc) + p_u_wmc * exp(-(tt / sc_wmc)^sh_wmc))

# Semiparametric PH mixture cure model: the expectation-maximization algorithm of
# smcure (Peng and Dear 2000; Sy and Taylor 2000; Cai et al. 2012), written out
# here so that individual survival predictions are available for the Brier score.
X_lat <- cbind(ecog$TRT, ecog$AGE, ecog$SEX)
ev_t  <- sort(unique(t_e[d_e == 1])); max_ev <- max(ev_t)
a_em  <- fit_wmc$par[1:4]; b_em <- coef(cox_fit); w_em <- ifelse(d_e == 1, 1, 0.5)
for (it in 1:150) {
  a_em <- suppressWarnings(glm.fit(X_mc, w_em, family = binomial())$coefficients)
  p_em <- plogis(as.vector(X_mc %*% a_em))
  b_em <- coef(coxph(Surv(t_e, d_e) ~ X_lat + offset(log(pmax(w_em, 1e-12))), ties = "breslow"))
  wexp <- w_em * exp(as.vector(X_lat %*% b_em))
  dh0  <- sapply(ev_t, function(tt) sum(d_e[t_e == tt]) / sum(wexp[t_e >= tt]))
  H0_i <- sapply(t_e, function(tt) sum(dh0[ev_t <= tt]))
  Su_i <- ifelse(t_e > max_ev, 0, exp(-exp(as.vector(X_lat %*% b_em)) * H0_i))
  w_nw <- ifelse(d_e == 1, 1, (p_em * Su_i) / pmax((1 - p_em) + p_em * Su_i, 1e-12))
  if (max(abs(w_nw - w_em)) < 1e-7) { w_em <- w_nw; break }
  w_em <- w_nw
}
H0_em_g  <- sapply(t_ibs, function(tt) sum(dh0[ev_t <= tt]))
S_smcure <- outer(seq_len(nrow(ecog)), seq_along(t_ibs), function(i, j) {
  Su <- ifelse(t_ibs[j] > max_ev, 0, exp(-exp(as.vector(X_lat %*% b_em))[i] * H0_em_g[j]))
  (1 - p_em[i]) + p_em[i] * Su
})

y0_e <- exp(as.vector(X1_e %*% fit_w$par[1:3]))                # Wiener FHT
mu_e <- as.vector(X2_e %*% fit_w$par[4:7])
S_fht <- sapply(t_ibs, function(tt) fht_S_lam(tt, y0_e, mu_e, lam = 0))

pg <- gomp$fit_g$par                                           # Gompertzian FHT (lambda >= 0)
y0_g <- exp(as.vector(X1_e %*% pg[1:3])); mu_g <- as.vector(X2_e %*% pg[4:7])
S_gomp <- sapply(t_ibs, function(tt) fht_S_lam(tt, y0_g, mu_g, lam = lam_hat_e))
cure_g <- c(fht_cure(exp(pg[1]), pg[4], lam_hat_e), fht_cure(exp(pg[1]), pg[4] + pg[5], lam_hat_e))

# ---- Table 4: AIC, IBS and paired bootstrap of IBS differences from Wiener FHT -
set.seed(2026)
L_fht <- subj_ibs(S_fht)
boot_idx <- matrix(sample.int(nrow(ecog), nrow(ecog) * B_BOOT, replace = TRUE),
                   nrow = nrow(ecog), ncol = B_BOOT)
mods <- list(
  list(nm = "Weibull AFT",                 k = 5,  aic = m_weib$aic, S = m_weib$S, obs = 0, ifn = 0),
  list(nm = "Log-logistic AFT",            k = 5,  aic = m_llog$aic, S = m_llog$S, obs = 0, ifn = 0),
  list(nm = "Log-normal AFT",              k = 5,  aic = m_lnrm$aic, S = m_lnrm$S, obs = 0, ifn = 0),
  list(nm = "Cox PH",                      k = 3,  aic = NA,         S = S_cox,    obs = NA, ifn = NA),
  list(nm = "Weibull mixture cure",        k = 9,  aic = aic_wmc,    S = S_wmc,
       obs = 1 - plogis(fit_wmc$par[1]), ifn = 1 - plogis(fit_wmc$par[1] + fit_wmc$par[2])),
  list(nm = "Semiparametric mixture cure", k = NA, aic = NA,         S = S_smcure,
       obs = 1 - plogis(a_em[1]), ifn = 1 - plogis(a_em[1] + a_em[2])),
  list(nm = "Wiener FHT (lambda=0)",       k = 7,  aic = 2 * 7 + 2 * fit_w$value, S = S_fht,
       obs = ci_obs["est"], ifn = ci_ifn["est"]),
  list(nm = "Gompertzian FHT (lambda>=0)", k = 8,  aic = 2 * 8 + 2 * gomp$fit_g$value, S = S_gomp,
       obs = cure_g[1], ifn = cure_g[2]))
tab4 <- do.call(rbind, lapply(mods, function(m) {
  Lm <- subj_ibs(m$S); dv <- Lm - L_fht
  bd <- colMeans(matrix(dv[boot_idx], nrow = nrow(ecog)))
  qs <- quantile(bd, c(0.025, 0.975))
  data.frame(Model = m$nm, k = m$k, AIC = round(m$aic, 2), IBS = round(mean(Lm), 4),
             dIBS_x1000 = round(1000 * mean(dv), 1),
             CI_lo_x1000 = round(1000 * qs[1], 1), CI_hi_x1000 = round(1000 * qs[2], 1),
             S_inf_Obs = round(as.numeric(m$obs), 3), S_inf_IFN = round(as.numeric(m$ifn), 3),
             row.names = NULL)
}))
write.csv(tab4, "results/table4_e1684_comparison.csv", row.names = FALSE)
cat("\n--- Table 4 ---\n"); print(tab4, row.names = FALSE)

# ---- Cross-check: the smcure package itself (cure probabilities only) --------
smc <- tryCatch(smcure(Surv(FAILTIME, FAILCENS) ~ TRT + AGE + SEX, cureform = ~ TRT + AGE + SEX,
                       data = ecog, model = "ph", Var = FALSE),
                error = function(e) NULL)
if (!is.null(smc))
  cat(sprintf("\nsmcure package cure probabilities (check): observation %.3f, interferon %.3f\n",
              1 - plogis(smc$b[1]), 1 - plogis(smc$b[1] + smc$b[2])))

saveRDS(list(ecog = ecog, X1_e = X1_e, X2_e = X2_e, fit_w = fit_w),
        "results/e1684_fit.rds")
log_close()
