# ==============================================================================
# Core functions of the Gompertzian first-hitting-time (FHT) threshold
# regression model: operational time, survival, likelihood, exact gradients,
# multi-start fitting, data generation, and shared helpers.
# Notation follows the manuscript: eta = ln y0, mu = drift, lambda = deceleration.
# ==============================================================================

# Operational time Lambda(t) = (1 - exp(-lambda t)) / lambda, Eq. (4);
# a series expansion is used for |lambda| < 1e-8.
Lambda_t <- function(t, lam) {
  if (abs(lam) < 1e-8) {
    t * (1 - 0.5 * lam * t + (lam * t)^2 / 6)
  } else {
    (1 - exp(-lam * t)) / lam
  }
}

# log S(t) = log{1 - G(Lambda(t); mu, y0)}, Eq. (6), on the log scale (any real lambda)
fht_logS_lam <- function(t, eta, mu, lam) {
  if (any(-lam * t > 500)) return(rep(-Inf, length(t)))
  u <- Lambda_t(t, lam)
  if (any(u <= 0) || any(!is.finite(u))) return(rep(-Inf, length(t)))
  y0  <- exp(eta)
  squ <- sqrt(u)
  z1  <- (mu * u - y0) / squ
  z2  <- (-mu * u - y0) / squ
  log_p1 <- pnorm(-z1, log.p = TRUE)
  log_t2 <- 2 * mu * y0 + pnorm(z2, log.p = TRUE)
  diff_l <- pmin(log_t2 - log_p1, -1e-12)
  log_p1 + log(-expm1(diff_l))
}

fht_S_lam <- function(t, y0, mu, lam = 0) {
  pmax(exp(fht_logS_lam(t, log(y0), mu, lam)), 1e-15)
}

# Long-term survival (cure fraction), Remark 2.2
fht_cure <- function(y0, mu, lam = 0) {
  if (lam > 1e-8) {
    fht_S_lam(1 / lam, y0, mu, 0)        # 1 - G(1/lambda): G at operational time 1/lambda
  } else {
    ifelse(mu < 0, 1 - exp(2 * mu * y0), 0)
  }
}

# Negative log-likelihood, Eq. (9); lambda free (last element of par) or fixed
fht_nll_lam <- function(par, X1, X2, t, d, fixed_lam = NULL) {
  k1 <- ncol(X1); k2 <- ncol(X2)
  g  <- par[1:k1]
  b  <- par[(k1 + 1):(k1 + k2)]
  lam <- if (is.null(fixed_lam)) par[k1 + k2 + 1] else fixed_lam
  if (any(-lam * t > 500)) return(1e12)
  eta <- pmin(pmax(as.vector(X1 %*% g), -10), 10)
  mu  <- as.vector(X2 %*% b)
  u   <- Lambda_t(t, lam)
  if (any(u <= 0) || any(!is.finite(u))) return(1e12)
  y0    <- exp(eta)
  log_f <- eta - 0.5 * log(2 * pi * u^3) - ((y0 - mu * u)^2) / (2 * u) - lam * t
  log_S <- fht_logS_lam(t, eta, mu, lam)
  val   <- -sum(d * log_f + (1 - d) * log_S)
  if (!is.finite(val)) 1e12 else val
}

# Log-likelihood and exact gradients w.r.t. (eta_i, mu_i) for lambda = 0,
# Proposition 5.1, Eqs. (12)-(13). e^(2 mu y0) Phi(z2) and its ratio to S_i are
# computed on the log scale; eta and mu are bounded to [-4, 4] and [-5, 5].
fht_ll_grad <- function(eta, mu, t, d) {
  eta_c <- pmin(pmax(eta, -4.0), 4.0)
  mu_c  <- pmin(pmax(mu,  -5.0), 5.0)
  y0    <- exp(eta_c)
  sqt   <- sqrt(t)
  z1    <- (mu_c * t - y0) / sqt
  z2    <- (-mu_c * t - y0) / sqt

  log_p1 <- pnorm(-z1, log.p = TRUE)
  log_t2 <- 2.0 * mu_c * y0 + pnorm(z2, log.p = TRUE)
  diff_l <- pmin(log_t2 - log_p1, -1e-12)
  log_S  <- log_p1 + log(-expm1(diff_l))

  log_f <- eta_c - 0.5 * log(2 * pi * t^3) - ((y0 - mu_c * t)^2) / (2 * t)
  ll    <- sum(d * log_f + (1 - d) * log_S)

  g_eta_f <- 1.0 - y0 * (y0 - mu_c * t) / t
  g_mu_f  <- y0 - mu_c * t

  r_phi <- exp(pmin(pmax(dnorm(z1, log = TRUE) - log_S, -700), 30))
  r_t2  <- exp(pmin(pmax(log_t2 - log_S, -700), 30))

  g_eta_S <- y0 * ((2.0 / sqt) * r_phi - 2.0 * mu_c * r_t2)
  g_mu_S  <- -2.0 * y0 * r_t2

  g_eta <- d * g_eta_f + (1 - d) * g_eta_S
  g_mu  <- d * g_mu_f  + (1 - d) * g_mu_S
  g_eta[eta <= -4.0 | eta >= 4.0] <- 0.0
  g_mu[mu <= -5.0 | mu >= 5.0]    <- 0.0
  g_eta[!is.finite(g_eta)] <- 0.0
  g_mu[!is.finite(g_mu)]   <- 0.0

  list(ll = ll, g_eta = g_eta, g_mu = g_mu)
}

# Section 2.4: fit lambda = 0 by BFGS, then lambda in [0, 5] by L-BFGS-B from
# the lambda = 0 estimates and lambda in {0, 0.08, 0.25, 0.50}; keep the best.
fit_gompertz_fht <- function(X1, X2, t, d, lam_starts = c(0.0, 0.08, 0.25, 0.50)) {
  k1 <- ncol(X1); k2 <- ncol(X2)
  p_w <- k1 + k2
  par0_w <- numeric(p_w); par0_w[1] <- -0.4; par0_w[k1 + 1] <- -0.1

  fit0 <- optim(par0_w, fht_nll_lam, X1 = X1, X2 = X2, t = t, d = d, fixed_lam = 0.0,
                method = "BFGS", control = list(maxit = 400, reltol = 1e-10))

  best <- list(par = c(fit0$par, 0.0), value = fit0$value, convergence = fit0$convergence)
  lower_b <- c(rep(-Inf, p_w), 0.0)
  upper_b <- c(rep( Inf, p_w), 5.0)

  for (ls in lam_starts) {
    cand <- tryCatch(
      optim(c(fit0$par, ls), fht_nll_lam, X1 = X1, X2 = X2, t = t, d = d, fixed_lam = NULL,
            method = "L-BFGS-B", lower = lower_b, upper = upper_b,
            control = list(maxit = 400, factr = 1e6)),
      error = function(e) NULL
    )
    if (!is.null(cand) && is.finite(cand$value) && cand$value < best$value) {
      best <- cand
    }
  }
  list(fit0 = fit0, fit_g = best)
}

# p-value of the boundary LRT, reference 0.5 chi2_0 + 0.5 chi2_1 (Self and Liang 1987);
# a statistic of (numerically) zero has p = 1.
boundary_p <- function(lrt) if (lrt > 1e-6) 0.5 * pchisq(lrt, 1, lower.tail = FALSE) else 1

# Operational hitting times U (Section 3.1): finite with probability
# min{1, exp(2 mu y0)}; given finite, inverse Gaussian(y0/|mu|, y0^2) sampled by
# Michael, Schucany and Haas (1976); for mu = 0, U = y0^2 / Z^2.
r_fht_op <- function(y0, mu) {
  n <- length(y0)
  U <- rep(Inf, n)

  i0 <- which(abs(mu) < 1e-12)
  if (length(i0) > 0) {
    z <- rnorm(length(i0))
    U[i0] <- (y0[i0]^2) / pmax(z^2, 1e-12)
  }

  inz <- which(abs(mu) >= 1e-12)
  if (length(inz) > 0) {
    p_hit <- ifelse(mu[inz] < 0, exp(pmin(2 * mu[inz] * y0[inz], 0)), 1.0)
    hits  <- inz[runif(length(inz)) < p_hit]
    if (length(hits) > 0) {
      m_ig <- y0[hits] / abs(mu[hits])
      l_ig <- y0[hits]^2
      v <- rnorm(length(hits))^2
      x <- m_ig + (m_ig^2 * v) / (2 * l_ig) -
        (m_ig / (2 * l_ig)) * sqrt(4 * m_ig * l_ig * v + m_ig^2 * v^2)
      u_unif <- runif(length(hits))
      U[hits] <- ifelse(u_unif <= m_ig / (m_ig + x), x, (m_ig^2) / x)
    }
  }
  U
}

# ---- Shared helpers ------------------------------------------------------------

# Kaplan-Meier estimate evaluated at arbitrary times, returned in the order given.
# (summary.survfit() returns sorted times in some versions of survival, so the
# times are sorted here and the result is put back into the original order.)
km_at <- function(fit, times) {
  o <- order(times)
  out <- numeric(length(times))
  out[o] <- summary(fit, times = times[o], extend = TRUE)$surv
  out
}

# Standardize the columns of M with given centers and scales
scale_clean <- function(M, center, sd_vec) {
  out <- sweep(sweep(M, 2, center, "-"), 2, sd_vec, "/")
  colnames(out) <- colnames(M)
  out
}

# Intercept-only Wiener FHT fit (start of boosting and network fits)
fit_fht_null <- function(t_tr, d_tr) {
  optim(c(0.5, -0.1),
        function(p) -fht_ll_grad(rep(p[1], length(t_tr)), rep(p[2], length(t_tr)), t_tr, d_tr)$ll,
        method = "BFGS")$par
}

# Breslow survival predictions for a Cox linear predictor
breslow_surv <- function(t_tr, d_tr, lp_tr, lp_te, t_eval) {
  lp_tr <- pmin(pmax(lp_tr, -15), 15); lp_te <- pmin(pmax(lp_te, -15), 15)
  ord <- order(t_tr); t_s <- t_tr[ord]; d_s <- d_tr[ord]; exp_lp <- exp(lp_tr[ord])
  ev_t <- unique(t_s[d_s == 1])
  dh0  <- sapply(ev_t, function(tt) sum(d_s[t_s == tt]) / sum(exp_lp[t_s >= tt]))
  H0   <- sapply(t_eval, function(tt) sum(dh0[ev_t <= tt]))
  outer(exp(lp_te), H0, function(r, H0v) exp(-r * H0v))
}
