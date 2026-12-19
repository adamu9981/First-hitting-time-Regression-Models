# ==============================================================================
# High-dimensional learners for the Wiener FHT model (Section 5.1)
#   - component-wise gradient boosting, cyclical and non-cyclical (GB-FHT)
#   - inner cross-validation of a common stopping iteration M
#   - the algorithm of De Bin and Stikbakke (2023) with two stopping iterations
#   - regularized neural network (NN-FHT)
# All use fht_ll_grad() from R/fht_core.R.
# ==============================================================================

# ---- Cyclical boosting: eta and mu updated in turn at every iteration ---------
# Returns the coefficient path for iterations 1..M_max.
fit_gb_cyc_path <- function(X_tr, t_tr, d_tr, M_max = 120, nu = 0.05) {
  n_tr <- nrow(X_tr); p_tr <- ncol(X_tr)
  init <- fit_fht_null(t_tr, d_tr)
  g0 <- init[1]; b0 <- init[2]
  gamma <- numeric(p_tr); beta <- numeric(p_tr)
  G_path <- matrix(0, M_max, p_tr); B_path <- matrix(0, M_max, p_tr)
  eta <- rep(g0, n_tr); mu <- rep(b0, n_tr)
  col_ss <- pmax(colSums(X_tr^2), 1e-8)

  for (m in seq_len(M_max)) {
    gr1 <- fht_ll_grad(eta, mu, t_tr, d_tr)
    pe  <- as.vector(crossprod(X_tr, gr1$g_eta))
    je  <- which.max((pe^2) / col_ss)
    se  <- nu * (pe[je] / col_ss[je])
    gamma[je] <- gamma[je] + se; eta <- eta + se * X_tr[, je]

    gr2 <- fht_ll_grad(eta, mu, t_tr, d_tr)
    pm  <- as.vector(crossprod(X_tr, gr2$g_mu))
    jm  <- which.max((pm^2) / col_ss)
    sm  <- nu * (pm[jm] / col_ss[jm])
    beta[jm] <- beta[jm] + sm; mu <- mu + sm * X_tr[, jm]

    G_path[m, ] <- gamma; B_path[m, ] <- beta
  }
  list(g0 = g0, b0 = b0, G_path = G_path, B_path = B_path)
}

# ---- Non-cyclical boosting (Thomas et al. 2018; described in the Supplementary
# Information of De Bin and Stikbakke 2023): at each iteration only the
# component whose best update increases the log-likelihood more is updated.
fit_gb_noncyc_path <- function(X_tr, t_tr, d_tr, M_max = 200, nu = 0.05) {
  n_tr <- nrow(X_tr); p_tr <- ncol(X_tr)
  init <- fit_fht_null(t_tr, d_tr)
  g0 <- init[1]; b0 <- init[2]
  gamma <- numeric(p_tr); beta <- numeric(p_tr)
  G_path <- matrix(0, M_max, p_tr); B_path <- matrix(0, M_max, p_tr)
  eta <- rep(g0, n_tr); mu <- rep(b0, n_tr)
  col_ss <- pmax(colSums(X_tr^2), 1e-8)

  for (m in seq_len(M_max)) {
    gr <- fht_ll_grad(eta, mu, t_tr, d_tr)
    pe <- as.vector(crossprod(X_tr, gr$g_eta)); je <- which.max((pe^2) / col_ss); se <- nu * (pe[je] / col_ss[je])
    pm <- as.vector(crossprod(X_tr, gr$g_mu));  jm <- which.max((pm^2) / col_ss); sm <- nu * (pm[jm] / col_ss[jm])
    ll_e <- fht_ll_grad(eta + se * X_tr[, je], mu, t_tr, d_tr)$ll
    ll_m <- fht_ll_grad(eta, mu + sm * X_tr[, jm], t_tr, d_tr)$ll
    if (ll_e >= ll_m) {
      gamma[je] <- gamma[je] + se; eta <- eta + se * X_tr[, je]
    } else {
      beta[jm]  <- beta[jm]  + sm; mu  <- mu  + sm * X_tr[, jm]
    }
    G_path[m, ] <- gamma; B_path[m, ] <- beta
  }
  list(g0 = g0, b0 = b0, G_path = G_path, B_path = B_path)
}

# ---- Versions (ii) and (iii): common stopping iteration M chosen by inner
# 5-fold CV (held-out log-likelihood), then refit on the whole training set.
tune_and_fit_gb <- function(X_tr, t_tr, d_tr, cyclical = TRUE,
                            M_max = if (cyclical) 120 else 200, nu = 0.05) {
  n_tr <- nrow(X_tr)
  in_folds <- integer(n_tr)
  in_folds[d_tr == 1] <- sample(rep(1:5, length.out = sum(d_tr == 1)))
  in_folds[d_tr == 0] <- sample(rep(1:5, length.out = sum(d_tr == 0)))
  val_ll <- numeric(M_max)

  for (kf in 1:5) {
    itr <- which(in_folds != kf); iva <- which(in_folds == kf)
    path <- if (cyclical) fit_gb_cyc_path(X_tr[itr, , drop = FALSE], t_tr[itr], d_tr[itr], M_max, nu)
            else          fit_gb_noncyc_path(X_tr[itr, , drop = FALSE], t_tr[itr], d_tr[itr], M_max, nu)
    E_va <- sweep(X_tr[iva, , drop = FALSE] %*% t(path$G_path), 2, path$g0, "+")
    M_va <- sweep(X_tr[iva, , drop = FALSE] %*% t(path$B_path), 2, path$b0, "+")
    for (m in seq_len(M_max)) {
      val_ll[m] <- val_ll[m] + fht_ll_grad(E_va[, m], M_va[, m], t_tr[iva], d_tr[iva])$ll
    }
  }
  m_opt <- which.max(val_ll)
  full_p <- if (cyclical) fit_gb_cyc_path(X_tr, t_tr, d_tr, m_opt, nu)
            else          fit_gb_noncyc_path(X_tr, t_tr, d_tr, m_opt, nu)
  list(g0 = full_p$g0, b0 = full_p$b0,
       gamma = full_p$G_path[m_opt, ], beta = full_p$B_path[m_opt, ], m_opt = m_opt)
}

# ---- Version (i): De Bin and Stikbakke (2023), Algorithm 2, as published -------
# Cyclical updates with SEPARATE stopping iterations m_eta and m_mu, chosen by
# 10-fold CV on a 20 x 20 grid log-equidistant in 1..200; step length nu = 0.1.
grid20 <- unique(round(exp(seq(log(1), log(200), length.out = 20))))   # 18 values

# One cyclical run; eta is updated while m <= stop_e and mu while m <= stop_m.
# Returns the validation log-likelihood after each iteration.
cyc_run_val <- function(X_tr, t_tr, d_tr, X_va, t_va, d_va, stop_e, stop_m, M, nu, init) {
  eta <- rep(init[1], nrow(X_tr)); mu <- rep(init[2], nrow(X_tr))
  eta_v <- rep(init[1], nrow(X_va)); mu_v <- rep(init[2], nrow(X_va))
  col_ss <- pmax(colSums(X_tr^2), 1e-8)
  ll <- numeric(M)
  for (m in seq_len(M)) {
    if (m <= stop_e) {
      g  <- fht_ll_grad(eta, mu, t_tr, d_tr)$g_eta
      pe <- as.vector(crossprod(X_tr, g)); j <- which.max(pe^2 / col_ss)
      s  <- nu * pe[j] / col_ss[j]
      eta <- eta + s * X_tr[, j]; eta_v <- eta_v + s * X_va[, j]
    }
    if (m <= stop_m) {
      g  <- fht_ll_grad(eta, mu, t_tr, d_tr)$g_mu
      pm <- as.vector(crossprod(X_tr, g)); j <- which.max(pm^2 / col_ss)
      s  <- nu * pm[j] / col_ss[j]
      mu <- mu + s * X_tr[, j]; mu_v <- mu_v + s * X_va[, j]
    }
    ll[m] <- fht_ll_grad(eta_v, mu_v, t_va, d_va)$ll
  }
  ll
}

# 10-fold CV over the grid. Two families of runs cover every (m_eta, m_mu) pair:
#   eta stops at G[a], mu continues  -> pairs (G[a], G[b]) with G[b] >= G[a]
#   mu stops at G[a], eta continues  -> pairs (G[b], G[a]) with G[b] >  G[a]
tune_two_stops <- function(X, t, d, nu = 0.1, K = 10, M = 200) {
  G <- grid20
  folds <- integer(length(t))
  folds[d == 1] <- sample(rep(1:K, length.out = sum(d == 1)))
  folds[d == 0] <- sample(rep(1:K, length.out = sum(d == 0)))
  L <- matrix(0, length(G), length(G))       # rows: m_eta, columns: m_mu
  for (k in 1:K) {
    itr <- which(folds != k); iva <- which(folds == k)
    init <- fit_fht_null(t[itr], d[itr])
    Xa <- X[itr, , drop = FALSE]; Xv <- X[iva, , drop = FALSE]
    for (a in seq_along(G)) {
      ll <- cyc_run_val(Xa, t[itr], d[itr], Xv, t[iva], d[iva], G[a], M, M, nu, init)
      b  <- which(G >= G[a]); L[a, b] <- L[a, b] + ll[G[b]]
      ll <- cyc_run_val(Xa, t[itr], d[itr], Xv, t[iva], d[iva], M, G[a], M, nu, init)
      b  <- which(G > G[a]);  L[b, a] <- L[b, a] + ll[G[b]]
    }
  }
  best <- which(L == max(L), arr.ind = TRUE)[1, ]
  c(m_eta = G[best[1]], m_mu = G[best[2]])
}

fit_two_stops <- function(X, t, d, m_eta, m_mu, nu = 0.1) {
  init <- fit_fht_null(t, d)
  eta <- rep(init[1], nrow(X)); mu <- rep(init[2], nrow(X))
  gam <- numeric(ncol(X)); bet <- numeric(ncol(X))
  col_ss <- pmax(colSums(X^2), 1e-8)
  for (m in seq_len(max(m_eta, m_mu))) {
    if (m <= m_eta) {
      g  <- fht_ll_grad(eta, mu, t, d)$g_eta
      pe <- as.vector(crossprod(X, g)); j <- which.max(pe^2 / col_ss); s <- nu * pe[j] / col_ss[j]
      gam[j] <- gam[j] + s; eta <- eta + s * X[, j]
    }
    if (m <= m_mu) {
      g  <- fht_ll_grad(eta, mu, t, d)$g_mu
      pm <- as.vector(crossprod(X, g)); j <- which.max(pm^2 / col_ss); s <- nu * pm[j] / col_ss[j]
      bet[j] <- bet[j] + s; mu <- mu + s * X[, j]
    }
  }
  list(g0 = init[1], b0 = init[2], gamma = gam, beta = bet)
}

# ---- Regularized neural network (NN-FHT) ---------------------------------------
# One hidden layer of H tanh units, two linear outputs mapped to
# eta = 3.5 tanh(o1) and mu = 4 tanh(o2); BFGS with l2 weight decay wd,
# exact gradients (12)-(13) in backpropagation, n_starts random starts.
fit_nn_fht_multi <- function(X_tr, t_tr, d_tr, H = 6, wd = 6.0, n_starts = 3, base_seed = 42) {
  n_tr <- nrow(X_tr); p_tr <- ncol(X_tr)
  init <- fit_fht_null(t_tr, d_tr)
  unpack <- function(th) {
    i1 <- p_tr * H; i2 <- i1 + H; i3 <- i2 + H * 2
    list(W1 = matrix(th[1:i1], p_tr, H), b1 = th[(i1 + 1):i2],
         W2 = matrix(th[(i2 + 1):i3], H, 2), b2 = th[(i3 + 1):(i3 + 2)])
  }
  fn <- function(th) {
    u <- unpack(th)
    A <- tanh(sweep(X_tr %*% u$W1, 2, u$b1, "+"))
    out <- sweep(A %*% u$W2, 2, u$b2, "+")
    gr <- fht_ll_grad(3.5 * tanh(out[, 1]), 4.0 * tanh(out[, 2]), t_tr, d_tr)
    val <- -gr$ll + 0.5 * wd * (sum(u$W1^2) + sum(u$W2^2))
    if (!is.finite(val)) 1e12 else val
  }
  gr_fn <- function(th) {
    u <- unpack(th)
    A <- tanh(sweep(X_tr %*% u$W1, 2, u$b1, "+"))
    out <- sweep(A %*% u$W2, 2, u$b2, "+")
    t1 <- tanh(out[, 1]); t2 <- tanh(out[, 2])
    gr <- fht_ll_grad(3.5 * t1, 4.0 * t2, t_tr, d_tr)
    d_out <- cbind(-gr$g_eta * 3.5 * (1 - t1^2), -gr$g_mu * 4.0 * (1 - t2^2))
    d_W2 <- crossprod(A, d_out) + wd * u$W2
    d_b2 <- colSums(d_out)
    d_Z  <- (d_out %*% t(u$W2)) * (1 - A^2)
    d_W1 <- crossprod(X_tr, d_Z) + wd * u$W1
    d_b1 <- colSums(d_Z)
    gv   <- c(as.vector(d_W1), d_b1, as.vector(d_W2), d_b2)
    gv[!is.finite(gv)] <- 0
    gv
  }
  best <- NULL
  for (s in seq_len(n_starts)) {
    set.seed(base_seed + 1000L * s)
    th0 <- c(rnorm(p_tr * H, 0, 0.05), rep(0, H), rnorm(H * 2, 0, 0.05),
             atanh(pmin(pmax(init[1] / 3.5, -0.9), 0.9)),
             atanh(pmin(pmax(init[2] / 4.0, -0.9), 0.9)))
    opt <- optim(th0, fn = fn, gr = gr_fn, method = "BFGS", control = list(maxit = 200))
    if (is.null(best) || opt$value < best$value) best <- opt
  }
  list(params = unpack(best$par))
}

pred_nn_fht <- function(mod, X_new) {
  u <- mod$params
  A <- tanh(sweep(X_new %*% u$W1, 2, u$b1, "+"))
  out <- sweep(A %*% u$W2, 2, u$b2, "+")
  list(eta = 3.5 * tanh(out[, 1]), mu = 4.0 * tanh(out[, 2]))
}

# ---- NKI cohort: data preparation and evaluation metrics -----------------------
# Shared by scripts 03-05 so that all of them use identical data and metrics.
prep_nki <- function() {
  data("nki70", package = "penalized", envir = environment())
  nki <- na.omit(nki70)
  X_clin <- model.matrix(~ Diam + N + ER + Grade + Age, data = nki)[, -1, drop = FALSE]
  X_gene <- as.matrix(nki[, 8:77])
  X_raw  <- cbind(X_clin, X_gene)
  colnames(X_raw) <- make.names(colnames(X_raw), unique = TRUE)
  storage.mode(X_raw) <- "double"
  t_nki <- as.numeric(nki$time); d_nki <- as.numeric(nki$event)
  t_eval  <- seq(0.5, 10.0, length.out = 80)            # IBS grid, 0.5-10 years
  km_cens <- survfit(Surv(t_nki, 1 - d_nki) ~ 1)        # censoring distribution
  list(X_clin = X_clin, X_raw = X_raw, feat_names = colnames(X_raw),
       t_nki = t_nki, d_nki = d_nki, n_nki = nrow(X_raw), p_nki = ncol(X_raw),
       t_eval = t_eval,
       G_t0 = pmax(km_at(km_cens, t_eval), 1e-6),
       G_Ti = pmax(km_at(km_cens, pmax(t_nki - 1e-6, 0)), 1e-6))   # G(T_i-), subject order
}

# IPCW integrated Brier score over t_eval (Graf et al. 1999)
compute_ibs_nki <- function(S_mat) {
  bs <- sapply(seq_along(t_eval), function(j) {
    t0 <- t_eval[j]
    mean((as.numeric(t_nki <= t0 & d_nki == 1) / G_Ti) * (0 - S_mat[, j])^2 +
         (as.numeric(t_nki > t0) / G_t0[j]) * (1 - S_mat[, j])^2)
  })
  sum(diff(t_eval) * (head(bs, -1) + tail(bs, -1)) / 2) / (max(t_eval) - min(t_eval))
}

# Uno's concordance index truncated at tau (Uno et al. 2011)
uno_c_manual <- function(t_v, d_v, risk_v, tau = 10.0) {
  num <- 0; den <- 0
  for (i in which(d_v == 1 & t_v <= tau)) {
    w <- 1 / (G_Ti[i]^2)
    comp <- t_v > t_v[i]
    den <- den + w * sum(comp)
    num <- num + w * (sum(comp & (risk_v[i] > risk_v)) + 0.5 * sum(comp & (risk_v[i] == risk_v)))
  }
  num / den
}
