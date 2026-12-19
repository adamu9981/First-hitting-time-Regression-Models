# ==============================================================================
# Figures 1-3 (Lifetime Data Analysis style: 119 mm wide, Helvetica, panels (a),
# (b), no titles; colour with line types kept so they read in black and white).
# Each figure is saved as EPS (for submission) and PDF in figures/.
# Needs results/e1684_fit.rds (02_e1684.R) and results/nki_fig3.rds (05_nki_followup.R).
# ==============================================================================
source("R/setup.R")

save_both <- function(name, width, height, draw) {
  cairo_ps(file.path("figures", paste0(name, ".eps")), width = width, height = height, family = "Helvetica")
  draw(); invisible(dev.off())
  cairo_pdf(file.path("figures", paste0(name, ".pdf")), width = width, height = height, family = "Helvetica")
  draw(); invisible(dev.off())
  cat("Saved figures/", name, ".eps and .pdf\n", sep = "")
}
W <- 4.69   # 119 mm

col_blue  <- "#1F77B4"   # observation arm / no event / low risk / away from boundary
col_red   <- "#D62728"   # interferon arm / event / high risk / toward boundary
col_green <- "#2CA02C"   # mean trend (Fig. 1)
col_thr   <- "#9467BD"   # relapse threshold (Fig. 1)

e1684 <- readRDS("results/e1684_fit.rds")
ecog <- e1684$ecog; fit_w <- e1684$fit_w; X1_e <- e1684$X1_e; X2_e <- e1684$X2_e

# ---- Figure 1: simulated latent paths at the E1684 estimates ----------------------
mu_obs <- fit_w$par[4]                 # beta_0
mu_ifn <- fit_w$par[4] + fit_w$par[5]  # beta_0 + beta_TRT
y0_hat <- exp(fit_w$par[1])            # exp(gamma_0)

sim_paths <- function(mu, n_paths = 30, t_max = 10, dt = 0.01, seed = 1684) {
  set.seed(seed)                       # same random numbers in both panels
  tt <- seq(0, t_max, by = dt)
  lapply(seq_len(n_paths), function(i) {
    y   <- c(0, cumsum(mu * dt + sqrt(dt) * rnorm(length(tt) - 1)))
    hit <- which(y >= y0_hat)[1]
    if (!is.na(hit)) list(t = tt[1:hit], y = c(y[seq_len(hit - 1)], y0_hat), hit = TRUE)
    else             list(t = tt,        y = y,                             hit = FALSE)
  })
}
p_obs <- sim_paths(mu_obs); p_ifn <- sim_paths(mu_ifn)
ylim1 <- range(c(unlist(lapply(c(p_obs, p_ifn), `[[`, "y")), y0_hat))

draw_fig1 <- function() {
  par(mfrow = c(1, 2), mar = c(4, 4, 1.5, 0.5), oma = c(1.4, 0, 0, 0),
      cex = 0.7, las = 1, mgp = c(2.6, 0.7, 0))
  for (k in 1:2) {
    P  <- if (k == 1) p_obs else p_ifn
    mu <- if (k == 1) mu_obs else mu_ifn
    plot(NA, xlim = c(0, 10), ylim = ylim1, xlab = "Years",
         ylab = if (k == 1) "Latent log-burden" else "")
    for (p in P) if (!p$hit) lines(p$t, p$y, col = adjustcolor(col_blue, 0.75), lwd = 0.7)
    for (p in P) if ( p$hit) lines(p$t, p$y, col = col_red, lwd = 0.7)
    for (p in P) if ( p$hit) points(tail(p$t, 1), y0_hat, pch = 16, cex = 0.6, col = col_red)
    abline(h = y0_hat, lty = 2, lwd = 1.5, col = col_thr)
    abline(a = 0, b = mu, lty = 4, lwd = 1.5, col = col_green)
    mtext(c("(a)", "(b)")[k], side = 3, adj = 0, line = 0.3, font = 2)
    n_hit <- sum(vapply(P, `[[`, logical(1), "hit"))
    mtext(sprintf("%s: %d/%d relapse", c("Observation", "Interferon")[k], n_hit, length(P)),
          side = 3, adj = 1, line = 0.3, cex = 0.6)
  }
  par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE)
  plot(0, 0, type = "n", bty = "n", xaxt = "n", yaxt = "n", xlab = "", ylab = "")
  labs <- c("Relapse", "No relapse by 10 years", "Threshold", "Mean trend")
  legend("bottom", horiz = TRUE, bty = "n", cex = 0.95, xpd = NA, x.intersp = 0.6,
         text.width = strwidth(labs, cex = 0.95) * 1.15,   # each entry as wide as its label
         lty = c(1, 1, 2, 4), lwd = c(0.7, 0.7, 1.5, 1.5), pch = c(16, NA, NA, NA),
         col = c(col_red, col_blue, col_thr, col_green), legend = labs)
}
save_both("Fig1", W, 2.9, draw_fig1)

# ---- Figure 2: Kaplan-Meier vs fitted FHT survival, averaged over each arm -------
grid_t <- seq(0.01, 10, length.out = 300)
eta_i  <- as.vector(X1_e %*% fit_w$par[1:3])
mu_i   <- as.vector(X2_e %*% fit_w$par[4:7])
S_marg <- function(arm) {
  idx <- ecog$TRT == arm
  vapply(grid_t, function(tt) mean(fht_S_lam(tt, exp(eta_i[idx]), mu_i[idx], 0)), numeric(1))
}
S_obs <- S_marg(0); S_ifn <- S_marg(1)
km_e  <- survfit(Surv(FAILTIME, FAILCENS) ~ TRT, data = ecog)

draw_fig2 <- function() {
  par(mar = c(4, 4, 0.8, 0.5), cex = 0.75, las = 1, mgp = c(2.6, 0.7, 0))
  plot(km_e, lty = c(1, 2), lwd = 1, mark.time = TRUE, mark = 3, cex = 0.5,
       col = c(col_blue, col_red), xlim = c(0, 10), ylim = c(0, 1),
       xlab = "Years since randomization", ylab = "Relapse-free survival")
  lines(grid_t, S_obs, lty = 1, lwd = 2.6, col = adjustcolor(col_blue, 0.6))
  lines(grid_t, S_ifn, lty = 2, lwd = 2.6, col = adjustcolor(col_red, 0.6))
  legend("topright", bty = "n", lty = c(1, 2, 1, 2), lwd = c(1, 1, 2.6, 2.6),
         col = c(col_blue, col_red, adjustcolor(col_blue, 0.6), adjustcolor(col_red, 0.6)),
         legend = c("Observation, Kaplan-Meier", "Interferon, Kaplan-Meier",
                    "Observation, FHT model", "Interferon, FHT model"))
}
save_both("Fig2", W, 3.3, draw_fig2)

# ---- Figure 3: NKI risk groups and largest drift coefficients -------------------
nki3 <- readRDS("results/nki_fig3.rds"); km_grp <- nki3$km_grp; dr <- nki3$dr

draw_fig3 <- function() {
  par(mfrow = c(1, 2), cex = 0.7, las = 1, mgp = c(2.6, 0.7, 0))
  par(mar = c(4, 4, 1.5, 0.5))
  plot(km_grp, lty = c(1, 2), lwd = 1.5, mark.time = TRUE, mark = 3, cex = 0.5,
       col = c(col_blue, col_red), xlab = "Years", ylab = "Metastasis-free survival", ylim = c(0, 1))
  legend("bottomleft", c("Low risk", "High risk"), lty = c(1, 2), lwd = 1.5,
         col = c(col_blue, col_red), bty = "n")
  mtext("(a)", side = 3, adj = 0, line = 0.3, font = 2)
  par(mar = c(4, 7, 1.5, 1))
  xl <- range(c(0, dr$drift)); xl <- xl + c(-0.08, 0.08) * diff(xl)   # axis covers every bar
  barplot(dr$drift, names.arg = gsub("_", " ", dr$Feature), horiz = TRUE, las = 1, xlim = xl,
          density = ifelse(dr$drift < 0, 30, -1),
          col = ifelse(dr$drift < 0, col_blue, col_red), border = ifelse(dr$drift < 0, col_blue, col_red),
          xlab = "Drift coefficient (standardized)", cex.lab = 0.9)
  abline(v = 0)
  mtext("(b)", side = 3, adj = 0, line = 0.3, font = 2)
}
save_both("Fig3", W, 2.6, draw_fig3)
