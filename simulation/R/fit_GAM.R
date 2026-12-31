# =============================================================================
# Neural Network Models for Group Testing Data
# File: fit_GAM.R
# Last updated: December 31, 2026
#
# Description:
#   fit_gam(): Fits a Gaussian predictive process for X1 with linear effects for
#              X2-X4. Returns the posterior mean probabilities and diagnostics
#              from two chains.
# =============================================================================

fit_gam <- function(d, cfg) {
  load_benchmark("GAM")
  path <- file.path(sim_dir, "vendor", "gam")
  compile_cpp(file.path(path, "SampLatent.cpp"), environment())
  # The GPP routine uses V, VtV and M_mat from the enclosing environment.
  source(file.path(path, "BNR_RealData_PP.R"), local = TRUE)
  g <- cfg$gam
  X <- d$train$X
  N <- nrow(X)
  V <- cbind(1, X[, 2:4])
  VtV <- crossprod(V)
  V_test <- cbind(1, d$X_test[, 2:4])
  mcx <- sort(unique(X[, 1]))
  idx <- match(X[, 1], mcx)
  D <- Matrix::Diagonal(x = tabulate(idx, length(mcx)))
  M_mat <- Matrix::sparseMatrix(i = seq_len(N), j = idx, x = 1, dims = c(N, length(mcx)))
  kap <- 2
  mcw <- seq(min(mcx), max(mcx), length.out = g$knots)
  phi_range <- seq(0.01, 100, by = 0.01)
  phi_bound <- function(fraction) {
    distance <- diff(range(mcx)) * fraction
    correlation <- vapply(phi_range, function(phi)
      geoR::matern(distance, phi = phi, kappa = kap), numeric(1))
    phi_range[which.min(abs(correlation - 0.05))]
  }
  phi_min <- phi_bound(0.07)
  phi_max <- phi_bound(0.7)
  stopifnot(is.finite(phi_min), is.finite(phi_max), phi_min < phi_max)
  sampler <- function() {
    fit <- Bayes.NPReg.GT.PP(
      Z = d$train$Z, Y = d$train$Y + 0, Y_obs = d$train$Y[, 1],
      D = D, mcx = mcx, mcw = mcw, n.burn = g$burn, n.keep = g$keep,
      n.thin = g$thin, trphi_tune = 0.1,
      phi_min = phi_min, phi_max = phi_max, phi_0 = (phi_min + phi_max) / 2,
      kap = kap, na = 2L, Se = cfg$se, Sp = cfg$sp, est.error = FALSE,
      prediction_x = d$X_test[, 1])
    stopifnot(identical(as.numeric(fit$X_new), as.numeric(d$X_test[, 1])),
              all(fit$Se == matrix(cfg$se, 2L, g$keep)),
              all(fit$Sp == matrix(cfg$sp, 2L, g$keep)))
    list(draws = t(pnorm(fit$eta_new + V_test %*% fit$beta)),
         parameters = cbind(beta0 = fit$beta[1, ], beta2 = fit$beta[2, ],
                            beta3 = fit$beta[3, ], beta4 = fit$beta[4, ],
                            tau = fit$tau, phi = fit$phi))
  }

  run_chains(d, cfg, "GAM", sampler, cfg$gam_offsets, cfg$gam$keep)
}
