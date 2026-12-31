# Adapters for the two group-testing benchmarks. Each sampler gets a
# private environment because both author implementations export SampLatent.
bart_sampler <- function(d, cfg) {
  path <- file.path(sim_dir, "vendor", "bart")
  compile_cpp(file.path(path, "SampLatent.cpp"), environment())
  compile_cpp(file.path(path, "ErrUp.cpp"), environment())
  source(file.path(path, "BART_Up.R"), local = TRUE)
  train <- data.frame(W = ifelse(d$train$Y[, 1] == 1, 1, -1), d$train$X)
  test <- data.frame(W = 0, d$X_test)
  stopifnot(identical(names(train), names(test)))
  b <- cfg$bart
  function() {
    # The supplied sampler modifies Y in place. Do not carry its latent
    # statuses into a new chain or another method on this dataset.
    fit <- BART.gt(Z = d$train$Z, Y = d$train$Y + 0, train = train, test = test,
                   GI = b$burn + b$keep, na = 2L, Se = cfg$se, Sp = cfg$sp,
                   m = b$trees, est.error = FALSE)
    list(draws = fit$pmat.te[b$burn + seq_len(b$keep), , drop = FALSE])
  }
}

gam_sampler <- function(d, cfg) {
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
  function() {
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
}

fit_bayesian <- function(d, cfg, method) {
  need(method)
  # The authors' R code calls package functions by unqualified names.
  for (pkg in dependencies(method))
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  rng_base <- if (method == "BART") c(M1 = 3500000L, M2 = 3300000L, M3 = 3100000L)
              else c(M1 = 3600000L, M2 = 3400000L, M3 = 3200000L)
  seeds <- rng_base[[cfg$model]] + 100L * d$dataset_seed + 1:2
  sampler <- if (method == "BART") bart_sampler(d, cfg) else gam_sampler(d, cfg)
  keep <- if (method == "BART") cfg$bart$keep else cfg$gam$keep
  index <- diagnostic_indices(d$X_test)
  chains <- lapply(seeds, function(seed) {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(seed)
    chain <- sampler()
    stopifnot(identical(dim(chain$draws), c(keep, cfg$n_grid)),
              all(is.finite(chain$draws)), all(chain$draws >= 0 & chain$draws <= 1))
    chain
  })
  diagnostic <- chain_diagnostics(lapply(chains, function(z) {
    x <- z$draws[, index, drop = FALSE]
    colnames(x) <- sprintf("p_%04d", index)
    x
  }))
  ok <- passes(diagnostic, 1.05, 50)
  parameters <- NULL
  if (method == "GAM") {
    parameters <- chain_diagnostics(lapply(chains, function(x) x$parameters))
    ok <- ok && passes(parameters, 1.10, 20)
  }
  if (!ok && !cfg$small) warning(method, " convergence diagnostics flagged this fit")
  pred <- rowMeans(vapply(chains, function(z) colMeans(z$draws), numeric(cfg$n_grid)))
  list(pred_p = pred, seeds = seeds, predictive = diagnostic,
       parameters = parameters, converged = ok)
}
