# =============================================================================
# Neural Network Models for Group Testing Data
# File: fit_BART.R
# Last updated: December 31, 2026
#
# Description:
#   fit_bart(): Fits Bayesian additive regression trees using the known assay
#               accuracies. Returns the posterior mean probabilities and
#               diagnostics from two chains.
# =============================================================================

fit_bart <- function(d, cfg) {
  load_benchmark("BART")
  path <- file.path(sim_dir, "vendor", "bart")
  compile_cpp(file.path(path, "SampLatent.cpp"), environment())
  compile_cpp(file.path(path, "ErrUp.cpp"), environment())
  source(file.path(path, "BART_Up.R"), local = TRUE)
  train <- data.frame(W = ifelse(d$train$Y[, 1] == 1, 1, -1), d$train$X)
  test <- data.frame(W = 0, d$X_test)
  stopifnot(identical(names(train), names(test)))
  b <- cfg$bart
  sampler <- function() {
    # The supplied sampler modifies Y in place. Do not carry its latent
    # statuses into a new chain or another method on this dataset.
    fit <- BART.gt(Z = d$train$Z, Y = d$train$Y + 0, train = train, test = test,
                   GI = b$burn + b$keep, na = 2L, Se = cfg$se, Sp = cfg$sp,
                   m = b$trees, est.error = FALSE)
    list(draws = fit$pmat.te[b$burn + seq_len(b$keep), , drop = FALSE])
  }

  run_chains(d, cfg, "BART", sampler, cfg$bart_offsets, cfg$bart$keep)
}
