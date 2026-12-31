# =============================================================================
# Neural Network Models for Group Testing Data
# File: diagnostics.R
# Last updated: December 31, 2026
#
# Description:
#   run_chains(): Runs two independently seeded chains, checks convergence, and
#                 averages posterior predictions over draws and chains.
#
#   diagnostic_indices(): Selects representative grid points using the ranks of
#                         each covariate and the sum of standardized covariates.
#
#   chain_diagnostics(): Computes per-chain effective sample sizes, R-hat
#                        estimates, and Monte Carlo standard errors.
#
#   passes(): Checks the R-hat point estimates and effective sample sizes
#             against the configured limits.
# =============================================================================

run_chains <- function(d, cfg, method, sampler, offsets, keep) {
  seeds <- offsets[[cfg$model]] + 100L * d$dataset_seed + 1:2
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
  ok <- passes(diagnostic, cfg$prediction_limits)
  parameters <- NULL
  if (method == "GAM") {
    parameters <- chain_diagnostics(lapply(chains, function(x) x$parameters))
    ok <- ok && passes(parameters, cfg$parameter_limits)
  }
  if (!ok && !cfg$small) warning(method, " convergence diagnostics flagged this fit")
  pred <- rowMeans(vapply(chains, function(z) colMeans(z$draws), numeric(cfg$n_grid)))
  list(pred_p = pred, seeds = seeds, predictive = diagnostic,
       parameters = parameters, converged = ok)
}

diagnostic_indices <- function(xt) {
  rank_pick <- function(z) {
    k <- pmax(1L, pmin(length(z),
                      as.integer(round(1 + (length(z) - 1) * c(0.02, 0.5, 0.98)))))
    order(z, seq_along(z))[k]
  }
  scaled <- scale(xt)
  if (any(!is.finite(scaled))) stop("Cannot select diagnostic test positions")
  sort(unique(c(unlist(lapply(seq_len(ncol(xt)), function(j)
    rank_pick(xt[, j]))), rank_pick(rowSums(scaled)))))
}

chain_diagnostics <- function(draw_list) {
  stopifnot(length(draw_list) == 2L,
            all(vapply(draw_list, is.matrix, logical(1))),
            identical(colnames(draw_list[[1]]), colnames(draw_list[[2]])),
            nrow(draw_list[[1]]) == nrow(draw_list[[2]]))
  chain_ess <- t(vapply(draw_list, function(z)
    coda::effectiveSize(coda::as.mcmc(z)), numeric(ncol(draw_list[[1]]))))
  rownames(chain_ess) <- paste0("chain", seq_len(nrow(chain_ess)))
  colnames(chain_ess) <- colnames(draw_list[[1]])
  mlist <- do.call(coda::mcmc.list, lapply(draw_list, coda::as.mcmc))
  psrf <- tryCatch(suppressWarnings(coda::gelman.diag(
    mlist, autoburnin = FALSE, multivariate = FALSE)$psrf),
    error = function(e) matrix(NA_real_, ncol(draw_list[[1]]), 2L,
                               dimnames = list(colnames(draw_list[[1]]),
                                               c("Point est.", "Upper C.I."))))
  total_ess <- coda::effectiveSize(mlist)
  sd_draw <- vapply(seq_len(ncol(draw_list[[1]])), function(j)
    sd(c(draw_list[[1]][, j], draw_list[[2]][, j])), numeric(1))
  mcse <- sd_draw / sqrt(total_ess)
  list(ess_per_chain = chain_ess,
       rhat = data.frame(variable = rownames(psrf), point = psrf[, 1],
                         upper = psrf[, 2], row.names = NULL),
       mcse = setNames(mcse, colnames(draw_list[[1]])))
}

passes <- function(z, limits) {
  is.list(z) && all(is.finite(z$rhat$point)) &&
    all(is.finite(z$ess_per_chain)) &&
    max(z$rhat$point) <= limits[["rhat"]] &&
    min(z$ess_per_chain) >= limits[["ess"]]
}
