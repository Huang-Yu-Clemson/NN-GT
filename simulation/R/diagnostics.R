# Two-chain convergence checks shared by GAM and BART.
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

passes <- function(z, rhat_limit, ess_limit) {
  is.list(z) && all(is.finite(z$rhat$point)) &&
    all(is.finite(z$ess_per_chain)) &&
    max(z$rhat$point) <= rhat_limit &&
    min(z$ess_per_chain) >= ess_limit
}
