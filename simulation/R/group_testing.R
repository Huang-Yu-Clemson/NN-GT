# =============================================================================
# Neural Network Models for Group Testing Data
# File: group_testing.R
# Last updated: December 31, 2026
#
# Description:
#   dorfman(): Simulates pooled tests and individual retests of members of
#              positive pools using the specified sensitivities and
#              specificities.
#
#   fit_em(): Runs the common EM loop for the NN and GLMs. Tracks the observed
#             training log-likelihood and checks convergence.
#
#   expectation(): Computes conditional infection probabilities by exact
#                  enumeration within each master pool.
#
#   initial_probability(): Returns the initial infection probability for the
#                          first E-step.
# =============================================================================

# Each master pool and its individual retests form one testing component.
# Each row of Y stores a person's initial status, test count, and test IDs.
# Each row of Z stores a test result, pool size, assay type, and member IDs.
# All IDs are one-based. Unused matrix entries are marked with -99.
dorfman <- function(latent, se, sp, pool_size) {
  n <- length(latent)
  n_pools <- n %/% pool_size
  Y <- matrix(-99, nrow = n, ncol = 4L)
  Z <- matrix(-99, nrow = n_pools + n, ncol = pool_size + 3L)
  test_id <- 0L

  for (pool in seq_len(n_pools)) {
    members <- (pool - 1L) * pool_size + seq_len(pool_size)
    prob <- if (any(latent[members] == 1)) se[1] else 1 - sp[1]
    result <- rbinom(1L, 1L, prob)
    test_id <- test_id + 1L
    Z[test_id, ] <- c(result, pool_size, 1L, members)
    Y[members, 1] <- 0
    Y[members, 2] <- 1
    Y[members, 3] <- test_id

    # Only members of a positive pool receive individual retests.
    if (result == 0) next
    for (person in members) {
      prob <- if (latent[person] == 1) se[2] else 1 - sp[2]
      result <- rbinom(1L, 1L, prob)
      test_id <- test_id + 1L
      Z[test_id, 1:4] <- c(result, 1L, 2L, person)
      Y[person, 1] <- result
      Y[person, 2] <- 2
      Y[person, 4] <- test_id
    }
  }
  list(Z = Z[seq_len(test_id), , drop = FALSE], Y = Y)
}

# The E-step, likelihood, and stopping rule are shared by the NN and GLMs.
# Each method supplies its own M-step and prediction function.
fit_em <- function(d, cfg, initial_model, m_step, predict_fn,
                   rng_state = NULL, keep_best = FALSE) {
  load_core()
  train <- d$train
  p0 <- initial_probability(cfg, d$dataset_seed)
  if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = .GlobalEnv)
  p <- rep(p0, nrow(train$X))
  current <- initial_model
  previous <- NA_real_
  best <- -Inf
  trace <- list()
  k <- 0L

  while (k < cfg$max_em) {
    k <- k + 1L
    target <- expectation(train, p, cfg)
    current <- m_step(target, current)
    p <- predict_fn(train$X, current)
    ll <- loglik_cpp(train$C, train$B, train$Z, p, cfg$se, cfg$sp,
                     seq_len(nrow(train$C)))
    if (!is.finite(ll)) stop("Non-finite training likelihood at iteration ", k)
    change <- if (k == 1L) Inf else abs(ll - previous) / max(abs(previous), .Machine$double.eps)

    # Only the neural network has epoch-level diagnostics.
    nn <- is.list(current)
    trace[[k]] <- data.frame(iteration = k, training = ll, change = change,
                             epoch = if (nn) current$epoch else NA_integer_,
                             validation = if (nn) current$validation else NA_real_,
                             initial_H = if (nn) current$initial_H else NA_real_,
                             selected_H = if (nn) current$selected_H else NA_real_)
    if (keep_best && ll > best) {
      best <- ll
      best_model <- current
    }
    previous <- ll
    if (change < cfg$tolerance) break
  }

  if (change >= cfg$tolerance && !cfg$small) stop("EM failed to reach tolerance")
  model <- if (keep_best) best_model else current
  list(pred_p = predict_fn(d$X_test, model), model = model,
       trace = do.call(rbind, trace), initial_p = p0, converged = change < cfg$tolerance)
}

expectation <- function(train, p, cfg) {
  EnumeratePosteriorEi(nrow(train$X), p, train$C, train$B, train$Z, cfg$se, cfg$sp)
}

initial_probability <- function(cfg, id) {
  if (cfg$model == "M4") return(0.05)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(cfg$initial_seed_offset + id)
  runif(1L, 0.01, 0.15)
}
