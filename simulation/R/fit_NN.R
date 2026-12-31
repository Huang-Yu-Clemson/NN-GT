# =============================================================================
# Neural Network Models for Group Testing Data
# File: fit_NN.R
# Last updated: December 31, 2026
#
# Description:
#   fit_nn(): Fits the neural network by EM.
#
#   case_weights(): Computes inverse-frequency weights with mean one for
#                   weighted M4 fits.
#
#   predict_nn(): Evaluates the fitted network at the supplied covariate values
#                 and returns infection probabilities.
# =============================================================================

fit_nn <- function(d, cfg, method = "NN", rng_state = d$rng_generation_end) {
  train <- d$train
  val <- d$val
  weights <- case_weights(train$X, method)

  # The first M-step initializes a fresh network. Subsequent steps start
  # from the parameters selected in the preceding EM iteration.
  m_step <- function(target, current) {
    train_network(train$X, target, weights, val$X, val$C, val$B, val$Z,
                  cfg$se, cfg$sp, cfg$nodes, cfg$rate, cfg$epochs, current)
  }

  fit_em(d, cfg, initial_model = list(), m_step = m_step,
         predict_fn = predict_nn, rng_state = rng_state)
}

case_weights <- function(X, method) {
  if (method != "weighted") return(rep(1, nrow(X)))
  group <- match(X[, 1], unique(X[, 1]))
  w <- 1 / tabulate(group)[group]
  w / mean(w)
}

predict_nn <- function(X, model) {
  A <- X
  layers <- length(model$weights)
  for (j in seq_len(layers)) {
    A <- sweep(A %*% model$weights[[j]], 2, as.numeric(model$biases[[j]]), "+")
    if (j < layers) A <- pmax(A, 0)
  }
  as.numeric(plogis(A))
}
