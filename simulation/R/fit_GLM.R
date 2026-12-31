# =============================================================================
# Neural Network Models for Group Testing Data
# File: fit_GLM.R
# Last updated: December 31, 2026
#
# Description:
#   fit_glm(): Fits GLM-L1 or GLM-L2 by EM and retains the coefficients with the
#              highest observed training log-likelihood.
#
#   glm_features(): Uses four main effects for L1 and adds all six pairwise
#                   interactions for L2.
#
#   logistic_update(): Fits logistic regression to the conditional infection
#                      probabilities in the GLM M-step.
# =============================================================================

fit_glm <- function(d, cfg, method) {
  X <- glm_features(d$train$X, method)
  design <- cbind(1, X)
  m_step <- function(target, current) {
    logistic_update(design, target, current)
  }
  predict_glm <- function(x, beta) {
    plogis(drop(cbind(1, glm_features(x, method)) %*% beta))
  }

  fit_em(d, cfg, initial_model = numeric(ncol(design)), m_step = m_step,
         predict_fn = predict_glm, keep_best = TRUE)
}

glm_features <- function(X, method) {
  if (method != "L2") return(X)
  # Four main effects plus all six pairwise interactions. The GLM adds the intercept.
  stopifnot(ncol(X) == 4L)
  x1 <- X[, 1]
  x2 <- X[, 2]
  x3 <- X[, 3]
  x4 <- X[, 4]
  unname(cbind(X, x1*x2, x1*x3, x1*x4, x2*x3, x2*x4, x3*x4))
}

logistic_update <- function(design, target, initial) {
  loss <- function(beta) {
    z <- drop(design %*% beta)
    sum(pmax(z, 0) - target * z + log1p(exp(-abs(z))))
  }
  optim(initial, loss)$par
}
