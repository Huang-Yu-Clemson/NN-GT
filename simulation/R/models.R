# =============================================================================
# Neural Network Models for Group Testing Data
# File: models.R
# Last updated: December 31, 2026
#
# Description:
#   true_probability(): Computes the true conditional probability of infection
#                       given the covariates under simulation models M1-M4.
#
#   draw_covariates(): Generates X1-X4 for M1-M3. For M4, draws X1 from two
#                      intervals in fixed proportions, rounds the values to
#                      integers, and shuffles them.
# =============================================================================

# Data-generating models from Section 3. Input is always the raw covariate matrix.
true_probability <- function(X, model) {
  stopifnot(is.matrix(X), ncol(X) == (if (model == "M4") 1L else 4L),
            all(is.finite(X)))
  x1 <- X[, 1]
  if (model == "M4") return(plogis(-4 + 3 * sin(pi * x1 / 100 + pi / 4)))
  x2 <- X[, 2]
  x3 <- X[, 3]
  x4 <- X[, 4]
  eta <- switch(model,
    M1 = -3.5 + 0.5 * x1 + 0.25 * x2 + 0.75 * x3 + x4,
    M2 = -2.5 + 0.6 * x1 * (-1.25 + 0.5 * x2 + x3 + 2 * x4),
    M3 = -2.5 + sin(1.5 * x1) * (-1.5 + 0.75 * x2 + x3 + 1.75 * x4),
    stop("Unknown generating model"))
  plogis(eta)
}

draw_covariates <- function(n, cfg) {
  if (cfg$model == "M4") {
    # Fix the two stratum sizes before rounding X1 and shuffling the subjects.
    first <- round(cfg$delta * n)
    x <- round(c(runif(first, 0, 20), runif(n - first, 20, 100)))
    return(cbind(X1 = x[sample.int(n)]))
  }
  cbind(X1 = runif(n, -pi/2, pi/2), X2 = rbinom(n, 1, 0.5),
        X3 = rbinom(n, 1, 0.5), X4 = rbinom(n, 1, 0.5))
}
