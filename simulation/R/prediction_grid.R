# =============================================================================
# Neural Network Models for Group Testing Data
# File: prediction_grid.R
# Last updated: December 31, 2026
#
# Description:
#   prediction_grid(): Constructs the grid of covariate values at which all
#                      fitted models in a scenario predict infection
#                      probabilities.
#
#   reference_grid(): Adds a point identifier (test_id) and the true infection
#                     probability (Real_p) to each row of the prediction grid.
# =============================================================================

prediction_grid <- function(cfg) {
  n <- cfg$n_grid
  if (cfg$model == "M4") return(cbind(X1 = seq(0, 100, length.out = n)))
  binary <- expand.grid(X2 = 0:1, X3 = 0:1, X4 = 0:1)
  x <- cbind(X1 = seq(-pi/2, pi/2, length.out = n),
             as.matrix(binary[rep(1:8, length.out = n), ]))
  rownames(x) <- NULL
  x
}

reference_grid <- function(cfg) {
  x <- prediction_grid(cfg)
  data.frame(test_id = seq_len(nrow(x)), x, Real_p = true_probability(x, cfg$model))
}
