# =============================================================================
# Neural Network Models for Group Testing Data
# File: config.R
# Last updated: December 31, 2026
#
# Description:
#   methods_for(): Lists the estimation methods available for each simulation
#                  scenario.
#
#   settings(): Defines sample sizes, assay parameters, optimization settings,
#               random seed offsets, and the smaller demo settings.
#
#   dependencies(): Lists the R packages required by each method.
# =============================================================================

# Edit the study settings here. Each array task runs a single dataset.
regular <- c("M1", "M2", "M3")
imbalance <- c("M4-balanced" = 0.2, "M4-moderate" = 0.02, "M4-extreme" = 0.002)
scenarios <- c(regular, names(imbalance))
n_datasets <- 500L
n_bootstrap <- 100L

methods_for <- function(scenario) {
  if (scenario %in% regular) c("NN", "L1", "L2", "GAM", "BART")
  else if (scenario %in% names(imbalance)) c("unweighted", "weighted")
  else stop("Unknown scenario. Choose one of ", paste(scenarios, collapse = ", "))
}

settings <- function(scenario, small = FALSE) {
  methods <- methods_for(scenario)
  m4 <- scenario %in% names(imbalance)
  cfg <- list(
    scenario = scenario, model = if (m4) "M4" else scenario,
    delta = if (m4) unname(imbalance[scenario]) else NULL,
    methods = methods, small = small,

    # Sample sizes and assay accuracy, ordered by pooled and individual tests.
    datasets = n_datasets, replicates = n_bootstrap,
    n_train = 20000L, n_val = 5000L, n_grid = 500L, pool_size = 4L,
    se = c(0.95, 0.98), sp = c(0.98, 0.99),

    # Neural network and EM. The last entry of nodes is the output width.
    nodes = c(50L, 50L, 50L, 1L), rate = 0.01,
    epochs = if (m4) 20000L else 2000L,
    tolerance = 1e-5, max_em = Inf,

    # Two chains per Bayesian benchmark.
    bart = list(trees = 200L, burn = 3000L, keep = 3000L),
    gam = list(knots = 100L, burn = 3000L, keep = 1500L, thin = 5L),
    prediction_limits = c(rhat = 1.05, ess = 50),
    parameter_limits = c(rhat = 1.10, ess = 20),

    # Random seeds. Each dataset has its own block of bootstrap seeds.
    initial_seed_offset = 600000L,
    bootstrap_stride = 500L,
    bart_offsets = c(M1 = 3500000L, M2 = 3300000L, M3 = 3100000L),
    gam_offsets = c(M1 = 3600000L, M2 = 3400000L, M3 = 3200000L)
  )

  # Only the demo commands use these reduced settings.
  if (small) {
    cfg$datasets <- 2L
    cfg$replicates <- 3L
    cfg$n_train <- 400L
    cfg$n_val <- 100L
    cfg$epochs <- 4L
    cfg$max_em <- 3L
    cfg$nodes <- c(8L, 8L, 8L, 1L)
    cfg$bart <- list(trees = 10L, burn = 10L, keep = 20L)
    cfg$gam <- list(knots = 10L, burn = 10L, keep = 20L, thin = 1L)
  }
  if (cfg$replicates > cfg$bootstrap_stride)
    stop("Increase bootstrap_stride to keep dataset seed blocks separate")
  cfg
}

dependencies <- function(method) {
  switch(method,
    GAM = c("Rcpp", "mvtnorm", "msm", "ltsa", "geoR", "Matrix", "coda"),
    BART = c("Rcpp", "msm", "dbarts", "coda"),
    c("Rcpp", "RcppArmadillo"))
}
