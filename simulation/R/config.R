# The six named scenarios correspond to Sections 3.1 and 3.3.
regular <- c("M1", "M2", "M3")
imbalance <- c("M4-balanced" = 0.2, "M4-moderate" = 0.02, "M4-extreme" = 0.002)
scenarios <- c(regular, names(imbalance))
methods_for <- function(scenario) {
  if (scenario %in% regular) c("NN", "L1", "L2", "GAM", "BART")
  else if (scenario %in% names(imbalance)) c("unweighted", "weighted")
  else stop("Unknown scenario. Choose one of ", paste(scenarios, collapse = ", "))
}

settings <- function(scenario, profile = Sys.getenv("NNGT_PROFILE", "manuscript"),
                     small = FALSE) {
  if (!profile %in% c("manuscript", "snapshot")) stop("Invalid NNGT_PROFILE")
  methods <- methods_for(scenario)
  m4 <- scenario %in% names(imbalance)
  cfg <- list(scenario = scenario, model = if (m4) "M4" else scenario,
              delta = if (m4) unname(imbalance[scenario]) else NULL,
              profile = profile, small = small, methods = methods,
              datasets = 500L, replicates = 100L, n_grid = 500L,
              n_train = 20000L, n_val = 5000L, pool_size = 4L,
              se = c(0.95, 0.98), sp = c(0.98, 0.99),
              nodes = c(50L, 50L, 50L, 1L), rate = 0.01,
              epochs = if (m4) 20000L else 2000L,
              tolerance = 1e-5, max_em = Inf,
              screen = profile == "manuscript",
              gibbs = if (m4 && profile == "snapshot") 5000L else 0L,
              bart = list(trees = 200L, burn = 3000L, keep = 3000L),
              gam = list(knots = 100L, burn = 3000L, keep = 1500L, thin = 5L))
  # These reduced settings are for the demo only. Never pool its results.
  if (small) {
    cfg$datasets <- 2L
    cfg$replicates <- 3L
    cfg$n_train <- 400L
    cfg$n_val <- 100L
    cfg$epochs <- 4L
    cfg$max_em <- 3L
    cfg$nodes <- c(8L, 8L, 8L, 1L)
    if (cfg$gibbs > 0L) cfg$gibbs <- 5L
    cfg$bart <- list(trees = 10L, burn = 10L, keep = 20L)
    cfg$gam <- list(knots = 10L, burn = 10L, keep = 20L, thin = 1L)
  }
  cfg
}

positive_integer <- function(x, label) {
  z <- suppressWarnings(as.numeric(x))
  if (length(z) != 1L || !is.finite(z) || z < 1 ||
      z != floor(z) || z > .Machine$integer.max) stop(label, " must be a positive integer")
  as.integer(z)
}

validate_id <- function(id, maximum, label = "Dataset ID") {
  id <- positive_integer(id, label)
  if (id > maximum) stop(label, " must be in 1:", maximum)
  id
}

dependencies <- function(method) {
  switch(method,
    GAM = c("Rcpp", "mvtnorm", "msm", "ltsa", "geoR", "Matrix", "coda"),
    BART = c("Rcpp", "msm", "dbarts", "coda"),
    c("Rcpp", "RcppArmadillo"))
}

need <- function(method) {
  pkgs <- dependencies(method)
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the following R packages for ", method,
                            " first: ", paste(missing, collapse = ", "))
}
