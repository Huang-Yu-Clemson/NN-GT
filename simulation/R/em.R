# Shared EM driver for the neural network and both group-testing GLMs.
compile_cpp <- function(path, env) {
  cache <- Sys.getenv("NNGT_CACHE", tempdir())
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  Rcpp::sourceCpp(path, env = env, cacheDir = cache)
}

load_core <- function(cfg) {
  need("NN")
  env <- environment(load_core)
  if (!exists("train_network", envir = env, inherits = FALSE))
    compile_cpp(file.path(sim_dir, "src", "group_testing.cpp"), env)
  if (cfg$gibbs && !exists("legacy_sweep", envir = env, inherits = FALSE))
    compile_cpp(file.path(sim_dir, "src", "legacy_sampler.cpp"), env)
}

features <- function(X, method) {
  if (method != "L2") return(X)
  # Four main effects plus all six pairwise interactions. The GLM adds the intercept.
  stopifnot(ncol(X) == 4L)
  x1 <- X[, 1]
  x2 <- X[, 2]
  x3 <- X[, 3]
  x4 <- X[, 4]
  unname(cbind(X, x1*x2, x1*x3, x1*x4, x2*x3, x2*x4, x3*x4))
}

case_weights <- function(X, method) {
  if (method != "weighted") return(rep(1, nrow(X)))
  group <- match(X[, 1], unique(X[, 1]))
  w <- 1 / tabulate(group)[group]
  w / mean(w)
}

expectation <- function(train, p, cfg) {
  n <- nrow(train$X)
  if (!cfg$gibbs)
    return(EnumeratePosteriorEi(n, p, train$C, train$B, train$Z, cfg$se, cfg$sp))

  # Only the historical imbalance study used a Gibbs E-step. Work on a
  # private copy of Y because the sampler updates latent statuses in place.
  Y <- train$Y + 0
  total <- numeric(n)
  for (i in seq_len(cfg$gibbs)) {
    Y[, 1] <- legacy_sweep(n, p, Y, train$Z, runif(n), cfg$se, cfg$sp, 2L)
    total <- total + Y[, 1]
  }
  total / cfg$gibbs
}

logistic_update <- function(X, target, initial) {
  design <- cbind(1, X)
  loss <- function(beta) {
    z <- drop(design %*% beta)
    sum(pmax(z, 0) - target * z + log1p(exp(-abs(z))))
  }
  # Same optimizer and intercept convention as the original LR drivers.
  optim(initial, loss)$par
}

predict_fit <- function(X, model, method) {
  A <- features(X, method)
  if (method %in% c("L1", "L2")) return(plogis(drop(cbind(1, A) %*% model)))
  layers <- length(model$weights)
  for (j in seq_len(layers)) {
    A <- sweep(A %*% model$weights[[j]], 2, as.numeric(model$biases[[j]]), "+")
    if (j < layers) A <- pmax(A, 0)
  }
  as.numeric(plogis(A))
}

fit_em <- function(d, cfg, method, initial_p, state) {
  load_core(cfg)
  assign(".Random.seed", state, envir = .GlobalEnv)
  train <- d$train
  val <- d$val
  X <- features(train$X, method)
  weights <- case_weights(X, method)
  p <- rep(initial_p, nrow(X))
  nn <- !method %in% c("L1", "L2")
  current <- if (nn) list() else numeric(ncol(X) + 1L)
  previous <- NA_real_
  best <- -Inf
  trace <- list()

  k <- 0L
  while (k < cfg$max_em) {
    k <- k + 1L
    target <- expectation(train, p, cfg)
    if (nn) {
      current <- train_network(X, target, weights, val$X, val$C, val$B, val$Z,
                               cfg$se, cfg$sp, cfg$nodes, cfg$rate, cfg$epochs,
                               current, cfg$screen)
    } else {
      current <- logistic_update(X, target, current)
    }
    p <- predict_fit(train$X, current, method)
    ll <- loglik_cpp(train$C, train$B, train$Z, p, cfg$se, cfg$sp, seq_len(nrow(train$C)))
    if (!is.finite(ll)) stop("Non-finite training likelihood at iteration ", k)
    change <- if (k == 1L) Inf else abs(ll - previous) / max(abs(previous), .Machine$double.eps)
    trace[[k]] <- data.frame(iteration = k, training = ll, change = change,
                             epoch = if (nn) current$epoch else NA_integer_,
                             validation = if (nn) current$validation else NA_real_,
                             initial_H = if (nn) current$initial_H else NA_real_,
                             selected_H = if (nn) current$selected_H else NA_real_)
    if (ll > best) {
      best <- ll
      best_model <- current
    }
    previous <- ll
    if (change < cfg$tolerance) break
  }
  if (change >= cfg$tolerance && !cfg$small) stop("EM failed to reach tolerance")
  model <- if (nn) current else best_model
  list(pred_p = predict_fit(d$X_test, model, method), model = model,
       trace = do.call(rbind, trace), initial_p = initial_p, converged = change < cfg$tolerance)
}
