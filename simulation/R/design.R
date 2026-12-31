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

prediction_grid <- function(cfg, method = NULL) {
  n <- cfg$n_grid
  # The historical IMCEL1 and IMCEL2 drivers evaluated 5,000 unweighted points.
  if (cfg$profile == "snapshot" && identical(method, "unweighted") &&
      cfg$scenario %in% c("M4-moderate", "M4-extreme")) n <- 5000L
  if (cfg$model == "M4") return(cbind(X1 = seq(0, 100, length.out = n)))
  binary <- expand.grid(X2 = 0:1, X3 = 0:1, X4 = 0:1)
  x <- cbind(X1 = seq(-pi/2, pi/2, length.out = n),
             as.matrix(binary[rep(1:8, length.out = n), ]))
  rownames(x) <- NULL
  x
}

reference_grid <- function(cfg, method = NULL) {
  x <- prediction_grid(cfg, method)
  data.frame(test_id = seq_len(nrow(x)), x, Real_p = true_probability(x, cfg$model))
}

draw_covariates <- function(n, cfg) {
  if (cfg$model == "M4") {
    # Preserve the fixed stratum counts and rounding used by the six drivers.
    first <- round(cfg$delta * n)
    x <- round(c(runif(first, 0, 20), runif(n - first, 20, 100)))
    return(cbind(X1 = x[sample.int(n)]))
  }
  cbind(X1 = runif(n, -pi/2, pi/2), X2 = rbinom(n, 1, 0.5),
        X3 = rbinom(n, 1, 0.5), X4 = rbinom(n, 1, 0.5))
}

# Each pool and its individual retests form one independent component.
# Y lists assays per person, Z lists members per assay, C and B index
# individuals and assays by component. All indices are one-based.
dorfman <- function(Y.true, Se, Sp, c) {
  N <- length(Y.true)
  Jmax <- N + N / c
  J <- 1

  Y <- matrix(-99, nrow = N, ncol = 4)
  Z <- matrix(-99, nrow = Jmax, ncol = c + 3)

  for (j in 1:(N / c)) {
    prob <- ifelse(sum(Y.true[((j-1)*c+1):(j*c)]) > 0, Se[1], 1 - Sp[1])
    Z[J, 1] <- rbinom(n = 1, size = 1, prob = prob)
    Z[J, 2] <- c
    Z[J, 3] <- 1
    Z[J, 4:(c+3)] <- ((j-1)*c+1):(j*c)
    Y[((j-1)*c+1):(j*c), 1] <- 0
    Y[((j-1)*c+1):(j*c), 2] <- 1
    Y[((j-1)*c+1):(j*c), 3] <- J
    J <- J + 1
    if (Z[J-1, 1] == 1) {
      for (k in ((j-1)*c+1):(j*c)) {
        prob <- ifelse(Y.true[k] > 0, Se[2], 1 - Sp[2])
        Z[J, 1] <- rbinom(n = 1, size = 1, prob = prob)
        Z[J, 2] <- 1
        Z[J, 3] <- 2
        Z[J, 4] <- k
        Y[k, 1] <- Z[J, 1]
        Y[k, 2] <- 2
        Y[k, 4] <- J
        J <- J + 1
      }
    }
  }

  J <- J - 1
  Z <- Z[1:J, , drop = FALSE]

  return(list("Z" = Z, "Y" = Y))
}

generate_partition <- function(n, cfg) {
  size <- cfg$pool_size
  stopifnot(n %% size == 0L)
  X <- draw_covariates(n, cfg)
  latent <- rbinom(n, 1, true_probability(X, cfg$model))
  assays <- dorfman(latent, cfg$se, cfg$sp, size)
  people <- matrix(seq_len(n), ncol = size, byrow = TRUE)
  master <- assays$Y[people[, 1], 3]
  positive <- assays$Z[master, 1] == 1
  B <- cbind(1 + size * positive, master, matrix(NA_real_, nrow(people), size))
  if (any(positive)) B[positive, 2L + seq_len(size)] <- outer(master[positive], seq_len(size), "+")
  if (!any(positive)) B <- B[, 1:2, drop = FALSE]
  list(X = X, Z = assays$Z, Y = assays$Y,
       C = unname(cbind(size, people)), B = unname(B))
}

generate_dataset <- function(cfg, id) {
  id <- validate_id(id, cfg$datasets)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(id)
  train <- generate_partition(cfg$n_train, cfg)
  val <- generate_partition(cfg$n_val, cfg)
  list(dataset_seed = id, train = train, val = val, X_test = prediction_grid(cfg),
       rng_generation_end = .Random.seed)
}

initial_probability <- function(cfg, id) {
  if (cfg$model == "M4") return(0.05)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(600000L + id)
  runif(1L, 0.01, 0.15)
}
