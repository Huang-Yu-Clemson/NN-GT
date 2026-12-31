# =============================================================================
# Neural Network Models for Group Testing Data
# File: bootstrap.R
# Last updated: December 31, 2026
#
# Description:
#   bootstrap_fits(): Refits the NN for an inclusive range of bootstrap
#                     replicates and saves one prediction table per replicate.
#
#   bootstrap_sample(): Resamples training and validation pools separately and
#                       retains the original prediction grid.
#
#   bootstrap_rng(): Creates separate random number streams for pool sampling
#                    and network initialization.
#
#   resample_pools(): Copies selected pools with all their retests and assigns
#                     new individual and test IDs to each copy.
# =============================================================================

bootstrap_fits <- function(cfg, id, first = 1L, last = cfg$replicates) {
  if (cfg$model == "M4") stop("NN bootstrap refits are available for M1-M3 only")
  id <- validate_id(id, cfg$datasets)
  first <- validate_id(first, cfg$replicates, "First replicate")
  last <- validate_id(last, cfg$replicates, "Last replicate")
  if (first > last) stop("The first replicate cannot exceed the last")
  ref <- reference_grid(cfg)
  folder <- dataset_dir(cfg, id)
  d <- load_dataset(cfg, id)
  # Each replicate starts from fresh weights. Bootstrap jobs can run
  # independently of the original fit on the same simulated dataset.
  for (seed in seq.int(first, last)) {
    path <- boot_path(folder, seed)
    if (file.exists(path)) {
      read_prediction(path, ref)
      next
    }
    message("Bootstrapping ", cfg$scenario, " dataset ", id, " replicate ", seed)
    sampled <- bootstrap_sample(d, seed, cfg)
    fit <- fit_nn(sampled, cfg, rng_state = sampled$rng$fitting)
    write_prediction(path, ref, fit$pred_p)
  }
  invisible(folder)
}

bootstrap_sample <- function(d, seed, cfg) {
  states <- bootstrap_rng(seed, d$dataset_seed, cfg)
  assign(".Random.seed", states$sampling, envir = .GlobalEnv)
  train_ids <- sample.int(nrow(d$train$C), nrow(d$train$C), replace = TRUE)
  val_ids <- sample.int(nrow(d$val$C), nrow(d$val$C), replace = TRUE)
  sampling_end <- .Random.seed
  list(dataset_seed = d$dataset_seed, X_test = d$X_test,
       train = resample_pools(d$train, train_ids),
       val = resample_pools(d$val, val_ids),
       train_pool_ids = train_ids, validation_pool_ids = val_ids,
       rng = c(states, list(sampling_end = sampling_end)))
}

bootstrap_rng <- function(seed, dataset_seed, cfg) {
  seed <- validate_id(seed, cfg$replicates, "Bootstrap replicate")
  dataset_seed <- validate_id(dataset_seed, cfg$datasets)
  actual_seed <- as.integer((dataset_seed - 1L) * cfg$bootstrap_stride + seed)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(actual_seed)
  sampling <- .Random.seed
  fitting <- parallel::nextRNGStream(sampling)
  list(actual_seed = actual_seed, sampling = sampling, fitting = fitting)
}

resample_pools <- function(data, pool_ids = sample.int(nrow(data$C), nrow(data$C), replace = TRUE)) {
  K <- nrow(data$C)
  if (length(pool_ids) != K || anyNA(pool_ids) ||
      any(pool_ids != floor(pool_ids)) || any(pool_ids < 1 | pool_ids > K)) {
    stop("pool_ids must contain K valid pool row numbers")
  }
  sizes <- as.integer(data$C[pool_ids, 1])
  counts <- as.integer(data$B[pool_ids, 1])
  N <- sum(sizes)
  J <- sum(counts)
  X <- matrix(NA_real_, N, ncol(data$X), dimnames = list(NULL, colnames(data$X)))
  Y <- matrix(-99, N, ncol(data$Y))
  C <- matrix(NA_real_, K, ncol(data$C))
  B <- matrix(NA_real_, K, ncol(data$B))
  Z <- matrix(-99, J, ncol(data$Z))
  person_offset <- 0L
  test_offset <- 0L
  for (k in seq_len(K)) {
    old_pool <- pool_ids[k]
    old_people <- as.integer(data$C[old_pool, 1L + seq_len(sizes[k])])
    old_tests <- as.integer(data$B[old_pool, 1L + seq_len(counts[k])])
    new_people <- person_offset + seq_len(sizes[k])
    new_tests <- test_offset + seq_len(counts[k])
    X[new_people, ] <- data$X[old_people, , drop = FALSE]
    Y[new_people, ] <- data$Y[old_people, , drop = FALSE]
    C[k, 1L + seq_len(sizes[k])] <- new_people
    C[k, 1] <- sizes[k]
    B[k, 1L + seq_len(counts[k])] <- new_tests
    B[k, 1] <- counts[k]
    Z[new_tests, ] <- data$Z[old_tests, , drop = FALSE]
    for (j in seq_along(old_tests)) {
      cols <- 3L + seq_len(as.integer(Z[new_tests[j], 2]))
      mapped <- match(Z[new_tests[j], cols], old_people)
      if (anyNA(mapped)) stop("Assay crosses pool boundaries")
      Z[new_tests[j], cols] <- new_people[mapped]
    }
    for (i in seq_along(old_people)) {
      cols <- 2L + seq_len(as.integer(Y[new_people[i], 2]))
      mapped <- match(Y[new_people[i], cols], old_tests)
      if (anyNA(mapped)) stop("Individual references an assay outside its pool")
      Y[new_people[i], cols] <- new_tests[mapped]
    }
    person_offset <- person_offset + sizes[k]
    test_offset <- test_offset + counts[k]
  }
  list(X = X, Z = Z, Y = Y, C = C, B = B)
}
