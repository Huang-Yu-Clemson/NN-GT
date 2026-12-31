# Each draw contains complete master pools and all their retests.
resample_pools <- function(data, pool_ids = sample.int(nrow(data$C), nrow(data$C), replace = TRUE)) {
  K <- nrow(data$C)
  if (length(pool_ids) != K || anyNA(pool_ids) ||
      any(pool_ids != floor(pool_ids)) || any(pool_ids < 1 | pool_ids > K)) {
    stop("pool_ids must contain K valid pool row numbers")
  }
  sizes <- as.integer(data$C[pool_ids, 1])
  counts <- as.integer(data$B[pool_ids, 1])
  N <- sum(sizes); J <- sum(counts)
  X <- matrix(NA_real_, N, ncol(data$X), dimnames = list(NULL, colnames(data$X)))
  Y <- matrix(-99, N, ncol(data$Y))
  C <- matrix(NA_real_, K, ncol(data$C))
  B <- matrix(NA_real_, K, ncol(data$B))
  Z <- matrix(-99, J, ncol(data$Z))
  person_offset <- 0L; test_offset <- 0L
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

# Preserve the historical stride of 500 even though the paper uses seeds 1:100.
bootstrap_rng_seed <- function(seed, dataset_seed = 1L) {
  seed <- positive_integer(seed, "Bootstrap seed")
  dataset_seed <- positive_integer(dataset_seed, "Dataset seed")
  if (seed > 100L || dataset_seed > 500L) stop("Use dataset IDs 1:500 and replicates 1:100")
  as.integer((dataset_seed - 1L) * 500L + seed)
}

bootstrap_rng <- function(seed, dataset_seed = 1L) {
  actual_seed <- bootstrap_rng_seed(seed, dataset_seed)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(actual_seed)
  sampling <- .Random.seed
  fitting <- parallel::nextRNGStream(sampling)
  list(actual_seed = actual_seed, sampling = sampling, fitting = fitting)
}

bootstrap_sample <- function(d, seed) {
  states <- bootstrap_rng(seed, d$dataset_seed)
  assign(".Random.seed", states$sampling, envir = .GlobalEnv)
  train_ids <- sample.int(nrow(d$train$C), nrow(d$train$C), replace = TRUE)
  val_ids <- sample.int(nrow(d$val$C), nrow(d$val$C), replace = TRUE)
  sampling_end <- .Random.seed
  list(train = resample_pools(d$train, train_ids),
       val = resample_pools(d$val, val_ids),
       train_pool_ids = train_ids, validation_pool_ids = val_ids,
       rng = c(states, list(sampling_end = sampling_end)))
}
