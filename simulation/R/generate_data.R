# =============================================================================
# Neural Network Models for Group Testing Data
# File: generate_data.R
# Last updated: December 31, 2026
#
# Description:
#   load_dataset(): Loads the shared dataset for a scenario and ID, generating
#                   it once if the file is missing.
#
#   generate_dataset(): Uses the dataset ID as the seed and returns the training
#                       and validation sets, the prediction grid, and the final
#                       random number generator state.
#
#   generate_partition(): Simulates covariates, infection statuses, and test
#                         outcomes for one training or validation set. Indexes
#                         individuals and tests by master pool.
# =============================================================================

load_dataset <- function(cfg, id) {
  id <- validate_id(id, cfg$datasets)
  check_protocol(cfg)
  path <- file.path(dataset_dir(cfg, id), "dataset.rds")
  if (!file.exists(path)) {
    dataset <- generate_dataset(cfg, id)
    publish(path, function(tmp) saveRDS(dataset, tmp))
  }
  d <- readRDS(path)
  stopifnot(identical(d$dataset_seed, id),
            identical(d$X_test, prediction_grid(cfg)),
            nrow(d$train$X) == cfg$n_train, nrow(d$val$X) == cfg$n_val)
  d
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

generate_partition <- function(n, cfg) {
  size <- cfg$pool_size
  stopifnot(n %% size == 0L)
  X <- draw_covariates(n, cfg)
  latent <- rbinom(n, 1, true_probability(X, cfg$model))
  assays <- dorfman(latent, cfg$se, cfg$sp, size)

  # Rows of C identify the people in a pool. Rows of B identify its tests.
  # In each matrix, the first column gives the number of IDs in that row.
  people <- matrix(seq_len(n), ncol = size, byrow = TRUE)
  master <- assays$Y[people[, 1], 3]
  positive <- assays$Z[master, 1] == 1
  B <- cbind(1 + size * positive, master, matrix(NA_real_, nrow(people), size))
  if (any(positive)) B[positive, 2L + seq_len(size)] <- outer(master[positive], seq_len(size), "+")
  if (!any(positive)) B <- B[, 1:2, drop = FALSE]
  list(X = X, Z = assays$Z, Y = assays$Y,
       C = unname(cbind(size, people)), B = unname(B))
}
