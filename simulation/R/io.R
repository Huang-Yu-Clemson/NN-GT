# Immutable inputs and fits. Publish a completed file in its destination
# directory so an interrupted job cannot leave a partial prediction table.
results_dir <- function(profile, small = FALSE) {
  root <- Sys.getenv("NNGT_OUTPUT_DIR", file.path(dirname(sim_dir), "results"))
  file.path(root, if (small) paste0("demo-", profile) else profile)
}

scenario_dir <- function(cfg) file.path(results_dir(cfg$profile, cfg$small), cfg$scenario)
dataset_dir <- function(cfg, id) file.path(scenario_dir(cfg), sprintf("dataset_%05d", id))
boot_path <- function(folder, seed) file.path(folder, "NN", "bootstrap", sprintf("boot_%05d.csv", seed))

publish <- function(path, writer) {
  if (file.exists(path)) return(invisible(FALSE))
  folder <- dirname(path)
  dir.create(folder, recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(".pending-", tmpdir = folder)
  on.exit(unlink(tmp), add = TRUE)
  writer(tmp)
  # A hard link prevents replacement when array jobs share an input.
  if (suppressWarnings(file.link(tmp, path))) return(invisible(TRUE))
  if (file.exists(path)) return(invisible(FALSE))
  # Some synced Windows drives do not support hard links.
  if (!suppressWarnings(file.rename(tmp, path)) && !file.exists(path))
    stop("Could not publish ", path)
  invisible(TRUE)
}

# Track the source files that determine the simulated inputs and fits.
protocol <- function(cfg) {
  files <- c(file.path("R", c("config.R", "design.R", "em.R", "bootstrap.R",
                               "benchmarks.R", "diagnostics.R", "io.R", "workflow.R")),
             file.path("src", c("group_testing.cpp", "legacy_sampler.cpp")),
             file.path("vendor", sort(list.files(file.path(sim_dir, "vendor"),
                                                "[.](R|cpp)$", recursive = TRUE))))
  hashes <- tools::md5sum(file.path(sim_dir, files))
  if (anyNA(hashes)) stop("Missing simulation source files")
  list(config = cfg, source_md5 = setNames(unname(hashes), files),
       R_version = as.character(getRversion()))
}

check_protocol <- function(cfg, create = FALSE) {
  path <- file.path(scenario_dir(cfg), "protocol.rds")
  expected <- protocol(cfg)
  if (create) publish(path, function(tmp) saveRDS(expected, tmp))
  if (!file.exists(path)) stop("No results for ", cfg$scenario, " in ", dirname(path))
  if (!identical(readRDS(path), expected))
    stop("Settings, R version or code changed. Use a fresh NNGT_OUTPUT_DIR. See ", path)
  invisible(TRUE)
}

read_input <- function(cfg, id) {
  check_protocol(cfg, create = TRUE)
  path <- file.path(dataset_dir(cfg, id), "dataset.rds")
  publish(path, function(tmp) saveRDS(generate_dataset(cfg, id), tmp))
  d <- readRDS(path)
  stopifnot(identical(d$dataset_seed, as.integer(id)),
            identical(d$X_test, prediction_grid(cfg)),
            nrow(d$train$X) == cfg$n_train, nrow(d$val$X) == cfg$n_val)
  d
}

check_probs <- function(p, n) {
  if (!is.numeric(p) || length(p) != n || any(!is.finite(p)) || any(p < 0 | p > 1))
    stop("Expected ", n, " finite probabilities in [0, 1]")
}

write_prediction <- function(path, reference, p) {
  check_probs(p, nrow(reference))
  publish(path, function(tmp)
    write.csv(data.frame(reference, pred_p = p), tmp, row.names = FALSE, quote = FALSE))
  actual <- read_prediction(path, reference)
  if (max(abs(actual - p)) > 1e-12) stop("Conflicting predictions in ", path)
  invisible(path)
}

read_prediction <- function(path, reference) {
  if (!file.exists(path)) stop("Missing prediction file: ", path)
  result <- utils::read.csv(path, check.names = FALSE)
  reference_columns <- seq_len(ncol(reference))
  if (!identical(names(result), c(names(reference), "pred_p")) ||
      nrow(result) != nrow(reference) ||
      !all(vapply(result, is.numeric, logical(1))) ||
      any(!is.finite(as.matrix(result))) ||
      !isTRUE(all.equal(as.matrix(result[reference_columns]), as.matrix(reference),
                        tolerance = 1e-12, check.attributes = FALSE)) ||
      any(result$pred_p < 0 | result$pred_p > 1)) {
    stop("Invalid prediction CSV: ", path)
  }
  result$pred_p
}
