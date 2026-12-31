# =============================================================================
# Neural Network Models for Group Testing Data
# File: utils.R
# Last updated: December 31, 2026
#
# Description:
#   validate_id(): Validates a dataset or replicate number.
#
#   need(): Checks the R packages required for a method.
#
#   load_benchmark(): Attaches packages used by the GAM or BART source.
#
#   compile_cpp(): Compiles Rcpp functions in the specified environment.
#
#   load_core(): Loads the shared group testing and NN routines once per
#                session.
#
#   results_dir(): Returns the output directory for study or demo runs.
#
#   scenario_dir(): Returns the output directory for one scenario.
#
#   dataset_dir(): Returns the output directory for one dataset.
#
#   boot_path(): Builds the CSV path for one bootstrap replicate.
#
#   publish(): Writes a complete file before making it visible to other jobs.
#
#   check_protocol(): Checks the scenario settings, code, and R version before
#                     any results are reused.
#
#   check_probs(): Checks the length and range of a vector of probabilities.
#
#   write_prediction(): Writes predictions and verifies them against the fitted
#                       values.
#
#   read_prediction(): Checks a saved prediction table against its reference
#                      grid.
# =============================================================================

validate_id <- function(id, maximum, label = "Dataset ID") {
  z <- suppressWarnings(as.numeric(id))
  if (length(z) != 1L || !is.finite(z) || z != floor(z) || z < 1 || z > maximum)
    stop(label, " must be an integer in 1:", maximum)
  as.integer(z)
}

need <- function(method) {
  pkgs <- dependencies(method)
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install the following R packages for ", method,
                            " first: ", paste(missing, collapse = ", "))
}

load_benchmark <- function(method) {
  need(method)
  # The supplied R functions refer to package functions by unqualified names.
  for (pkg in dependencies(method))
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
}

compile_cpp <- function(paths, env) {
  cache <- Sys.getenv("NNGT_CACHE", tempdir())
  dir.create(cache, recursive = TRUE, showWarnings = FALSE)
  if (length(paths) == 1L) {
    Rcpp::sourceCpp(paths, env = env, cacheDir = cache)
  } else {
    # Compile both kernels together so the NN can call loglik_cpp directly.
    lines <- unlist(lapply(paths, readLines, warn = FALSE), use.names = FALSE)
    Rcpp::sourceCpp(code = paste(lines, collapse = "\n"), env = env, cacheDir = cache)
  }
}

load_core <- function() {
  env <- environment(load_core)
  if (!exists("train_network", envir = env, inherits = FALSE)) {
    need("NN")
    files <- c("group_testing.cpp", "neural_network.cpp")
    compile_cpp(file.path(sim_dir, "src", files), env)
  }
}

results_dir <- function(small = FALSE) {
  root <- Sys.getenv("NNGT_OUTPUT_DIR", file.path(dirname(sim_dir), "results"))
  file.path(root, if (small) "demo-manuscript" else "manuscript")
}

scenario_dir <- function(cfg) file.path(results_dir(cfg$small), cfg$scenario)

dataset_dir <- function(cfg, id) {
  file.path(scenario_dir(cfg), sprintf("dataset_%05d", id))
}

boot_path <- function(folder, seed) {
  file.path(folder, "NN", "bootstrap", sprintf("boot_%05d.csv", seed))
}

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

check_protocol <- function(cfg) {
  # Include every R and C++ module loaded by the study and its benchmarks.
  files <- c("run.R", "config.R", file.path("R", modules),
             file.path("src", c("group_testing.cpp", "neural_network.cpp")),
             file.path("vendor", sort(list.files(file.path(sim_dir, "vendor"),
                                                "[.](R|cpp)$", recursive = TRUE))))
  hashes <- tools::md5sum(file.path(sim_dir, files))
  if (anyNA(hashes)) stop("Missing simulation source files")
  expected <- list(config = cfg, source_md5 = setNames(unname(hashes), files),
                   R_version = as.character(getRversion()))
  path <- file.path(scenario_dir(cfg), "protocol.rds")
  publish(path, function(tmp) saveRDS(expected, tmp))
  if (!identical(readRDS(path), expected))
    stop("Settings, R version or code changed. Use a fresh NNGT_OUTPUT_DIR. See ", path)
  invisible(TRUE)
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
