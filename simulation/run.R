#!/usr/bin/env Rscript
# =============================================================================
# Neural Network Models for Group Testing Data
# File: run.R
# Last updated: December 31, 2026
#
# Description:
#   main(): Routes a command to data generation, model fitting, bootstrap
#           resampling, or an installation check.
#
#   original_fit(): Loads a dataset, fits the requested method, and saves the
#                   original fit and predictions.
#
#   demo(): Runs small examples for M1 or all six scenarios.
#
#   check_installation(): Checks package dependencies and compiles the shared
#                         C++ routines when NN is requested.
#
#   usage(): Prints command syntax, scenario names, and valid ID ranges.
# =============================================================================

file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!exists("sim_dir", inherits = FALSE)) {
  if (length(file_arg) != 1L) stop("Run this file with Rscript")
  sim_dir <- dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/"))
}
source(file.path(sim_dir, "config.R"), local = TRUE)
modules <- c("models.R", "generate_data.R", "group_testing.R", "prediction_grid.R",
             "fit_NN.R", "fit_GLM.R", "fit_GAM.R", "fit_BART.R",
             "bootstrap.R", "diagnostics.R", "utils.R")
for (module in modules) source(file.path(sim_dir, "R", module), local = TRUE)

main <- function(args) {
  n <- length(args)
  if (!n || args[1] %in% c("help", "-h", "--help")) return(usage())
  action <- args[1]
  if (action == "check" && n <= 2L)
    return(check_installation(if (n == 2L) args[2] else "all"))
  if (action == "demo" && (n == 1L || (n == 2L && args[2] == "all")))
    return(demo(full = n == 2L))

  if (action == "data" && n == 3L) {
    cfg <- settings(args[2])
    id <- validate_id(args[3], cfg$datasets)
    load_dataset(cfg, id)
    return(message("Dataset ready in ", dataset_dir(cfg, id)))
  }
  if (action == "fit" && n == 4L)
    return(original_fit(settings(args[2]), args[3], args[4]))
  if (action == "bootstrap" && n == 5L)
    return(bootstrap_fits(settings(args[2]), args[3], args[4], args[5]))
  usage()
  stop("Invalid command or number of arguments", call. = FALSE)
}

original_fit <- function(cfg, method, id) {
  if (!method %in% cfg$methods) stop("Choose a method from ", paste(cfg$methods, collapse = ", "))
  id <- validate_id(id, cfg$datasets)
  d <- load_dataset(cfg, id)
  ref <- reference_grid(cfg)
  folder <- file.path(dataset_dir(cfg, id), method)
  model_path <- file.path(folder, "fit.rds")
  csv <- file.path(folder, "predictions.csv")
  if (!file.exists(model_path)) {
    message("Fitting ", cfg$scenario, " ", method, " dataset ", id)
    start <- proc.time()[["elapsed"]]
    fit <- if (method %in% c("NN", "weighted", "unweighted")) {
      fit_nn(d, cfg, method)
    } else if (method %in% c("L1", "L2")) {
      fit_glm(d, cfg, method)
    } else {
      switch(method, GAM = fit_gam(d, cfg), BART = fit_bart(d, cfg))
    }
    check_probs(fit$pred_p, nrow(ref))
    fit$elapsed_seconds <- proc.time()[["elapsed"]] - start
    fit$dataset_id <- id
    fit$scenario <- cfg$scenario
    fit$method <- method
    packages <- dependencies(method)
    fit$packages <- vapply(packages, function(pkg) as.character(packageVersion(pkg)),
                           character(1))
    publish(model_path, function(tmp) saveRDS(fit, tmp))
  }
  fit <- readRDS(model_path)
  stopifnot(identical(fit$dataset_id, id), identical(fit$scenario, cfg$scenario),
            identical(fit$method, method))
  write_prediction(csv, ref, fit$pred_p)
}

demo <- function(full = FALSE) {
  message("Demo: two datasets per scenario, short fits and three NN refits per M1-M3 dataset.")
  cases <- if (full) scenarios else "M1"
  for (scenario in cases) {
    cfg <- settings(scenario, small = TRUE)
    for (id in seq_len(cfg$datasets)) {
      for (method in if (full) cfg$methods else c("NN", "L1", "L2"))
        original_fit(cfg, method, id)
      if (cfg$model != "M4") bootstrap_fits(cfg, id)
    }
  }
  message("Demo complete in ", results_dir(small = TRUE))
}

check_installation <- function(which) {
  choices <- c("NN", "GAM", "BART")
  if (!which %in% c(choices, "all")) stop("Unknown dependency group")
  for (method in if (which == "all") choices else which) {
    need(method)
    for (pkg in dependencies(method)) message(pkg, " ", packageVersion(pkg))
    if (method == "NN") load_core()
  }
  message("Dependency check passed for ", which)
}

usage <- function() {
  cat("NN-GT simulation study\n\n",
      "  Rscript simulation/run.R check [NN|GAM|BART|all]\n",
      "  Rscript simulation/run.R demo [all]\n",
      "  Rscript simulation/run.R data SCENARIO ID\n",
      "  Rscript simulation/run.R fit SCENARIO METHOD ID\n",
      "  Rscript simulation/run.R bootstrap MODEL ID FIRST LAST\n\n",
      "  M1, M2, M3                     NN, L1, L2, GAM, BART\n",
      "  M4-balanced, M4-moderate,\n",
      "  M4-extreme                     weighted, unweighted\n\n",
      "Dataset IDs are 1-", n_datasets, ". NN bootstrap replicates are 1-",
      n_bootstrap, " for M1-M3.\nSee README.md for examples.\n", sep = "")
}

if (sys.nframe() == 0L) invisible(main(commandArgs(trailingOnly = TRUE)))
