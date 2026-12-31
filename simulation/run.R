#!/usr/bin/env Rscript
# Single entry point. All input paths are relative to this file.
file_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (!exists("sim_dir", inherits = FALSE)) {
  if (length(file_arg) != 1L) stop("Run this file with Rscript")
  sim_dir <- dirname(normalizePath(sub("^--file=", "", file_arg), winslash = "/"))
}
for (module in c("config", "design", "bootstrap", "em", "diagnostics",
                 "benchmarks", "io", "workflow")) {
  source(file.path(sim_dir, "R", paste0(module, ".R")), local = TRUE)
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
      "Dataset IDs are 1-500. NN bootstrap replicates are 1-100 for M1-M3.\n",
      "See README.md for the manuscript and snapshot settings.\n", sep = "")
}

check_installation <- function(which, profile) {
  choices <- c("NN", "GAM", "BART")
  if (!which %in% c(choices, "all")) stop("Unknown dependency group")
  for (method in if (which == "all") choices else which) {
    need(method)
    for (pkg in dependencies(method)) message(pkg, " ", packageVersion(pkg))
    if (method == "NN") load_core(settings("M4-balanced", profile))
  }
  message("Dependency check passed for ", which)
}

demo <- function(profile, full = FALSE) {
  message("Demo only. Two datasets per scenario, short fits and three bootstrap replicates.")
  cases <- if (full) scenarios else "M1"
  for (scenario in cases) {
    cfg <- settings(scenario, profile, small = TRUE)
    for (id in seq_len(cfg$datasets)) {
      for (method in if (full) cfg$methods else c("NN", "L1", "L2"))
        original_fit(cfg, method, id)
      if (cfg$model != "M4") bootstrap_fits(cfg, id)
    }
  }
  message("Demo complete in ", results_dir(profile, TRUE))
}

main <- function(args) {
  n <- length(args)
  if (!n || args[1] %in% c("help", "-h", "--help")) return(usage())
  action <- args[1]
  profile <- Sys.getenv("NNGT_PROFILE", "manuscript")
  if (!profile %in% c("manuscript", "snapshot")) stop("Invalid NNGT_PROFILE")
  if (action == "check" && n <= 2L)
    return(check_installation(if (n == 2L) args[2] else "all", profile))
  if (action == "demo" && (n == 1L || (n == 2L && args[2] == "all")))
    return(demo(profile, n == 2L))
  if (action == "data" && n == 3L) {
    cfg <- settings(args[2], profile)
    id <- validate_id(args[3], cfg$datasets)
    read_input(cfg, id)
    return(message("Dataset ready in ", dataset_dir(cfg, id)))
  }
  if (action == "fit" && n == 4L)
    return(original_fit(settings(args[2], profile), args[3], args[4]))
  if (action == "bootstrap" && n == 5L)
    return(bootstrap_fits(settings(args[2], profile), args[3], args[4], args[5]))
  usage()
  stop("Invalid command or number of arguments", call. = FALSE)
}

if (sys.nframe() == 0L) invisible(main(commandArgs(trailingOnly = TRUE)))
