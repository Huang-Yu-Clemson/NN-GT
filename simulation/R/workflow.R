original_fit <- function(cfg, method, id) {
  if (!method %in% cfg$methods) stop("Choose a method from ", paste(cfg$methods, collapse = ", "))
  id <- validate_id(id, cfg$datasets)
  d <- read_input(cfg, id)
  d$X_test <- prediction_grid(cfg, method)
  ref <- reference_grid(cfg, method)
  folder <- file.path(dataset_dir(cfg, id), method)
  model_path <- file.path(folder, "fit.rds")
  csv <- file.path(folder, "predictions.csv")
  if (!file.exists(model_path)) {
    message("Fitting ", cfg$scenario, " ", method, " dataset ", id)
    start <- proc.time()[["elapsed"]]
    if (method %in% c("BART", "GAM")) {
      fit <- fit_bayesian(d, cfg, method)
    } else {
      p0 <- initial_probability(cfg, id)
      fit <- fit_em(d, cfg, method, p0, d$rng_generation_end)
    }
    check_probs(fit$pred_p, nrow(ref))
    fit$elapsed_seconds <- proc.time()[["elapsed"]] - start
    fit$dataset_id <- id
    fit$scenario <- cfg$scenario
    fit$method <- method
    fit$profile <- cfg$profile
    fit$packages <- setNames(vapply(dependencies(method),
      function(pkg) as.character(packageVersion(pkg)), character(1)), dependencies(method))
    publish(model_path, function(tmp) saveRDS(fit, tmp))
  }
  fit <- readRDS(model_path)
  stopifnot(identical(fit$dataset_id, id), identical(fit$scenario, cfg$scenario),
            identical(fit$method, method), identical(fit$profile, cfg$profile))
  write_prediction(csv, ref, fit$pred_p)
}

bootstrap_fits <- function(cfg, id, first = 1L, last = cfg$replicates) {
  if (cfg$model == "M4") stop("NN bootstrap refits are available for M1-M3 only")
  id <- validate_id(id, cfg$datasets)
  first <- validate_id(first, cfg$replicates, "First replicate")
  last <- validate_id(last, cfg$replicates, "Last replicate")
  if (first > last) stop("The first replicate cannot exceed the last")
  ref <- reference_grid(cfg)
  folder <- dataset_dir(cfg, id)
  d <- read_input(cfg, id)
  p0 <- initial_probability(cfg, id)
  # Each replicate starts from fresh weights. Bootstrap jobs can run
  # independently of the original fit on the same simulated dataset.
  for (seed in seq.int(first, last)) {
    path <- boot_path(folder, seed)
    if (file.exists(path)) {
      read_prediction(path, ref)
      next
    }
    message("Bootstrapping ", cfg$scenario, " dataset ", id, " replicate ", seed)
    sampled <- bootstrap_sample(d, seed)
    sampled$X_test <- d$X_test
    fit <- fit_em(sampled, cfg, "NN", p0, sampled$rng$fitting)
    write_prediction(path, ref, fit$pred_p)
  }
  invisible(folder)
}
