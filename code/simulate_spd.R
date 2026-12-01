#!/usr/bin/env Rscript
# Run from the repository root. See README.md for the design and commands.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1",
           VECLIB_MAXIMUM_THREADS = "1")
source("code/spd_simulation.R")

args <- commandArgs(trailingOnly = TRUE)
options <- list(nrep = "500", J = "20,50", T0 = "20,100", sigma = "0.1",
                dimension = "3", seed = "20261009", workers = "1",
                out = "output/simulation", summarize = "false")
for (arg in args) {
  if (!grepl("^--[^=]+=.+$", arg)) stop("Use --name=value arguments.")
  key <- sub("^--([^=]+)=.*$", "\\1", arg)
  if (!key %in% names(options)) stop("Unknown option: ", key)
  options[[key]] <- sub("^--[^=]+=", "", arg)
}
positive_integer <- function(x) {
  value <- as.numeric(x)
  if (any(!is.finite(value) | value < 1 | value != floor(value))) stop("Expected positive integers.")
  as.integer(value)
}
config <- list(version = "1.1", nrep = positive_integer(options$nrep),
               J = sort(unique(positive_integer(strsplit(options$J, ",", fixed = TRUE)[[1]]))),
               T0 = sort(unique(positive_integer(strsplit(options$T0, ",", fixed = TRUE)[[1]]))),
               sigma = as.numeric(options$sigma), dimension = positive_integer(options$dimension),
               seed = positive_integer(options$seed),
               scenarios = c("balanced", "level", "trend", "omitted_loading"))
stopifnot(config$nrep >= 2L, min(config$J) >= 4L, min(config$T0) >= 2L,
          is.finite(config$sigma), config$sigma >= 0, config$dimension >= 3L,
          options$summarize %in% c("true", "false"))
workers <- positive_integer(options$workers)
if (.Platform$OS.type == "windows" && workers > 1L) {
  stop("Parallel execution uses forked workers; use --workers=1 on Windows.")
}
detected_cores <- parallel::detectCores()
if (is.finite(detected_cores) && workers > detected_cores) stop("Worker count exceeds detected CPUs.")
run_dir <- options$out
dir.create(run_dir, recursive = TRUE, showWarnings = FALSE)
record_file <- file.path(run_dir, "replications.rds")
source_files <- c("code/spd_simulation.R", "code/simulate_spd.R")
fingerprints <- tools::md5sum(source_files)
tasks <- expand.grid(replication = seq_len(config$nrep), scenario = config$scenarios,
                     T0 = config$T0, J = config$J, stringsAsFactors = FALSE)
# Pair innovations across scenarios; seed does not depend on scheduling or grid order.
seed_key <- with(tasks, paste(config$seed, J, T0, replication, sep = "/"))
seed_hash <- function(key) {
  value <- 0
  for (character in utf8ToInt(key)) value <- (131 * value + character) %% 2147483646
  as.integer(value + 1)
}
seed_map <- vapply(unique(seed_key), seed_hash, integer(1))
if (anyDuplicated(seed_map)) stop("Seed collision for this grid; select another base seed.")
tasks$seed <- unname(seed_map[seed_key])
tasks$id <- with(tasks, paste(J, T0, scenario, replication, sep = "_"))
atomic_save <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary, compress = "gzip")
  if (!file.rename(temporary, path)) stop("Atomic checkpoint rename failed.")
}
if (file.exists(record_file)) {
  run <- readRDS(record_file)
  if (!identical(run$config, config) || !identical(run$fingerprints, fingerprints))
    stop("Existing run has different design or source fingerprints; use a new output directory.")
} else {
  if (options$summarize == "true") stop("No saved replications to summarize.")
  run <- list(config = config, fingerprints = fingerprints, tasks = tasks,
              started = format(Sys.time(), tz = "UTC", usetz = TRUE),
              host = Sys.info()[["nodename"]], session = capture.output(sessionInfo()),
              packages = vapply(c("osqp", "Matrix"), function(p) as.character(utils::packageVersion(p)), character(1)),
              source = setNames(lapply(source_files, readLines), source_files),
              command = commandArgs(), workers = workers,
              records = list())
}
run_one <- function(i) {
  task <- tasks[i, ]
  started <- proc.time()[["elapsed"]]
  tryCatch({
    panel <- spd_sim_design(J = task$J, T0 = task$T0, scenario = task$scenario,
                            sigma = config$sigma, dimension = config$dimension, seed = task$seed)
    fit <- spd_sim_fit(panel$observed)
    list(task = task, status = "success", fit = fit, truth = panel$truth,
         elapsed = proc.time()[["elapsed"]] - started)
  }, error = function(e) list(task = task, status = "failed", error = conditionMessage(e),
                              elapsed = proc.time()[["elapsed"]] - started))
}
pending <- which(!tasks$id %in% names(run$records))
if (options$summarize != "true" && length(pending)) {
  batches <- split(pending, ceiling(seq_along(pending) / 100L))
  for (batch in batches) {
    values <- if (workers == 1L) lapply(batch, run_one) else
      parallel::mclapply(batch, run_one, mc.cores = workers, mc.set.seed = FALSE)
    for (k in seq_along(batch)) run$records[[tasks$id[batch[k]]]] <- values[[k]]
    run$updated <- format(Sys.time(), tz = "UTC", usetz = TRUE)
    atomic_save(run, record_file)
    failed <- sum(vapply(run$records, function(x) x$status != "success", logical(1)))
    cat(length(run$records), "/", nrow(tasks), "panels saved;", failed, "failed\n")
  }
}

# All summaries are recomputed from saved prediction and truth coordinates.
run <- readRDS(record_file)
success <- Filter(function(x) identical(x$status, "success"), run$records)
failures <- Filter(function(x) !identical(x$status, "success"), run$records)
missing <- setdiff(tasks$id, names(run$records))
audit <- data.frame(expected = nrow(tasks), success = length(success),
                    failed = length(failures), missing = length(missing))
write.csv(audit, file.path(run_dir, "audit.csv"), row.names = FALSE)
if (length(failures)) {
  failure_table <- do.call(rbind, lapply(failures, function(x) cbind(x$task, error = x$error)))
  write.csv(failure_table, file.path(run_dir, "failures.csv"), row.names = FALSE)
}
if (!length(success)) stop("No successful panels; inspect saved errors.")
records <- do.call(rbind, lapply(success, function(x) {
  predicted <- x$fit$predictions
  error <- sweep(predicted, 2L, x$truth$realized_post)
  latent_error <- sweep(predicted, 2L, x$truth$latent_post)
  data.frame(J = x$task$J, T0 = x$task$T0, scenario = x$task$scenario,
             replication = x$task$replication, method = rownames(predicted),
             squared_error = rowSums(error^2), latent_squared_error = rowSums(latent_error^2),
             distance = sqrt(rowSums(error^2)), stringsAsFactors = FALSE)
}))
groups <- split(records, interaction(records$J, records$T0, records$scenario, records$method, drop = TRUE))
summary <- do.call(rbind, lapply(groups, function(z) {
  rmse <- sqrt(mean(z$squared_error))
  data.frame(J = z$J[1], T0 = z$T0[1], scenario = z$scenario[1], method = z$method[1],
             n = nrow(z), rmse = rmse,
             rmse_mcse = sd(z$squared_error) / (2 * rmse * sqrt(nrow(z))),
             mean_distance = mean(z$distance), distance_mcse = sd(z$distance) / sqrt(nrow(z)),
             latent_rmse = sqrt(mean(z$latent_squared_error)))
}))
summary <- summary[order(match(summary$scenario, config$scenarios), summary$J, summary$T0, summary$method), ]
write.csv(summary, file.path(run_dir, "summary.csv"), row.names = FALSE)
paired <- do.call(rbind, lapply(c("GSC", "GDID", "Regression", "GSDID_uniform_time"), function(baseline) {
  reference <- records[records$method == baseline, c("J", "T0", "scenario", "replication", "squared_error")]
  joined <- merge(records, reference, by = c("J", "T0", "scenario", "replication"), suffixes = c("", "_reference"))
  split_joined <- split(joined, interaction(joined$J, joined$T0, joined$scenario, joined$method, drop = TRUE))
  do.call(rbind, lapply(split_joined, function(z) {
    delta <- z$squared_error - z$squared_error_reference
    data.frame(J = z$J[1], T0 = z$T0[1], scenario = z$scenario[1], method = z$method[1],
               baseline = baseline, n = nrow(z), mse_difference = mean(delta),
               mcse = sd(delta) / sqrt(length(delta)))
  }))
}))
write.csv(paired, file.path(run_dir, "comparisons.csv"), row.names = FALSE)
cat("\nAudit:\n"); print(audit, row.names = FALSE)
cat("Elapsed seconds per panel, median:", median(vapply(success, `[[`, numeric(1), "elapsed")), "\n")
print(summary[, c("J", "T0", "scenario", "method", "n", "rmse", "rmse_mcse")], row.names = FALSE, digits = 4)
if (length(failures) || length(missing)) stop("Run is incomplete; failures and missing panels retained.")
