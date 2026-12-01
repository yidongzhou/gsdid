# Annual mortality analysis and sensitivity comparisons. Run from the project root.
# Rscript --vanilla code/check_mortality_annual.R [output_directory]
# Reads external HMD tables in place; saves only derived objects and diagnostics.
source("code/spd_simulation.R")
source("code/mortality_data.R")
source("code/mortality_analysis.R")
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else file.path("output", "mortality")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
hmd <- Sys.getenv("GSDID_HMD_DIR")
if (!nzchar(hmd) || !dir.exists(hmd)) {
  stop("Set GSDID_HMD_DIR to the directory containing the external HMD life-table files; see README.md.")
}
countries <- c("RUS", "AUT", "BEL", "CHE", "DNK", "ESP", "FIN", "FRATNP", "GBR_NP",
               "IRL", "ISL", "ITA", "LUX", "NLD", "NOR", "PRT", "SWE")
donors <- countries[-1]
sexes <- c("Female", "Male")
config <- list(primary_pre = 1970:1990, primary_post = 1992:1999, donors = donors,
               excluded_primary = c("GRC", "SVN", "DEU"), primary_upper = 100L,
               tail_upper = 110L, grid_size = 1001L,
               backtests = list(`1980-1984` = list(pre = 1970:1979, post = 1980:1984),
                                `1985-1987` = list(pre = 1970:1984, post = 1985:1987),
                                `1988-1990` = list(pre = 1970:1987, post = 1988:1990)),
               transport = "monotone linear interpolation of Q_beta o F_alpha o Q_omega",
               quadrature = "trapezoidal on 1001 probability points", regularization = 0,
               endpoints = "input quantiles at probabilities 0 and 1 set to the declared common support; interior quantiles unchanged",
               placebo = "assignment-symmetric ranks with treated assignment included; descriptive only")
saveRDS(config, file.path(out, "design.rds"))
atomic_save <- function(object, path) {
  temporary <- paste0(path, ".tmp")
  saveRDS(object, temporary)
  if (!file.rename(temporary, path)) stop("Cannot save ", path)
}
load_cached <- function(name, cs, ys, upper = 100L) {
  path <- file.path(out, paste0(name, ".rds"))
  signature <- unname(tools::md5sum("code/mortality_data.R"))
  if (file.exists(path)) {
    old <- readRDS(path)
    good <- identical(old$loader_md5, signature) && identical(old$settings$countries, cs) &&
      identical(old$settings$years, as.integer(ys)) && identical(old$settings$upper, as.integer(upper)) &&
      identical(old$input_manifest$md5, unname(tools::md5sum(old$input_manifest$path)))
    if (good) { cat("Using validated cache:", name, "\n"); return(old) }
  }
  cat("Constructing", name, "with", length(cs) * length(ys) * 2, "distributions\n")
  z <- load_mortality_panel(hmd, cs, ys, upper = upper, grid_size = config$grid_size)
  z$loader_md5 <- signature
  atomic_save(z, path)
  z
}
started <- Sys.time()
main <- load_cached("annual-panel-100", countries, 1960:1999)
p <- main$q_grid
cases <- list(); failures <- list()
case_path <- file.path(out, "case-checkpoints")
dir.create(case_path, showWarnings = FALSE)
run_case <- function(id, sex, type, pre, post, ds = donors, target = "RUS", panel = main$panels[[sex]], upper = 100L) {
  name <- paste(sex, id, sep = "_")
  record <- list(id = id, sex = sex, type = type, pre_years = pre, post_years = post,
                 donors = ds, target = target, upper = upper)
  tryCatch({
    subpanel <- panel[c(target, ds), as.character(c(pre, post)), , drop = FALSE]
    record$fit <- fit_mortality_panel(subpanel, pre, post, p, target = target, donors = ds, support = c(0, upper))
    cases[[name]] <<- record
    atomic_save(record, file.path(case_path, paste0(name, ".rds")))
  }, error = function(e) {
    record$error <- conditionMessage(e)
    failures[[name]] <<- record
    atomic_save(record, file.path(case_path, paste0(name, "_failure.rds")))
    cat("FAILED", name, record$error, "\n")
  })
}
for (sex in sexes) {
  run_case("primary", sex, "primary", 1970:1990, 1992:1999)
  for (b in names(config$backtests)) {
    z <- config$backtests[[b]]
    run_case(paste0("backtest_", b), sex, "backtest", z$pre, z$post)
    for (year in z$post) run_case(paste0("validation_", year), sex, "annual_validation", z$pre, year)
  }
  for (year in 1992:1999) run_case(paste0("annual_", year), sex, "annual_post", 1970:1990, year)
  run_case("pre_1960", sex, "sensitivity", 1960:1990, 1992:1999)
  run_case("pre_1980", sex, "sensitivity", 1980:1990, 1992:1999)
  run_case("post_1991", sex, "sensitivity", 1970:1990, 1991:1999)
  run_case("post_1992_1994", sex, "sensitivity", 1970:1990, 1992:1994)
  run_case("post_1995_1999", sex, "sensitivity", 1970:1990, 1995:1999)
  for (country in donors) run_case(paste0("omit_", country), sex, "leave_one_out", 1970:1990, 1992:1999, ds = setdiff(donors, country))
  for (country in donors) run_case(paste0("placebo_", country), sex, "placebo", 1970:1990, 1992:1999,
                                  ds = setdiff(countries, country), target = country)
  cat("Completed main cases for", sex, ":", length(cases), "successful,", length(failures), "failed\n")
}
# Equal-calendar comparison of the added donors, avoiding period relabeling.
extras <- load_cached("annual-extra-donors-100", c("GRC", "SVN", "DEUTW"), 1983:1999)
combine_panels <- function(a, b) {
  years <- intersect(dimnames(a)[[2]], dimnames(b)[[2]])
  z <- array(NA_real_, c(dim(a)[1] + dim(b)[1], length(years), length(p)),
             dimnames = list(c(dimnames(a)[[1]], dimnames(b)[[1]]), years, NULL))
  z[dimnames(a)[[1]], , ] <- a[, years, , drop = FALSE]
  z[dimnames(b)[[1]], , ] <- b[, years, , drop = FALSE]
  z
}
for (sex in sexes) {
  augmented <- combine_panels(main$panels[[sex]], extras$panels[[sex]])
  run_case("common_1983_clean", sex, "sensitivity", 1983:1990, 1992:1999)
  for (extra in c("GRC", "SVN", "DEUTW")) {
    run_case(paste0("common_1983_add_", extra), sex, "sensitivity", 1983:1990, 1992:1999,
             ds = c(donors, extra), panel = augmented)
  }
}
tail_panel <- load_cached("annual-panel-110", countries, 1970:1999, upper = 110L)
for (sex in sexes) {
  run_case("upper_110", sex, "tail_primary", 1970:1990, 1992:1999, panel = tail_panel$panels[[sex]], upper = 110L)
  for (b in names(config$backtests)) {
    z <- config$backtests[[b]]
    run_case(paste0("upper_110_backtest_", b), sex, "tail_backtest", z$pre, z$post, panel = tail_panel$panels[[sex]], upper = 110L)
  }
}
sources <- c("code/check_mortality_annual.R", "code/mortality_data.R", "code/mortality_analysis.R", "code/spd_simulation.R")
result <- list(cases = cases, failures = failures, q_grid = p, config = config,
               started = started, completed = Sys.time(),
               source_fingerprints = data.frame(path = sources, md5 = unname(tools::md5sum(sources))),
               source_manifests = rbind(main$input_manifest, extras$input_manifest, tail_panel$input_manifest),
               omitted_mass = rbind(main$omitted_mass, extras$omitted_mass, tail_panel$omitted_mass),
               session = capture.output(sessionInfo()))
atomic_save(result, file.path(out, "results.rds"))
metrics <- do.call(rbind, lapply(cases, function(z) cbind(
  data.frame(id = z$id, sex = z$sex, type = z$type, target = z$target,
             pre_start = min(z$pre_years), pre_end = max(z$pre_years),
             post_start = min(z$post_years), post_end = max(z$post_years),
             donors = length(z$donors), pre_fit_W2 = sqrt(mean(z$fit$pre_fit_W2^2)),
             largest_time_weight = max(z$fit$time_weights),
             largest_time_year = names(which.max(z$fit$time_weights)),
             max_endpoint_adjustment = z$fit$max_endpoint_adjustment,
             weighted_pre_year = sum(z$pre_years * z$fit$time_weights)), z$fit$metrics)))
rownames(metrics) <- NULL
write.csv(metrics, file.path(out, "metrics.csv"), row.names = FALSE)
weights <- do.call(rbind, lapply(cases, function(z) data.frame(id = z$id, sex = z$sex, type = z$type,
  kind = c(rep("unit", length(z$fit$weights)), rep("time", length(z$fit$time_weights))),
  name = c(names(z$fit$weights), names(z$fit$time_weights)), weight = c(z$fit$weights, z$fit$time_weights))))
write.csv(weights, file.path(out, "weights.csv"), row.names = FALSE)
write.csv(result$omitted_mass, file.path(out, "omitted_mass.csv"), row.names = FALSE)
write.csv(unique(result$source_manifests), file.path(out, "input_manifest.csv"), row.names = FALSE)
write.csv(result$source_fingerprints, file.path(out, "source_fingerprints.csv"), row.names = FALSE)
failure_table <- if (length(failures)) do.call(rbind, lapply(failures, function(z) data.frame(id = z$id, sex = z$sex, error = z$error))) else data.frame(id = character(), sex = character(), error = character())
write.csv(failure_table, file.path(out, "failures.csv"), row.names = FALSE)
ranks <- do.call(rbind, lapply(sexes, function(sex) {
  s <- metrics[metrics$sex == sex, ]
  do.call(rbind, lapply(unique(s$method), function(method) {
    treated <- s$W2[s$type == "primary" & s$method == method]
    placebo <- s$W2[s$type == "placebo" & s$method == method]
    data.frame(sex = sex, method = method, treated_W2 = treated, completed_placebos = length(placebo),
               expected_placebos = length(donors), count_at_least_treated = sum(placebo >= treated),
               descriptive_rank_fraction = if (length(placebo) == length(donors)) (1 + sum(placebo >= treated)) / (length(donors) + 1) else NA_real_)
  }))
}))
write.csv(ranks, file.path(out, "placebo_ranks.csv"), row.names = FALSE)
cat("Completed", length(cases), "cases;", length(failures), "failures. Elapsed minutes:",
    round(as.numeric(difftime(Sys.time(), started, units = "mins")), 2), "\n")
print(metrics[metrics$type %in% c("primary", "backtest") & metrics$method %in% c("GSC", "GDID", "GSDID", "GDID_last_time"),
              c("id", "sex", "method", "W2", "mean_gap", "largest_time_year")], row.names = FALSE)
if (length(failures)) stop("Some cases failed; inspect failures.csv and retained checkpoints.")
