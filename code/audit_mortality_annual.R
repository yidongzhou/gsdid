# Audit all saved annual mortality records without refitting or sourcing estimators.
# Run from the project root:
# Rscript --vanilla code/audit_mortality_annual.R output/mortality
args <- commandArgs(trailingOnly = TRUE)
out <- if (length(args)) args[1] else "output/mortality"
run <- readRDS(file.path(out, "results.rds"))
csv <- read.csv(file.path(out, "metrics.csv"), stringsAsFactors = FALSE)
rank_csv <- read.csv(file.path(out, "placebo_ranks.csv"), stringsAsFactors = FALSE)
expected <- c(annual_post = 16L, annual_validation = 22L, backtest = 6L,
              leave_one_out = 32L, placebo = 32L, primary = 2L,
              sensitivity = 18L, tail_backtest = 6L, tail_primary = 2L)
counts <- table(vapply(run$cases, `[[`, "", "type"))
stopifnot(identical(names(counts), names(expected)), all(as.integer(counts) == expected),
          length(run$failures) == 0L, nrow(csv) == 816L,
          nrow(read.csv(file.path(out, "failures.csv"))) == 0L)
fingerprints <- run$source_fingerprints
stopifnot(identical(unname(tools::md5sum(fingerprints$path)), fingerprints$md5))
inputs <- unique(run$source_manifests)
stopifnot(identical(unname(tools::md5sum(inputs$path)), inputs$md5))
p <- run$q_grid
integrate_grid <- function(y) sum(diff(p) * (head(y, -1L) + tail(y, -1L)) / 2)
metric_names <- c("W2", "mean_gap", "q10_gap", "q25_gap", "median_gap", "q75_gap", "q90_gap", "centered_W2")
method_names <- c("GSC", "GDID", "GSDID", "GSDID_uniform_time", "GDID_last_time", "GSDID_last_time")
rows <- list(); qp_rows <- list()
max_metric_difference <- 0
for (name in names(run$cases)) {
  record <- run$cases[[name]]
  fit <- record$fit
  stopifnot(identical(readRDS(file.path(out, "case-checkpoints", paste0(name, ".rds"))), record),
            identical(names(fit$predictions), method_names),
            identical(names(fit$weights), record$donors),
            identical(names(fit$time_weights), as.character(record$pre_years)),
            record$target %in% c("RUS", run$config$donors),
            !(record$target %in% record$donors),
            !any(record$pre_years %in% record$post_years),
            identical(fit$support, c(0, as.numeric(record$upper))))
  for (weights in list(fit$weights, fit$time_weights)) {
    stopifnot(all(is.finite(weights)), min(weights) >= -1e-10, abs(sum(weights) - 1) < 1e-9)
  }
  for (curve in c(list(fit$observed), fit$predictions)) {
    stopifnot(length(curve) == length(p), all(is.finite(curve)),
              all(diff(curve) >= -1e-9), min(curve) >= -1e-8,
              max(curve) <= record$upper + 1e-8)
  }
  for (method in method_names) {
    gap <- fit$observed - fit$predictions[[method]]
    mean_gap <- integrate_grid(gap)
    m <- c(sqrt(integrate_grid(gap^2)), mean_gap,
           approx(p, gap, xout = c(.1, .25, .5, .75, .9))$y,
           sqrt(integrate_grid((gap - mean_gap)^2)))
    names(m) <- metric_names
    stored <- fit$metrics[fit$metrics$method == method, metric_names]
    exported <- csv[csv$id == record$id & csv$sex == record$sex & csv$method == method, metric_names]
    stopifnot(nrow(stored) == 1L, nrow(exported) == 1L)
    discrepancy <- max(abs(m - as.numeric(stored)), abs(m - as.numeric(exported)))
    max_metric_difference <- max(max_metric_difference, discrepancy)
    stopifnot(discrepancy < 1e-10)
    rows[[length(rows) + 1L]] <- data.frame(id = record$id, sex = record$sex,
      type = record$type, method = method, as.list(m))
  }
  for (kind in names(fit$qp)) {
    diagnostic <- fit$qp[[kind]]
    stopifnot(diagnostic$status == "solved", diagnostic$kkt_gap < 1e-7,
              diagnostic$simplex_error < 1e-9)
    qp_rows[[length(qp_rows) + 1L]] <- data.frame(id = record$id, sex = record$sex,
      kind = kind, as.data.frame(diagnostic))
  }
}
recomputed <- do.call(rbind, rows)
qp <- do.call(rbind, qp_rows)
stopifnot(nrow(qp) == 272L)
for (i in seq_len(nrow(rank_csv))) {
  row <- rank_csv[i, ]
  primary <- subset(recomputed, sex == row$sex & method == row$method & type == "primary")$W2
  placebo <- subset(recomputed, sex == row$sex & method == row$method & type == "placebo")$W2
  stopifnot(length(primary) == 1L, length(placebo) == 16L,
            abs(row$treated_W2 - primary) < 1e-10,
            row$count_at_least_treated == sum(placebo >= primary),
            abs(row$descriptive_rank_fraction - (1 + sum(placebo >= primary)) / 17) < 1e-12)
}
write.csv(recomputed, file.path(out, "audited-metrics.csv"), row.names = FALSE)
write.csv(qp, file.path(out, "audited-qp-diagnostics.csv"), row.names = FALSE)
lines <- c("Annual mortality diagnostic audit: PASSED",
           paste("Audited at:", format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")),
           "136 expected fits; 136 successes; zero failed or missing fits.",
           "816 method predictions; 272 solved quadratic programs.",
           "All case checkpoints agree with results.rds.",
           "All saved curves are finite, nondecreasing, and within their declared support.",
           "All fitted weights are feasible and match the recorded donor/time sets.",
           "All eight metrics were recomputed from each observed/predicted curve pair.",
           sprintf("Maximum metric discrepancy from RDS/CSV: %.3g", max_metric_difference),
           sprintf("Maximum QP KKT gap: %.3g", max(qp$kkt_gap)),
           "All twelve descriptive assignment ranks were recomputed, including the treated assignment.",
           "Estimator/driver/loader fingerprints and all raw input fingerprints still match.",
           "These are numerical and reproducibility checks; they do not establish causal identification.",
           "", "Case counts:", capture.output(print(counts)), "", "R session:", capture.output(sessionInfo()))
writeLines(lines, file.path(out, "audit.txt"))
cat(paste(head(lines, 14L), collapse = "\n"), "\n")
