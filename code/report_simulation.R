# Rebuild the simulation table from saved prediction and truth coordinates.
# Rscript --vanilla code/report_simulation.R [run_directory] [table.tex]
arguments <- commandArgs(trailingOnly = TRUE)
run_dir <- if (length(arguments)) arguments[1] else "output/simulation"
table_path <- if (length(arguments) >= 2L) arguments[2] else "output/tables/simulation.tex"
if (length(arguments) > 2L) stop("Use [run_directory] [table.tex].")
run <- readRDS(file.path(run_dir, "replications.rds"))
stopifnot(length(run$records) == nrow(run$tasks),
          setequal(names(run$records), run$tasks$id),
          all(vapply(run$records, function(x) identical(x$status, "success"), logical(1))))
methods <- c("GSC", "Regression", "GDID", "GSDID_uniform_time", "AGSC", "GSDID")
labels <- c(balanced = "Exact unit balance", level = "Persistent level imbalance",
            trend = "Heterogeneous trends", omitted_loading = "Omitted trend loading")
saved_summary <- read.csv(file.path(run_dir, "summary.csv"))
lines <- c("\\begin{tabular}{rrcccccc}", "\\toprule",
           "$J$ & $T_0$ & GSC & Regression & GDID & Uniform-time GSDID & AGSC & GSDID \\\\",
           "\\midrule")
for (scenario in run$config$scenarios) {
  lines <- c(lines, sprintf("\\multicolumn{8}{l}{%s} \\\\", labels[[scenario]]))
  for (J in run$config$J) for (T0 in run$config$T0) {
    cell <- Filter(function(x) x$task$scenario == scenario && x$task$J == J && x$task$T0 == T0, run$records)
    stopifnot(length(cell) == run$config$nrep,
              setequal(vapply(cell, function(x) x$task$replication, integer(1)), seq_len(run$config$nrep)))
    entries <- vapply(methods, function(method) {
      squared_error <- vapply(cell, function(x) sum((x$fit$predictions[method, ] - x$truth$realized_post)^2), numeric(1))
      rmse <- sqrt(mean(squared_error))
      mcse <- sd(squared_error) / (2 * rmse * sqrt(length(squared_error)))
      reference <- saved_summary[saved_summary$J == J & saved_summary$T0 == T0 &
                                  saved_summary$scenario == scenario & saved_summary$method == method, ]
      stopifnot(nrow(reference) == 1L, abs(rmse - reference$rmse) < 1e-12,
                abs(mcse - reference$rmse_mcse) < 1e-12)
      sprintf("%.3f (%.3f)", rmse, mcse)
    }, character(1))
    lines <- c(lines, paste0(paste(c(J, T0, entries), collapse = " & "), " \\\\"))
  }
  if (scenario != tail(run$config$scenarios, 1)) lines <- c(lines, "\\addlinespace")
}
lines <- c(lines, "\\bottomrule", "\\end{tabular}")
dir.create(dirname(table_path), recursive = TRUE, showWarnings = FALSE)
writeLines(lines, table_path, useBytes = TRUE)
cat("Verified all table entries against saved records and summary.csv; wrote ",
    table_path, ".\n", sep = "")
