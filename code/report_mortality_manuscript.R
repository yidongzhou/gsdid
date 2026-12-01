# Generate the paper figures and validation table from saved annual fits.
# Run from the project root:
# Rscript --vanilla code/report_mortality_manuscript.R [run_directory] [output_directory]
# No estimation is performed. Default inputs are output/mortality; outputs are under output/.
arguments <- commandArgs(trailingOnly = TRUE)
run_dir <- if (length(arguments)) arguments[1] else "output/mortality"
output_dir <- if (length(arguments) >= 2L) arguments[2] else "output"
table_dir <- file.path(output_dir, "tables")
dir.create(table_dir, showWarnings = FALSE, recursive = TRUE)
if (!requireNamespace("ggplot2", quietly = TRUE)) stop("ggplot2 is required")
library(ggplot2)
run <- readRDS(file.path(run_dir, "results.rds"))
stopifnot(length(run$cases) == 136L, length(run$failures) == 0L)
cases <- unname(run$cases)
q_grid <- run$q_grid
stopifnot(length(q_grid) > 1L, all(diff(q_grid) > 0))
image_dir <- file.path(output_dir, "figures")
dir.create(image_dir, showWarnings = FALSE, recursive = TRUE)
main_methods <- c("GSC", "GDID", "GSDID")
colors <- c(Observed = "#222222", GSC = "#4477AA", GDID = "#EE7733", GSDID = "#228833")
line_types <- c(Observed = "solid", GSC = "dotted", GDID = "longdash", GSDID = "solid")
bind <- function(rows) do.call(rbind, rows)
select <- function(types) Filter(function(x) x$type %in% types, cases)
period <- function(years) paste(range(years), collapse = "--")
median_age <- function(q) as.numeric(approx(q_grid, q, xout = 0.5)$y)
theme_set(theme_bw(base_size = 9.5, base_family = "Helvetica") +
            theme(panel.grid.minor = element_blank(),
                  panel.grid.major = element_line(color = "grey92", linewidth = 0.25),
                  strip.background = element_rect(fill = "grey95", color = "grey65", linewidth = 0.3),
                  strip.text = element_text(face = "bold"),
                  legend.position = "bottom", legend.title = element_blank(),
                  legend.margin = margin(0, 0, 0, 0),
                  legend.box.spacing = grid::unit(0.05, "in"),
                  plot.margin = margin(5, 5, 3, 5)))
save_plot <- function(plot, stem, height) {
  for (extension in c("pdf", "png")) {
    path <- file.path(image_dir, paste0("mortality-annual-", stem, ".", extension))
    if (extension == "pdf") {
      ggsave(path, plot, width = 6.3, height = height, device = grDevices::pdf,
             family = "Helvetica", useDingbats = FALSE)
    } else {
      ggsave(path, plot, width = 6.3, height = height, dpi = 240, bg = "white")
    }
  }
}

# Annual estimates have their own target-year time weights. Predictions from
# different held-out training blocks are deliberately disconnected.
annual <- bind(lapply(select(c("annual_validation", "annual_post")), function(x) {
  stopifnot(length(x$post_years) == 1L)
  values <- c(Observed = median_age(x$fit$observed),
              vapply(x$fit$predictions[main_methods], median_age, numeric(1)))
  data.frame(sex = x$sex, year = x$post_years,
             training_period = period(x$pre_years), phase = x$type,
             method = names(values), median_age = unname(values))
}))
annual$method <- factor(annual$method, c("Observed", main_methods))
annual$line_group <- interaction(annual$method, annual$phase,
  ifelse(annual$method == "Observed", "Observed", annual$training_period))
annual_plot <- ggplot(annual, aes(year, median_age, color = method,
                                linetype = method, group = line_group)) +
  annotate("rect", xmin = 1990.5, xmax = 1991.5, ymin = -Inf, ymax = Inf,
           fill = "grey85", alpha = 0.75) +
  geom_line(linewidth = 0.55) + geom_point(size = 0.95) +
  facet_wrap(~sex, nrow = 1, scales = "free_y") +
  scale_color_manual(values = colors, drop = FALSE) +
  scale_linetype_manual(values = line_types, drop = FALSE) +
  scale_x_continuous(breaks = c(1980, 1985, 1990, 1995, 1999)) +
  labs(x = "Year", y = "Median age at death (years)") +
  guides(color = guide_legend(nrow = 1), linetype = guide_legend(nrow = 1))
save_plot(annual_plot, "medians", 3.45)

gaps <- bind(lapply(select("primary"), function(x) {
  bind(lapply(main_methods, function(method) {
    data.frame(sex = x$sex, method = method, probability = q_grid,
               quantile_gap = x$fit$observed - x$fit$predictions[[method]])
  }))
}))
gaps$method <- factor(gaps$method, main_methods)
gap_plot <- ggplot(gaps, aes(probability, quantile_gap, color = method, linetype = method)) +
  geom_hline(yintercept = 0, color = "grey65", linewidth = 0.3) +
  geom_line(linewidth = 0.6) + facet_wrap(~sex, nrow = 1) +
  scale_color_manual(values = colors) + scale_linetype_manual(values = line_types) +
  scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), limits = c(0, 1)) +
  labs(x = "Quantile probability", y = "Quantile gap (years)")
save_plot(gap_plot, "quantile-gaps", 3.35)

# Compact validation table.
validation_methods <- c(main_methods, "GDID_last_time")
validation <- select("backtest")
validation <- validation[order(vapply(validation, function(x) x$sex, ""),
                               vapply(validation, function(x) min(x$post_years), 0))]
table_lines <- c("\\begin{tabular}{llrrrr}", "\\toprule",
                 "Sex & Held-out years & GSC & GDID & GSDID & GDID (last) \\\\",
                 "\\midrule")
for (i in seq_along(validation)) {
  x <- validation[[i]]
  if (i > 1L && x$sex != validation[[i - 1L]]$sex) table_lines <- c(table_lines, "\\addlinespace")
  m <- x$fit$metrics
  values <- m$W2[match(validation_methods, m$method)]
  stopifnot(length(values) == 4L, all(is.finite(values)))
  table_lines <- c(table_lines, paste0(x$sex, " & ", period(x$post_years), " & ",
                                      paste(sprintf("%.2f", values), collapse = " & "), " \\\\"))
}
table_lines <- c(table_lines, "\\bottomrule", "\\end{tabular}")
writeLines(table_lines, file.path(table_dir, "mortality-validation.tex"))

country_labels <- c(AUT = "Austria", BEL = "Belgium", CHE = "Switzerland", DNK = "Denmark",
                    ESP = "Spain", FIN = "Finland", FRATNP = "France", GBR_NP = "United Kingdom",
                    IRL = "Ireland", ISL = "Iceland", ITA = "Italy", LUX = "Luxembourg",
                    NLD = "Netherlands", NOR = "Norway", PRT = "Portugal", SWE = "Sweden")
specification_label <- function(x) {
  switch(x$id,
         primary = "Primary",
         pre_1960 = "Pre: 1960-1990",
         pre_1980 = "Pre: 1980-1990",
         post_1991 = "Post: 1991-1999",
         post_1992_1994 = "Post: 1992-1994",
         post_1995_1999 = "Post: 1995-1999",
         common_1983_clean = "Pre: 1983-1990",
         common_1983_add_GRC = "1983-1990, + Greece",
         common_1983_add_SVN = "1983-1990, + Slovenia",
         common_1983_add_DEUTW = "1983-1990, + West Germany",
         upper_110 = "Age support: [0,110]",
         if (grepl("^omit_", x$id)) unname(country_labels[sub("^omit_", "", x$id)]) else stop("Unknown case: ", x$id))
}
sensitivity_plot <- function(types, stem, height, omission = FALSE) {
  chosen <- select(types)
  rows <- bind(lapply(chosen, function(x) {
    m <- x$fit$metrics[x$fit$metrics$method == "GSDID", , drop = FALSE]
    stopifnot(nrow(m) == 1L)
    data.frame(sex = x$sex, label = specification_label(x), type = x$type,
               mean_gap = m$mean_gap, W2 = m$W2)
  }))
  long <- rbind(data.frame(rows, metric = "Mean age gap", value = rows$mean_gap),
                data.frame(rows, metric = "Wasserstein gap", value = rows$W2))
  labels <- unique(rows$label)
  long$label <- factor(long$label, rev(labels))
  long$metric <- factor(long$metric, c("Mean age gap", "Wasserstein gap"))
  long$specification <- factor(ifelse(long$type == "primary", "Primary", "Alternative"),
                               c("Primary", "Alternative"))
  reference <- long[long$type == "primary", , drop = FALSE]
  plot <- ggplot(long, aes(value, label, color = specification, shape = specification)) +
    geom_vline(data = reference, aes(xintercept = value), color = "#228833",
               linetype = "dashed", linewidth = 0.4) +
    geom_point(size = 1.8) +
    facet_wrap(vars(sex, metric), ncol = 2, scales = "free_x",
               labeller = labeller(.multi_line = FALSE)) +
    scale_color_manual(values = c(Primary = "#228833", Alternative = "#555555")) +
    scale_shape_manual(values = c(Primary = 17, Alternative = 16)) +
    labs(x = "Years", y = if (omission) "Omitted donor" else NULL) +
    theme(legend.position = "none", axis.text.y = element_text(size = 8.5),
          panel.grid.major.y = element_line(color = "grey93", linewidth = 0.25),
          panel.spacing = grid::unit(0.45, "lines"))
  save_plot(plot, stem, height)
}
sensitivity_plot(c("primary", "sensitivity", "tail_primary"), "sensitivity", 5.75)
sensitivity_plot(c("primary", "leave_one_out"), "donor-omissions", 7.15, omission = TRUE)

# Treat the equally spaced quantiles as
# representative observations and apply Gaussian KDE with the same adjust=2
# rule to every curve. Saved quantiles and fitted estimands remain unchanged.
if (!requireNamespace("patchwork", quietly = TRUE)) stop("patchwork is required")
panel_file <- file.path(run_dir, "annual-panel-100.rds")
panel <- readRDS(panel_file)
stopifnot(identical(panel$q_grid, q_grid),
          max(abs(diff(q_grid) - 1 / (length(q_grid) - 1L))) < 1e-12)
display_adjust <- 2
display_ages <- seq(0, 100, length.out = length(q_grid))
density_audits <- quantile_rows <- list()
display_density <- function(q, id, sex, role, years) {
  stopifnot(length(q) == length(q_grid), all(is.finite(q)))
  endpoint_adjustment <- max(abs(q[c(1L, length(q))] - c(0, 100)))
  q[c(1L, length(q))] <- c(0, 100)
  stopifnot(all(diff(q) > 0), q_grid[1] == 0, tail(q_grid, 1) == 1)
  kde <- stats::density(x = q, bw = "nrd0", adjust = display_adjust,
                        kernel = "gaussian", from = 0, to = 100,
                        n = length(display_ages))
  density <- kde$y
  quantile_mean <- sum(diff(q_grid) * (head(q, -1) + tail(q, -1)) / 2)
  stopifnot(all(is.finite(density)), min(density) >= 0,
            is.finite(kde$bw), kde$bw > 0,
            max(abs(kde$x - display_ages)) < 1e-12)
  density_audits[[length(density_audits) + 1L]] <<- data.frame(
    curve_id = id, sex = sex, role = role, period = years,
    endpoint_adjustment = endpoint_adjustment,
    density_method = "Gaussian KDE", bandwidth_rule = "nrd0",
    adjust = display_adjust, bandwidth_years = kde$bw,
    n_quantiles = length(q), n_display_ages = length(display_ages),
    minimum_quantile_increment = min(diff(q)), minimum_display_density = min(density),
    display_grid_trapezoidal_mass = sum(diff(display_ages) * (head(density, -1) + tail(density, -1)) / 2),
    quantile_trapezoidal_mean = quantile_mean)
  quantile_rows[[length(quantile_rows) + 1L]] <<- data.frame(
    curve_id = id, sex = sex, role = role, period = years,
    probability = q_grid, quantile = q)
  data.frame(curve_id = id, sex = sex, role = role, period = years,
             age = display_ages, density = density)
}

# Each displayed country curve is the equal-year Wasserstein Frechet mean of
# that country's annual outcome distributions in the stated block.
blocks <- list("1970-1979" = 1970:1979, "1980-1990" = 1980:1990,
               "1992-1994" = 1992:1994, "1995-1999" = 1995:1999)
primary_cases <- select("primary")
distribution_rows <- list()
for (x in primary_cases) {
  countries <- c(x$target, x$donors)
  stopifnot(length(countries) == 17L)
  for (block in names(blocks)) {
    years <- blocks[[block]]
    for (country in countries) {
      annual_quantiles <- panel$panels[[x$sex]][country, as.character(years), ]
      annual_quantiles[, c(1L, length(q_grid))] <- rep(c(0, 100), each = nrow(annual_quantiles))
      q <- colMeans(annual_quantiles)
      distribution_rows[[length(distribution_rows) + 1L]] <- display_density(
        q, paste(x$sex, country, block, sep = "_"), x$sex,
        if (country == x$target) "Russia" else "Donor country", block)
    }
  }
}
distributions <- bind(distribution_rows)
distributions$period <- factor(distributions$period, names(blocks))
distributions$role <- factor(distributions$role, c("Russia", "Donor country"))
distribution_plot <- ggplot(distributions, aes(age, density, group = curve_id, color = role)) +
  geom_line(data = distributions[distributions$role == "Donor country", ], linewidth = 0.3, alpha = 0.65) +
  geom_line(data = distributions[distributions$role == "Russia", ], linewidth = 0.65) +
  facet_grid(period ~ sex) +
  scale_color_manual(values = c(Russia = "#222222", "Donor country" = "#8AA9C1"),
                     limits = c("Russia", "Donor country")) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 100), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Age at death (years)", y = "Density") +
  theme(panel.spacing.x = grid::unit(1, "lines")) +
  guides(color = guide_legend(override.aes = list(linewidth = c(0.7, 0.5), alpha = 1)))
save_plot(distribution_plot, "distributions", 7.1)

# Endpoint densities and all three methods' transport displacements use the
# same aggregate 1992-1999 target, not averages of annual fits.
endpoint_rows <- list()
for (x in primary_cases) {
  for (method in c("Observed", "GSDID")) {
    q <- if (method == "Observed") x$fit$observed else x$fit$predictions[[method]]
    endpoint_rows[[length(endpoint_rows) + 1L]] <- display_density(
      q, paste(x$sex, "primary", method, sep = "_"), x$sex, method, "1992-1999")
  }
}
endpoints <- bind(endpoint_rows)
estimator_methods <- c("Observed", main_methods)
endpoints$role <- factor(endpoints$role, estimator_methods)

# T(Q_cf(p)) = Q_observed(p): pair each saved quantile gap with its
# counterfactual age to display the transport displacement without smoothing.
transport <- bind(lapply(primary_cases, function(x) {
  observed <- x$fit$observed
  stopifnot(length(observed) == length(q_grid),
            all(is.finite(observed)), all(diff(observed) > 0))
  bind(lapply(main_methods, function(method) {
    counterfactual <- x$fit$predictions[[method]]
    stopifnot(length(counterfactual) == length(q_grid),
              all(is.finite(counterfactual)), all(diff(counterfactual) > 0))
    data.frame(sex = x$sex, method = method, probability = q_grid,
               counterfactual_age = counterfactual, observed_age = observed,
               displacement = observed - counterfactual)
  }))
}))
transport$method <- factor(transport$method, main_methods)
estimator_top <- ggplot(endpoints, aes(age, density, color = role, linetype = role)) +
  geom_line(linewidth = 0.6, show.legend = TRUE) + facet_wrap(~sex, nrow = 1) +
  scale_color_manual(values = colors, limits = estimator_methods, drop = FALSE) +
  scale_linetype_manual(values = line_types, limits = estimator_methods, drop = FALSE) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), limits = c(0, 100), expand = expansion(mult = c(0, 0))) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(x = "Age at death (years)", y = "Density") +
  theme(panel.spacing.x = grid::unit(1, "lines"))
estimator_bottom <- ggplot(transport, aes(counterfactual_age, displacement, color = method, linetype = method)) +
  geom_hline(yintercept = 0, color = "grey65", linetype = "dashed", linewidth = 0.3) +
  geom_line(linewidth = 0.6, show.legend = TRUE) + facet_wrap(~sex, nrow = 1) +
  scale_color_manual(values = colors, limits = estimator_methods, drop = FALSE) +
  scale_linetype_manual(values = line_types, limits = estimator_methods, drop = FALSE) +
  scale_x_continuous(breaks = c(0, 25, 50, 75, 100), expand = expansion(mult = c(0, 0))) +
  coord_cartesian(xlim = range(display_ages)) +
  labs(x = "Counterfactual age at death (years)", y = "Transport displacement (years)") +
  theme(panel.spacing.x = grid::unit(1, "lines"))
estimator_plot <- patchwork::wrap_plots(estimator_top, estimator_bottom, ncol = 1, heights = c(1, 1)) +
  patchwork::plot_layout(guides = "collect") & theme(legend.position = "bottom")
save_plot(estimator_plot, "estimator", 5.75)

write.csv(distributions, file.path(run_dir, "manuscript-distributions-plot-data.csv"), row.names = FALSE)
write.csv(endpoints, file.path(run_dir, "manuscript-estimator-density-plot-data.csv"), row.names = FALSE)
write.csv(gaps, file.path(run_dir, "manuscript-estimator-gap-plot-data.csv"), row.names = FALSE)
write.csv(transport, file.path(run_dir, "manuscript-estimator-transport-plot-data.csv"), row.names = FALSE)
write.csv(bind(quantile_rows), file.path(run_dir, "manuscript-density-quantile-knots.csv"), row.names = FALSE)
write.csv(bind(density_audits), file.path(run_dir, "manuscript-density-audit.csv"), row.names = FALSE)
writeLines(c(
  "Mortality manuscript distribution and estimator figures",
  "Reproduce from the repository root: Rscript --vanilla code/report_mortality_manuscript.R output/mortality output",
  "",
  "Inputs: the audited results.rds and annual-panel-100.rds in the supplied run directory; no models are refitted.",
  "Input-distribution figure: for each sex, country, and displayed block, take the arithmetic mean of its annual quantile functions (the equal-year Wasserstein Frechet mean). This is not a pooled death distribution or an arithmetic average of densities.",
  "The four blocks are 1970-1979, 1980-1990, 1992-1994, and 1995-1999. Each panel contains Russia and all 16 primary donor countries.",
  "Estimator figure: observed and GSDID counterfactual densities use the primary 1992-1999 aggregate outcome and saved prediction. The lower panels compare GSC, GDID with uniform unit and time weights, and GSDID transport displacements T(a)-a against counterfactual age a. Each method uses its own counterfactual in T=F_observed^{-1} composed with F_counterfactual. At each saved probability p, the plotted coordinates are (Q_counterfactual(p), Q_observed(p)-Q_counterfactual(p)); no smoothing is applied to these curves.",
  "Supplementary quantile-gap figure: saved observed minus predicted quantiles for GSC, GDID, and GSDID, all plotted on the same probability grid.",
  "",
  "Density display: retain the common-support endpoint representatives 0 and 100 and treat the 1001 equally spaced quantile values as equally weighted representative observations. Apply stats::density(x=q, bw='nrd0', adjust=2, kernel='gaussian', from=0, to=100, n=1001). There is no random sampling.",
  "Every observed, counterfactual, and donor curve uses the same adjust=2 multiplier; each curve's nrd0 bandwidth is selected from its quantile values and recorded in the audit. The plotted age range is [0,100]; the Gaussian KDE is not boundary-corrected or renormalized. The audit checks finite, nonnegative densities and records bandwidths, displayed mass, and the unchanged quantile means.",
  "KDE is used for density displays. Saved annual quantiles, fitted predictions, quantile gaps, method comparisons, and all manuscript table values remain unchanged.",
  "",
  paste0("Quantile cache MD5: ", unname(tools::md5sum(panel_file))),
  paste0("Saved fits MD5: ", unname(tools::md5sum(file.path(run_dir, "results.rds"))))
), file.path(run_dir, "manuscript-density-figures.txt"))
cat("Created six paper figures (PDF and PNG), the validation table, and density, quantile-gap, and transport plot data.\n")
