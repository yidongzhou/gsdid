# Read annual HMD period life-table death distributions without copying inputs.
#
# The distribution is the period life-table distribution of deaths (dx), not
# observed death counts. Ages 0:(upper - 1) are converted to
# a density by frechet::CreateDensity and then to a quantile function by
# fdadensity::dens2quantile. The density routine normalizes the retained mass;
# deaths at ages >= upper, including the open interval 110+, are audited below.
#
# Return value:
#   panels: named list by sex; each array has dimensions [country, year, q_grid]
#           and country/year dimnames in the requested order.
#   q_grid, d_grid: probability and age grids.
#   input_manifest: one row per input file, with absolute path, MD5, first-line
#                   source header, available year range, and row count.
#   coverage: one row per requested sex/country/year, recording complete ages.
#   omitted_mass: retained and omitted dx and fractions of total life-table dx.
#   settings: requested inputs, construction settings, and package versions.
# Missing years, incomplete/duplicated ages, and invalid dx cause explicit errors.

load_mortality_panel <- function(hmd_root, countries, years, upper = 100L,
                                grid_size = 1001L,
                                sexes = c("Female", "Male")) {
  for (package in c("frechet", "fdadensity")) {
    if (!requireNamespace(package, quietly = TRUE)) {
      stop("Package required for the density construction: ", package)
    }
  }
  if (!is.character(hmd_root) || length(hmd_root) != 1L ||
      is.na(hmd_root) || !dir.exists(hmd_root)) {
    stop("hmd_root must identify an existing HMD directory.")
  }
  if (!is.character(countries) || !length(countries) || anyNA(countries) ||
      anyDuplicated(countries) || any(!grepl("^[A-Z][A-Z0-9_]*$", countries))) {
    stop("countries must be a nonempty vector of distinct HMD country codes.")
  }
  if (!is.numeric(years) || !length(years) || anyNA(years) ||
      any(!is.finite(years)) || any(years != as.integer(years)) ||
      anyDuplicated(years)) {
    stop("years must be a nonempty vector of distinct integer years.")
  }
  if (!is.numeric(upper) || length(upper) != 1L || is.na(upper) ||
      !is.finite(upper) || upper != as.integer(upper) || upper < 1L || upper > 110L) {
    stop("upper must be an integer between 1 and 110.")
  }
  if (!is.numeric(grid_size) || length(grid_size) != 1L || is.na(grid_size) ||
      !is.finite(grid_size) || grid_size != as.integer(grid_size) || grid_size < 3L) {
    stop("grid_size must be an integer of at least 3.")
  }
  if (!is.character(sexes) || !length(sexes) || anyNA(sexes) ||
      anyDuplicated(sexes) || any(!sexes %in% c("Female", "Male"))) {
    stop("sexes must contain distinct entries from Female and Male.")
  }

  hmd_root <- normalizePath(hmd_root, mustWork = TRUE)
  countries <- unname(countries)
  years <- as.integer(years)
  upper <- as.integer(upper)
  grid_size <- as.integer(grid_size)
  q_grid <- seq(0, 1, length.out = grid_size)
  d_grid <- seq(0, upper, length.out = grid_size)
  required_ages <- c(as.character(0:109), "110+")
  panels <- setNames(vector("list", length(sexes)), sexes)
  manifests <- coverage <- omitted_mass <- list()
  file_index <- panel_index <- 0L

  for (sex in sexes) {
    prefix <- if (sex == "Female") "fltper_1x1" else "mltper_1x1"
    directory <- if (sex == "Female") "lt_female" else "lt_male"
    panel <- array(NA_real_, dim = c(length(countries), length(years), grid_size),
                   dimnames = list(country = countries, year = as.character(years),
                                   quantile = format(q_grid, digits = 12, trim = TRUE)))
    for (country in countries) {
      path <- file.path(hmd_root, directory, prefix,
                        paste0(country, ".", prefix, ".txt"))
      if (!file.exists(path)) stop("Missing annual HMD input: ", path)
      path <- normalizePath(path, mustWork = TRUE)
      header <- readLines(path, n = 1L, warn = FALSE)
      life_table <- read.table(path, skip = 1L, header = TRUE,
                               colClasses = "character", na.strings = ".",
                               stringsAsFactors = FALSE)
      if (!all(c("Year", "Age", "dx") %in% names(life_table))) {
        stop("Missing Year, Age, or dx column: ", path)
      }
      if (!nrow(life_table) || anyNA(life_table$Year) ||
          any(!grepl("^[0-9]{4}$", life_table$Year))) {
        stop("Input must contain exact annual years: ", path)
      }
      source_years <- as.integer(life_table$Year)
      missing_years <- setdiff(years, source_years)
      if (length(missing_years)) {
        stop("Missing annual years for ", sex, " ", country, ": ",
             paste(missing_years, collapse = ", "))
      }
      file_index <- file_index + 1L
      manifests[[file_index]] <- data.frame(
        sex = sex, country = country, path = path,
        md5 = unname(tools::md5sum(path)), header = header,
        first_year = min(source_years), last_year = max(source_years),
        n_years = length(unique(source_years)), n_rows = nrow(life_table),
        stringsAsFactors = FALSE
      )

      for (year in years) {
        rows <- life_table[source_years == year, , drop = FALSE]
        context <- paste(sex, country, year)
        if (nrow(rows) != length(required_ages) || anyNA(rows$Age) ||
            anyDuplicated(rows$Age) || !setequal(rows$Age, required_ages)) {
          stop("Expected exactly ages 0:109 and 110+ for ", context)
        }
        rows <- rows[match(required_ages, rows$Age), , drop = FALSE]
        dx <- suppressWarnings(as.numeric(rows$dx))
        if (anyNA(dx) || any(!is.finite(dx)) || any(dx < 0)) {
          stop("Invalid life-table dx for ", context)
        }
        retained_dx <- sum(dx[seq_len(upper)])
        total_dx <- sum(dx)
        if (retained_dx <= 0) stop("Zero retained life-table mass for ", context)
        density <- frechet::CreateDensity(
          freq = dx[seq_len(upper)], bin = 0:upper,
          optns = list(outputGrid = d_grid)
        )$y
        if (length(density) != grid_size || any(!is.finite(density)) ||
            any(density < 0)) {
          stop("Invalid estimated density for ", context)
        }
        quantile <- fdadensity::dens2quantile(dens = density, dSup = d_grid,
                                             qSup = q_grid)
        if (length(quantile) != grid_size || any(!is.finite(quantile)) ||
            any(diff(quantile) < -1e-8) || min(quantile) < -1e-8 ||
            max(quantile) > upper + 1e-8) {
          stop("Invalid quantile function for ", context)
        }
        panel[country, as.character(year), ] <- quantile
        panel_index <- panel_index + 1L
        coverage[[panel_index]] <- data.frame(
          sex = sex, country = country, year = year,
          n_numeric_ages = 110L, numeric_age_min = 0L, numeric_age_max = 109L,
          open_age_110 = TRUE, complete = TRUE,
          stringsAsFactors = FALSE
        )
        omitted_mass[[panel_index]] <- data.frame(
          sex = sex, country = country, year = year, upper = upper,
          total_dx = total_dx, retained_dx = retained_dx,
          omitted_dx = sum(dx[-seq_len(upper)]),
          omitted_fraction = sum(dx[-seq_len(upper)]) / total_dx,
          omitted_finite_age_dx = if (upper < 110L) sum(dx[(upper + 1L):110L]) else 0,
          open_age_110_dx = dx[111L],
          stringsAsFactors = FALSE
        )
      }
    }
    panels[[sex]] <- panel
  }

  list(
    panels = panels, q_grid = q_grid, d_grid = d_grid,
    input_manifest = do.call(rbind, manifests),
    coverage = do.call(rbind, coverage),
    omitted_mass = do.call(rbind, omitted_mass),
    settings = list(hmd_root = hmd_root, countries = countries, years = years,
                    sexes = sexes, upper = upper, grid_size = grid_size,
                    construction = "frechet::CreateDensity -> fdadensity::dens2quantile (package defaults)",
                    outcome = "period life-table dx distribution, renormalized below upper",
                    package_versions = vapply(c("frechet", "fdadensity"),
                                              function(package) as.character(utils::packageVersion(package)),
                                              character(1L)))
  )
}
