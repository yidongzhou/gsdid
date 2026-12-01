packages <- c("osqp", "Matrix", "frechet", "fdadensity", "ggplot2", "patchwork")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
unavailable <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(unavailable)) stop("Packages could not be loaded: ", paste(unavailable, collapse = ", "))
cat(R.version.string, "\n")
print(data.frame(package = packages,
                 version = vapply(packages, function(x) as.character(packageVersion(x)), character(1))),
      row.names = FALSE)
