# Simulation core for SPD outcomes under the log-Euclidean metric.
# Coordinates are coefficients of the matrix logarithm in a Frobenius-orthonormal
# symmetric basis. Euclidean operations below are therefore exact log-Euclidean
# distances, Frechet means, transports, and global Frechet linear regressions.

spd_basis <- function(dimension = 3L) {
  if (length(dimension) != 1L || !is.finite(dimension) ||
      dimension < 2L || dimension != as.integer(dimension)) {
    stop("dimension must be an integer of at least 2.")
  }
  d <- as.integer(dimension)
  basis <- array(0, c(d, d, d * (d + 1L) / 2L))
  for (i in seq_len(d)) basis[i, i, i] <- 1
  k <- d
  for (i in seq_len(d - 1L)) for (j in seq.int(i + 1L, d)) {
    k <- k + 1L
    basis[i, j, k] <- basis[j, i, k] <- 1 / sqrt(2)
  }
  basis
}

spd_from_coords <- function(coords, basis = spd_basis()) {
  if (length(dim(basis)) != 3L || length(coords) != dim(basis)[3L] ||
      any(!is.finite(coords))) stop("Invalid log coordinates or basis.")
  d <- dim(basis)[1L]
  log_matrix <- matrix(matrix(basis, nrow = d * d) %*% coords, d, d)
  eig <- eigen(log_matrix, symmetric = TRUE)
  out <- tcrossprod(sweep(eig$vectors, 2L, exp(eig$values / 2), "*"))
  if (any(!is.finite(out))) stop("Matrix exponential overflow.")
  out
}

spd_to_coords <- function(outcome, basis = spd_basis()) {
  d <- dim(basis)[1L]
  if (!is.matrix(outcome) || !identical(dim(outcome), c(d, d)) ||
      any(!is.finite(outcome)) || max(abs(outcome - t(outcome))) > 1e-10) {
    stop("outcome must be a finite symmetric matrix matching the basis.")
  }
  eig <- eigen(outcome, symmetric = TRUE)
  if (min(eig$values) <= 0) stop("outcome must be positive definite.")
  log_matrix <- eig$vectors %*% (log(eig$values) * t(eig$vectors))
  as.numeric(crossprod(matrix(basis, nrow = d * d), as.vector(log_matrix)))
}

# Minimize mean((X %*% w - y)^2) subject to w >= 0 and sum(w) = 1.
solve_simplex_ls <- function(X, y, tolerance = 1e-6) {
  X <- as.matrix(X)
  y <- as.numeric(y)
  if (!nrow(X) || !ncol(X) || nrow(X) != length(y) ||
      any(!is.finite(X)) || any(!is.finite(y)) ||
      length(tolerance) != 1L || !is.finite(tolerance) || tolerance <= 0) {
    stop("Invalid simplex least-squares inputs.")
  }
  if (!requireNamespace("osqp", quietly = TRUE)) stop("Package osqp is required.")
  n <- nrow(X)
  p <- ncol(X)
  # Because sum(w) = 1, subtracting the same row center from X and y
  # preserves every feasible residual. One common scale preserves the argmin.
  center <- rowMeans(X)
  X_centered <- X - center
  y_centered <- y - center
  scale <- max(abs(X_centered), abs(y_centered))
  if (scale == 0) {
    w <- rep(1 / p, p)
    return(list(weights = w, diagnostics = list(
      status = "constant objective", iterations = 0L, rho_updates = 0L,
      objective = 0, kkt_gap = 0, simplex_error = 0,
      raw_simplex_error = 0, raw_min_weight = min(w),
      primal_residual = 0, dual_residual = 0, scale = 0)))
  }
  X_scaled <- X_centered / scale
  y_scaled <- y_centered / scale
  P <- crossprod(X_scaled) / n
  linear <- -as.numeric(crossprod(X_scaled, y_scaled)) / n
  settings <- osqp::osqpSettings(
    verbose = FALSE, eps_abs = 1e-8, eps_rel = 1e-8,
    max_iter = 100000L, polish = TRUE, warm_start = FALSE,
    adaptive_rho = TRUE, adaptive_rho_interval = 50L
  )
  # A fixed adaptation interval avoids OSQP's timing-dependent rho updates.
  solver <- osqp::osqp(
    P = Matrix::forceSymmetric(Matrix::Matrix(P, sparse = TRUE)), q = linear,
    A = Matrix::Matrix(rbind(rep(1, p), diag(p)), sparse = TRUE),
    l = c(1, rep(0, p)), u = c(1, rep(Inf, p)), pars = settings
  )
  fit <- solver$Solve()
  if (!identical(fit$info$status, "solved")) {
    stop("Simplex QP did not solve exactly: ", fit$info$status)
  }
  raw_w <- as.numeric(fit$x)
  raw_error <- abs(sum(raw_w) - 1)
  if (length(raw_w) != p || any(!is.finite(raw_w)) ||
      raw_error > tolerance || min(raw_w) < -tolerance) {
    stop("Simplex QP returned infeasible weights.")
  }
  # Remove solver-scale negative roundoff before computing barycenters.
  w <- pmax(raw_w, 0)
  w <- w / sum(w)
  gradient <- as.numeric(crossprod(X_scaled, X_scaled %*% w - y_scaled)) / n
  # This simplex first-order gap is zero exactly at a global minimizer.
  kkt_gap <- max(0, sum(w * gradient) - min(gradient))
  simplex_error <- abs(sum(w) - 1)
  if (simplex_error > tolerance || kkt_gap > tolerance) {
    stop("Simplex QP failed validation: gap = ", signif(kkt_gap, 5))
  }
  list(weights = w, diagnostics = list(
    status = fit$info$status, iterations = fit$info$iter,
    rho_updates = fit$info$rho_updates,
    objective = mean(as.numeric(X %*% w - y)^2),
    kkt_gap = kkt_gap, simplex_error = simplex_error,
    raw_simplex_error = raw_error, raw_min_weight = min(raw_w),
    primal_residual = fit$info$pri_res, dual_residual = fit$info$dua_res,
    scale = scale
  ))
}

spd_sim_design <- function(J, T0, scenario, sigma = 0.1, dimension = 3L, seed) {
  scenario <- match.arg(scenario, c("balanced", "level", "trend", "omitted_loading"))
  if (length(J) != 1L || !is.finite(J) || J < 2 || J != as.integer(J) ||
      length(T0) != 1L || !is.finite(T0) || T0 < 2 || T0 != as.integer(T0)) {
    stop("J and T0 must be integers of at least 2.")
  }
  if (length(sigma) != 1L || !is.finite(sigma) || sigma < 0) stop("sigma must be nonnegative.")
  if (missing(seed) || length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != as.integer(seed)) {
    stop("Provide a nonnegative integer replication seed.")
  }
  basis <- spd_basis(dimension)
  d <- dim(basis)[1L]
  q <- dim(basis)[3L]
  donor_a <- seq(-1, 1, length.out = J)
  a <- c(if (scenario == "balanced") 0.5 else 1.5, donor_a)
  b <- if (scenario == "level") rep(1, J + 1L) else a
  if (scenario == "omitted_loading") {
    if (J < 4L) stop("The omitted-loading design requires at least four donors.")
    # Both loading endpoints occur at every observed covariate value. Thus
    # donor regression on (1, a) averages out b, while unit weights can balance
    # the treated pair (.5, .75). An odd J adds the central donor (0, 0).
    donor_a <- rep(seq(-1, 1, length.out = J %/% 2L), each = 2L)
    donor_b <- rep(c(-1, 1), J %/% 2L)
    if (J %% 2L) {
      donor_a <- c(donor_a, 0)
      donor_b <- c(donor_b, 0)
    }
    a <- c(0.5, donor_a)
    b <- c(0.75, donor_b)
  }
  f <- c(seq(-1, 1, length.out = T0), 0.75)
  latent <- array(0, c(J + 1L, T0 + 1L, q))
  for (k in seq_len(d)) latent[, , k] <- 0.3
  latent[, , 1L] <- latent[, , 1L] + a
  latent[, , d + 1L] <- outer(b, f) # H2 = symmetric off-diagonal (1, 2).
  latent[, , 2L] <- latent[, , 2L] + rep(0.5 * f, each = J + 1L)
  set.seed(as.integer(seed))
  noise <- array(stats::runif(length(latent), -sqrt(3), sqrt(3)), dim(latent))
  observed_coords <- latent + sigma * noise
  truth <- list(
    latent_post = as.numeric(latent[1L, T0 + 1L, ]),
    realized_post = as.numeric(observed_coords[1L, T0 + 1L, ])
  )
  # The treated post-treatment outcome is inaccessible to every fitted method.
  observed_coords[1L, T0 + 1L, ] <- NA_real_
  list(
    observed = list(coords = observed_coords, covariate = a, T0 = as.integer(T0)),
    truth = truth,
    config = list(J = as.integer(J), T0 = as.integer(T0), scenario = scenario,
                  sigma = sigma, dimension = d, seed = as.integer(seed),
                  kappa = 0.5, f_pre = f[seq_len(T0)], f_post = f[T0 + 1L]),
    basis = basis
  )
}

# Only observed outcomes and the baseline covariate are accepted here.
# coords has dimensions unit x time x log-coordinate, with the treated unit
# first and one post period last. Its treated post entry must be entirely NA.
spd_sim_predict <- function(observed) {
  coords <- observed$coords
  a <- observed$covariate
  T0 <- observed$T0
  dims <- dim(coords)
  if (length(dims) != 3L || length(T0) != 1L || !is.finite(T0) ||
      T0 < 2L || T0 != as.integer(T0) || dims[2L] != T0 + 1L ||
      dims[1L] < 3L || length(a) != dims[1L] || any(!is.finite(a))) {
    stop("Invalid observed simulation panel.")
  }
  donors <- seq.int(2L, dims[1L])
  pre_times <- seq_len(T0)
  q <- dims[3L]
  J <- length(donors)
  if (any(!is.na(coords[1L, T0 + 1L, ])) ||
      any(!is.finite(coords[, pre_times, ])) ||
      any(!is.finite(coords[donors, T0 + 1L, ]))) {
    stop("Observed pre and donor post outcomes must be finite; treated post must be NA.")
  }
  donor_post <- matrix(coords[donors, T0 + 1L, ], nrow = J, ncol = q)
  treated_pre <- matrix(coords[1L, pre_times, ], nrow = T0, ncol = q)
  unit_X <- do.call(rbind, lapply(pre_times, function(t) {
    t(matrix(coords[donors, t, ], nrow = J, ncol = q))
  }))
  unit_y <- as.vector(t(treated_pre))
  unit_qp <- solve_simplex_ls(unit_X, unit_y)
  w <- unit_qp$weights
  time_X <- vapply(pre_times, function(t) {
    as.vector(t(matrix(coords[donors, t, ], nrow = J, ncol = q)))
  }, numeric(J * q))
  time_qp <- solve_simplex_ls(time_X, as.vector(t(donor_post)))
  lambda <- time_qp$weights

  donor_pre_w <- t(matrix(unit_X %*% w, nrow = q, ncol = T0))
  gsc <- as.numeric(crossprod(w, donor_post))
  # A time-specific donor-only global Frechet regression on intercept + a is
  # ordinary multivariate least squares in these log-Euclidean coordinates.
  regression_X <- cbind(intercept = 1, a = a[donors])
  regression_qr <- qr(regression_X)
  if (regression_qr$rank != 2L) stop("The donor regression design is rank deficient.")
  regression_coefficients <- qr.coef(regression_qr, donor_post)
  regression_donors <- regression_X %*% regression_coefficients
  regression_treated <- as.numeric(c(1, a[1L]) %*% regression_coefficients)
  agsc <- gsc + regression_treated - as.numeric(crossprod(w, regression_donors))
  gsdid <- as.numeric(crossprod(lambda, treated_pre)) + gsc -
    as.numeric(crossprod(lambda, donor_pre_w))
  gsdid_uniform_time <- colMeans(treated_pre) + gsc - colMeans(donor_pre_w)
  donor_pre_uniform <- matrix(0, T0, q)
  for (t in pre_times) {
    donor_pre_uniform[t, ] <- colMeans(matrix(coords[donors, t, ], nrow = J, ncol = q))
  }
  gdid <- colMeans(treated_pre) + colMeans(donor_post) - colMeans(donor_pre_uniform)
  predictions <- rbind(GSC = gsc, AGSC = agsc, GSDID = gsdid, GDID = gdid,
                       Regression = regression_treated,
                       GSDID_uniform_time = gsdid_uniform_time)
  if (any(!is.finite(predictions))) stop("Nonfinite fitted prediction.")
  prefit_by_time <- rowSums((donor_pre_w - treated_pre)^2)
  list(predictions = predictions, w = w, lambda = lambda,
       qp = list(unit = unit_qp$diagnostics, time = time_qp$diagnostics),
       prefit = mean(prefit_by_time), prefit_by_time = prefit_by_time,
       regression = list(coefficients = regression_coefficients, rank = regression_qr$rank))
}

spd_sim_fit <- function(observed) spd_sim_predict(observed)
