# Mathematical and implementation checks; run from the project root.
source("code/spd_simulation.R")
close_to <- function(actual, expected, tolerance = 1e-7) {
  stopifnot(all(is.finite(actual)), max(abs(actual - expected)) < tolerance)
}

# An independent matrix-log calculation checks the coordinate geometry.
basis <- spd_basis(3L)
flat_basis <- matrix(basis, 9L, 6L)
close_to(crossprod(flat_basis), diag(6L))
u <- c(.4, -.2, .1, .7, -.3, .2)
v <- c(-.1, .3, .2, -.4, .2, .5)
A <- spd_from_coords(u, basis)
B <- spd_from_coords(v, basis)
stopifnot(min(eigen(A, symmetric = TRUE)$values) > 0)
close_to(spd_to_coords(A, basis), u)
matrix_log <- function(M) {
  eig <- eigen(M, symmetric = TRUE)
  eig$vectors %*% diag(log(eig$values)) %*% t(eig$vectors)
}
close_to(sum((matrix_log(A) - matrix_log(B))^2), sum((u - v)^2))

# These errors follow analytically from the four noiseless designs, including
# the ordinary-DID and uniform-time cases where a correction remains biased.
expected <- rbind(GSC = c(0, .5, .625, 0), AGSC = c(0, 0, 0, 0),
                  GSDID = c(0, 0, 0, 0), GDID = c(.375, 0, 1.125, .5625),
                  Regression = c(0, 0, 0, .5625),
                  GSDID_uniform_time = c(0, 0, .375, 0))
scenarios <- c("balanced", "level", "trend", "omitted_loading")
colnames(expected) <- scenarios
for (s in seq_along(scenarios)) {
  panel <- spd_sim_design(20L, 20L, scenarios[s], sigma = 0, seed = 17L)
  fit <- spd_sim_fit(panel$observed)
  errors <- sqrt(rowSums(sweep(fit$predictions, 2L, panel$truth$realized_post)^2))
  close_to(errors, expected[rownames(fit$predictions), s], 1e-6)
  close_to(sum(fit$lambda * panel$config$f_pre), panel$config$f_post, 1e-6)
}

# The omitted loading is recoverable from noiseless pre-treatment outcomes but
# is not supplied as a regression predictor. Joint unit balance removes its
# post-period bias, whereas donor-only regression leaves b_j * f_post residuals.
for (J in c(5L, 20L, 50L)) {
  panel <- spd_sim_design(J, 20L, "omitted_loading", sigma = 0, seed = 17L)
  fit <- spd_sim_fit(panel$observed)
  errors <- sqrt(rowSums(sweep(fit$predictions, 2L, panel$truth$realized_post)^2))
  close_to(errors, expected[rownames(fit$predictions), "omitted_loading"], 1e-6)
  stopifnot(identical(sort(names(panel$observed)), sort(c("T0", "coords", "covariate"))))
  a <- panel$observed$covariate
  loading_coordinate <- panel$config$dimension + 1L
  b <- panel$observed$coords[, 1L, loading_coordinate] / panel$config$f_pre[1L]
  close_to(c(a[1L], b[1L]), c(.5, .75))
  close_to(c(sum(fit$w * a[-1L]), sum(fit$w * b[-1L])), c(.5, .75), 1e-6)
  close_to(c(sum(b[-1L]), sum(a[-1L] * b[-1L])), c(0, 0))
  close_to(fit$regression$coefficients[, loading_coordinate], c(0, 0))
  donor_post <- panel$observed$coords[-1L, 21L, loading_coordinate]
  regression_prediction <- cbind(1, a[-1L]) %*%
    fit$regression$coefficients[, loading_coordinate]
  close_to(as.numeric(donor_post - regression_prediction), b[-1L] * panel$config$f_post)
  close_to(sum(fit$lambda * panel$config$f_pre), panel$config$f_post, 1e-6)
  if (J %% 2L) close_to(c(tail(a, 1L), tail(b, 1L)), c(0, 0))
}

# Identical inputs are reproducible. Truth is separate, and supplying a treated
# post outcome to the observed-data fitting interface is rejected.
panel <- spd_sim_design(20L, 20L, "trend", seed = 919L)
fit <- spd_sim_fit(panel$observed)
stopifnot(identical(fit, spd_sim_fit(panel$observed)))
altered <- panel
altered$truth$realized_post <- rep(1e6, 6L)
stopifnot(identical(fit, spd_sim_fit(altered$observed)))
altered$observed$coords[1L, 21L, ] <- 1e6
stopifnot(inherits(try(spd_sim_fit(altered$observed), silent = TRUE), "try-error"))

# Independent direct residual objectives validate the array-to-QP ordering.
treated_pre <- matrix(panel$observed$coords[1L, 1:20, ], 20L, 6L)
donor_post <- matrix(panel$observed$coords[2:21, 21L, ], 20L, 6L)
unit_residual <- time_residual <- 0
for (t in 1:20) {
  control <- matrix(panel$observed$coords[2:21, t, ], 20L, 6L)
  unit_residual <- unit_residual + sum((treated_pre[t, ] - crossprod(fit$w, control))^2)
}
for (j in 2:21) {
  pre <- matrix(panel$observed$coords[j, 1:20, ], 20L, 6L)
  time_residual <- time_residual + sum((donor_post[j - 1L, ] - crossprod(fit$lambda, pre))^2)
}
close_to(fit$qp$unit$objective, unit_residual / (20 * 6))
close_to(fit$qp$time$objective, time_residual / (20 * 6))

cat("Passed geometry, four-setting six-method analytic truth, omitted-loading balance and regression, odd donor count, determinism, leakage, and direct-objective checks.\n")
