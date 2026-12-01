# Distribution-valued counterfactual estimators for the annual mortality analysis.
# Uses solve_simplex_ls() from code/spd_simulation.R; no simulation is run.
# Quantiles are [country, year, probability]. All losses use trapezoidal
# quadrature on the supplied probability grid. No regularization is added.

mortality_quadrature <- function(p) {
  stopifnot(length(p) >= 3L, p[1] == 0, tail(p, 1) == 1, all(diff(p) > 0))
  h <- diff(p)
  c(h[1] / 2, (head(h, -1) + tail(h, -1)) / 2, tail(h, 1) / 2)
}

mortality_transport <- function(alpha, beta, omega) {
  stopifnot(length(alpha) == length(beta), all(is.finite(c(alpha, beta, omega))),
            all(diff(alpha) > 0), all(diff(beta) >= 0), all(diff(omega) >= 0),
            min(omega) >= min(alpha) - 1e-8, max(omega) <= max(alpha) + 1e-8)
  # Monotone linear interpolation of Q_beta(F_alpha(Q_omega(p))).
  ans <- approx(alpha, beta, xout = omega, method = "linear", rule = 2)$y
  if (any(!is.finite(ans)) || any(diff(ans) < -1e-10)) stop("Invalid transported quantiles")
  ans
}

mortality_metrics <- function(observed, predicted, p) {
  a <- mortality_quadrature(p)
  d <- observed - predicted
  avg <- sum(a * d)
  gaps <- approx(p, d, xout = c(.1, .25, .5, .75, .9))$y
  c(W2 = sqrt(sum(a * d^2)), mean_gap = avg, q10_gap = gaps[1],
    q25_gap = gaps[2], median_gap = gaps[3], q75_gap = gaps[4],
    q90_gap = gaps[5], centered_W2 = sqrt(sum(a * (d - avg)^2)))
}

fit_mortality_panel <- function(panel, pre_years, post_years, p,
                                target = "RUS", donors = setdiff(dimnames(panel)[[1]], target),
                                support = NULL) {
  if (!length(pre_years) || !length(post_years) || !length(donors) ||
      any(pre_years %in% post_years) || target %in% donors || anyDuplicated(donors)) {
    stop("Invalid countries or time split")
  }
  countries <- c(target, donors)
  if (!all(countries %in% dimnames(panel)[[1]]) ||
      !all(as.character(c(pre_years, post_years)) %in% dimnames(panel)[[2]])) stop("Incomplete panel")
  y <- panel[countries, , , drop = FALSE]
  n <- length(countries); nq <- length(p); nt <- length(pre_years)
  if (dim(y)[3] != nq || any(!is.finite(y))) stop("Invalid panel values")
  endpoint_adjustment <- 0
  if (!is.null(support)) {
    stopifnot(length(support) == 2L, all(is.finite(support)), diff(support) > 0,
              min(y) >= support[1] - 1e-8, max(y) <= support[2] + 1e-8)
    # Select common-support endpoint representatives at probabilities 0 and 1.
    # The quantile inversion can return q(1) a grid step below the stated
    # upper support. Interior quantiles remain unchanged. Record the correction.
    endpoint_adjustment <- max(abs(y[, , 1] - support[1]), abs(y[, , nq] - support[2]))
    y[, , 1] <- support[1]
    y[, , nq] <- support[2]
  }
  a <- mortality_quadrature(p)
  row_scale <- sqrt(nq * a)
  get_q <- function(j, years) matrix(y[j, as.character(years), , drop = FALSE], nrow = length(years), ncol = nq)
  unit_X <- do.call(rbind, lapply(pre_years, function(t) {
    t(matrix(y[-1, as.character(t), , drop = FALSE], nrow = n - 1L, ncol = nq)) * row_scale
  }))
  unit_y <- as.vector(t(get_q(1, pre_years))) * rep(row_scale, nt)
  uq <- solve_simplex_ls(unit_X, unit_y)
  w <- setNames(uq$weights, donors)
  post <- t(vapply(seq_len(n), function(j) colMeans(get_q(j, post_years)), numeric(nq)))
  time_X <- do.call(rbind, lapply(2:n, function(j) t(get_q(j, pre_years)) * row_scale))
  time_y <- as.vector(t(post[-1, , drop = FALSE])) * rep(row_scale, n - 1L)
  tq <- solve_simplex_ls(time_X, time_y)
  lambda <- setNames(tq$weights, pre_years)
  pre_mean <- function(l) t(vapply(seq_len(n), function(j) as.numeric(crossprod(l, get_q(j, pre_years))), numeric(nq)))
  uniform <- rep(1 / nt, nt)
  last <- c(rep(0, nt - 1L), 1)
  wu <- rep(1 / (n - 1L), n - 1L)
  counterfactual <- function(weights, times) {
    pre <- pre_mean(times)
    mortality_transport(as.numeric(crossprod(weights, pre[-1, , drop = FALSE])),
                        as.numeric(crossprod(weights, post[-1, , drop = FALSE])), pre[1, ])
  }
  predictions <- list(
    GSC = as.numeric(crossprod(w, post[-1, , drop = FALSE])),
    GDID = counterfactual(wu, uniform),
    GSDID = counterfactual(w, lambda),
    GSDID_uniform_time = counterfactual(w, uniform),
    GDID_last_time = counterfactual(wu, last),
    GSDID_last_time = counterfactual(w, last)
  )
  for (pred in predictions) {
    if (any(!is.finite(pred)) || any(diff(pred) < -1e-9) ||
        min(pred) < min(y) - 1e-8 || max(pred) > max(y) + 1e-8) stop("Invalid counterfactual")
  }
  metrics <- do.call(rbind, lapply(names(predictions), function(method) {
    data.frame(method = method, as.list(mortality_metrics(post[1, ], predictions[[method]], p)), row.names = NULL)
  }))
  pre_fit <- vapply(pre_years, function(t) {
    actual <- get_q(1, t)[1, ]
    synthetic <- as.numeric(crossprod(w, matrix(y[-1, as.character(t), , drop = FALSE], nrow = n - 1L)))
    sqrt(sum(a * (actual - synthetic)^2))
  }, numeric(1))
  names(pre_fit) <- pre_years
  list(observed = post[1, ], predictions = predictions, metrics = metrics,
       weights = w, time_weights = lambda, pre_fit_W2 = pre_fit,
       support = support, max_endpoint_adjustment = endpoint_adjustment,
       qp = list(unit = uq$diagnostics, time = tq$diagnostics))
}
