# Focused checks for the numerical geometry and absence of treated-outcome leakage.
source("code/spd_simulation.R")
source("code/mortality_analysis.R")
p <- seq(0, 1, length.out = 101)
alpha <- 100 * p^.8; beta <- 100 * p^1.2; omega <- 100 * p^1.1
stopifnot(max(abs(mortality_transport(alpha, beta, alpha) - beta)) < 1e-10,
          max(abs(mortality_transport(alpha, alpha, omega) - omega)) < 1e-10)
years <- 2000:2005
y <- array(NA_real_, c(4, 6, length(p)), dimnames = list(c("RUS", "A", "B", "C"), years, NULL))
for (j in 1:4) for (t in 1:6) y[j, t, ] <- 100 * p^(0.8 + .06*j + .02*t)
f <- fit_mortality_panel(y, 2000:2003, 2004:2005, p)
y_changed <- y
y_changed[1, 5:6, ] <- rbind(100 * p^2, 100 * p^3)
g <- fit_mortality_panel(y_changed, 2000:2003, 2004:2005, p)
stopifnot(identical(f$predictions, g$predictions), identical(f$weights, g$weights),
          identical(f$time_weights, g$time_weights))
# Constant changes preserve a zero-effect panel through the transport operation.
yy <- y[, rep(1, 6), , drop = FALSE]; dimnames(yy)[[2]] <- as.character(years)
z <- fit_mortality_panel(yy, 2000:2003, 2004:2005, p)
stopifnot(max(abs(z$predictions$GSDID - z$observed)) < 1e-9,
          max(abs(z$predictions$GDID - z$observed)) < 1e-9)
cat("Passed transport identities, zero-change control, and treated-outcome leakage checks.\n")
