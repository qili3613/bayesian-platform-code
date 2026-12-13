source("R/sim_main.R")
sim_trial4 <- function(sc, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  a1f <- if (is.null(sc$a1_drift)) function(t) 0 * t else sc$a1_drift
  enrol_end <- 36
  n <- rpois(1, sc$rate_per_month * enrol_end)
  e <- sort(runif(n, 0, enrol_end))
  open_arms <- function(t) c("C", if (t < 24) "A1", if (t >= 12) "A2")
  arm <- vapply(e, function(t) { a <- open_arms(t); a[sample.int(length(a), 1)] }, "")
  drop_t <- rexp(n, sc$drop_per_yr / 12)
  ana <- if (is.na(sc$analysis_time)) enrol_end + sc$fu else sc$analysis_time
  keep <- e < ana
  e <- e[keep]; arm <- arm[keep]; drop_t <- drop_t[keep]; n <- length(e)
  end <- pmin(e + sc$fu, e + drop_t, ana)
  beta <- c(C = 0, log(sc$rr))
  a0 <- log(sc$base_rate_yr / 12)
  log_lam <- function(t, s, e_i) {
    a0 + season_fun(t, sc$amp) + sc$trend_per_yr * t / 12 +
      (if (!is.na(sc$step_at)) sc$step_size * (t >= sc$step_at) else 0) +
      sc$entry_boost * (s < sc$entry_len) + sc$cohort_per_yr * e_i / 12
  }
  mu0 <- mua1 <- numeric(n)
  for (i in seq_len(n)) {
    len <- end[i] - e[i]
    if (len <= 0) next
    g <- seq(e[i], end[i], length.out = max(2, ceiling(len / 0.1) + 1))
    mid <- (g[-1] + g[-length(g)]) / 2
    base <- diff(g) * exp(log_lam(mid, mid - e[i], e[i]))
    mu0[i] <- sum(base); mua1[i] <- sum(base * exp(a1f(mid)))
  }
  mu <- ifelse(arm == "A1", mua1 * exp(beta["A1"]), mu0 * exp(beta[arm]))
  mu <- mu * exp(sc$pre_shift * (arm == "C" & e < 12))
  u <- rgamma(n, shape = sc$k, rate = sc$k)
  y <- rpois(n, u * mu)
  d <- data.frame(id = seq_len(n), arm = factor(arm, levels = c("C", "A1", "A2")),
                  entry = e, end = end, exposure = end - e, y = y,
                  period = cut(e, c(0, 12, 24, 36), right = FALSE, labels = c("P1", "P2", "P3")))
  attr(d, "truth") <- unname(beta["A2"])
  d
}
