source("R/sim_main.R")

sim_trial5 <- function(sc, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  enrol_end <- 36
  n <- rpois(1, sc$rate_per_month * enrol_end)
  e <- sort(runif(n, 0, enrol_end))
  open_arms <- function(t) c("C", if (t < 24) "A1", if (t >= 12) "A2")
  arm <- vapply(e, function(t) { a <- open_arms(t); a[sample.int(length(a), 1)] }, "")
  reg <- if (is.null(sc$reg)) rep(1L, n) else
    vapply(e, function(t) { p <- sc$reg$p0 + (sc$reg$p1 - sc$reg$p0) * t / enrol_end; sample.int(length(p), 1, prob = p) }, 1L)
  u <- if (identical(sc$frailty, "lognormal")) {
    s2 <- log(1 + 1 / sc$k); exp(rnorm(n, -s2 / 2, sqrt(s2)))
  } else rgamma(n, shape = sc$k, rate = sc$k)
  drop_rate <- sc$drop_per_yr / 12 * (if (is.null(sc$drop_dep)) 1 else u^sc$drop_dep)
  drop_t <- rexp(n, drop_rate)
  ana <- if (is.na(sc$analysis_time)) enrol_end + sc$fu else sc$analysis_time
  keep <- e < ana
  e <- e[keep]; arm <- arm[keep]; reg <- reg[keep]; u <- u[keep]; drop_t <- drop_t[keep]; n <- length(e)
  end <- pmin(e + sc$fu, e + drop_t, ana)
  beta <- c(C = 0, log(sc$rr))
  a0 <- log(sc$base_rate_yr / 12)
  amp_fun <- if (is.null(sc$amp_fun)) function(t) sc$amp else sc$amp_fun
  cal_extra <- if (is.null(sc$cal_extra)) function(t) 0 else sc$cal_extra
  entry_fun <- if (is.null(sc$entry_fun)) function(s, a) sc$entry_boost * (s < sc$entry_len) else sc$entry_fun
  trt_fun <- if (is.null(sc$trt_fun)) function(t, s) 0 else sc$trt_fun
  peak <- if (is.null(sc$reg)) 0.5 else sc$reg$peak
  rr_reg <- if (is.null(sc$reg)) 1 else sc$reg$rr
  log_cal <- function(t, r) a0 + amp_fun(t) * cos(2 * pi * (t - peak[r]) / 12) +
    sc$trend_per_yr * t / 12 + cal_extra(t) + log(rr_reg[r])
  mu0 <- mu1 <- numeric(n)
  for (i in seq_len(n)) {
    len <- end[i] - e[i]
    if (len <= 0) next
    g <- seq(e[i], end[i], length.out = max(2, ceiling(len / 0.1) + 1))
    mid <- (g[-1] + g[-length(g)]) / 2
    s <- mid - e[i]
    lc <- log_cal(mid, reg[i])
    mu0[i] <- sum(diff(g) * exp(lc + entry_fun(s, "C")))
    mu1[i] <- sum(diff(g) * exp(lc + entry_fun(s, "A2") + trt_fun(mid, s)))
  }
  mu <- ifelse(arm == "A2", mu1 * exp(beta["A2"]), mu0 * exp(beta[arm]))
  mu <- mu * exp(sc$pre_shift * (arm == "C" & e < 12))
  y <- rpois(n, u * mu)
  a2 <- arm == "A2"
  d <- data.frame(id = seq_len(n), arm = factor(arm, levels = c("C", "A1", "A2")),
                  entry = e, end = end, exposure = end - e, y = y, region = factor(reg),
                  period = cut(e, c(0, 12, 24, 36), right = FALSE, labels = c("P1", "P2", "P3")))
  attr(d, "truth") <- log(sum(mu1[a2] * exp(beta["A2"])) / sum(mu0[a2]))
  d
}
