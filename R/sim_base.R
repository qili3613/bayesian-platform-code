season_fun <- function(t, amp, peak = 0.5) {

  amp * cos(2 * pi * (t - peak) / 12)
}

make_scenario <- function(name = "S0",
                          amp = 0,
                          trend_per_yr = 0,
                          step_at = NA, step_size = 0,
                          entry_boost = 0,
                          entry_len = 3,
                          cohort_per_yr = 0,
                          pre_shift = 0,

                          rr = c(A1 = 0.8, A2 = 1.0),
                          base_rate_yr = 1.5,
                          k = 1.0,
                          fu = 6,
                          analysis_time = NA,
                          rate_per_month = 20,
                          drop_per_yr = 0.10) {
  as.list(environment())
}

sim_trial <- function(sc, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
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

  mu <- numeric(n)
  for (i in seq_len(n)) {
    len <- end[i] - e[i]
    if (len <= 0) next
    g <- seq(e[i], end[i], length.out = max(2, ceiling(len / 0.1) + 1))
    mid <- (g[-1] + g[-length(g)]) / 2
    mu[i] <- sum(diff(g) * exp(log_lam(mid, mid - e[i], e[i])))
  }
  mu <- mu * exp(beta[arm])
  if (!is.null(sc$pre_shift)) mu <- mu * exp(sc$pre_shift * (arm == "C" & e < 12))
  u <- rgamma(n, shape = sc$k, rate = sc$k)
  y <- rpois(n, u * mu)
  data.frame(id = seq_len(n), arm = factor(arm, levels = c("C", "A1", "A2")),
             entry = e, end = end, exposure = end - e, y = y,
             period = cut(e, c(0, 12, 24, 36), right = FALSE, labels = c("P1", "P2", "P3")))
}

split_exposure <- function(d, entry_len = 3) {
  out <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    a <- d$entry[i]; b <- d$end[i]
    if (b <= a) next
    br <- sort(unique(c(a, b, seq(ceiling(a), floor(b)), a + entry_len)))
    br <- br[br >= a & br <= b]
    lo <- br[-length(br)]; hi <- br[-1]
    mid <- (lo + hi) / 2
    out[[i]] <- data.frame(id = d$id[i], t_mid = mid, s_mid = mid - a, len = hi - lo)
  }
  do.call(rbind, out)
}
