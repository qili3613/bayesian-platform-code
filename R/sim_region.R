source("R/sim_main.R")

sim_trial3 <- function(sc, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  rr_season <- if (is.null(sc$rr_season)) 0 else sc$rr_season
  reg_rr <- if (is.null(sc$reg_rr)) c(1, 1.7, 2.5) else sc$reg_rr
  enrol_end <- 36
  n <- rpois(1, sc$rate_per_month * enrol_end)
  e <- sort(runif(n, 0, enrol_end))
  open_arms <- function(t) c("C", if (t < 24) "A1", if (t >= 12) "A2")
  arm <- vapply(e, function(t) { a <- open_arms(t); a[sample.int(length(a), 1)] }, "")
  reg <- vapply(e, function(t) { p <- sc$reg_p0 + (sc$reg_p1 - sc$reg_p0) * t / 36; sample.int(3, 1, prob = p) }, 1L)
  drop_t <- rexp(n, sc$drop_per_yr / 12)
  ana <- if (is.na(sc$analysis_time)) enrol_end + sc$fu else sc$analysis_time
  keep <- e < ana
  e <- e[keep]; arm <- arm[keep]; reg <- reg[keep]; drop_t <- drop_t[keep]; n <- length(e)
  end <- pmin(e + sc$fu, e + drop_t, ana)
  beta <- c(C = 0, log(sc$rr))
  a0 <- log(sc$base_rate_yr / 12)
  log_lam <- function(t, s, e_i) {
    a0 + season_fun(t, sc$amp) + sc$trend_per_yr * t / 12 +
      (if (!is.na(sc$step_at)) sc$step_size * (t >= sc$step_at) else 0) +
      sc$entry_boost * (s < sc$entry_len) + sc$cohort_per_yr * e_i / 12
  }
  mu0 <- mu1 <- numeric(n)
  for (i in seq_len(n)) {
    len <- end[i] - e[i]
    if (len <= 0) next
    g <- seq(e[i], end[i], length.out = max(2, ceiling(len / 0.1) + 1))
    mid <- (g[-1] + g[-length(g)]) / 2
    base <- diff(g) * exp(log_lam(mid, mid - e[i], e[i]))
    mu0[i] <- sum(base)
    mu1[i] <- sum(base * exp(rr_season * cos(2 * pi * (mid - 0.5) / 12)))
  }
  rf <- reg_rr[reg]; mu0 <- mu0 * rf; mu1 <- mu1 * rf
  mu <- ifelse(arm == "A2", mu1 * exp(beta["A2"]), mu0 * exp(beta[arm]))
  mu <- mu * exp(sc$pre_shift * (arm == "C" & e < 12))
  u <- rgamma(n, shape = sc$k, rate = sc$k)
  y <- rpois(n, u * mu)
  a2 <- arm == "A2"
  d <- data.frame(id = seq_len(n), arm = factor(arm, levels = c("C", "A1", "A2")),
                  entry = e, end = end, exposure = end - e, y = y,
                  region = factor(reg, levels = 1:3),
                  period = cut(e, c(0, 12, 24, 36), right = FALSE, labels = c("P1", "P2", "P3")))
  attr(d, "truth") <- log(sum(mu1[a2] * exp(beta["A2"])) / sum(mu0[a2]))
  d
}

fit_glmnb_reg <- function(d, method = c("cc", "period")) {
  method <- match.arg(method); d <- d[d$exposure > 0, ]
  if (method == "cc") { d <- d[d$arm == "A2" | (d$arm == "C" & d$entry >= 12), ]; d$arm <- droplevels(d$arm)
    f <- y ~ arm + region + offset(log(exposure)) } else f <- y ~ arm + period + region + offset(log(exposure))
  m <- tryCatch(suppressWarnings(glm.nb(f, data = d)), error = function(e) NULL)
  if (is.null(m)) return(na_out); co <- summary(m)$coefficients
  if (!"armA2" %in% rownames(co)) return(na_out); summ(co["armA2", 1], co["armA2", 2])
}
calnb_design_base <- calnb_design
calnb_design_reg <- function(d, seg, ...) {
  D <- calnb_design_base(d, seg, ...)
  R <- cbind(R2 = as.numeric(d$region == 2), R3 = as.numeric(d$region == 3))
  D$Xp <- cbind(D$Xp, R); D$sp <- c(D$sp, 2, 2); D
}
fit_calnb_reg <- function(d, seg, ...) {
  calnb_design <<- calnb_design_reg; on.exit(calnb_design <<- calnb_design_base)
  fit_calnb(d, seg, ...)
}
