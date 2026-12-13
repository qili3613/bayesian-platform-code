source("R/fit_methods.R"); source("R/sim_main.R"); library(parallel)
args <- commandArgs(TRUE); nsim <- if (length(args)) as.integer(args[1]) else 4000
real  <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, ...)
realS <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65,
                                     rate_per_month = 10, base_rate_yr = 0.75, ...)
scen <- list(R0_real_null = real(pre_shift = 0), R2_real_shm30 = real(pre_shift = -0.3),
             R4_realS_null = realS(pre_shift = 0),
             K5_lowOD_null = make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 5, pre_shift = 0),
             K03_highOD_null = make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.3, pre_shift = 0))
nb <- function(f, d) tryCatch(suppressWarnings(MASS::glm.nb(f, data = d)), error = function(e) NULL)
one <- function(r, sc, sname) {
  d <- sim_trial2(sc, seed = 9e6 + 1e5 * match(sname, names(scen)) + r); d <- d[d$exposure > 0, ]
  dc <- d[d$arm == "A2" | (d$arm == "C" & d$entry >= 12), ]; dc$arm <- droplevels(dc$arm)
  m1 <- nb(y ~ arm + offset(log(exposure)), dc); m0 <- nb(y ~ 1 + offset(log(exposure)), dc)
  if (is.null(m1) || is.null(m0)) return(c(NA, NA, NA, NA))
  z <- summary(m1)$coefficients["armA2", 3]
  lr <- 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))

  tp <- 2 * pt(-abs(z), df = nrow(dc) - 3)
  c(wald = abs(z) > qnorm(0.975), lrt = lr > qchisq(0.95, 1), wald_t = tp < 0.05, theta = m1$theta)
}
t0 <- Sys.time(); out <- list()
for (s in names(scen)) {
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = detectCores()))
  out[[s]] <- data.frame(scenario = s, n = sum(!is.na(x[, 1])),
    wald = mean(x[, 1], na.rm = TRUE), lrt = mean(x[, 2], na.rm = TRUE), wald_t = mean(x[, 3], na.rm = TRUE),
    theta_med = median(x[, 4], na.rm = TRUE))
  cat(s, format(Sys.time() - t0), "\n")
}
res <- do.call(rbind, out); res$mcse <- sqrt(0.05 * 0.95 / res$n); print(res)
write.csv(res, "results/fp_extra.csv", row.names = FALSE)
