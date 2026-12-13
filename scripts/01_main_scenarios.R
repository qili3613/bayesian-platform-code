source("R/fit_methods.R"); source("R/sim_main.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores())
SDS <- c(0.05, 0.1, 0.3, 0.5, 1, 2, 5)

real  <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, ...)
realS <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65,
                                     rate_per_month = 10, base_rate_yr = 0.75, ...)
stress <- function(...) make_scenario(amp = 0.4, trend_per_yr = -0.15, entry_boost = 0.4, ...)
scen <- list(
  R0_real_null    = real(pre_shift = 0),
  R1_real_sh30    = real(pre_shift = 0.3),
  R2_real_shm30   = real(pre_shift = -0.3),
  R3_real_power   = real(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.75)),
  R4_realS_null   = realS(pre_shift = 0),
  R5_realS_power  = realS(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.65)),
  E0_season_null  = c(real(pre_shift = 0), rr_season = 0.1),
  E1_season_eff   = c(real(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.85)), rr_season = 0.1),
  S0_stress_null  = stress(pre_shift = 0),
  S1_stress_sh30  = stress(pre_shift = 0.3),
  S2_stress_sh80  = stress(pre_shift = 0.8),
  S3_stress_power = stress(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.7))
)
seed0 <- 6e6

one <- function(r, sc, sname) {
  d <- sim_trial2(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"), spline = fit_spline(d),
               calnb = fit_calnb(d, seg, full = TRUE))
  for (s in SDS) rows[[paste0("pre_", s)]] <- fit_calnb(d, seg, pre_sd = s, full = TRUE)
  keep <- c("est", "se", "lo", "hi", "lml", "pre_est", "pre_se")
  rows <- lapply(rows, function(x) { x <- x[keep]; names(x) <- keep; x })
  out <- do.call(rbind, rows)
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), comp = rownames(out), out, row.names = NULL)
}

t0 <- Sys.time()
pdir <- "results/fix_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
