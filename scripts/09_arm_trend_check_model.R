source("R/fit_methods.R"); source("R/sim_arm_trends.R")
library(parallel)
args <- commandArgs(TRUE); nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores())
realk <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, ...)
fade <- function(t) log(1 / 0.8) * pmin(t, 24) / 24
grow <- function(t) log(0.75) * pmin(t, 24) / 24
step <- function(t) log(1 / 0.8) * (t >= 12)
scen4 <- list(
  T1_fade_null  = c(realk(pre_shift = 0, rr = c(A1 = 0.8, A2 = 1)), list(a1_drift = fade)),
  T2_grow_null  = c(realk(pre_shift = 0, rr = c(A1 = 0.8, A2 = 1)), list(a1_drift = grow)),
  T3_step_null  = c(realk(pre_shift = 0, rr = c(A1 = 0.8, A2 = 1)), list(a1_drift = step)),
  T4_step_power = c(realk(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.75)), list(a1_drift = step)))
scenE <- list(
  E0_null  = realk(pre_shift = 0,   rr = c(A1 = 0.8, A2 = 1)),
  E1_sh30  = realk(pre_shift = 0.3, rr = c(A1 = 0.8, A2 = 1)),
  E2_power = realk(pre_shift = 0,   rr = c(A1 = 0.8, A2 = 0.75)))
keep <- c("est", "se", "lo", "hi", "lml", "pre_est", "pre_se")
tidy <- function(rows) { rows <- lapply(rows, function(x) { x <- x[keep]; names(x) <- keep; x }); do.call(rbind, rows) }
noA1 <- function(d, seg, rows = list()) {
  d2 <- d[d$arm != "A1", ]; seg2 <- seg[seg$id %in% d2$id, ]
  rows$noA1_calnb <- fit_calnb(d2, seg2, full = TRUE)
  for (s in c(0.05, 1)) rows[[paste0("noA1pre_", s)]] <- fit_calnb(d2, seg2, pre_sd = s, full = TRUE)
  rows
}
one4 <- function(r, sc, sname) {
  d <- sim_trial4(sc, seed = 8e6 + 1e5 * match(sname, names(scen4)) + r); seg <- split_exposure(d)
  out <- tidy(noA1(d, seg))
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), comp = rownames(out), out, row.names = NULL)
}
oneE <- function(r, sc, sname) {
  d <- sim_trial4(sc, seed = 9e6 + 1e5 * match(sname, names(scenE)) + r); seg <- split_exposure(d)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"), spline = fit_spline(d),
               calnb = fit_calnb(d, seg, full = TRUE))
  for (s in c(0.05, 1)) rows[[paste0("pre_", s)]] <- fit_calnb(d, seg, pre_sd = s, full = TRUE)
  out <- tidy(noA1(d, seg, rows))
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), comp = rownames(out), out, row.names = NULL)
}
t0 <- Sys.time(); pdir <- "results/fix5_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen4)) { f <- file.path(pdir, paste0(s, "_", nsim, ".csv")); if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one4, sc = scen4[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n") }
for (s in names(scenE)) { f <- file.path(pdir, paste0(s, "_", nsim, ".csv")); if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), oneE, sc = scenE[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n") }
cat("Run time:", format(Sys.time() - t0), "\n")
