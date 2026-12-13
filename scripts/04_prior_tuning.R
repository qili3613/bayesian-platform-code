source("R/sim_base.R"); source("R/fit_methods.R")
library(parallel)
args <- commandArgs(TRUE)
set  <- if (length(args)) args[1] else "tune"
nsim <- if (length(args) > 1) as.integer(args[2]) else 1000
cores <- max(1, detectCores())
SDS <- c(0.05, 0.1, 0.3, 0.5, 1, 2, 5)

base <- function(...) make_scenario(amp = 0.4, trend_per_yr = -0.15, entry_boost = 0.4, ...)
small <- function(...) make_scenario(amp = 0.4, trend_per_yr = -0.15, entry_boost = 0.4,
                                     rate_per_month = 10, base_rate_yr = 0.75, ...)
scen <- if (set == "tune") list(
  T0_shift0      = base(pre_shift = 0),
  T1_shift15     = base(pre_shift = 0.15),
  T2_shift30     = base(pre_shift = 0.3),
  T3_shift50     = base(pre_shift = 0.5),
  T4_shift80     = base(pre_shift = 0.8),
  T5_shiftm50    = base(pre_shift = -0.5),
  T6_power0      = base(pre_shift = 0,   rr = c(A1 = 0.8, A2 = 0.7)),
  T7_power30     = base(pre_shift = 0.3, rr = c(A1 = 0.8, A2 = 0.7))
) else list(
  V0_shift0      = base(pre_shift = 0),
  V2_shift30     = base(pre_shift = 0.3),
  V4_shift80     = base(pre_shift = 0.8),
  V6_power0      = base(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.7)),
  W0_small0      = small(pre_shift = 0),
  W2_small30     = small(pre_shift = 0.3),
  W4_small80     = small(pre_shift = 0.8),
  W6_smallpower  = small(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.6))
)
seed0 <- if (set == "tune") 4e6 else 5e6

one <- function(r, sc, sname) {
  d <- sim_trial(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"),
               calnb = fit_calnb(d, seg, full = TRUE))
  for (s in SDS) rows[[paste0("pre_", s)]] <- fit_calnb(d, seg, pre_sd = s, full = TRUE)
  keep <- c("est", "se", "lo", "hi", "lml", "pre_est", "pre_se")
  rows <- lapply(rows, function(x) { x <- x[keep]; names(x) <- keep; x })
  out <- do.call(rbind, rows)
  data.frame(scenario = sname, rep = r, comp = rownames(out), out, row.names = NULL)
}

t0 <- Sys.time()
pdir <- file.path("results/robtune_parts"); dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
