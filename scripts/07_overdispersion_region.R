source("R/fit_methods.R"); source("R/sim_region.R")
library(parallel)
args <- commandArgs(TRUE); nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores()); SDS <- c(0.05, 0.1, 0.3, 0.5, 1, 2, 5)
realk <- function(k, ...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = k, ...)

regA <- list(reg_p0 = c(0.7, 0.2, 0.1), reg_p1 = c(0.2, 0.3, 0.5))
regB <- list(reg_p0 = c(0.9, 0.1, 0.0), reg_p1 = c(0.1, 0.2, 0.7))
scen <- list(
  K03_null  = realk(0.3, pre_shift = 0),
  K03_sh30  = realk(0.3, pre_shift = 0.3),
  K03_power = realk(0.3, pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.75)),
  K5_null   = realk(5, pre_shift = 0),
  K5_sh30   = realk(5, pre_shift = 0.3),
  K5_power  = realk(5, pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.75)),
  G0_reg_null   = c(realk(0.65, pre_shift = 0), regA),
  G1_reg_power  = c(realk(0.65, pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.75)), regA),
  G2_regB_null  = c(realk(0.65, pre_shift = 0), regB)
)
seed0 <- 7e6
keep <- c("est", "se", "lo", "hi", "lml", "pre_est", "pre_se")
tidy <- function(rows) { rows <- lapply(rows, function(x) { x <- x[keep]; names(x) <- keep; x }); do.call(rbind, rows) }
one <- function(r, sc, sname) {
  reg <- !is.null(sc$reg_p0)
  d <- if (reg) sim_trial3(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r) else
                sim_trial2(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"), spline = fit_spline(d),
               calnb = fit_calnb(d, seg, full = TRUE))
  sds <- if (reg) c(0.05, 0.2, 1) else SDS
  for (s in sds) rows[[paste0("pre_", s)]] <- fit_calnb(d, seg, pre_sd = s, full = TRUE)
  if (reg) {
    rows$cc_reg <- fit_glmnb_reg(d, "cc"); rows$period_reg <- fit_glmnb_reg(d, "period")
    rows$calnb_reg <- fit_calnb_reg(d, seg, full = TRUE)
    for (s in sds) rows[[paste0("regpre_", s)]] <- fit_calnb_reg(d, seg, pre_sd = s, full = TRUE)
  }
  out <- tidy(rows)
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), comp = rownames(out), out, row.names = NULL)
}
t0 <- Sys.time()
pdir <- "results/fix3_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv")); if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
