source("R/fit_methods.R"); source("R/sim_misspec.R"); source("R/fit_btm.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000
only <- if (length(args) > 1) strsplit(args[2], ",")[[1]] else NULL
cores <- max(1, detectCores())

real <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, pre_shift = 0, ...)
add <- function(sc, ...) { sc[names(list(...))] <- list(...); sc }
pw <- c(A1 = 0.8, A2 = 0.75)
spike <- function(t) { dd <- ((t - 0.5 + 6) %% 12) - 6; 0.6 * exp(-0.5 * (dd / 0.75)^2) }
reg2 <- list(rr = c(1, 1.5), p0 = c(0.8, 0.2), p1 = c(0.2, 0.8), peak = c(0.5, 6.5))
scen <- list(
  X1_shock_step      = add(real(), cal_extra = function(t) -0.4 * (t >= 14)),
  X2_shock_pulse     = add(real(), cal_extra = function(t) -0.5 * (t >= 9 & t < 15)),
  X3_pulse_power     = add(real(rr = pw), cal_extra = function(t) -0.5 * (t >= 9 & t < 15)),
  X4_amp_grows       = add(real(), amp_fun = function(t) 0.1 + 0.4 * t / 48),
  X5_sharp_peak      = add(real(), amp = 0, cal_extra = spike),
  X6_region_season   = add(real(), reg = reg2),
  X7_region_power    = add(real(rr = pw), reg = reg2),
  X8_effect_fades    = add(real(rr = c(A1 = 0.8, A2 = 1)), trt_fun = function(t, s) log(0.65) + (log(0.95) - log(0.65)) * pmin(pmax((t - 12) / 30, 0), 1)),
  X9_effect_early    = add(real(rr = c(A1 = 0.8, A2 = 1)), trt_fun = function(t, s) log(0.6) * (s < 3)),
  X10_dropout_inf    = add(real(), drop_per_yr = 0.2, drop_dep = 1),
  X11_dropout_power  = add(real(rr = pw), drop_per_yr = 0.2, drop_dep = 1),
  X12_lognormal      = add(real(), frailty = "lognormal"),
  N1_no_entry        = add(real(), entry_boost = 0),
  N2_entry_6m        = add(real(), entry_len = 6),
  N3_entry_gradual   = add(real(), entry_fun = function(s, a) 0.6 * exp(-s / 2)),
  N4_entry_by_arm    = add(real(), entry_fun = function(s, a) (if (a == "A2") 0.2 else 0.4) * (s < 3)),
  N5_entry_6m_power  = add(real(rr = pw), entry_len = 6)
)
if (!is.null(only)) scen <- scen[only]
seed0 <- 8e6

one <- function(r, sc, sname) {
  d <- sim_trial5(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  rob <- fit_calnb_rob(d, seg, w = 0.5)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"),
               calnb = fit_calnb(d, seg), robust = rob[1:4], btm = fit_btm(d))
  out <- do.call(rbind, lapply(rows, function(x) x[c("est", "se", "lo", "hi")]))
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), method = rownames(out), out,
             w_close = ifelse(rownames(out) == "robust", rob[["pw"]], NA), row.names = NULL)
}

t0 <- Sys.time()
pdir <- "results/misspec_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
