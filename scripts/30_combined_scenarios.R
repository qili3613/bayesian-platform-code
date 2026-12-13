source("R/fit_methods.R"); source("R/sim_misspec.R"); source("R/fit_btm.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores())

real <- function(pre_shift = 0, ...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, pre_shift = pre_shift, ...)
add <- function(sc, ...) { sc[names(list(...))] <- list(...); sc }
spike <- function(t) { dd <- ((t - 0.5 + 6) %% 12) - 6; 0.6 * exp(-0.5 * (dd / 0.75)^2) }
reg2 <- list(rr = c(1, 1.5), p0 = c(0.8, 0.2), p1 = c(0.2, 0.8), peak = c(0.5, 6.5))
shock <- function(t) -0.4 * (t >= 14)
scen <- list(
  C1_shock_0     = add(real(), cal_extra = shock),
  C1_shock_05    = add(real(pre_shift = 0.5), cal_extra = shock),
  C2_peak_0      = add(real(), amp = 0, cal_extra = spike),
  C2_peak_05     = add(real(pre_shift = 0.5), amp = 0, cal_extra = spike),
  C3_region_0    = add(real(), reg = reg2),
  C3_region_05   = add(real(pre_shift = 0.5), reg = reg2)
)
seed0 <- 9e6

rob_eta <- function(d, seg, w = 0.5) {
  f1 <- fit_calnb(d, seg, pre_sd = 0.05, pre_at = 12, full = TRUE)
  f2 <- fit_calnb(d, seg, pre_sd = 1, pre_at = 12, full = TRUE)
  if (anyNA(c(f1[1:5], f2[1:5]))) return(c(na_out, pw = NA, eta = NA))
  lw <- log(c(w, 1 - w)) + c(f1["lml"], f2["lml"])
  pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  m <- c(f1["est"], f2["est"]); s <- c(f1["se"], f2["se"])
  est <- sum(pw * m); se <- sqrt(sum(pw * (s^2 + m^2)) - est^2)
  c(est = est, se = se, lo = mix_q(0.025, m, s, pw), hi = mix_q(0.975, m, s, pw),
    pw = unname(pw[1]), eta = unname(f2["pre_est"]))
}

one <- function(r, sc, sname) {
  d <- sim_trial5(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  rob <- rob_eta(d, seg)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"),
               calnb = fit_calnb(d, seg), robust = rob[1:4], btm = fit_btm(d))
  out <- do.call(rbind, lapply(rows, function(x) x[c("est", "se", "lo", "hi")]))
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), method = rownames(out), out,
             w_close = ifelse(rownames(out) == "robust", rob[["pw"]], NA),
             eta_wide = ifelse(rownames(out) == "robust", rob[["eta"]], NA), row.names = NULL)
}

t0 <- Sys.time()
pdir <- "results/combined_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
