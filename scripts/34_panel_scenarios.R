source("R/fit_methods.R")
src <- readLines("R/sim_misspec.R")
i <- grep("pre_shift \\* \\(arm == \"C\" & e < 12\\)", src)
src <- append(src, "  if (!is.null(sc$cohort_fun)) mu <- mu * exp(sc$cohort_fun(e))", after = i)
eval(parse(text = src))
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores())

real <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, ...)
add <- function(sc, ...) { sc[names(list(...))] <- list(...); sc }
pand_drop <- function(t) -0.7 * (t >= 14 & t < 28)
pand_amp <- function(t) 0.25 * (t < 14 | t >= 28)
scen <- list(
  K1_cohort_step  = add(real(), cohort_fun = function(e) 0.3 * (e < 12)),
  K2_cohort_drift = add(real(), cohort_fun = function(e) -0.15 * e / 12),
  K3_cal_step12   = add(real(), cal_extra = function(t) -0.4 * (t >= 12)),
  G1_shift05      = real(pre_shift = 0.5),
  N6_entry_neg    = add(real(), entry_boost = -0.4),
  P1_pandemic     = add(real(), cal_extra = pand_drop, amp_fun = pand_amp),
  P2_pandemic_sh  = add(real(pre_shift = 0.3), cal_extra = pand_drop, amp_fun = pand_amp),
  F0_fu12_null    = real(fu = 12),
  F1_fu12_sh30    = real(fu = 12, pre_shift = 0.3),
  F2_fu12_sh80    = real(fu = 12, pre_shift = 0.8),
  F3_fu12_power   = real(fu = 12, rr = c(A1 = 0.8, A2 = 0.75))
)
seed0 <- 11e6

rob <- function(d, seg) {
  f1 <- fit_calnb(d, seg, pre_sd = 0.05, pre_at = 12, full = TRUE)
  f2 <- fit_calnb(d, seg, pre_sd = 1, pre_at = 12, full = TRUE)
  mk <- function(w) {
    if (anyNA(c(f1[1:5], f2[1:5]))) return(c(est = NA, se = NA, lo = NA, hi = NA, pw = NA))
    lw <- log(c(w, 1 - w)) + c(f1["lml"], f2["lml"])
    pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
    m <- c(f1["est"], f2["est"]); s <- c(f1["se"], f2["se"])
    est <- sum(pw * m); se <- sqrt(sum(pw * (s^2 + m^2)) - est^2)
    c(est = est, se = se, lo = mix_q(0.025, m, s, pw), hi = mix_q(0.975, m, s, pw), pw = unname(pw[1]))
  }
  list(w5 = mk(0.5), w2 = mk(0.2), eta = unname(f2["pre_est"]), eta_se = unname(f2["pre_se"]))
}

one <- function(r, sc, sname) {
  d <- sim_trial5(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  rb <- rob(d, seg)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"),
               calnb = fit_calnb(d, seg), robust = rb$w5, robust_w0.2 = rb$w2)
  out <- do.call(rbind, lapply(rows, function(x) x[c("est", "se", "lo", "hi")]))
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), method = rownames(out), out,
             w_close = c(NA, NA, NA, rb$w5[["pw"]], rb$w2[["pw"]]),
             eta_wide = rb$eta, eta_wide_se = rb$eta_se, row.names = NULL)
}

t0 <- Sys.time()
pdir <- "results/panel_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
