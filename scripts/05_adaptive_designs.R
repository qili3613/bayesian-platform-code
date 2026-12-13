source("R/sim_base.R"); source("R/fit_methods.R"); source("R/sim_adaptive.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 400
cores <- max(1, detectCores())
b <- list(amp = 0.4, entry_boost = 0.4)
mk <- function(...) do.call(make_scenario2, c(b, list(...)))
scen <- list(
  H1_rar        = mk(trend_per_yr = -0.15, rar = TRUE),
  H2_rar_strong = mk(trend_per_yr = -0.30, rar = TRUE, rar_every = 1),
  H3_rar_power  = mk(trend_per_yr = -0.15, rar = TRUE, rr = c(A1 = 0.8, A2 = 0.7)),
  H4_drop       = mk(trend_per_yr = -0.15, a1_close = 18, ctrl = "sqrtk"),
  H5_drop_step  = mk(step_at = 18, step_size = -0.3, a1_close = 18, ctrl = "sqrtk"),
  H6_drop_power = mk(trend_per_yr = -0.15, a1_close = 18, ctrl = "sqrtk", rr = c(A1 = 0.8, A2 = 0.7))
)
one <- function(r, sc, sname) {
  d <- sim_trial2(sc, seed = 2e6 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  out <- rbind(cc = fit_glmnb(d, "cc"), pooled = fit_glmnb(d, "pooled"),
               period = fit_glmnb(d, "period"), period_fine = fit_glmnb(d, "period_fine"),
               calnb = fit_calnb(d, seg), calnb_rob = fit_calnb_rob(d, seg)[1:4])
  data.frame(scenario = sname, rep = r, method = rownames(out), out, row.names = NULL)
}
t0 <- Sys.time()
dir.create("results/complex_parts", recursive = TRUE, showWarnings = FALSE)
raw <- do.call(rbind, lapply(names(scen), function(s) {
  f <- file.path("results/complex_parts", paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) return(read.csv(f))
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n"); x
}))
truth <- sapply(scen, function(s) log(s$rr[["A2"]]))
raw$truth <- truth[raw$scenario]
summ_fun <- function(x) {
  ok <- !is.na(x$est); e <- x$est[ok]; n <- sum(ok); rej <- (x$lo[ok] > 0 | x$hi[ok] < 0)
  data.frame(n_ok = n, bias = mean(e - x$truth[ok]), bias_mcse = sd(e) / sqrt(n), emp_se = sd(e),
             mean_se = mean(x$se[ok]), coverage = mean(x$lo[ok] <= x$truth[ok] & x$hi[ok] >= x$truth[ok]),
             reject = mean(rej), reject_mcse = sqrt(mean(rej) * (1 - mean(rej)) / n))
}
sm <- do.call(rbind, lapply(split(raw, list(raw$scenario, raw$method), drop = TRUE), function(x)
  cbind(scenario = x$scenario[1], method = x$method[1], summ_fun(x))))
sm$method <- factor(sm$method, c("cc", "pooled", "period", "period_fine", "calnb", "calnb_rob"))
sm <- sm[order(sm$scenario, sm$method), ]
cc_se <- setNames(sm$emp_se[sm$method == "cc"], sm$scenario[sm$method == "cc"])
sm$rel_eff_vs_cc <- (cc_se[sm$scenario] / sm$emp_se)^2
write.csv(sm, "results/complex_test_summary.csv", row.names = FALSE)
cat("Run time:", format(Sys.time() - t0), "\n")
