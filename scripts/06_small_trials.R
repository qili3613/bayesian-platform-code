source("R/sim_base.R"); source("R/fit_methods.R"); source("R/sim_adaptive.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000
h2_extra <- if (length(args) > 1) as.integer(args[2]) else 3000
cores <- max(1, detectCores())
b  <- list(amp = 0.4, entry_boost = 0.4, rate_per_month = 10, base_rate_yr = 0.75)
mk <- function(...) do.call(make_scenario2, c(b, list(...)))
scen <- list(
  M1_simple       = mk(trend_per_yr = -0.15),
  M2_simple_power = mk(trend_per_yr = -0.15, rr = c(A1 = 0.8, A2 = 0.6)),
  M3_drop         = mk(trend_per_yr = -0.15, a1_close = 18, ctrl = "sqrtk"),
  M4_drop_power   = mk(trend_per_yr = -0.15, a1_close = 18, ctrl = "sqrtk", rr = c(A1 = 0.8, A2 = 0.6)),
  M5_rar_strong   = mk(trend_per_yr = -0.30, rar = TRUE, rar_every = 1),
  M6_old_differ   = mk(trend_per_yr = -0.15, pre_shift = 0.3)
)

h2 <- make_scenario2(amp = 0.4, entry_boost = 0.4, trend_per_yr = -0.30, rar = TRUE, rar_every = 1)

fit6 <- function(d) {
  seg <- split_exposure(d)
  rbind(cc = fit_glmnb(d, "cc"), pooled = fit_glmnb(d, "pooled"),
        period = fit_glmnb(d, "period"), period_fine = fit_glmnb(d, "period_fine"),
        calnb = fit_calnb(d, seg), calnb_rob = fit_calnb_rob(d, seg)[1:4])
}
one <- function(r, sc, sname, seed0) {
  out <- fit6(sim_trial2(sc, seed = seed0 + r))
  data.frame(scenario = sname, rep = r, method = rownames(out), out, row.names = NULL)
}
t0 <- Sys.time()
dir.create("results/small_parts", recursive = TRUE, showWarnings = FALSE)
run_part <- function(sname, sc, reps, seed0) {
  f <- file.path("results/small_parts", paste0(sname, "_", length(reps), ".csv"))
  if (file.exists(f)) return(read.csv(f))
  x <- do.call(rbind, mclapply(reps, one, sc = sc, sname = sname, seed0 = seed0, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(sname, "done", format(Sys.time() - t0), "\n"); x
}
raw <- do.call(rbind, lapply(names(scen), function(s)
  run_part(s, scen[[s]], seq_len(nsim), 3e6 + 1e5 * match(s, names(scen)))))

h2x <- run_part("H2_rar_strong_extra", h2, 1000 + seq_len(h2_extra), 2e6 + 2e5)
h2a <- read.csv("results/complex_parts/H2_rar_strong_1000.csv")
h2all <- rbind(h2a, h2x); h2all$scenario <- "H2_rar_strong_all"
raw <- rbind(raw, h2all)

truth <- c(sapply(scen, function(s) log(s$rr[["A2"]])), H2_rar_strong_all = 0)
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
write.csv(sm, "results/small_test_summary.csv", row.names = FALSE)
cat("Run time:", format(Sys.time() - t0), "\n")
