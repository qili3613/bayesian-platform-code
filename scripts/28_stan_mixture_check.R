source("R/fit_methods.R"); source("R/sim_main.R")
suppressPackageStartupMessages({ library(rstan); library(parallel) })
rstan_options(auto_write = TRUE)
if (!file.exists(rstan_options("boost_lib"))) rstan_options(boost_lib = "/usr/include")
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 40
src <- readLines("scripts/01_main_scenarios.R")
eval(parse(text = src[grep("^real  <-", src):grep("^seed0 <-", src)]))
use <- c("R0_real_null", "S2_stress_sh80")
mod <- stan_model("stan/calnb_mix.stan")

stan_mix <- function(d, seg) {
  d <- d[d$exposure > 0, ]; seg <- seg[seg$id %in% d$id, ]
  d$id2 <- seq_len(nrow(d)); seg$id <- d$id2[match(seg$id, d$id)]; d$id <- d$id2
  seg <- seg[order(seg$id, seg$t_mid), ]
  D <- calnb_design(d, seg, pre_sd = 1, pre_at = 12)
  pr <- calnb_prior_sd(D, log(max(sum(d$y), 1) / sum(d$exposure)))
  r <- split(seq_len(nrow(seg)), seg$id)
  sd_ <- list(N = nrow(d), M = nrow(seg), P = ncol(D$Xp), S = ncol(D$Xs), Xp = D$Xp, Xs = D$Xs,
              len = seg$len, first = vapply(r, min, 1L), last = vapply(r, max, 1L), y = d$y,
              sd_p = array(pr$p), sd_s = array(pr$s), a0_mean = pr$a0_mean,
              jpre = which(colnames(D$Xp) == "pre"), w0 = 0.5, sd_close = 0.05, sd_wide = 1)
  f <- sampling(mod, data = sd_, chains = 2, iter = 2000, warmup = 1000, cores = 1, refresh = 0,
                seed = 1, control = list(adapt_delta = 0.95))
  j <- which(colnames(D$Xp) == "A2")
  dr <- as.matrix(f, pars = "thp")[, j]
  sm <- summary(f, pars = c("thp", "resp"))$summary
  c(w = mean(as.matrix(f, pars = "resp")), est = mean(dr), se = sd(dr),
    lo = unname(quantile(dr, 0.025)), hi = unname(quantile(dr, 0.975)),
    rhat = max(sm[, "Rhat"], na.rm = TRUE), ess = min(sm[, "n_eff"], na.rm = TRUE),
    ndiv = sum(get_divergent_iterations(f)))
}
one <- function(r, sname) {
  d <- sim_trial2(scen[[sname]], seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  seg <- split_exposure(d)
  lap <- fit_calnb_rob(d, seg)
  st <- tryCatch(stan_mix(d, seg), error = function(e) rep(NA, 8))
  data.frame(scenario = sname, rep = r, lap_w = lap[["pw"]], lap_est = lap[["est"]], lap_se = lap[["se"]],
             lap_lo = lap[["lo"]], lap_hi = lap[["hi"]], st_w = st[1], st_est = st[2], st_se = st[3],
             st_lo = st[4], st_hi = st[5], rhat = st[6], ess = st[7], ndiv = st[8], row.names = NULL)
}
t0 <- Sys.time()
x <- do.call(rbind, lapply(use, function(s) {
  y <- do.call(rbind, mclapply(seq_len(nsim), one, sname = s, mc.cores = detectCores()))
  cat(s, "done", format(Sys.time() - t0), "\n"); y }))
write.csv(x, "results/stan_mixture_check.csv", row.names = FALSE)
cat("Run time:", format(Sys.time() - t0), "\n")
