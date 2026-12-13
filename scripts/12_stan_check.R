source("R/sim_base.R"); source("R/fit_methods.R"); source("R/sim_adaptive.R")
suppressPackageStartupMessages({ library(rstan); library(parallel) })
rstan_options(auto_write = TRUE)
if (!file.exists(rstan_options("boost_lib"))) rstan_options(boost_lib = "/usr/include")
args <- commandArgs(TRUE)
n_pow <- if (length(args)) as.integer(args[1]) else 300
n_nul <- if (length(args) > 1) as.integer(args[2]) else 200
mod <- stan_model("stan/calnb.stan")
b  <- list(amp = 0.4, entry_boost = 0.4, rate_per_month = 10, base_rate_yr = 0.75, trend_per_yr = -0.15)
scen <- list(M1_simple = do.call(make_scenario2, b),
             M2_simple_power = do.call(make_scenario2, c(b, list(rr = c(A1 = 0.8, A2 = 0.6)))))
seed0 <- c(M1_simple = 3e6 + 1e5, M2_simple_power = 3e6 + 2e5)

stan_fit_one <- function(d, seg) {
  d <- d[d$exposure > 0, ]; seg <- seg[seg$id %in% d$id, ]
  d$id2 <- seq_len(nrow(d)); seg$id <- d$id2[match(seg$id, d$id)]; d$id <- d$id2
  seg <- seg[order(seg$id, seg$t_mid), ]
  D <- calnb_design(d, seg)
  pr <- calnb_prior_sd(D, log(max(sum(d$y), 1) / sum(d$exposure)))
  r <- range_by <- split(seq_len(nrow(seg)), seg$id)
  sd_ <- list(N = nrow(d), M = nrow(seg), P = ncol(D$Xp), S = ncol(D$Xs), Xp = D$Xp, Xs = D$Xs,
              len = seg$len, first = vapply(r, min, 1L), last = vapply(r, max, 1L), y = d$y,
              sd_p = array(pr$p), sd_s = array(pr$s), a0_mean = pr$a0_mean)
  f <- sampling(mod, data = sd_, chains = 2, iter = 1000, warmup = 500, cores = 1, refresh = 0,
                seed = 1, control = list(adapt_delta = 0.9))
  dr <- as.matrix(f, pars = "thp")[, which(colnames(D$Xp) == "A2")]
  sm <- summary(f, pars = "thp")$summary[which(colnames(D$Xp) == "A2"), ]
  ndiv <- sum(get_divergent_iterations(f))
  c(est = mean(dr), se = sd(dr), lo = unname(quantile(dr, 0.025)), hi = unname(quantile(dr, 0.975)),
    med = median(dr), rhat = unname(sm["Rhat"]), ess = unname(sm["n_eff"]), ndiv = ndiv)
}
one <- function(r, sname) {
  d <- sim_trial2(scen[[sname]], seed = seed0[[sname]] + r); seg <- split_exposure(d)
  lap <- fit_calnb(d, seg)
  st <- tryCatch(stan_fit_one(d, seg), error = function(e) rep(NA, 8))
  data.frame(scenario = sname, rep = r,
             lap_est = lap[["est"]], lap_se = lap[["se"]], lap_lo = lap[["lo"]], lap_hi = lap[["hi"]],
             st_est = st[1], st_se = st[2], st_lo = st[3], st_hi = st[4], st_med = st[5],
             rhat = st[6], ess = st[7], ndiv = st[8], row.names = NULL)
}
t0 <- Sys.time()
dir.create("results/stan_parts", recursive = TRUE, showWarnings = FALSE)
res <- do.call(rbind, lapply(c("M2_simple_power", "M1_simple"), function(s) {
  n <- if (s == "M2_simple_power") n_pow else n_nul
  f <- file.path("results/stan_parts", paste0(s, "_", n, ".csv"))
  if (file.exists(f)) return(read.csv(f))
  x <- do.call(rbind, mclapply(seq_len(n), one, sname = s, mc.cores = detectCores()))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n"); x
}))
cat("Run time:", format(Sys.time() - t0), "\n")
