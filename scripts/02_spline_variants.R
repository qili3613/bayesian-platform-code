source("R/fit_methods.R"); source("R/sim_main.R")
library(parallel)
args <- commandArgs(TRUE); nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores())
real  <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65, ...)
realS <- function(...) make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65,
                                     rate_per_month = 10, base_rate_yr = 0.75, ...)
stress <- function(...) make_scenario(amp = 0.4, trend_per_yr = -0.15, entry_boost = 0.4, ...)
scen <- list(
  R0_real_null    = real(pre_shift = 0),
  R1_real_sh30    = real(pre_shift = 0.3),
  R2_real_shm30   = real(pre_shift = -0.3),
  R3_real_power   = real(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.75)),
  R4_realS_null   = realS(pre_shift = 0),
  R5_realS_power  = realS(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.65)),
  E0_season_null  = c(real(pre_shift = 0), rr_season = 0.1),
  E1_season_eff   = c(real(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.85)), rr_season = 0.1),
  S0_stress_null  = stress(pre_shift = 0),
  S1_stress_sh30  = stress(pre_shift = 0.3),
  S2_stress_sh80  = stress(pre_shift = 0.8),
  S3_stress_power = stress(pre_shift = 0, rr = c(A1 = 0.8, A2 = 0.7))
)
seed0 <- 6e6
nb_fit <- function(f, d) tryCatch(suppressWarnings(MASS::glm.nb(f, data = d)), error = function(e) NULL)
spl <- function(d, form) {
  m <- nb_fit(as.formula(paste("y ~ arm +", form, "+ offset(log(exposure))")), d)
  if (is.null(m)) return(c(NA, NA))
  co <- summary(m)$coefficients; if (!"armA2" %in% rownames(co)) return(c(NA, NA))
  co["armA2", 1:2]
}
one <- function(r, sc, sname) {
  d <- sim_trial2(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  d <- d[d$exposure > 0, ]
  forms <- c(ns_k1224 = "splines::ns(entry, knots = c(12, 24), Boundary.knots = c(0, 36))",
             ns_df2 = "splines::ns(entry, df = 2)", ns_df3 = "splines::ns(entry, df = 3)",
             ns_df4 = "splines::ns(entry, df = 4)", ns_df6 = "splines::ns(entry, df = 6)",
             lin = "entry")
  S <- t(vapply(forms, function(f) spl(d, f), numeric(2)))

  dc <- d[d$arm == "A2" | (d$arm == "C" & d$entry >= 12), ]; dc$arm <- droplevels(dc$arm)
  m1 <- nb_fit(y ~ arm + offset(log(exposure)), dc); m0 <- nb_fit(y ~ 1 + offset(log(exposure)), dc)
  lr <- if (is.null(m1) || is.null(m0)) NA else 2 * (as.numeric(logLik(m1)) - as.numeric(logLik(m0)))
  wz <- if (is.null(m1)) NA else summary(m1)$coefficients["armA2", 3]
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"),
             comp = c(rownames(S), "cc_wald", "cc_lrt"),
             est = c(S[, 1], NA, NA), se = c(S[, 2], NA, NA),
             stat = c(rep(NA, nrow(S)), wz^2, lr), row.names = NULL)
}
t0 <- Sys.time()
pdir <- "results/fix2_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv")); if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
