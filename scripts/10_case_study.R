source("R/fit_methods.R"); source("R/sim_region.R")

sim_trial3c <- sim_trial3
body(sim_trial3c) <- parse(text = sub("rpois(n, u * mu)", "qpois(runif(n), u * mu)", paste(deparse(body(sim_trial3)), collapse = "\n"), fixed = TRUE))[[1]]
stopifnot(grepl("qpois", paste(deparse(body(sim_trial3c)), collapse = "")))
season_fun <- function(t, amp, peak = 3) amp * cos(2 * pi * (t - peak) / 12)
args <- commandArgs(TRUE); seed <- if (length(args)) as.integer(args[1]) else 20261212
base <- function(base_rate_yr, ...) c(make_scenario(amp = 0.25, trend_per_yr = -0.07, entry_boost = 0.4, k = 0.65,
                      rr = c(A1 = 0.88, A2 = 0.85), base_rate_yr = base_rate_yr, fu = 12,
                      rate_per_month = 2676 / 36, drop_per_yr = -log(1 - 0.138), ...),
                      list(reg_p0 = c(0.4, 0.35, 0.25), reg_p1 = c(0.4, 0.35, 0.25)))

cal <- function(b) { d <- sim_trial3(base(b, pre_shift = 0), seed = 1); x <- d[d$arm == "C", ]; 12 * sum(x$y) / sum(x$exposure) }
if (!exists("B0")) B0 <- 0.737
cat("calibrated base rate:", round(B0, 3), "\n")
vers <- list(A_as_run = base(B0, pre_shift = 0), B_prepandemic_old = base(B0, pre_shift = log(1.61 / 1.22)))
fit_one <- function(d) {
  seg <- split_exposure(d)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"), spline = fit_spline(d),
               calnb_full = fit_calnb(d, seg, full = TRUE),
               robust_w0.5 = fit_calnb_rob(d, seg, w = 0.5)[1:5], robust_w0.2 = fit_calnb_rob(d, seg, w = 0.2)[1:5],
               cc_reg = fit_glmnb_reg(d, "cc"), period_reg = fit_glmnb_reg(d, "period"),
               calnb_full_reg = fit_calnb_reg(d, seg, full = TRUE))
  rr <- function(w) { f1 <- fit_calnb_reg(d, seg, pre_sd = 0.05, full = TRUE); f2 <- fit_calnb_reg(d, seg, pre_sd = 1, full = TRUE)
    lw <- log(c(w, 1 - w)) + c(f1["lml"], f2["lml"]); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
    m <- c(f1["est"], f2["est"]); s <- c(f1["se"], f2["se"]); est <- sum(pw * m)
    c(est = est, se = sqrt(sum(pw * (s^2 + m^2)) - est^2), lo = mix_q(0.025, m, s, pw), hi = mix_q(0.975, m, s, pw), pw = unname(pw[1])) }
  rows$robust_reg_w0.5 <- rr(0.5); rows$robust_reg_w0.2 <- rr(0.2)
  out <- do.call(rbind, lapply(names(rows), function(n) { x <- rows[[n]]; data.frame(method = n, est = x["est"], se = x["se"], lo = x["lo"], hi = x["hi"],
                     w_close = if ("pw" %in% names(x)) x["pw"] else NA, row.names = NULL) }))
  out
}
res <- list()
for (v in names(vers)) {
  d <- sim_trial3c(vers[[v]], seed = seed)
  tab <- with(d, data.frame(arm = levels(arm), n = as.vector(table(arm)),
              rate = as.vector(tapply(y, arm, sum) / tapply(exposure, arm, sum) * 12)))
  cat("\n==", v, " n =", nrow(d), " truth RR A2 =", round(exp(attr(d, "truth")), 3), "\n"); print(tab, digits = 3)
  oc <- d[d$arm == "C" & d$entry < 12, ]; nc <- d[d$arm == "C" & d$entry >= 12, ]
  cat("placebo rate, old vs concurrent:", round(12 * sum(oc$y) / sum(oc$exposure), 2), round(12 * sum(nc$y) / sum(nc$exposure), 2), "\n")
  o <- fit_one(d); o$version <- v; o$truth <- attr(d, "truth")
  o$RR <- exp(o$est); o$RR_lo <- exp(o$lo); o$RR_hi <- exp(o$hi); o$width <- o$RR_hi - o$RR_lo
  o$sig <- o$RR_hi < 1
  print(format(o[, c("method", "RR", "RR_lo", "RR_hi", "width", "sig", "w_close")], digits = 3), row.names = FALSE)
  res[[v]] <- o
  write.csv(d, paste0("results/example_data_", v, ".csv"), row.names = FALSE)
}
write.csv(do.call(rbind, res), "results/example_results.csv", row.names = FALSE)
