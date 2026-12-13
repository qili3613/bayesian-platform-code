source("R/fit_methods.R")
fs <- list.files("results/fix_parts", pattern = "csv$", full.names = TRUE)
raw <- do.call(rbind, lapply(fs, read.csv))
key <- split(raw, list(raw$scenario, raw$rep), drop = TRUE)
cfg <- expand.grid(w = c(0.2, 0.5, 0.8), close = c(0.05, 0.1), wide = c(0.3, 0.5, 1, 2, 5))
cfg$id <- sprintf("w%.1f_c%s_w%s", cfg$w, cfg$close, cfg$wide)
DEFAULT <- "w0.5_c0.05_w1"
combine <- function(x, cf) {
  a <- x[x$comp == paste0("pre_", cf$close), ]; b <- x[x$comp == paste0("pre_", cf$wide), ]
  if (nrow(a) == 0 || nrow(b) == 0 || anyNA(c(a$est, b$est, a$lml, b$lml))) return(rep(NA_real_, 5))
  lw <- log(c(cf$w, 1 - cf$w)) + c(a$lml, b$lml); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  m <- c(a$est, b$est); s <- c(a$se, b$se)
  est <- sum(pw * m); se <- sqrt(sum(pw * (s^2 + m^2)) - est^2)
  c(est, se, mix_q(0.025, m, s, pw), mix_q(0.975, m, s, pw), pw[1])
}
summ <- function(e, se, lo, hi, tr) {
  ok <- !is.na(e) & !is.na(tr); n <- sum(ok); e <- e[ok]; tr <- tr[ok]; lo <- lo[ok]; hi <- hi[ok]
  rej <- mean(hi < 0 | lo > 0); cov <- mean(lo <= tr & hi >= tr)
  c(n = n, truth = mean(tr), bias = mean(e - tr), bias_mcse = sd(e - tr) / sqrt(n), empse = sd(e),
    rmse = sqrt(mean((e - tr)^2)), modse = mean(se[ok]), cov = cov, cov_mcse = sqrt(cov * (1 - cov) / n),
    rej = rej, rej_mcse = sqrt(rej * (1 - rej) / n))
}
res <- list()
for (sc in unique(raw$scenario)) {
  ks <- key[grepl(paste0("^", sc, "\\."), names(key))]
  trv <- vapply(ks, function(x) x$truth[1], 0)
  for (m in c("cc", "period", "spline", "calnb")) {
    xx <- raw[raw$scenario == sc & raw$comp == m, ]; xx <- xx[order(xx$rep), ]
    res[[length(res) + 1]] <- data.frame(scen = sc, method = m, t(summ(xx$est, xx$se, xx$lo, xx$hi, xx$truth)))
  }
  for (i in seq_len(nrow(cfg))) {
    z <- t(vapply(ks, combine, numeric(5), cf = cfg[i, ]))
    res[[length(res) + 1]] <- data.frame(scen = sc, method = cfg$id[i], t(summ(z[, 1], z[, 2], z[, 3], z[, 4], trv)))
  }
}
res <- do.call(rbind, res)
cc <- res[res$method == "cc", ]
res$eff <- (cc$empse[match(res$scen, cc$scen)] / res$empse)^2
res$rmse_ratio <- res$rmse / cc$rmse[match(res$scen, cc$scen)]
write.csv(res, "results/fix_summary.csv", row.names = FALSE)
show <- res[res$method %in% c("cc", "period", "spline", "calnb", DEFAULT), ]
show$method[show$method == DEFAULT] <- "robust"
show$method[show$method == "period"] <- "cohort"
print(format(show[, c("scen", "method", "truth", "bias", "bias_mcse", "empse", "cov", "rej", "rej_mcse", "eff", "rmse_ratio")], digits = 3), row.names = FALSE)

nul <- !grepl("power|eff", res$scen)
sens <- do.call(rbind, lapply(c("cc", "period", "spline", "calnb", cfg$id), function(m) {
  r <- res[res$method == m, ]
  data.frame(method = m, worst_fp = max(r$rej[!grepl("power|eff", r$scen)]),
             worst_rmse_ratio = max(r$rmse_ratio[!grepl("power|eff", r$scen)]),
             worst_absbias = max(abs(r$bias[!grepl("power|eff", r$scen)])),
             pow_R3 = r$rej[r$scen == "R3_real_power"], pow_R5 = r$rej[r$scen == "R5_realS_power"],
             pow_S3 = r$rej[r$scen == "S3_stress_power"], pow_E1 = r$rej[r$scen == "E1_season_eff"])
}))
write.csv(sens, "results/fix_sensitivity.csv", row.names = FALSE)
print(format(sens, digits = 3), row.names = FALSE)
