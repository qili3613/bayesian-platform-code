args <- commandArgs(TRUE)
dir_in <- if (length(args) >= 1) args[1] else "results/combined_parts"
out <- if (length(args) >= 2) args[2] else "results/combined_summary.csv"
fs <- list.files(dir_in, pattern = "_1000\\.csv$", full.names = TRUE)
d <- do.call(rbind, lapply(fs, read.csv))
d <- d[!is.na(d$est), ]
res <- do.call(rbind, lapply(split(d, list(d$scenario, d$method), drop = TRUE), function(g) {
  e <- g$est - g$truth; n <- nrow(g); rej <- 100 * mean(g$lo > 0 | g$hi < 0)
  data.frame(scenario = g$scenario[1], method = g$method[1], n = n, bias = mean(e), bias_mcse = sd(g$est) / sqrt(n),
             empse = sd(g$est), modse = mean(g$se), coverage = 100 * mean(g$lo <= g$truth & g$hi >= g$truth),
             reject = rej, reject_mcse = sqrt(rej * (100 - rej) / n), rmse = sqrt(mean(e^2)),
             w_close = mean(g$w_close), eta_wide = mean(g$eta_wide), eta_wide_sd = sd(g$eta_wide))
}))
cc <- res[res$method == "cc", c("scenario", "empse", "rmse")]
names(cc)[2:3] <- c("empse_cc", "rmse_cc")
res <- merge(res, cc, by = "scenario")
res$rel_eff <- res$empse_cc^2 / res$empse^2
res$rel_rmse <- res$rmse / res$rmse_cc
res$empse_cc <- NULL; res$rmse_cc <- NULL
write.csv(res[order(res$scenario, res$method), ], out, row.names = FALSE)
