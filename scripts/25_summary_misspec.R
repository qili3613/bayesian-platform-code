args <- commandArgs(trailingOnly = TRUE)
dir_in <- if (length(args) >= 1) args[1] else "results/misspec_parts"
out <- if (length(args) >= 2) args[2] else "results/misspec_summary.csv"
fs <- list.files(dir_in, pattern = "\\.csv$", full.names = TRUE)
d <- do.call(rbind, lapply(fs, read.csv))
d <- d[is.finite(d$est) & abs(d$est) <= 3, ]
key <- unique(d[, c("scenario", "method")])
res <- do.call(rbind, lapply(seq_len(nrow(key)), function(i) {
  x <- d[d$scenario == key$scenario[i] & d$method == key$method[i], ]
  cc <- d[d$scenario == key$scenario[i] & d$method == "cc", ]
  m <- merge(x[, c("rep", "est", "truth")], cc[, c("rep", "est")], by = "rep", suffixes = c("", "_cc"))
  err <- x$est - x$truth
  rej <- x$lo > 0 | x$hi < 0
  cov <- x$lo <= x$truth & x$hi >= x$truth
  n <- nrow(x)
  data.frame(scenario = key$scenario[i], method = key$method[i], n = n,
             truth = mean(x$truth), bias = mean(err), bias_mcse = sd(err) / sqrt(n),
             empse = sd(x$est), modse = sqrt(mean(x$se^2)),
             coverage = 100 * mean(cov), reject = 100 * mean(rej),
             reject_mcse = 100 * sqrt(mean(rej) * (1 - mean(rej)) / n),
             rel_eff = var(m$est_cc) / var(m$est),
             rel_rmse = sqrt(mean((m$est - m$truth)^2)) / sqrt(mean((m$est_cc - m$truth)^2)),
             w_close = mean(x$w_close, na.rm = TRUE))
}))
res <- res[order(res$scenario, match(res$method, c("cc", "period", "calnb", "robust", "btm"))), ]
num <- sapply(res, is.numeric)
res[num] <- lapply(res[num], round, 4)
write.csv(res, out, row.names = FALSE)
print(res, row.names = FALSE)
