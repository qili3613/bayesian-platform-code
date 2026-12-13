args <- commandArgs(trailingOnly = TRUE)
dir_btm <- if (length(args) >= 1) args[1] else "results/btm_parts"
dir_main <- if (length(args) >= 2) args[2] else "results/fix_parts"
out <- if (length(args) >= 3) args[3] else "results/btm_main_summary.csv"
rd <- function(f) { x <- read.csv(f); names(x)[names(x) == "comp"] <- "method"; x[, c("scenario", "rep", "truth", "method", "est", "se", "lo", "hi")] }
b <- do.call(rbind, lapply(list.files(dir_btm, "\\.csv$", full.names = TRUE), rd))
m <- do.call(rbind, lapply(list.files(dir_main, "\\.csv$", full.names = TRUE), rd))
m <- m[m$method == "cc" & m$scenario %in% b$scenario, ]
d <- rbind(m, b); d <- d[is.finite(d$est) & abs(d$est) <= 3, ]
res <- do.call(rbind, lapply(unique(b$scenario), function(s) {
  x <- d[d$scenario == s & d$method == "btm", ]; cc <- d[d$scenario == s & d$method == "cc", ]
  p <- merge(x[, c("rep", "est", "truth")], cc[, c("rep", "est")], by = "rep", suffixes = c("", "_cc"))
  err <- x$est - x$truth; rej <- x$lo > 0 | x$hi < 0; n <- nrow(x)
  data.frame(scenario = s, method = "btm", n = n, bias = mean(err), bias_mcse = sd(err) / sqrt(n),
             empse = sd(x$est), modse = sqrt(mean(x$se^2)), cov = 100 * mean(x$lo <= x$truth & x$hi >= x$truth),
             rej = 100 * mean(rej), rej_mcse = 100 * sqrt(mean(rej) * (1 - mean(rej)) / n),
             eff = var(p$est_cc) / var(p$est),
             rrmse = sqrt(mean((p$est - p$truth)^2)) / sqrt(mean((p$est_cc - p$truth)^2)))
}))
num <- sapply(res, is.numeric); res[num] <- lapply(res[num], round, 4)
write.csv(res, out, row.names = FALSE)
print(res, row.names = FALSE)
