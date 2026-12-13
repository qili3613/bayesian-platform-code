args <- commandArgs(trailingOnly = TRUE)
inp <- if (length(args) >= 1) args[1] else "results/example_reps.csv"
out <- if (length(args) >= 2) args[2] else "results/example_reps_mcse.csv"
x <- read.csv(inp)
s <- do.call(rbind, lapply(split(x, list(x$version, x$method), drop = TRUE), function(z) {
  z <- z[!is.na(z$est), ]; n <- nrow(z); e <- z$est - z$truth
  cv <- mean(z$lo <= z$truth & z$hi >= z$truth); pw <- mean(z$hi < 0)
  data.frame(version = z$version[1], method = z$method[1], n = n,
             bias = mean(e), bias_mcse = sd(e) / sqrt(n), empse = sd(z$est), rmse = sqrt(mean(e^2)),
             cov = 100 * cv, cov_mcse = 100 * sqrt(cv * (1 - cv) / n),
             power = 100 * pw, power_mcse = 100 * sqrt(pw * (1 - pw) / n),
             w_close = mean(z$w_close, na.rm = TRUE))
}))
cc <- s[s$method == "cc", ]
s$rel_eff <- (cc$empse[match(s$version, cc$version)] / s$empse)^2
s$rel_rmse <- s$rmse / cc$rmse[match(s$version, cc$version)]
num <- sapply(s, is.numeric); s[num] <- lapply(s[num], signif, 4)
write.csv(s, out, row.names = FALSE)
print(s, row.names = FALSE)
