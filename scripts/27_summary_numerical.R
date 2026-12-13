args <- commandArgs(trailingOnly = TRUE)
inp <- if (length(args) >= 1) args[1] else "results/numerical_checks.csv"
out <- if (length(args) >= 2) args[2] else "results/numerical_summary.csv"
x <- read.csv(inp)
res <- do.call(rbind, lapply(split(x, x$scenario), function(d) {
  dw <- abs(d$w_m - d$w_q)
  data.frame(scenario = d$scenario[1], n = nrow(d),
             seg_est_max = max(abs(d$full_est_m - d$full_est_q)), seg_est_mean = mean(abs(d$full_est_m - d$full_est_q)),
             seg_se_ratio = mean(d$full_se_q / d$full_se_m),
             seg_w_max = max(dw), seg_w_p95 = unname(quantile(dw, 0.95)), seg_w_mean = mean(dw),
             n_better_start = sum(d$start_best_gain > 0.01), start_gain_max = max(d$start_best_gain),
             start_est_max = max(abs(d$start_best_est_diff)),
             min_eigen = min(c(d$minev1, d$minev2)), max_gnorm = max(c(d$gnorm1, d$gnorm2)),
             n_nonconv = sum(d$conv != 0))
}))
num <- sapply(res, is.numeric); res[num] <- lapply(res[num], signif, 4)
write.csv(res, out, row.names = FALSE)
print(res, row.names = FALSE)
