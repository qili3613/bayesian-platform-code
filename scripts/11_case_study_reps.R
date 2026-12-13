args <- commandArgs(TRUE); nrep <- if (length(args)) as.integer(args[1]) else 300
B0 <- 0.737
src <- readLines("scripts/10_case_study.R"); cut_at <- grep("^res <- list\\(\\)", src)
eval(parse(text = src[1:(cut_at - 1)]))
library(parallel)
one <- function(r) do.call(rbind, lapply(names(vers), function(v) {
  d <- sim_trial3c(vers[[v]], seed = 5e6 + r); o <- fit_one(d); o$version <- v; o$rep <- r; o$truth <- attr(d, "truth"); o }))
t0 <- Sys.time()
x <- do.call(rbind, mclapply(seq_len(nrep), one, mc.cores = detectCores()))
write.csv(x, "results/example_reps.csv", row.names = FALSE)
s <- do.call(rbind, lapply(split(x, list(x$version, x$method), drop = TRUE), function(z) data.frame(
  version = z$version[1], method = z$method[1], n = sum(!is.na(z$est)), bias = mean(z$est - z$truth, na.rm = TRUE),
  empse = sd(z$est, na.rm = TRUE), cov = mean(z$lo <= z$truth & z$hi >= z$truth, na.rm = TRUE),
  power = mean(z$hi < 0, na.rm = TRUE), mean_w_close = mean(z$w_close, na.rm = TRUE))))
cc <- s[s$method == "cc", ]; s$eff <- (cc$empse[match(s$version, cc$version)] / s$empse)^2
write.csv(s, "results/example_reps_summary.csv", row.names = FALSE)
print(format(s, digits = 3), row.names = FALSE); cat("Run time:", format(Sys.time() - t0), "\n")
