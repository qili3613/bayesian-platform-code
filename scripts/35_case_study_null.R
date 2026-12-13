args <- commandArgs(TRUE); nrep <- if (length(args)) as.integer(args[1]) else 500
B0 <- 0.737
src <- readLines("scripts/10_case_study.R"); cut_at <- grep("^res <- list\\(\\)", src)
eval(parse(text = src[1:(cut_at - 1)]))
library(parallel)
vers0 <- lapply(vers, function(v) { v$rr <- c(A1 = 0.88, A2 = 1); v })
fit_null <- function(d) {
  seg <- split_exposure(d)
  rows <- list(cc = fit_glmnb(d, "cc"), period = fit_glmnb(d, "period"),
               calnb_full = fit_calnb(d, seg, full = TRUE),
               robust_w0.5 = fit_calnb_rob(d, seg, w = 0.5)[1:5], robust_w0.2 = fit_calnb_rob(d, seg, w = 0.2)[1:5])
  do.call(rbind, lapply(names(rows), function(n) { x <- rows[[n]]; data.frame(method = n, est = x["est"], se = x["se"], lo = x["lo"], hi = x["hi"],
    w_close = if ("pw" %in% names(x)) x["pw"] else NA, row.names = NULL) }))
}
one <- function(r) do.call(rbind, lapply(names(vers0), function(v) {
  d <- sim_trial3c(vers0[[v]], seed = 7e6 + r); o <- fit_null(d); o$version <- v; o$rep <- r; o$truth <- attr(d, "truth"); o }))
t0 <- Sys.time()
x <- do.call(rbind, mclapply(seq_len(nrep), one, mc.cores = detectCores()))
dir.create("results", showWarnings = FALSE)
write.csv(x, "results/case_study_null_reps.csv", row.names = FALSE)
cat("Run time:", format(Sys.time() - t0), "\n")
