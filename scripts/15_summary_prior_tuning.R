source("R/fit_methods.R")
args <- commandArgs(TRUE); set <- if (length(args)) args[1] else "tune"
pat <- if (set == "tune") "^T" else "^[VW]"
fs <- list.files("results/robtune_parts", pattern = "csv$", full.names = TRUE)
fs <- fs[grepl(pat, basename(fs))]
raw <- do.call(rbind, lapply(fs, read.csv))
truth <- function(s) ifelse(grepl("power", s), ifelse(grepl("^W", s), log(0.6), log(0.7)), 0)
key <- split(raw, list(raw$scenario, raw$rep), drop = TRUE)

cfg <- rbind(
  expand.grid(type = "fixed", w = c(0.2, 0.5, 0.8), close = c(0.05, 0.1), wide = c(0.3, 0.5, 1, 2, 5),
              delta = NA, stringsAsFactors = FALSE),
  expand.grid(type = "sam", w = NA, close = 0.05, wide = c(0.5, 1, 2), delta = c(0.1, 0.2),
              stringsAsFactors = FALSE))
cfg$id <- with(cfg, ifelse(type == "fixed", sprintf("w%.1f_c%s_w%s", w, close, wide),
                                          sprintf("SAM%.1f_c%s_w%s", delta, close, wide)))

combine <- function(x, cf) {
  g <- function(n) x[x$comp == n, ]
  a <- g(paste0("pre_", cf$close)); b <- g(paste0("pre_", cf$wide))
  if (nrow(a) == 0 || nrow(b) == 0 || anyNA(c(a$est, b$est, a$lml, b$lml))) return(c(NA, NA, NA, NA, NA))
  if (cf$type == "fixed") w <- cf$w else {

    f <- g("pre_5"); if (nrow(f) == 0 || is.na(f$est)) return(c(NA, NA, NA, NA, NA))
    p <- f$pre_est; s <- f$pre_se
    if (is.null(p) || is.na(p)) return(c(NA, NA, NA, NA, NA))
    ll <- function(v) -(v - p)^2 / (2 * s^2)
    R <- exp(ll(0) - max(ll(cf$delta), ll(-cf$delta))); w <- R / (1 + R)
  }
  w <- min(max(w, 1e-6), 1 - 1e-6)
  lw <- log(c(w, 1 - w)) + c(a$lml, b$lml); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  m <- c(a$est, b$est); s <- c(a$se, b$se)
  est <- sum(pw * m); se <- sqrt(sum(pw * (s^2 + m^2)) - est^2)
  c(est, se, mix_q(0.025, m, s, pw), mix_q(0.975, m, s, pw), pw[1])
}
summ <- function(e, se, lo, hi, tr) {
  ok <- !is.na(e); rej <- lo[ok] > 0 | hi[ok] < 0
  c(n = sum(ok), bias = mean(e[ok] - tr), empse = sd(e[ok]), rmse = sqrt(mean((e[ok] - tr)^2)),
    modse = mean(se[ok]), cov = mean(lo[ok] <= tr & hi[ok] >= tr), rej = mean(rej))
}
res <- list()
for (sc in unique(raw$scenario)) {
  tr <- truth(sc); ks <- key[grepl(paste0("^", sc, "\\."), names(key))]
  for (m in c("cc", "period", "calnb", "pre_0.05")) {
    xx <- raw[raw$scenario == sc & raw$comp == m, ]
    res[[length(res) + 1]] <- data.frame(scen = sc, method = m, t(summ(xx$est, xx$se, xx$lo, xx$hi, tr)), pw = NA)
  }
  for (i in seq_len(nrow(cfg))) {
    z <- t(vapply(ks, combine, numeric(5), cf = cfg[i, ]))
    res[[length(res) + 1]] <- data.frame(scen = sc, method = cfg$id[i],
                                         t(summ(z[, 1], z[, 2], z[, 3], z[, 4], tr)), pw = mean(z[, 5], na.rm = TRUE))
  }
}
res <- do.call(rbind, res)
cc <- res[res$method == "cc", ]; res$eff <- (cc$empse[match(res$scen, cc$scen)] / res$empse)^2
res$rmse_ratio <- res$rmse / cc$rmse[match(res$scen, cc$scen)]
write.csv(res, sprintf("results/robtune_%s_summary.csv", set), row.names = FALSE)
cat("saved\n")
