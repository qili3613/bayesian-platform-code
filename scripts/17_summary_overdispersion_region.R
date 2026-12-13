source("R/fit_methods.R")
fs <- list.files("results/fix3_parts", pattern = "csv$", full.names = TRUE)
raw <- do.call(rbind, lapply(fs, read.csv))
mix <- function(x, close, wide, w, pfx) {
  a <- x[x$comp == paste0(pfx, close), ]; b <- x[x$comp == paste0(pfx, wide), ]
  if (nrow(a) == 0 || nrow(b) == 0 || anyNA(c(a$est, b$est, a$lml, b$lml))) return(rep(NA_real_, 4))
  lw <- log(c(w, 1 - w)) + c(a$lml, b$lml); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  m <- c(a$est, b$est); s <- c(a$se, b$se); est <- sum(pw * m)
  c(est, sqrt(sum(pw * (s^2 + m^2)) - est^2), mix_q(0.025, m, s, pw), mix_q(0.975, m, s, pw))
}
summ <- function(e, se, lo, hi, tr) {
  ok <- !is.na(e) & !is.na(tr); n <- sum(ok); e <- e[ok]; tr <- tr[ok]; lo <- lo[ok]; hi <- hi[ok]
  rej <- mean(hi < 0 | lo > 0); cov <- mean(lo <= tr & hi >= tr)
  c(n = n, bias = mean(e - tr), bias_mcse = sd(e - tr) / sqrt(n), empse = sd(e),
    rmse = sqrt(mean((e - tr)^2)), cov = cov, rej = rej, rej_mcse = sqrt(rej * (1 - rej) / n))
}
res <- list()
for (sc in unique(raw$scenario)) {
  r <- raw[raw$scenario == sc, ]; ks <- split(r, r$rep)
  trv <- vapply(ks, function(x) x$truth[1], 0)
  for (m in intersect(c("cc", "period", "spline", "calnb", "cc_reg", "period_reg", "calnb_reg"), unique(r$comp))) {
    xx <- r[r$comp == m, ]; xx <- xx[order(xx$rep), ]
    res[[length(res) + 1]] <- data.frame(scen = sc, method = m, t(summ(xx$est, xx$se, xx$lo, xx$hi, xx$truth)))
  }
  for (pf in intersect(c("pre_", "regpre_"), sub("[0-9.]+$", "", unique(r$comp)))) for (w in c(0.5, 0.2)) {
    z <- t(vapply(ks, mix, numeric(4), close = 0.05, wide = 1, w = w, pfx = pf))
    res[[length(res) + 1]] <- data.frame(scen = sc, method = paste0(ifelse(pf == "pre_", "robust", "robust_reg"), "_w", w),
                                         t(summ(z[, 1], z[, 2], z[, 3], z[, 4], trv)))
  }
}
res <- do.call(rbind, res)
cc <- res[res$method == "cc", ]; res$eff <- (cc$empse[match(res$scen, cc$scen)] / res$empse)^2
write.csv(res, "results/fix3_summary.csv", row.names = FALSE)
print(format(res[, c("scen", "method", "n", "bias", "bias_mcse", "empse", "cov", "rej", "rej_mcse", "eff")], digits = 3), row.names = FALSE)
