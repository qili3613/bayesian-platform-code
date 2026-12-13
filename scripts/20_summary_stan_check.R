fs <- list.files("results/stan_parts", full.names = TRUE)
x <- do.call(rbind, lapply(fs, read.csv))
for (s in unique(x$scenario)) {
  a <- x[x$scenario == s & !is.na(x$st_est), ]; tr <- if (grepl("power", s)) log(0.6) else 0
  cat("\n", s, " n =", nrow(a), " max Rhat", round(max(a$rhat), 3), " min ESS", round(min(a$ess)),
      " fits with divergences", sum(a$ndiv > 0), "\n")
  f <- function(e, se, lo, hi) c(bias = mean(e) - tr, empse = sd(e), meanse = mean(se),
    ratio = mean(se) / sd(e), cover = mean(lo <= tr & hi >= tr), reject = mean(hi < 0 | lo > 0))
  print(round(rbind(laplace = f(a$lap_est, a$lap_se, a$lap_lo, a$lap_hi),
                    stan = f(a$st_est, a$st_se, a$st_lo, a$st_hi)), 3))
  cat(" mean |stan - laplace| est:", round(mean(abs(a$st_est - a$lap_est)), 4),
      " mean stan SD / laplace SE:", round(mean(a$st_se / a$lap_se), 3),
      " same decision:", round(mean((a$st_hi < 0 | a$st_lo > 0) == (a$lap_hi < 0 | a$lap_lo > 0)), 3), "\n")
}
