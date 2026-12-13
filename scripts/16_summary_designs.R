args <- commandArgs(TRUE)
fs <- list.files(args[1], full.names = TRUE, pattern = "csv$")
raw <- do.call(rbind, lapply(fs, read.csv))
truth <- c(M1_simple = 0, M2_simple_power = log(0.6), M3_drop = 0, M4_drop_power = log(0.6),
           M5_rar_strong = 0, M6_old_differ = 0, H2_rar_strong_extra = 0)
raw$truth <- truth[raw$scenario]
s <- do.call(rbind, lapply(split(raw, list(raw$scenario, raw$method), drop = TRUE), function(x) {
  ok <- !is.na(x$est); e <- x$est[ok]; rej <- x$lo[ok] > 0 | x$hi[ok] < 0
  data.frame(scen = x$scenario[1], method = x$method[1], n = sum(ok), bias = mean(e - x$truth[ok]),
             mcse = sd(e) / sqrt(sum(ok)), empse = sd(e), modse = mean(x$se[ok]),
             cov = mean(x$lo[ok] <= x$truth[ok] & x$hi[ok] >= x$truth[ok]), rej = mean(rej)) }))
s$method <- factor(s$method, c("cc", "pooled", "period", "period_fine", "calnb", "calnb_rob"))
s <- s[order(s$scen, s$method), ]
ccse <- setNames(s$empse[s$method == "cc"], s$scen[s$method == "cc"]); s$eff <- (ccse[s$scen] / s$empse)^2
num <- sapply(s, is.numeric); s[num] <- lapply(s[num], round, 3); print(s, row.names = FALSE)
