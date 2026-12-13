source("R/fit_methods.R"); source("R/sim_main.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 200
cores <- max(1, detectCores())
src <- readLines("scripts/01_main_scenarios.R")
eval(parse(text = src[grep("^real  <-", src):grep("^seed0 <-", src)]))
use <- c("R0_real_null", "R1_real_sh30", "S2_stress_sh80")

split_fine <- function(d, step = 0.25, entry_len = 3) {
  out <- vector("list", nrow(d))
  for (i in seq_len(nrow(d))) {
    a <- d$entry[i]; b <- d$end[i]
    if (b <= a) next
    g <- if (ceiling(a / step) <= floor(b / step)) seq(ceiling(a / step), floor(b / step)) * step else numeric(0)
    br <- sort(unique(c(a, b, g, a + entry_len)))
    br <- br[br >= a & br <= b]
    lo <- br[-length(br)]; hi <- br[-1]; mid <- (lo + hi) / 2
    out[[i]] <- data.frame(id = d$id[i], t_mid = mid, s_mid = mid - a, len = hi - lo)
  }
  do.call(rbind, out)
}

calnb_mode <- function(d, seg, pre_sd, jitter = 0) {
  d <- d[d$exposure > 0, ]; seg <- seg[seg$id %in% d$id, ]
  d$id2 <- seq_len(nrow(d)); seg$id <- d$id2[match(seg$id, d$id)]; d$id <- d$id2
  D <- calnb_design(d, seg, pre_sd = pre_sd)
  a0 <- log(max(sum(d$y), 1) / sum(d$exposure)); pr <- calnb_prior_sd(D, a0)
  np <- ncol(D$Xp); ns_ <- ncol(D$Xs)
  start <- c(rep(0, np), a0, rep(0, ns_ - 1), 0)
  start <- start + rnorm(length(start), 0, jitter)
  fn <- function(p) calnb_negpost(p, D, pr)[1]
  gr <- function(p) attr(calnb_negpost(p, D, pr), "gradient")
  o <- optim(start, fn, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-10))
  n_restart <- 0
  while (sqrt(sum(gr(o$par)^2)) > 1e-3 && n_restart < 10) {
    o <- optim(o$par, fn, gr, method = "BFGS", control = list(maxit = 1000, reltol = 1e-12)); n_restart <- n_restart + 1
  }
  H <- optimHess(o$par, fn, gr)
  ev <- min(eigen(H, symmetric = TRUE, only.values = TRUE)$values)
  V <- solve(H); j <- which(colnames(D$Xp) == "A2")
  lml <- -o$value + 0.5 * length(o$par) * log(2 * pi) - 0.5 * as.numeric(determinant(H)$modulus) -
    log(pre_sd) - 0.5 * log(2 * pi)
  list(o = o, H = H, V = V, fn = fn, est = o$par[j], se = sqrt(V[j, j]), lml = lml, minev = ev,
       gnorm = sqrt(sum(gr(o$par)^2)), conv = o$convergence, sd = pre_sd, n_restart = n_restart, value = o$value)
}

mixw <- function(l1, l2, w = 0.5) { lw <- log(c(w, 1 - w)) + c(l1, l2); p <- exp(lw - max(lw)); p[1] / sum(p) }

one <- function(r, sname) {
  set.seed(9e6 + 1e5 * match(sname, use) + r)
  d <- sim_trial2(scen[[sname]], seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  s1 <- split_exposure(d); s4 <- split_fine(d)
  a1 <- calnb_mode(d, s1, 0.05); a2 <- calnb_mode(d, s1, 1)
  b1 <- calnb_mode(d, s4, 0.05); b2 <- calnb_mode(d, s4, 1)
  full1 <- fit_calnb(d, s1); full4 <- fit_calnb(d, s4)
  js <- lapply(1:5, function(k) calnb_mode(d, s1, 1, jitter = 0.5))
  out <- data.frame(scenario = sname, rep = r,
    full_est_m = full1[["est"]], full_est_q = full4[["est"]], full_se_m = full1[["se"]], full_se_q = full4[["se"]],
    w_m = mixw(a1$lml, a2$lml), w_q = mixw(b1$lml, b2$lml),
    wide_est_m = a2$est, wide_est_q = b2$est,
    start_maxdiff_est = max(abs(vapply(js, function(x) x$est, 0) - a2$est)),
    start_maxdiff_lml = max(abs(vapply(js, function(x) x$lml, 0) - a2$lml)),
    start_best_gain = a2$value - min(vapply(js, function(x) x$value, 0)),
    start_best_est_diff = js[[which.min(vapply(js, function(x) x$value, 0))]]$est - a2$est,
    start_n_worse = sum(vapply(js, function(x) x$value, 0) > a2$value + 1e-4),
    restarts_default = a1$n_restart + a2$n_restart, restarts_jitter = sum(vapply(js, function(x) x$n_restart, 0)),
    minev1 = a1$minev, minev2 = a2$minev, gnorm1 = a1$gnorm, gnorm2 = a2$gnorm,
    conv = max(a1$conv, a2$conv, b1$conv, b2$conv))
  out
}
t0 <- Sys.time()
x <- do.call(rbind, lapply(use, function(s) {
  y <- mclapply(seq_len(nsim), function(r) one(r, s), mc.cores = cores)
  cat(s, "done", format(Sys.time() - t0), "\n"); do.call(rbind, y) }))
write.csv(x, "results/numerical_checks.csv", row.names = FALSE)
cat("Run time:", format(Sys.time() - t0), "\n")
