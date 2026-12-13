source("R/fit_methods.R"); source("R/sim_main.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- 200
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
  k <- which.min(vapply(js, function(x) x$value, 0))
  best <- if (js[[k]]$value < a2$value) js[[k]] else a2
  rob <- function(f2) {
    lw <- log(c(0.5, 0.5)) + c(a1$lml, f2$lml); pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
    m <- c(a1$est, f2$est); s <- c(a1$se, f2$se); est <- sum(pw * m)
    c(w = pw[1], est = est, lo = mix_q(0.025, m, s, pw), hi = mix_q(0.975, m, s, pw))
  }
  r0 <- rob(a2); r1 <- rob(best)
  data.frame(scenario = sname, rep = r, gain = a2$value - js[[k]]$value, wide_diff = js[[k]]$est - a2$est,
    w0 = r0["w"], w1 = r1["w"], est0 = r0["est"], est1 = r1["est"], lo0 = r0["lo"], hi0 = r0["hi"], lo1 = r1["lo"], hi1 = r1["hi"])
}
reps <- subset(read.csv("results/numerical_checks.csv"), start_best_gain > 0.01)[, c("scenario", "rep")]
t0 <- Sys.time()
y <- mclapply(seq_len(nrow(reps)), function(i) one(reps$rep[i], reps$scenario[i]), mc.cores = cores)
x <- do.call(rbind, y)
write.csv(x, "results/restart_exact.csv", row.names = FALSE)
cat("Run time:", format(Sys.time() - t0), "\n")
