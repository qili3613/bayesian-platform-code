make_scenario2 <- function(..., rar = FALSE, rar_every = 3, rar_start = 6, a1_close = 24,
                           ctrl = c("equal", "sqrtk")) {
  sc <- make_scenario(...)
  c(sc, list(rar = rar, rar_every = rar_every, rar_start = rar_start, a1_close = a1_close,
             ctrl = match.arg(ctrl)))
}

sim_trial2 <- function(sc, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  enrol_end <- 36
  ana <- enrol_end + sc$fu
  n <- rpois(1, sc$rate_per_month * enrol_end)
  e <- sort(runif(n, 0, enrol_end))
  beta <- c(C = 0, log(sc$rr)); a0 <- log(sc$base_rate_yr / 12)
  log_lam <- function(t, s, e_i) {
    a0 + season_fun(t, sc$amp) + sc$trend_per_yr * t / 12 +
      (if (!is.na(sc$step_at)) sc$step_size * (t >= sc$step_at) else 0) +
      sc$entry_boost * (s < sc$entry_len) + sc$cohort_per_yr * e_i / 12
  }

  upd <- if (sc$rar) seq(sc$rar_start, enrol_end - 1e-9, by = sc$rar_every) else numeric(0)
  cuts <- sort(unique(c(0, 12, sc$a1_close, upd, enrol_end)))
  open_arms <- function(t) c("C", if (t < sc$a1_close) "A1", if (t >= 12) "A2")
  arm <- character(n); end <- numeric(n); u <- rgamma(n, sc$k, sc$k)
  bucket <- vector("list", n)
  drop_t <- rexp(n, sc$drop_per_yr / 12)
  probs_at <- function(tau, idx) {
    a <- open_arms(tau); ex <- setdiff(a, "C"); K <- length(ex)
    pc <- if (sc$ctrl == "sqrtk") sqrt(K) / (K + sqrt(K)) else 1 / (K + 1)
    w <- rep(1, K); names(w) <- ex
    if (sc$rar && K > 1 && tau >= sc$rar_start && length(idx)) {
      obs <- function(arms) {
        ii <- idx[arm[idx] %in% arms]; ev <- 0; ex_ <- 0
        for (i in ii) { b <- bucket[[i]]; ev <- ev + sum(b$y[b$hi <= tau + 1e-9])
                        ex_ <- ex_ + max(0, min(end[i], tau) - e[i]) }
        c(ev, ex_)
      }
      oc <- obs("C")
      for (j in ex) {
        oj <- obs(j)
        if (oj[2] < 12 * 5) { w[j] <- 0.5; next }
        z <- (log((oc[1] + 0.5) / (oc[2] + 0.5)) - log((oj[1] + 0.5) / (oj[2] + 0.5))) /
             sqrt(1 / (oc[1] + 0.5) + 1 / (oj[1] + 0.5))
        w[j] <- pnorm(z)
      }
      w <- pmax(w / sum(w), 0.1); w <- w / sum(w)
    } else w <- w / sum(w)
    c(C = pc, (1 - pc) * w)
  }
  for (b in seq_len(length(cuts) - 1)) {
    idx_new <- which(e >= cuts[b] & e < cuts[b + 1]); if (!length(idx_new)) next
    p <- probs_at(cuts[b], which(e < cuts[b]))
    arm[idx_new] <- sample(names(p), length(idx_new), replace = TRUE, prob = p)
    for (i in idx_new) {
      end[i] <- min(e[i] + sc$fu, e[i] + drop_t[i], ana)
      br <- sort(unique(c(e[i], end[i], seq(ceiling(e[i]), floor(end[i])))))
      br <- br[br >= e[i] & br <= end[i]]
      ys <- numeric(length(br) - 1)
      for (m in seq_along(ys)) {
        g <- seq(br[m], br[m + 1], length.out = max(2, ceiling((br[m + 1] - br[m]) / 0.1) + 1))
        mid <- (g[-1] + g[-length(g)]) / 2
        ys[m] <- rpois(1, u[i] * exp(beta[[arm[i]]] + sc$pre_shift * (arm[i] == "C" & e[i] < 12)) * sum(diff(g) * exp(log_lam(mid, mid - e[i], e[i]))))
      }
      bucket[[i]] <- list(hi = br[-1], y = ys)
    }
  }
  y <- vapply(bucket, function(b) sum(b$y), 0)
  data.frame(id = seq_len(n), arm = factor(arm, levels = c("C", "A1", "A2")),
             entry = e, end = end, exposure = end - e, y = y,
             period = cut(e, c(0, 12, 24, 36), right = FALSE, labels = c("P1", "P2", "P3")),
             period_fine = cut(e, cuts, right = FALSE))
}
