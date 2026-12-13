btm_negpost <- function(par, X, off, y, ps, pm) {
  np <- ncol(X); b <- par[1:np]; logk <- par[np + 1]; k <- exp(logk)
  eta <- drop(X %*% b) + off; mu <- exp(eta)
  ll <- sum(lgamma(y + k) - lgamma(k) - lgamma(y + 1) + k * (logk - log(k + mu)) + y * (eta - log(k + mu)))
  lp <- -0.5 * (sum(((b - pm) / ps)^2) + (logk / 2)^2)
  r <- k * (y - mu) / (k + mu)
  g_b <- drop(crossprod(X, r)) - (b - pm) / ps^2
  g_k <- k * sum(digamma(y + k) - digamma(k) - log1p(mu / k) + (mu - y) / (k + mu)) - logk / 4
  structure(-(ll + lp), gradient = -c(g_b, g_k))
}

fit_btm <- function(d, width = 3, taus = c(0.01, 0.03, 0.1, 0.3, 1)) {
  d <- d[d$exposure > 0, ]
  bin <- floor(d$entry / width) + 1; B <- max(bin)
  Z <- outer(bin, 2:B, ">=") * 1
  X <- cbind(a0 = 1, A1 = as.numeric(d$arm == "A1"), A2 = as.numeric(d$arm == "A2"), Z)
  off <- log(d$exposure); y <- d$y
  a0m <- log(max(sum(y), 1) / sum(d$exposure))
  pm <- c(a0m, 0, 0, rep(0, B - 1))
  fits <- lapply(taus, function(tau) {
    ps <- c(5, 2, 2, rep(tau, B - 1))
    fn <- function(p) btm_negpost(p, X, off, y, ps, pm)[1]
    gr <- function(p) attr(btm_negpost(p, X, off, y, ps, pm), "gradient")
    o <- tryCatch(suppressWarnings(optim(c(pm, 0), fn, gr, method = "BFGS", control = list(maxit = 500, reltol = 1e-10))), error = function(e) NULL)
    if (is.null(o) || o$convergence != 0) return(NULL)
    H <- tryCatch(optimHess(o$par, fn, gr), error = function(e) NULL)
    V <- if (is.null(H)) NULL else tryCatch(solve(H), error = function(e) NULL)
    if (is.null(V)) return(NULL)
    lml <- -o$value + 0.5 * length(o$par) * log(2 * pi) - 0.5 * as.numeric(determinant(H)$modulus) -
      (B - 1) * (log(tau) + 0.5 * log(2 * pi))
    c(est = o$par[3], se = sqrt(V[3, 3]), lml = lml)
  })
  ok <- !vapply(fits, is.null, TRUE)
  if (!any(ok)) return(c(est = NA, se = NA, lo = NA, hi = NA))
  f <- do.call(rbind, fits[ok])
  lw <- f[, "lml"]; pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  m <- f[, "est"]; s <- f[, "se"]; est <- sum(pw * m)
  c(est = est, se = sqrt(sum(pw * (s^2 + m^2)) - est^2), lo = mix_q(0.025, m, s, pw), hi = mix_q(0.975, m, s, pw))
}
