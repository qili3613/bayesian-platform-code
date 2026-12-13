suppressPackageStartupMessages({ library(MASS); library(splines) })

summ <- function(est, se) c(est = est, se = se, lo = est - 1.96 * se, hi = est + 1.96 * se)
na_out <- c(est = NA, se = NA, lo = NA, hi = NA)

fit_glmnb <- function(d, method = c("cc", "pooled", "period", "period_fine")) {
  method <- match.arg(method)
  d <- d[d$exposure > 0, ]
  if (method == "cc") {
    d <- d[d$arm == "A2" | (d$arm == "C" & d$entry >= 12), ]
    d$arm <- droplevels(d$arm)
    f <- y ~ arm + offset(log(exposure))
  } else if (method == "pooled") {
    f <- y ~ arm + offset(log(exposure))
  } else if (method == "period") {
    f <- y ~ arm + period + offset(log(exposure))
  } else {
    d$period_fine <- droplevels(d$period_fine)
    f <- y ~ arm + period_fine + offset(log(exposure))
  }
  m <- tryCatch(suppressWarnings(glm.nb(f, data = d)), error = function(e) NULL)
  if (is.null(m)) return(na_out)
  co <- summary(m)$coefficients
  if (!"armA2" %in% rownames(co)) return(na_out)
  summ(co["armA2", 1], co["armA2", 2])
}

calnb_design <- function(d, seg, cohort = FALSE, trend_df = 6, t_max = 48, entry_len = 3,
                         pre_sd = NULL, pre_at = 12) {

  Xp <- cbind(A1 = as.numeric(d$arm == "A1"), A2 = as.numeric(d$arm == "A2"))
  sp <- c(2, 2)
  if (cohort) { Xp <- cbind(Xp, P2 = as.numeric(d$period == "P2"), P3 = as.numeric(d$period == "P3")); sp <- c(sp, 0.3, 0.3) }
  if (!is.null(pre_sd)) { Xp <- cbind(Xp, pre = as.numeric(d$arm == "C" & d$entry < pre_at)); sp <- c(sp, pre_sd) }

  tt <- seg$t_mid
  Xs <- cbind(a0 = 1,
              s1 = sin(2 * pi * tt / 12), c1 = cos(2 * pi * tt / 12),
              s2 = sin(4 * pi * tt / 12), c2 = cos(4 * pi * tt / 12),
              ns(tt, df = trend_df, Boundary.knots = c(0, t_max)),
              entry = as.numeric(seg$s_mid < entry_len))
  colnames(Xs)[6:(5 + trend_df)] <- paste0("tr", 1:trend_df)
  idx <- match(seg$id, d$id)
  list(Xp = Xp, Xs = Xs, sp = sp, idx = idx, len = seg$len, y = d$y, n = nrow(d))
}

calnb_prior_sd <- function(D, a0_mean, trend_sd = 10) {
  sp <- D$sp
  ss <- c(a0 = 5, rep(1, 4), rep(trend_sd, ncol(D$Xs) - 6), entry = 1)
  list(p = sp, s = ss, logk = 2, a0_mean = a0_mean)
}

calnb_negpost <- function(par, D, pr) {
  np <- ncol(D$Xp); ns_ <- ncol(D$Xs)
  thp <- par[1:np]; ths <- par[np + 1:ns_]; logk <- par[np + ns_ + 1]; k <- exp(logk)
  w <- D$len * exp(drop(D$Xs %*% ths))
  S <- rowsum(w, D$idx, reorder = TRUE)[, 1]
  S_full <- numeric(D$n); S_full[as.integer(names(S))] <- S
  eta <- drop(D$Xp %*% thp) + log(pmax(S_full, 1e-300))
  mu <- exp(eta); y <- D$y

  big <- k > 1e4
  lgd <- if (big) y * logk + y * (y - 1) / (2 * k) else lgamma(y + k) - lgamma(k)
  ll <- sum(lgd - y * logk - lgamma(y + 1) - k * log1p(mu / k) + y * (eta - log1p(mu / k)))
  lp <- -0.5 * (sum((thp / pr$p)^2) + sum(((ths - c(pr$a0_mean, rep(0, ns_ - 1))) / pr$s)^2) + (logk / pr$logk)^2)

  r <- k * (y - mu) / (k + mu)
  g_p <- drop(crossprod(D$Xp, r))
  wn <- w / S_full[D$idx]
  g_s <- drop(crossprod(D$Xs, wn * r[D$idx]))
  dgd <- if (big) y / k - y * (y - 1) / (2 * k^2) else digamma(y + k) - digamma(k)
  g_k <- k * sum(dgd - log1p(mu / k) + (mu - y) / (k + mu))
  g <- c(g_p, g_s, g_k) - c(thp / pr$p^2, (ths - c(pr$a0_mean, rep(0, ns_ - 1))) / pr$s^2, logk / pr$logk^2)
  structure(-(ll + lp), gradient = -g)
}

fit_calnb <- function(d, seg, cohort = FALSE, trend_df = 6, trend_sd = 10, t_max = 48,
                      pre_sd = NULL, pre_at = 12, full = FALSE) {
  d <- d[d$exposure > 0, ]; seg <- seg[seg$id %in% d$id, ]
  d$id2 <- seq_len(nrow(d)); seg$id <- d$id2[match(seg$id, d$id)]; d$id <- d$id2
  D <- calnb_design(d, seg, cohort = cohort, trend_df = trend_df, t_max = t_max,
                    pre_sd = pre_sd, pre_at = pre_at)
  a0_mean <- log(max(sum(d$y), 1) / sum(d$exposure))
  pr <- calnb_prior_sd(D, a0_mean, trend_sd = trend_sd)
  np <- ncol(D$Xp); ns_ <- ncol(D$Xs)
  start <- c(rep(0, np), a0_mean, rep(0, ns_ - 1), 0)
  fn <- function(p) calnb_negpost(p, D, pr)[1]
  gr <- function(p) attr(calnb_negpost(p, D, pr), "gradient")
  o <- tryCatch(optim(start, fn, gr, method = "BFGS", control = list(maxit = 500, reltol = 1e-10)),
                error = function(e) NULL)
  if (is.null(o) || o$convergence != 0) return(na_out)
  H <- tryCatch(optimHess(o$par, fn, gr), error = function(e) NULL)
  if (is.null(H)) return(na_out)
  V <- tryCatch(solve(H), error = function(e) NULL)
  if (is.null(V)) return(na_out)
  j <- which(colnames(D$Xp) == "A2")
  out <- summ(o$par[j], sqrt(V[j, j]))
  if (!full) return(out)

  ld <- determinant(H, logarithm = TRUE)
  lml <- -o$value + 0.5 * length(o$par) * log(2 * pi) - 0.5 * as.numeric(ld$modulus) -
    (if (is.null(pre_sd)) 0 else log(pre_sd) + 0.5 * log(2 * pi))
  pj <- which(colnames(D$Xp) == "pre")
  pre <- if (length(pj)) c(pre_est = o$par[pj], pre_se = sqrt(V[pj, pj])) else c(pre_est = NA, pre_se = NA)
  c(out, lml = lml, pre)
}

mix_q <- function(p, m, s, w) uniroot(function(x) sum(w * pnorm(x, m, s)) - p,
                                      range(m) + c(-8, 8) * max(s))$root
fit_calnb_rob <- function(d, seg, w = 0.5, sd_close = 0.05, sd_wide = 1, pre_at = 12) {
  f1 <- fit_calnb(d, seg, pre_sd = sd_close, pre_at = pre_at, full = TRUE)
  f2 <- fit_calnb(d, seg, pre_sd = sd_wide,  pre_at = pre_at, full = TRUE)
  if (anyNA(c(f1, f2))) return(c(na_out, pw = NA))
  lw <- log(c(w, 1 - w)) + c(f1["lml"], f2["lml"])
  pw <- exp(lw - max(lw)); pw <- pw / sum(pw)
  m <- c(f1["est"], f2["est"]); s <- c(f1["se"], f2["se"])
  est <- sum(pw * m); se <- sqrt(sum(pw * (s^2 + m^2)) - est^2)
  c(est = est, se = se, lo = mix_q(0.025, m, s, pw), hi = mix_q(0.975, m, s, pw), pw = unname(pw[1]))
}

fit_all <- function(d, seg = split_exposure(d)) {
  rbind(cc      = fit_glmnb(d, "cc"),
        pooled  = fit_glmnb(d, "pooled"),
        period  = fit_glmnb(d, "period"),
        calnb   = fit_calnb(d, seg, cohort = FALSE),
        calnb_c = fit_calnb(d, seg, cohort = TRUE),
        calnb_rob = fit_calnb_rob(d, seg)[1:4])
}
