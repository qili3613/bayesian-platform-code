fs <- list.files("results/fix2_parts", full.names = TRUE)
x <- do.call(rbind, lapply(fs, read.csv))
sp <- x[!is.na(x$est), ]
z <- qnorm(0.975)
sp$rej <- abs(sp$est / sp$se) > z
sp$cov <- abs(sp$est - sp$truth) <= z * sp$se
agg <- aggregate(cbind(err = est - truth, rej = rej, cov = cov) ~ scenario + comp, data = transform(sp, err = est - truth), FUN = mean)
agg$rmse <- aggregate((est - truth)^2 ~ scenario + comp, sp, mean)[[3]]^0.5
names(agg)[3] <- "bias"
w <- reshape(agg[, c("scenario","comp","bias")], idvar = "scenario", timevar = "comp", direction = "wide")
r <- reshape(agg[, c("scenario","comp","rej")], idvar = "scenario", timevar = "comp", direction = "wide")
cat("BIAS\n"); print(w, digits = 2); cat("REJECTION %\n"); r[,-1] <- 100*r[,-1]; print(r, digits = 3)
cc <- x[x$comp %in% c("cc_wald","cc_lrt"), ]; cc$rej <- cc$stat > qchisq(0.95,1)
cat("CC Wald vs LRT %\n"); print(100*tapply(cc$rej, list(cc$scenario, cc$comp), mean, na.rm=TRUE), digits=3)
write.csv(agg, "results/fix2_summary.csv", row.names = FALSE)
