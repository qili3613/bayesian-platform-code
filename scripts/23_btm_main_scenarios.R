source("R/fit_methods.R"); source("R/sim_main.R"); source("R/fit_btm.R")
library(parallel)
args <- commandArgs(TRUE)
nsim <- if (length(args)) as.integer(args[1]) else 1000
cores <- max(1, detectCores())
src <- readLines("scripts/01_main_scenarios.R")
eval(parse(text = src[grep("^real  <-", src):grep("^seed0 <-", src)]))
one <- function(r, sc, sname) {
  d <- sim_trial2(sc, seed = seed0 + 1e5 * match(sname, names(scen)) + r)
  b <- fit_btm(d)
  data.frame(scenario = sname, rep = r, truth = attr(d, "truth"), comp = "btm",
             est = b[["est"]], se = b[["se"]], lo = b[["lo"]], hi = b[["hi"]])
}
t0 <- Sys.time()
pdir <- "results/btm_parts"; dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
for (s in names(scen)) {
  f <- file.path(pdir, paste0(s, "_", nsim, ".csv"))
  if (file.exists(f)) next
  x <- do.call(rbind, mclapply(seq_len(nsim), one, sc = scen[[s]], sname = s, mc.cores = cores))
  write.csv(x, f, row.names = FALSE); cat(s, "done", format(Sys.time() - t0), "\n")
}
cat("Run time:", format(Sys.time() - t0), "\n")
