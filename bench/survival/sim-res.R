# Survival benchmark, results step: summary tables from results/*.rds.
library(mcstatsim)
here <- if (interactive()) "." else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
sim <- readRDS(file.path(here, "results", "sim.rds"))
real <- readRDS(file.path(here, "results", "real.rds"))

meas <- list(cindex = ~ mean(cindex), cindex_sd = ~ sd(cindex),
             ibs = ~ mean(ibs), ibs_sd = ~ sd(ibs), fit_s = ~ median(fit_time))
tab_sim <- summarise_sim(sim, by = c("scenario", "n", "model"),
                         measures = c(meas, oracle = ~ mean(oracle_cindex)), digits = 3)
tab_real <- summarise_sim(real, by = c("dataset", "model"), measures = meas, digits = 3)
tab_sim <- tab_sim[order(tab_sim$scenario, tab_sim$n, tab_sim$model), ]
tab_real <- tab_real[order(tab_real$dataset, tab_real$model), ]
print(tab_sim, row.names = FALSE)
print(tab_real, row.names = FALSE)
write.csv(tab_sim, file.path(here, "results", "summary-sim.csv"), row.names = FALSE)
write.csv(tab_real, file.path(here, "results", "summary-real.csv"), row.names = FALSE)
