# Survival benchmark, run step: Cox PH vs densemlp vs kan.
# Simulated scenarios (linear / nonlinear / interaction PH) and 7 datasets
# from the survival package. Results saved to results/*.rds.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
library(mcstatsim)
here <- if (interactive()) "." else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "bench-helpers.R"))
n_rep <- as.integer(Sys.getenv("N_REP", "20"))
cores <- as.integer(Sys.getenv("N_CORES", "12"))

sim_one <- function(scenario, n) {
  tr <- sim_surv(n, scenario)
  te <- sim_surv(2000, scenario)
  seed <- sample.int(1e6, 1)
  fits <- fit_models(tr$X, tr$time, tr$status, te$X, seed)
  res <- evaluate(fits, tr$time, tr$status, te$time, te$status)
  oracle <- harrell_c(te$time, te$status, te$lp)
  cbind(res, oracle_cindex = oracle, cens_rate = 1 - mean(tr$status))
}

real_one <- function(dataset) {
  d <- real_surv(dataset)
  n <- nrow(d$X)
  idx <- sample.int(n, floor(0.7 * n))
  seed <- sample.int(1e6, 1)
  fits <- fit_models(d$X[idx, , drop = FALSE], d$time[idx], d$status[idx],
                     d$X[-idx, , drop = FALSE], seed)
  cbind(evaluate(fits, d$time[idx], d$status[idx], d$time[-idx], d$status[-idx]),
        n = n, p = ncol(d$X))
}

sim_grid <- expand.grid(scenario = c("linear", "nonlinear", "interaction"),
                        n = c(500, 2000), stringsAsFactors = FALSE)
res_sim <- runsim(n_rep, sim_grid, sim_one, num_cores = cores, seed = 2026,
                  on_error = "warn", show_progress = FALSE)
saveRDS(res_sim, file.path(here, "results", "sim.rds"))

real_grid <- data.frame(dataset = c("veteran", "lung", "pbc", "gbsg", "colon",
                                    "rotterdam", "flchain"), stringsAsFactors = FALSE)
res_real <- runsim(n_rep, real_grid, real_one, num_cores = cores, seed = 2026,
                   on_error = "warn", show_progress = FALSE)
saveRDS(res_real, file.path(here, "results", "real.rds"))
