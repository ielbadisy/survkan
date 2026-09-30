# FP-KAN benchmark, run step: Cox / rpsurv (PH, all-TVE) / KAN-Cox /
# FP-KAN (additive, plain and adaptive time-varying penalty; hidden 5), all
# untuned, at the package defaults. Simulated TVE/NLE scenarios with
# known survival, and 7 datasets from the survival package.
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
library(mcstatsim)
here <- if (interactive()) "." else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "bench-helpers.R"))
n_rep <- as.integer(Sys.getenv("N_REP", "20"))
cores <- as.integer(Sys.getenv("N_CORES", parallel::detectCores()))
which_run <- Sys.getenv("RUN", "both")

eval_times <- function(time, status) {
  stats::quantile(time[status == 1], seq(0.1, 0.9, length.out = 20), names = FALSE)
}

sim_one <- function(scenario, n) {
  tr <- sim_fp(n, scenario)
  te <- sim_fp(1000, scenario)
  times <- eval_times(te$time, te$status)
  fits <- fit_predict(tr$X, tr$time, tr$status, te$X, times, sample.int(1e6, 1))
  cbind(score(fits, te$time, te$status, times, te$true_S(times)),
        cens_rate = 1 - mean(tr$status))
}

real_one <- function(dataset) {
  d <- real_surv(dataset)
  idx <- sample.int(nrow(d$X), floor(0.7 * nrow(d$X)))
  times <- eval_times(d$time[-idx], d$status[-idx])
  fits <- fit_predict(d$X[idx, , drop = FALSE], d$time[idx], d$status[idx],
                      d$X[-idx, , drop = FALSE], times, sample.int(1e6, 1))
  cbind(score(fits, d$time[-idx], d$status[-idx], times), n = nrow(d$X), p = ncol(d$X))
}

if (which_run %in% c("both", "sim")) {
  grid <- expand.grid(scenario = names(fp_scenarios), n = c(500, 2000), stringsAsFactors = FALSE)
  res <- runsim(n_rep, grid, sim_one, num_cores = cores, seed = 2026,
                on_error = "warn", show_progress = FALSE,
                save_path = file.path(here, "results", "sim-ckpt.rds"), checkpoint_every = 2)
  saveRDS(res, file.path(here, "results", "sim.rds"))
}
if (which_run %in% c("both", "real")) {
  grid <- data.frame(dataset = c("veteran", "lung", "pbc", "gbsg", "colon", "rotterdam", "flchain"),
                     stringsAsFactors = FALSE)
  res <- runsim(n_rep, grid, real_one, num_cores = cores, seed = 2026,
                on_error = "warn", show_progress = FALSE,
                save_path = file.path(here, "results", "real-ckpt.rds"), checkpoint_every = 2)
  saveRDS(res, file.path(here, "results", "real.rds"))
}
