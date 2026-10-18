# FP-KAN simulation study, run step (ADEMP; see manuscript Section 3).
#   Arm A: prediction (MISE, C, IBS), AME_j(t) point estimates, and the size of
#          each covariate's time-varying part, for all methods.
#   Arm B: bootstrap percentile intervals for AME_j(t) and for S(t | x = 0),
#          FP-KAN plain and adaptive, TVE scenarios only.
# Usage: Rscript R/sim-run.R            (full run)
#        ARM=A N_REP=2 Rscript R/sim-run.R   (smoke test)
# Env: ARM (A, B, AB), N_REP_A, N_REP_B, N_BOOT, N_CORES, TAG (suffix of result files).
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
library(mcstatsim)
here <- if (interactive()) "R" else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "helpers.R"))
out_dir <- file.path(here, "..", "results")
dir.create(out_dir, showWarnings = FALSE)

arm <- Sys.getenv("ARM", "AB")
n_rep_a <- as.integer(Sys.getenv("N_REP_A", Sys.getenv("N_REP", "500")))
n_rep_b <- as.integer(Sys.getenv("N_REP_B", Sys.getenv("N_REP", "200")))
n_boot <- as.integer(Sys.getenv("N_BOOT", "100"))
cores <- as.integer(Sys.getenv("N_CORES", max(1L, parallel::detectCores() - 1L)))
tag <- Sys.getenv("TAG", "")
N_TEST <- 1000L

long <- function(model, measure, est, truth = NA_real_, var = NA_character_, time = NA_real_) {
  data.frame(model = model, measure = measure, var = var, time = time, est = est, truth = truth)
}

# ---- arm A -------------------------------------------------------------------
sim_a <- function(scenario, n) {
  tr <- simdata(n, scenario)
  te <- simdata(N_TEST, scenario)
  times <- eval_times(te$time, te$status)
  S_true <- true_S(te$X, times, scenario)
  mid <- which.min(abs(times - stats::median(times)))
  tcal <- stats::quantile(te$time[te$status == 1], CAL_PROBS, names = FALSE)
  Xa <- tr$X[seq_len(min(n, N_AME)), , drop = FALSE]
  ame_times <- sort(unique(c(AME_TIMES, RANGE_TIMES)))
  ia <- match(AME_TIMES, ame_times); ir <- match(RANGE_TIMES, ame_times)
  ame_true <- true_ame(Xa, AME_TIMES, scenario)
  rng_true <- apply(true_ame(Xa, RANGE_TIMES, scenario), 1, function(a) diff(range(a)))
  seed <- sample.int(1e6, 1)
  rows <- list(long("all", "cens_rate", 1 - mean(tr$status)))
  for (m in names(fitters)) {
    t0 <- proc.time()[["elapsed"]]
    predS <- tryCatch(fitters[[m]](tr$X, tr$time, tr$status, seed), error = function(e) NULL)
    if (is.null(predS)) next
    S <- tryCatch(pmin(pmax(unname(as.matrix(predS(te$X, times))), 0), 1), error = function(e) NULL)
    if (is.null(S)) next
    sec <- proc.time()[["elapsed"]] - t0
    ame_all <- tryCatch(est_ame(predS, Xa, ame_times), error = function(e) NULL)
    if (is.null(ame_all)) next
    ame <- ame_all[, ia, drop = FALSE]
    rng <- apply(ame_all[, ir, drop = FALSE], 1, function(a) diff(range(a)))
    vars <- paste0("x", seq_len(P))
    Sc <- tryCatch(unname(as.matrix(predS(te$X, tcal))), error = function(e) NULL)
    cal <- if (is.null(Sc)) matrix(NA_real_, 2, length(tcal)) else
      vapply(seq_along(tcal), function(j) tryCatch(calib(te$time, te$status, Sc[, j], tcal[j]),
                                                   error = function(e) c(NA_real_, NA_real_)),
             numeric(2))
    wald <- attr(predS, "tve_p")
    rows[[m]] <- rbind(
      long(m, "cal_slope", cal[1, ], time = CAL_PROBS),
      long(m, "ici", cal[2, ], time = CAL_PROBS),
      if (!is.null(wald)) long(m, "tve_wald_p", unname(wald), var = names(wald)),
      long(m, "mise", mean((S - S_true)^2)),
      long(m, "cindex", harrell_c(te$time, te$status, 1 - S[, mid])),
      long(m, "ibs", ibs(te$time, te$status, S, times)),
      long(m, "sec", sec),
      long(m, "ame", as.vector(ame), as.vector(ame_true),
           rep(vars, length(AME_TIMES)), rep(AME_TIMES, each = P)),
      long(m, "tve_range", rng, rng_true, vars)
    )
  }
  do.call(rbind, rows)
}

# ---- arm B -------------------------------------------------------------------
sim_b <- function(scenario, n) {
  tr <- simdata(n, scenario)
  d <- data.frame(time = tr$time, status = tr$status, tr$X)
  x0 <- data.frame(matrix(0, 1, P, dimnames = list(NULL, colnames(tr$X))))
  ame_true <- true_ame(tr$X, AME_TIMES, scenario)
  s_true <- as.vector(true_S(as.matrix(x0), AME_TIMES, scenario))
  seed <- sample.int(1e6, 1)
  rows <- list()
  for (m in c("fpkan", "fpkan_ad2")) {
    f <- fpkan(surv_formula(colnames(tr$X)), d, tve.adaptive = if (m == "fpkan_ad2") 2 else 0,
               seed = seed)
    b <- bootfpkan(f, B = n_boot, seed = seed)
    for (j in 1:3) {
      a <- kaneffect(b, paste0("x", j), times = AME_TIMES, type = "ame", interval = "confidence")
      rows[[paste(m, j)]] <- data.frame(model = m, measure = "ame", var = paste0("x", j),
                                        time = AME_TIMES, est = a$ame, lower = a$lower,
                                        upper = a$upper, truth = ame_true[j, ])
    }
    p <- predict(b, x0, times = AME_TIMES, interval = "confidence")
    rows[[paste(m, "S")]] <- data.frame(model = m, measure = "surv0", var = NA_character_,
                                        time = AME_TIMES, est = as.vector(p$fit),
                                        lower = as.vector(p$lower), upper = as.vector(p$upper),
                                        truth = s_true)
  }
  do.call(rbind, rows)
}

grid_a <- expand.grid(scenario = names(scenarios), n = c(500L, 2000L), stringsAsFactors = FALSE)
grid_b <- expand.grid(scenario = c("tve_linear", "nle_tve"), n = c(500L, 2000L), stringsAsFactors = FALSE)

if (grepl("A", arm)) {
  res <- runsim(n_rep_a, grid_a, sim_a, num_cores = cores, seed = 2026, on_error = "warn",
                show_progress = FALSE, save_path = file.path(out_dir, paste0("simA-ckpt", tag, ".rds")),
                checkpoint_every = 5L)
  saveRDS(res, file.path(out_dir, paste0("simA", tag, ".rds")))
}
if (grepl("B", arm)) {
  res <- runsim(n_rep_b, grid_b, sim_b, num_cores = cores, seed = 2027, on_error = "warn",
                show_progress = FALSE, save_path = file.path(out_dir, paste0("simB-ckpt", tag, ".rds")),
                checkpoint_every = 2L)
  saveRDS(res, file.path(out_dir, paste0("simB", tag, ".rds")))
}
