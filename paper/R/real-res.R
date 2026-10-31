# FP-KAN real-data comparison: seven datasets from the survival package, repeated
# random 70/30 splits, all methods of the simulation study at their defaults.
# Usage: Rscript R/real-res.R    Env: N_REP (default 50), N_CORES (default 6).
Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
library(mcstatsim)
here <- if (interactive()) "R" else dirname(sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE)))
source(file.path(here, "helpers.R"))
res_dir <- file.path(here, "..", "results")
n_rep <- as.integer(Sys.getenv("N_REP", "50"))
cores <- as.integer(Sys.getenv("N_CORES", "6"))

# ---- data -----------------------------------------------------------------------
real_data <- function(name) {
  d <- switch(name,
    lung = transform(na.omit(subset(survival::lung, select = -inst)), status = status - 1L),
    veteran = survival::veteran,
    pbc = {
      x <- subset(survival::pbc[1:312, ], select = -id)
      x$status <- as.integer(x$status == 2)
      na.omit(x)
    },
    gbsg = {
      x <- subset(survival::gbsg, select = -pid)
      names(x)[names(x) == "rfstime"] <- "time"
      x
    },
    rotterdam = {
      x <- subset(survival::rotterdam, select = -c(pid, rtime, recur))
      names(x)[names(x) %in% c("dtime", "death")] <- c("time", "status")
      x
    },
    colon = na.omit(subset(survival::colon, etype == 2, select = -c(id, study, etype))),
    flchain = {
      x <- subset(survival::flchain, select = -chapter)
      names(x)[names(x) %in% c("futime", "death")] <- c("time", "status")
      na.omit(x[x$time > 0, ])
    }
  )
  X <- model.matrix(~ . - 1, subset(d, select = -c(time, status)))
  X <- X[, apply(X, 2, function(v) length(unique(v)) > 1), drop = FALSE]
  colnames(X) <- make.names(colnames(X))
  list(X = X, time = as.numeric(d$time), status = as.integer(d$status))
}
DATASETS <- c("veteran", "lung", "pbc", "gbsg", "colon", "rotterdam", "flchain")

# The RP-RCS comparators expand only continuous columns (at least 10 distinct
# values) with restricted cubic splines; binary and count codes enter linearly.
rcs_fitter <- function(tve) function(X, time, status, seed) {
  cont <- colnames(X)[apply(X, 2, function(v) length(unique(v)) >= 10)]
  K <- lapply(rcs_knots(X[, cont, drop = FALSE]), unique)
  cont <- cont[lengths(K) >= 3]
  expand <- function(Xn) {
    if (!length(cont)) return(Xn)
    E <- rcs_expand(Xn[, cont, drop = FALSE], K[cont])
    cbind(Xn, E[, !colnames(E) %in% cont, drop = FALSE])
  }
  E <- expand(X)
  f <- rpsurv(surv_formula(colnames(E)), data.frame(time, status, E), df = 3,
              tve = if (tve) colnames(X), tve.df = if (tve) 2)
  function(Xn, times) rp_pred(f, data.frame(expand(Xn)), times)
}
fitters$rp_rcs <- rcs_fitter(FALSE)
fitters$rp_rcs_tve <- rcs_fitter(TRUE)

# ---- one split -----------------------------------------------------------------------
real_one <- function(dataset) {
  d <- real_data(dataset)
  idx <- sample.int(nrow(d$X), floor(0.7 * nrow(d$X)))
  tt <- d$time[-idx]; st <- d$status[-idx]
  times <- eval_times(tt, st)
  t0 <- stats::median(tt[st == 1])
  seed <- sample.int(1e6, 1)
  do.call(rbind, lapply(names(fitters), function(m) {
    out <- tryCatch({
      predS <- fitters[[m]](d$X[idx, , drop = FALSE], d$time[idx], d$status[idx], seed)
      S <- pmin(pmax(unname(as.matrix(predS(d$X[-idx, , drop = FALSE], c(times, t0)))), 0), 1)
      k <- length(times) + 1
      cal <- calib(tt, st, S[, k], t0)
      data.frame(model = m, cindex = harrell_c(tt, st, 1 - S[, k]),
                 ibs = ibs(tt, st, S[, -k, drop = FALSE], times),
                 cal_slope = cal[["slope"]], ici = cal[["ici"]])
    }, error = function(e) NULL)
    out
  }))
}

grid <- data.frame(dataset = DATASETS, stringsAsFactors = FALSE)
res <- runsim(n_rep, grid, real_one, num_cores = cores, seed = 2026, on_error = "warn",
              show_progress = FALSE)
saveRDS(res, file.path(res_dir, "real.rds"))

# ---- summary: mean (MCSE) over splits ----------------------------------------------
long <- do.call(rbind, lapply(c("cindex", "ibs", "cal_slope", "ici"), function(ms) {
  data.frame(dataset = res$dataset, model = res$model, measure = ms, est = res[[ms]])
}))
long <- long[is.finite(long$est), ]
tab <- aggregate(est ~ dataset + model + measure, long, function(x)
  c(mean = mean(x), mcse = stats::sd(x) / sqrt(length(x)), n = length(x)))
tab <- do.call(data.frame, tab)
names(tab) <- sub("^est\\.", "", names(tab))
sizes <- do.call(rbind, lapply(DATASETS, function(nm) {
  d <- real_data(nm); data.frame(dataset = nm, rows = nrow(d$X), events = sum(d$status), p = ncol(d$X))
}))
tab <- merge(tab, sizes)
write.csv(tab, file.path(res_dir, "tab-real.csv"), row.names = FALSE)
print(sizes)
cat("Real-data results in", res_dir, "\n")
