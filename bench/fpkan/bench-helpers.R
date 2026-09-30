# Helpers for the FP-KAN benchmark: data generators, models, metrics.
suppressPackageStartupMessages({
  library(survival)
  library(survkan)
  library(rpsurv)
})
source(file.path(here, "..", "survival", "bench-helpers.R"))  # real_surv, harrell_c, ibs

# log H(t | x) = (1.5 + c * x2) * log(0.1 t) + g(x); c != 0 makes x2 a
# time-varying effect. p = 6 covariates, U(-1, 1), the last 3 are noise.
fp_scenarios <- list(
  ph_linear   = list(c = 0,   g = function(x) 0.8 * x[, 1] - 0.6 * x[, 2] + 0.4 * x[, 3]),
  tve_linear  = list(c = 0.8, g = function(x) 0.8 * x[, 1] + 0.4 * x[, 3]),
  nle_ph      = list(c = 0,   g = function(x) sin(pi * x[, 1]) + 1.5 * x[, 2]^2 + 0.4 * x[, 3]),
  nle_tve     = list(c = 0.8, g = function(x) sin(pi * x[, 1]) + 1.5 * x[, 3]^2),
  inter_tve   = list(c = 0.8, g = function(x) x[, 1] + 1.5 * x[, 1] * x[, 3])
)

sim_fp <- function(n, scenario, p = 6) {
  sc <- fp_scenarios[[scenario]]
  X <- matrix(runif(n * p, -1, 1), n, p, dimnames = list(NULL, paste0("x", seq_len(p))))
  k <- 1.5 + sc$c * X[, 2]
  g <- sc$g(X)
  t <- exp((log(-log(runif(n))) - g) / k) / 0.1
  cens <- runif(n, 0, stats::quantile(t, 0.9))
  true_S <- function(times) exp(-exp(outer(k, log(0.1 * times)) + g))
  list(X = X, time = pmin(t, cens), status = as.integer(t <= cens), true_S = true_S)
}

# Every model returns an n_test x length(times) survival matrix.
fit_predict <- function(Xtr, ttr, str, Xte, times, seed) {
  colnames(Xtr) <- colnames(Xte) <- make.names(colnames(Xtr), unique = TRUE)
  vars <- colnames(Xtr)
  dtr <- data.frame(time = ttr, status = str, Xtr)
  dte <- data.frame(Xte)
  fml <- stats::as.formula(paste("Surv(time, status) ~", paste(vars, collapse = " + ")))
  out <- list()
  safe <- function(name, expr) {
    t0 <- proc.time()[3]
    S <- tryCatch(expr, error = function(e) NULL)
    if (!is.null(S)) out[[name]] <<- list(S = unname(as.matrix(S)), sec = proc.time()[3] - t0)
  }
  safe("cox", {
    f <- coxph(fml, dtr)
    sf <- survfit(f, newdata = dte)
    t(summary(sf, times = times, extend = TRUE)$surv)
  })
  rp <- function(f) {
    p <- predict(f, newdata = dte, times = times, type = "survival")
    matrix(p$est, nrow(dte), length(times), byrow = TRUE)
  }
  safe("rp_ph", rp(rpsurv(fml, dtr, df = 3)))
  safe("rp_tve", rp(rpsurv(fml, dtr, df = 3, tve = vars, tve.df = 2)))
  safe("kan_cox", {
    f <- coxkan(fml, dtr, hidden = 5, grid = 5, epochs = 200, batch_size = 128, lr = 0.01,
             patience = 20, seed = seed)
    predict(f, dte, type = "survival", times = times)
  })
  fp <- function(...) predict(fpkan(fml, dtr, df = 3, tve.df = 2, seed = seed, ...), dte, times = times)
  safe("fpkan", fp())
  safe("fpkan_ad2", fp(tve.adaptive = 2))
  safe("fpkan_h5", fp(hidden = 5))
  out
}

score <- function(fits, tte, ste, times, true_S = NULL) {
  mid <- which.min(abs(times - stats::median(times)))
  do.call(rbind, lapply(names(fits), function(m) {
    S <- pmin(pmax(fits[[m]]$S, 0), 1)
    data.frame(model = m,
               cindex = harrell_c(tte, ste, 1 - S[, mid]),
               ibs = ibs(tte, ste, S, times),
               mise = if (is.null(true_S)) NA_real_ else mean((S - true_S)^2),
               sec = fits[[m]]$sec)
  }))
}
