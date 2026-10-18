# Helpers for the FP-KAN simulation study (ADEMP) and application.
# Sourced by sim-run.R, sim-res.R and example-res.R.
suppressPackageStartupMessages({
  library(survival)
  library(survkan)
  library(rpsurv)
})

# ---- data-generating mechanisms --------------------------------------------
# log H(t | x) = (1.5 + c * x2) * log(0.1 t) + g(x); x1..x6 ~ U(-1, 1), x4..x6
# are noise; c != 0 makes x2 a time-varying effect. Censoring U(0, q90(T)).
scenarios <- list(
  ph_linear  = list(c = 0,   g = function(x) 0.8 * x[, 1] - 0.6 * x[, 2] + 0.4 * x[, 3]),
  tve_linear = list(c = 0.8, g = function(x) 0.8 * x[, 1] + 0.4 * x[, 3]),
  nle_ph     = list(c = 0,   g = function(x) sin(pi * x[, 1]) + 1.5 * x[, 2]^2 + 0.4 * x[, 3]),
  nle_tve    = list(c = 0.8, g = function(x) sin(pi * x[, 1]) + 1.5 * x[, 3]^2),
  inter_tve  = list(c = 0.8, g = function(x) x[, 1] + 1.5 * x[, 1] * x[, 3])
)
P <- 6L

simdata <- function(n, scenario) {
  sc <- scenarios[[scenario]]
  X <- matrix(runif(n * P, -1, 1), n, P, dimnames = list(NULL, paste0("x", seq_len(P))))
  k <- 1.5 + sc$c * X[, 2]
  t <- exp((log(-log(runif(n))) - sc$g(X)) / k) / 0.1
  cens <- runif(n, 0, stats::quantile(t, 0.9))
  list(X = X, time = pmin(t, cens), status = as.integer(t <= cens))
}

# True log cumulative hazard and survival for covariate matrix X.
true_eta <- function(X, times, scenario) {
  sc <- scenarios[[scenario]]
  outer(1.5 + sc$c * X[, 2], log(0.1 * times)) + sc$g(X)
}
true_S <- function(X, times, scenario) exp(-exp(true_eta(X, times, scenario)))

# True AME_j(t) on the log cumulative hazard scale, averaged over the rows of X.
true_ame <- function(X, times, scenario, h = 1e-4) {
  sc <- scenarios[[scenario]]
  t(vapply(seq_len(P), function(j) {
    Xp <- X; Xm <- X
    Xp[, j] <- Xp[, j] + h; Xm[, j] <- Xm[, j] - h
    dg <- mean((sc$g(Xp) - sc$g(Xm)) / (2 * h))
    dg + (j == 2) * sc$c * log(0.1 * times)
  }, numeric(length(times))))
}

# ---- restricted cubic spline covariate expansion (for the RP-RCS comparator) --
rcs_cols <- function(x, knots) {
  m <- length(knots)
  lam <- (knots[m] - knots[1:(m - 2)]) / (knots[m] - knots[1])
  sapply(seq_len(m - 2), function(j) {
    (pmax(x - knots[j], 0)^3 - lam[j] * pmax(x - knots[m - 1], 0)^3 -
       (1 - lam[j]) * pmax(x - knots[m], 0)^3) / (knots[m] - knots[1])^2
  })
}
rcs_knots <- function(X, probs = c(0.05, 0.35, 0.65, 0.95)) {
  lapply(setNames(colnames(X), colnames(X)), function(v) unname(stats::quantile(X[, v], probs)))
}
rcs_expand <- function(X, knots) {
  do.call(cbind, lapply(colnames(X), function(v) {
    nl <- matrix(rcs_cols(X[, v], knots[[v]]), nrow(X))
    colnames(nl) <- paste0(v, "_nl", seq_len(ncol(nl)))
    cbind(X[, v, drop = FALSE], nl)
  }))
}

# ---- methods ------------------------------------------------------------------
# Each fitter returns a function predS(Xnew, times) -> n x length(times) matrix.
surv_formula <- function(vars) {
  stats::as.formula(paste("Surv(time, status) ~", paste(vars, collapse = " + ")))
}

# Vectorized RP survival predictions (rows x times): predict.rpsurv() builds the
# design one row at a time, which dominated the run time; rp_design() is
# elementwise, so all rows and times go through one matrix product.
rp_pred <- function(f, dnew, times) {
  n <- nrow(dnew)
  cov <- as.data.frame(dnew)[rep(seq_len(n), each = length(times)), colnames(f$cov_data), drop = FALSE]
  X <- rpsurv:::rp_design(rep(log(times), n), cov, f$knots, f$tve, f$tve_knots, f$nle,
                          f$nle_knots)$X
  matrix(rpsurv:::rp_inv_link(f$scale)(as.numeric(X %*% f$coefficients)), n, length(times),
         byrow = TRUE)
}

# Cox survival predictions (rows x times) from one baseline curve:
# S(t | x) = S_ref(t)^exp(lp(x)), with lp centered as in survfit.coxph().
cox_pred <- function(f, dnew, times) {
  S0 <- summary(survfit(f), times = times, extend = TRUE)$surv
  lp <- predict(f, newdata = as.data.frame(dnew), type = "lp")
  outer(exp(lp), -log(S0), function(r, h) exp(-h * r))
}

fitters <- list(
  cox = function(X, time, status, seed) {
    f <- coxph(surv_formula(colnames(X)), data.frame(time, status, X), model = TRUE)
    function(Xn, times) cox_pred(f, data.frame(Xn), times)
  },
  rp_ph = function(X, time, status, seed) {
    f <- rpsurv(surv_formula(colnames(X)), data.frame(time, status, X), df = 3)
    function(Xn, times) rp_pred(f, data.frame(Xn), times)
  },
  rp_tve = function(X, time, status, seed) {
    f <- rpsurv(surv_formula(colnames(X)), data.frame(time, status, X), df = 3,
                tve = colnames(X), tve.df = 2)
    structure(function(Xn, times) rp_pred(f, data.frame(Xn), times), tve_p = tve_wald(f))
  },
  rp_rcs = function(X, time, status, seed) {
    K <- rcs_knots(X); E <- rcs_expand(X, K)
    f <- rpsurv(surv_formula(colnames(E)), data.frame(time, status, E), df = 3)
    function(Xn, times) rp_pred(f, data.frame(rcs_expand(Xn, K)), times)
  },
  rp_rcs_tve = function(X, time, status, seed) {
    K <- rcs_knots(X); E <- rcs_expand(X, K)
    f <- rpsurv(surv_formula(colnames(E)), data.frame(time, status, E), df = 3,
                tve = colnames(X), tve.df = 2)
    structure(function(Xn, times) rp_pred(f, data.frame(rcs_expand(Xn, K)), times),
              tve_p = tve_wald(f))
  },
  coxkan = function(X, time, status, seed) {
    f <- coxkan(surv_formula(colnames(X)), data.frame(time, status, X), hidden = 5, grid = 5,
                epochs = 200, batch_size = 128, lr = 0.01, patience = 20, seed = seed)
    function(Xn, times) predict(f, data.frame(Xn), type = "survival", times = times)
  },
  fpkan = function(X, time, status, seed) {
    f <- fpkan(surv_formula(colnames(X)), data.frame(time, status, X), seed = seed)
    function(Xn, times) predict(f, data.frame(Xn), times = times)
  },
  fpkan_ad2 = function(X, time, status, seed) {
    f <- fpkan(surv_formula(colnames(X)), data.frame(time, status, X), tve.adaptive = 2, seed = seed)
    function(Xn, times) predict(f, data.frame(Xn), times = times)
  },
  fpkan_h5 = function(X, time, status, seed) {
    f <- fpkan(surv_formula(colnames(X)), data.frame(time, status, X), hidden = 5, seed = seed)
    function(Xn, times) predict(f, data.frame(Xn), times = times)
  }
)

# AME_j(t) of any fitted model by central differences of log(-log S) over X.
# All 2 * ncol(X) perturbed copies of X go through a single prediction call.
est_ame <- function(predS, X, times, h = 0.01) {
  n <- nrow(X); p <- ncol(X)
  Xs <- do.call(rbind, lapply(seq_len(p), function(j) {
    Xp <- X; Xm <- X
    Xp[, j] <- Xp[, j] + h; Xm[, j] <- Xm[, j] - h
    rbind(Xp, Xm)
  }))
  S <- pmin(pmax(unname(as.matrix(predS(Xs, times))), 1e-12), 1 - 1e-12)
  L <- log(-log(S))
  t(vapply(seq_len(p), function(j) {
    i <- (j - 1) * 2 * n
    colMeans((L[i + seq_len(n), , drop = FALSE] - L[i + n + seq_len(n), , drop = FALSE]) / (2 * h))
  }, numeric(length(times))))
}

# Rows of the training data over which AME_j(t) is averaged (estimate and truth).
N_AME <- 500L

# Wald test of each covariate's time-varying terms (all tve.df coefficients = 0)
# in an RP fit: the conventional detection rule for the RP comparators.
tve_wald <- function(f) {
  b <- stats::coef(f); V <- stats::vcov(f)
  vapply(f$tve, function(v) {
    i <- grep(paste0("^", v, ":s\\(logt\\)"), names(b))
    w <- tryCatch(drop(b[i] %*% solve(V[i, i, drop = FALSE], b[i])), error = function(e) NA_real_)
    stats::pchisq(w, length(i), lower.tail = FALSE)
  }, numeric(1))
}

# ---- performance measures -------------------------------------------------------
# Calibration at t0 (Austin, Harrell and van Klaveren 2020): regress the outcome
# on the predicted cloglog risk with a Cox model; the slope uses the linear term,
# the observed risk a 3-df natural spline, and ICI = mean |observed - predicted|.
calib <- function(time, status, S0, t0) {
  p <- pmin(pmax(1 - S0, 1e-6), 1 - 1e-6)
  # Follow-up is censored at t0 so the calibration model targets risk by t0;
  # over the whole follow-up, time-varying effects bias the slope (Austin,
  # Harrell and van Klaveren 2020 assume the risk ranking holds beyond t0).
  d <- data.frame(time = pmin(time, t0), status = status * (time <= t0),
                  cll = log(-log(1 - p)))
  slope <- unname(stats::coef(coxph(Surv(time, status) ~ cll, data = d))[1])
  fs <- coxph(Surv(time, status) ~ splines::ns(cll, df = 3), data = d)
  obs <- 1 - exp(-predict(fs, newdata = transform(d, time = t0, status = 1L), type = "expected"))
  c(slope = slope, ici = mean(abs(obs - p)))
}
CAL_PROBS <- c(0.25, 0.5, 0.75)

harrell_c <- function(time, status, risk) {
  survival::concordance(Surv(time, status) ~ risk, reverse = TRUE)$concordance
}

# IPCW integrated Brier score (Graf et al. 1999) over `times`.
ibs <- function(time, status, S, times) {
  km_c <- survfit(Surv(time, 1 - status) ~ 1)
  G <- stepfun(km_c$time, c(1, km_c$surv))
  G_t <- pmax(G(times), 1e-8)
  G_i <- pmax(G(time - 1e-10), 1e-8)
  bs <- vapply(seq_along(times), function(j) {
    died <- time <= times[j] & status == 1
    alive <- time > times[j]
    mean(died * S[, j]^2 / G_i + alive * (1 - S[, j])^2 / G_t[j])
  }, numeric(1))
  sum(diff(times) * (head(bs, -1) + tail(bs, -1)) / 2) / diff(range(times))
}

eval_times <- function(time, status) {
  stats::quantile(time[status == 1], seq(0.1, 0.9, length.out = 20), names = FALSE)
}

# Fixed times for AME(t) (true AME_2 ranges from -1.84 to -0.18 in TVE scenarios)
# and a finer log-spaced grid for the size of the time-varying part.
AME_TIMES <- c(1, 2, 4, 8)
RANGE_TIMES <- exp(seq(log(1), log(8), length.out = 10))
