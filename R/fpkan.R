# Restricted cubic spline basis (Durrleman-Simon / Royston-Parmar
# parameterisation): a linear term plus one term per interior knot, linear
# beyond the boundary knots. `knots` holds all knots, boundaries included.
fp_rcs_basis <- function(x, knots, derivative = FALSE) {
  knots <- sort(knots)
  nk <- length(knots)
  kmin <- knots[1]
  kmax <- knots[nk]
  out <- matrix(0, length(x), nk - 1L)
  out[, 1] <- if (derivative) 1 else x
  if (nk > 2L) {
    for (j in seq_len(nk - 2L)) {
      kj <- knots[j + 1L]
      lambda <- (kmax - kj) / (kmax - kmin)
      if (derivative) {
        p2 <- function(u) 3 * pmax(u, 0)^2
        out[, j + 1L] <- p2(x - kj) - lambda * p2(x - kmin) - (1 - lambda) * p2(x - kmax)
      } else {
        p3 <- function(u) pmax(u, 0)^3
        out[, j + 1L] <- p3(x - kj) - lambda * p3(x - kmin) - (1 - lambda) * p3(x - kmax)
      }
    }
  }
  out
}

# Boundary knots at the range of `x`, interior knots at equally spaced
# centiles (the rstpm2 / flexsurvspline / rpsurv default); interior knots
# that coincide with a boundary are dropped.
fp_default_knots <- function(x, df) {
  kmin <- min(x)
  kmax <- max(x)
  interior <- if (df > 1L) stats::quantile(x, seq_len(df - 1L) / df, names = FALSE) else numeric(0)
  eps <- sqrt(.Machine$double.eps) * max(1, kmax - kmin)
  interior <- unique(interior[interior > kmin + eps & interior < kmax - eps])
  sort(c(kmin, interior, kmax))
}

fp_scale_code <- function(scale) switch(scale, hazard = 0L, odds = 1L, normal = 2L)

fp_link <- function(scale) {
  switch(scale,
    hazard = function(S) log(-log(S)),
    odds = function(S) log((1 - S) / S),
    normal = function(S) stats::qnorm(1 - S)
  )
}

fp_inv_link <- function(scale) {
  switch(scale,
    hazard = function(eta) exp(-exp(eta)),
    odds = function(eta) 1 / (1 + exp(eta)),
    normal = function(eta) stats::pnorm(-eta)
  )
}

# Time bases. The raw restricted cubic spline columns of log time reach
# values in the hundreds, which a first-order optimizer handles badly, so
# they are re-expressed in an orthonormal basis of the same span (evaluated
# at the event log times), as in rstpm2. With `tb$T0` applied to
# [1, rcs0(log t)] and `tb$TK` to [1, rcsK(log t)] the model space is
# unchanged: the intercept that the time-varying block picks up is absorbed
# by f0. dB0 and dBK are derivatives in log time.
fp_time_basis <- function(logt_ev, knots0, knotsK, orthogonal = TRUE) {
  p0 <- length(knots0)
  K <- if (length(knotsK)) length(knotsK) - 1L else 0L
  T0 <- diag(p0)
  TK <- if (K > 0L) rbind(0, diag(K)) else matrix(0, 1L, 0L)
  if (orthogonal) {
    m <- length(logt_ev)
    orth <- function(A) backsolve(qr.R(qr(A)), diag(ncol(A))) * sqrt(m)
    T0 <- orth(cbind(1, fp_rcs_basis(logt_ev, knots0)))
    if (K > 0L) TK <- orth(cbind(1, fp_rcs_basis(logt_ev, knotsK)))[, -1, drop = FALSE]
  }
  list(knots0 = knots0, knotsK = knotsK, T0 = T0, TK = TK)
}

fp_time_bases <- function(logt, tb) {
  B0 <- cbind(1, fp_rcs_basis(logt, tb$knots0)) %*% tb$T0
  dB0 <- cbind(0, fp_rcs_basis(logt, tb$knots0, derivative = TRUE)) %*% tb$T0
  if (length(tb$knotsK)) {
    BK <- cbind(1, fp_rcs_basis(logt, tb$knotsK)) %*% tb$TK
    dBK <- cbind(0, fp_rcs_basis(logt, tb$knotsK, derivative = TRUE)) %*% tb$TK
  } else {
    BK <- dBK <- matrix(0, length(logt), 0L)
  }
  list(B0 = B0, dB0 = dB0, BK = BK, dBK = dBK)
}

# Per-row design passed to the engine as the "target" matrix (see the FP-KAN
# section of src/kan.cpp for the layout).
fp_design <- function(time, status, entry, monitor, tb) {
  has_entry <- as.numeric(entry > 0)
  log_entry <- log(ifelse(entry > 0, entry, time))
  at_exit <- fp_time_bases(log(time), tb)
  at_entry <- fp_time_bases(log_entry, tb)
  at_mon <- fp_time_bases(log(monitor), tb)
  B0e <- at_entry$B0 * has_entry
  BKe <- at_entry$BK * has_entry
  unname(cbind(status, has_entry, log(time),
               at_exit$B0, at_exit$dB0, B0e, at_mon$dB0,
               at_exit$BK, at_exit$dBK, BKe, at_mon$dBK))
}

fp_start_head <- function(time, status, tb, scale) {
  p0 <- length(tb$knots0)
  head <- numeric(p0)
  sf <- stats::approxfun(c(0, sort(time)), c(1, fp_km(time, status)), method = "constant", rule = 2)
  ev <- sort(unique(time[status == 1]))
  S <- sf(ev)
  ok <- S > 0 & S < 1
  if (sum(ok) >= 2L) {
    fit <- stats::lm(fp_link(scale)(S[ok]) ~ log(ev[ok]))
    head[1:2] <- stats::coef(fit)
  }
  if (!is.finite(head[2]) || head[2] <= 0) head[2] <- 1
  if (!is.finite(head[1])) head[1] <- 0
  as.vector(solve(tb$T0, head))
}

# Kaplan-Meier survival at each sorted observed time (right-continuous).
fp_km <- function(time, status) {
  o <- order(time)
  time <- time[o]
  status <- status[o]
  n <- length(time)
  at_risk <- n - seq_len(n) + 1
  cumprod(1 - status / at_risk)
}

#' Flexible parametric Kolmogorov-Arnold network (FP-KAN)
#'
#' Generalizes the Royston-Parmar flexible parametric survival model by
#' replacing its linear covariate terms with a Kolmogorov-Arnold network.
#' On the link scale \eqn{g(S)} (log cumulative hazard, log odds or probit)
#' \deqn{\eta(t, x) = s_0(\log t) + f_0(x) + \sum_{k=1}^{K} f_k(x) s_k(\log t),}
#' where \eqn{s_0} is the baseline restricted cubic spline of log time,
#' \eqn{s_1, \dots, s_K} are the restricted cubic splines of the
#' time-varying part, and \eqn{f_0, f_1, \dots, f_K} are the outputs of a KAN.
#' \eqn{f_0} carries nonlinear effects and \eqn{f_1, \dots, f_K} let every
#' effect change over time. The model is fit by maximum likelihood (the full
#' Royston-Parmar likelihood, including left truncation), so mini-batches
#' are unbiased and survival curves come directly from the model.
#'
#' With linear edges, `hidden = integer(0)` and `tve.df = 0` this is the
#' proportional Royston-Parmar model; with `tve.df > 0` it is the
#' Royston-Parmar model with a time-varying effect of every covariate
#' (`rpsurv::rpsurv(..., tve = )`). Without a hidden layer the model is
#' additive, \eqn{\eta = s_0(\log t) + \sum_j g_j(x_j, t)}, and each
#' covariate's effect surface is read with [fpkan_effect()].
#'
#' @param formula A formula `Surv(time, status) ~ .` or, for left-truncated
#'   data and time-varying covariates, `Surv(start, stop, status) ~ .`.
#' @param data A data frame.
#' @param df Degrees of freedom of the baseline spline of log time.
#' @param tve.df Degrees of freedom of the time-varying part; `0` gives a
#'   model with proportional effects on the chosen scale.
#' @param scale `"hazard"` (proportional hazards), `"odds"` (proportional
#'   odds) or `"normal"` (probit).
#' @param hidden Hidden layer widths; the default `integer(0)` gives the
#'   additive (directly readable) model.
#' @param epochs,batch_size,lr,validation Training controls, as in
#'   [kan()].
#' @inheritParams kan
#' @return An object of class `c("fpkan", "kan")`.
#' @references Royston P, Parmar MKB (2002). Flexible parametric
#'   proportional-hazards and proportional-odds models for censored survival
#'   data. Statistics in Medicine 21, 2175-2197.
#' @examples
#' \donttest{
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   fit <- fpkan(survival::Surv(time, status) ~ age + karno, survival::veteran,
#'                epochs = 100)
#'   predict(fit, survival::veteran[1:3, ], times = c(30, 90, 180))
#' }
#' }
#' @export
fpkan <- function(formula, data, df = 4L, tve.df = 3L,
                  scale = c("hazard", "odds", "normal"), hidden = integer(0),
                  grid = 5L, k = 3L, epochs = 500L, batch_size = 256L, lr = 0.01,
                  lambda = 0, mu1 = 1, mu2 = 1, grid_update = 10L, grid_eps = 0.02,
                  validation = 0.2, early_stopping = TRUE, patience = 30L,
                  min_delta = 1e-6, min_epochs = NULL,
                  lr_schedule = c("none", "cosine", "step"), noise_scale = 0.1,
                  seed = 1L, threads = 1L, verbose = FALSE) {
  call <- match.call()
  scale <- match.arg(scale)
  lr_schedule <- match.arg(lr_schedule)
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  y <- stats::model.response(mf)
  if (!inherits(y, "Surv")) stop("The response must be a `survival::Surv()` object.", call. = FALSE)
  labels <- attr(attr(mf, "terms"), "term.labels")
  if (!length(labels)) stop("The formula has no predictors.", call. = FALSE)
  x <- mf[, labels, drop = FALSE]
  ym <- unclass(y)
  if (ncol(ym) == 3L) {
    entry <- ym[, 1]; time <- ym[, 2]; status <- ym[, 3]
  } else {
    entry <- rep(0, nrow(ym)); time <- ym[, 1]; status <- ym[, 2]
  }
  keep <- stats::complete.cases(time, status, entry)
  x <- x[keep, , drop = FALSE]
  time <- time[keep]; status <- status[keep]; entry <- entry[keep]
  if (any(time <= 0)) stop("All exit times must be positive.", call. = FALSE)
  if (any(entry < 0 | entry >= time)) stop("Entry times must satisfy 0 <= start < stop.", call. = FALSE)
  if (sum(status) < 2) stop("At least two events are needed.", call. = FALSE)
  hidden <- as.integer(hidden)
  grid <- as.integer(grid)
  tve.df <- as.integer(tve.df)
  if (any(hidden < 1L)) stop("`hidden` widths must be positive.", call. = FALSE)
  if (tve.df < 0L) stop("`tve.df` must be non-negative.", call. = FALSE)
  if (is.null(min_epochs)) min_epochs <- min(20L, as.integer(epochs))

  log_ev <- log(time[status == 1])
  knots0 <- fp_default_knots(log_ev, as.integer(df))
  knotsK <- if (tve.df > 0L) fp_default_knots(log_ev, tve.df) else numeric(0)
  K <- if (tve.df > 0L) length(knotsK) - 1L else 0L
  n <- length(time)
  ev_times <- time[status == 1]
  monitor <- kan_with_seed(seed + 101L, ev_times[sample.int(length(ev_times), n, replace = TRUE)])
  tb <- fp_time_basis(log_ev, knots0, knotsK)
  Y <- fp_design(time, status, entry, monitor, tb)

  blueprint <- kan_train_blueprint(x)
  X <- kan_apply_blueprint(blueprint, x)
  sizes <- c(ncol(X), hidden, 1L + K)

  val_idx <- integer(0)
  if (validation > 0) val_idx <- kan_with_seed(seed, sample.int(n, max(1L, floor(n * validation))))
  tr_idx <- setdiff(seq_len(n), val_idx)

  layers <- kan_init_cpp(sizes, grid[1], as.integer(k), noise_scale, -2, 2, seed)
  last <- length(layers)
  layers[[last]]$wb[] <- 0
  head <- fp_start_head(time[tr_idx], status[tr_idx], tb, scale)
  settings <- list(epochs = as.integer(epochs), batch_size = as.integer(batch_size), lr = lr,
                   lambda = lambda, mu1 = mu1, mu2 = mu2, grid_update = as.integer(grid_update),
                   grid_eps = grid_eps, early_stopping = early_stopping, patience = as.integer(patience),
                   min_delta = min_delta, min_epochs = as.integer(min_epochs),
                   lr_schedule = lr_schedule, seed = seed, threads = as.integer(threads),
                   verbose = verbose)
  task_code <- 4L + fp_scale_code(scale)
  Xtr <- X[tr_idx, , drop = FALSE]
  Ytr <- Y[tr_idx, , drop = FALSE]
  Xva <- X[val_idx, , drop = FALSE]
  Yva <- Y[val_idx, , drop = FALSE]
  history <- list()
  for (s in seq_along(grid)) {
    if (s > 1L) layers <- kan_regrid_cpp(layers, Xtr, grid[s], grid_eps, threads)
    res <- kan_run_training(layers, Xtr, Ytr, Xva, Yva, task_code, settings, seed + s - 1L, head)
    layers <- res$layers
    head <- res$head
    history[[s]] <- data.frame(stage = s, grid = grid[s], epoch = seq_along(res$train_loss),
                               train_loss = res$train_loss,
                               val_loss = if (length(res$val_loss)) res$val_loss else NA_real_)
  }
  structure(list(
    layers = layers, head = head, sizes = sizes, task = "fpsurv", task_code = task_code,
    scale = scale, time_basis = tb, knots = knots0, tve_knots = knotsK, tve.df = tve.df,
    blueprint = blueprint, grid = grid, k = as.integer(k),
    history = do.call(rbind, history),
    train = list(x = Xtr, y = Ytr, x_val = Xva, y_val = Yva),
    surv = list(time = time, status = status, entry = entry),
    settings = settings, call = call
  ), class = c("fpkan", "kan"))
}

# Link-scale predictor and its log-time derivative: n x length(times)
# matrices for design matrix X (already on the network scale).
fp_eta <- function(object, X, times) {
  O <- kan_forward_cpp(object$layers, X, object$settings$threads)
  tb <- fp_time_bases(log(times), object$time_basis)
  eta <- outer(O[, 1], rep(1, length(times))) + matrix(tb$B0 %*% object$head, nrow(X), length(times), byrow = TRUE)
  deta <- matrix(tb$dB0 %*% object$head, nrow(X), length(times), byrow = TRUE)
  if (ncol(O) > 1L) {
    F <- O[, -1, drop = FALSE]
    eta <- eta + F %*% t(tb$BK)
    deta <- deta + F %*% t(tb$dBK)
  }
  list(eta = eta, deta = deta)
}

#' Predictions from an FP-KAN
#'
#' @param object A fitted `fpkan` object.
#' @param newdata Data frame of covariates; defaults to the training data.
#' @param times Times at which to predict. Defaults to 20 quantiles of the
#'   observed event times.
#' @param type `"survival"`, `"cumhaz"`, `"hazard"`, `"link"` (the
#'   linear predictor on the model scale), or `"risk"`: the link-scale
#'   predictor at a single time (the median event time by default), a risk
#'   score for concordance.
#' @param ... Unused.
#' @return An `n x length(times)` matrix, or a vector for `type = "risk"`.
#' @export
predict.fpkan <- function(object, newdata = NULL, times = NULL,
                          type = c("survival", "cumhaz", "hazard", "link", "risk"), ...) {
  type <- match.arg(type)
  X <- kan_data_matrix(object, newdata)
  ev <- object$surv$time[object$surv$status == 1]
  if (type == "risk") {
    if (is.null(times)) times <- stats::median(ev)
    if (length(times) != 1L) stop("`type = \"risk\"` takes a single time.", call. = FALSE)
    return(fp_eta(object, X, times)$eta[, 1])
  }
  if (is.null(times)) times <- stats::quantile(ev, seq(0.05, 0.95, length.out = 20), names = FALSE)
  if (any(times <= 0)) stop("`times` must be positive.", call. = FALSE)
  e <- fp_eta(object, X, times)
  S <- fp_inv_link(object$scale)(e$eta)
  out <- switch(type,
    link = e$eta,
    survival = S,
    cumhaz = -log(S),
    hazard = {
      base <- pmax(e$deta, 0) / matrix(times, nrow(S), length(times), byrow = TRUE)
      switch(object$scale,
        hazard = base * exp(e$eta),
        odds = base * exp(e$eta) * S,
        normal = base * stats::dnorm(e$eta) / S)
    })
  colnames(out) <- format(times)
  out
}

#' Covariate effect surfaces of an FP-KAN
#'
#' For a numeric covariate \eqn{x_j}, computes on the model's link scale
#' either the partial-dependence surface
#' \eqn{\bar\eta_j(v, t) - \bar\eta_j(v_{ref}, t)}, the average change in
#' \eqn{\eta(t, x)} when \eqn{x_j} is set to \eqn{v} instead of its median
#' (a log cumulative hazard ratio on the hazard scale), or the average
#' marginal effect \eqn{AME_j(t) = E[\partial \eta(t, x) / \partial x_j]}
#' per unit of \eqn{x_j}. Without hidden layers the surface is the model's
#' own additive component \eqn{g_j(v, t)}.
#'
#' @param object A fitted `fpkan` object.
#' @param feature Name of a numeric predictor.
#' @param times Times at which to evaluate.
#' @param values Covariate values; defaults to 25 points over the observed range.
#' @param type `"surface"` or `"ame"`.
#' @param newdata Data over which effects are averaged; defaults to the
#'   training data.
#' @return A data frame with columns `value`, `time`, `effect` (surface) or
#'   `time`, `ame`.
#' @export
fpkan_effect <- function(object, feature, times = NULL, values = NULL,
                         type = c("surface", "ame"), newdata = NULL) {
  stopifnot(inherits(object, "fpkan"))
  type <- match.arg(type)
  bp <- object$blueprint
  if (!identical(bp$types[[feature]], "numeric")) stop("`feature` must be a numeric predictor.", call. = FALSE)
  col <- match(feature, bp$columns)
  info <- bp$numeric[[feature]]
  X <- kan_data_matrix(object, newdata)
  ev <- object$surv$time[object$surv$status == 1]
  if (is.null(times)) times <- stats::quantile(ev, seq(0.1, 0.9, length.out = 9), names = FALSE)
  if (type == "ame") {
    h <- 1e-3
    Xp <- X; Xm <- X
    Xp[, col] <- Xp[, col] + h
    Xm[, col] <- Xm[, col] - h
    d <- (fp_eta(object, Xp, times)$eta - fp_eta(object, Xm, times)$eta) / (2 * h)
    return(data.frame(time = times, ame = colMeans(d) / info$scale))
  }
  xs <- X[, col] * info$scale + info$center
  if (is.null(values)) values <- seq(min(xs), max(xs), length.out = 25)
  ref <- stats::median(xs)
  pd <- function(v) {
    Z <- X
    Z[, col] <- (v - info$center) / info$scale
    colMeans(fp_eta(object, Z, times)$eta)
  }
  base <- pd(ref)
  eff <- t(vapply(values, function(v) pd(v) - base, numeric(length(times))))
  data.frame(value = rep(values, times = length(times)),
             time = rep(times, each = length(values)),
             effect = as.vector(eff))
}

#' @export
print.fpkan <- function(x, ...) {
  cat("Flexible parametric Kolmogorov-Arnold network (FP-KAN)\n")
  cat(sprintf("  scale:   %s\n", x$scale))
  cat(sprintf("  shape:   [%s] (outputs: f0%s)\n", paste(x$sizes, collapse = ", "),
              if (x$tve.df > 0L) sprintf(" + %d time-varying", x$sizes[length(x$sizes)] - 1L) else ", proportional"))
  cat(sprintf("  splines: baseline df %d, grid %s (degree %d)\n", length(x$knots) - 1L,
              paste(x$grid, collapse = " -> "), x$k))
  cat(sprintf("  data:    %d rows, %d events\n", length(x$surv$time), sum(x$surv$status)))
  h <- x$history
  if (all(is.na(h$val_loss))) {
    cat(sprintf("  epochs:  %d, final train loss %.5g\n", nrow(h), h$train_loss[nrow(h)]))
  } else {
    b <- h[which.min(h$val_loss), ]
    cat(sprintf("  epochs:  %d, best val loss %.5g (stage %d, epoch %d)\n", nrow(h), b$val_loss, b$stage, b$epoch))
  }
  invisible(x)
}
