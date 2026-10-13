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
  sf <- stats::approxfun(c(0, sort(time)), c(1, fp_km(time, status)), method = "constant", rule = 2,
                         ties = function(v) v[length(v)])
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
#' covariate's effect surface is read with [kaneffect()].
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
#'   additive (directly readable) model, which is also the most stable on
#'   small data. Hidden layers add interactions and are best kept for large
#'   samples.
#' @param smooth Smoothness penalty on every edge: the squared second
#'   differences of its spline coefficients plus its squared silu weight.
#'   Its null space is the linear edges, so a large `smooth` returns the
#'   Royston-Parmar model. The default `NULL` uses one over the number of
#'   training events, so the penalty weighs like a fixed prior whose
#'   influence fades as events accrue. Tune it with [tunefpkan()].
#' @param tve.penalty Group penalty shrinking time-varying effects toward
#'   proportional ones: \eqn{\tau \sum_j \lVert \theta_j^{TVE} \rVert_2},
#'   the sum over the inputs of the last layer (the covariates, in the
#'   additive network) of the Euclidean norm of the parameters of their
#'   edges into the time-varying outputs. A whole covariate's time-varying
#'   part is shrunk at once and its proportional part is left alone, so
#'   noise covariates do not pick up spurious time-varying effects. `0`
#'   disables it.
#' @param tve.adaptive Exponent \eqn{\gamma} of an adaptive group penalty
#'   (Wang and Leng 2008) for the additive network: covariate \eqn{j} is
#'   penalized by \eqn{\tau / \lVert \tilde\theta_j^{TVE} \rVert_2^\gamma},
#'   where \eqn{\tilde\theta} is the unpenalized linear Royston-Parmar fit
#'   with time-varying effects. Covariates with a clear time-varying effect
#'   are then barely shrunk and noise covariates are shrunk hard, which
#'   removes most of the bias of the plain group penalty on a real
#'   time-varying effect. The default `0` is the plain penalty, the more
#'   robust choice for prediction with many correlated covariates, where the
#'   pilot fit is noisy; use `1` or `2` when the aim is to estimate a
#'   covariate's time-varying effect.
#' @param warm_start If `TRUE`, the network starts at the linear
#'   Royston-Parmar fit (obtained on the same likelihood) instead of at a
#'   random initialization; the additive network then keeps that fit when no
#'   training epoch improves its validation loss. The time-varying outputs
#'   keep free biases, so this fit contains the Royston-Parmar model with
#'   time-varying effects whatever the centering of the covariates. With
#'   hidden layers only the baseline is warm-started.
#' @param grid_eps Weight of the uniform grid when the spline grids are
#'   updated; the default `1` keeps them uniform, as the smoothness penalty
#'   assumes.
#' @param epochs,batch_size,lr,validation Training controls, as in
#'   [coxkan()].
#' @inheritParams coxkan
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
fpkan <- function(formula, data, df = 3L, tve.df = 2L,
                  scale = c("hazard", "odds", "normal"), hidden = integer(0),
                  smooth = NULL, tve.penalty = 0.03, tve.adaptive = 0, warm_start = TRUE,
                  grid = 5L, k = 3L, epochs = 500L, batch_size = 256L, lr = 0.01,
                  lambda = 0, mu1 = 1, mu2 = 1, grid_update = 10L, grid_eps = 1,
                  validation = 0.2, early_stopping = TRUE, patience = 30L,
                  min_delta = 1e-6, min_epochs = NULL,
                  lr_schedule = c("none", "cosine", "step"), noise_scale = 0.1,
                  seed = 1L, threads = 1L, verbose = FALSE) {
  call <- match.call()
  scale <- match.arg(scale)
  lr_schedule <- match.arg(lr_schedule)
  prep <- fp_prepare(formula, data, df, tve.df, seed)
  n <- length(prep$time)
  val_idx <- integer(0)
  if (validation > 0) val_idx <- kan_with_seed(seed, sample.int(n, max(1L, floor(n * validation))))
  tr_idx <- setdiff(seq_len(n), val_idx)
  if (is.null(smooth)) smooth <- 1 / sum(prep$status[tr_idx])
  settings <- fp_settings(epochs, batch_size, lr, lambda, mu1, mu2, grid_update, grid_eps,
                          early_stopping, patience, min_delta, min_epochs, lr_schedule,
                          seed, threads, verbose, smooth, tve.penalty, tve.adaptive)
  res <- fp_train(prep, tr_idx, val_idx, scale, hidden, grid, k, settings, warm_start,
                  noise_scale, seed)
  fp_object(prep, res, tr_idx, val_idx, scale, hidden, grid, k, settings, warm_start, call,
            noise_scale = noise_scale)
}

# Parses the formula and builds the network inputs and the time design.
fp_prepare <- function(formula, data, df, tve.df, seed) {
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
  tve.df <- as.integer(tve.df)
  if (tve.df < 0L) stop("`tve.df` must be non-negative.", call. = FALSE)
  log_ev <- log(time[status == 1])
  knots0 <- fp_default_knots(log_ev, as.integer(df))
  knotsK <- if (tve.df > 0L) fp_default_knots(log_ev, tve.df) else numeric(0)
  ev_times <- time[status == 1]
  monitor <- kan_with_seed(seed + 101L, ev_times[sample.int(length(ev_times), length(time), replace = TRUE)])
  tb <- fp_time_basis(log_ev, knots0, knotsK)
  blueprint <- kan_train_blueprint(x)
  list(X = kan_apply_blueprint(blueprint, x), Y = fp_design(time, status, entry, monitor, tb),
       blueprint = blueprint, tb = tb, tve.df = tve.df,
       K = if (tve.df > 0L) length(knotsK) - 1L else 0L,
       time = time, status = status, entry = entry)
}

fp_settings <- function(epochs, batch_size, lr, lambda, mu1, mu2, grid_update, grid_eps,
                        early_stopping, patience, min_delta, min_epochs, lr_schedule,
                        seed, threads, verbose, smooth, tve.penalty = 0, tve.adaptive = 0) {
  if (is.null(min_epochs)) min_epochs <- min(20L, as.integer(epochs))
  if (smooth < 0) stop("`smooth` must be non-negative.", call. = FALSE)
  if (tve.penalty < 0) stop("`tve.penalty` must be non-negative.", call. = FALSE)
  if (!is.numeric(tve.adaptive) || length(tve.adaptive) != 1L || tve.adaptive < 0)
    stop("`tve.adaptive` must be a non-negative number.", call. = FALSE)
  list(epochs = as.integer(epochs), batch_size = as.integer(batch_size), lr = lr,
       lambda = lambda, mu1 = mu1, mu2 = mu2, grid_update = as.integer(grid_update),
       grid_eps = grid_eps, early_stopping = early_stopping, patience = as.integer(patience),
       min_delta = min_delta, min_epochs = as.integer(min_epochs),
       lr_schedule = lr_schedule, seed = seed, threads = as.integer(threads),
       verbose = verbose, smooth = smooth, tve = tve.penalty,
       tve_adaptive = tve.adaptive)
}

# Linear Royston-Parmar fit on the network's own likelihood: one layer whose
# edges are linear splines (coefficients theta * Greville abscissae, no silu
# term), optimized over (head, theta, time-varying output biases) by BFGS.
# The free biases add the time-only terms sum_k beta_k B_Kk(log t), so the fit
# contains the RP model with time-varying effects for any centering of the
# covariates (that model is not location invariant when the time-varying knots
# are not nested in the baseline knots). Returns that layer and head.
fp_linear_start <- function(X, Y, task_code, head, nout, G, k, threads, tve = 0) {
  lo <- min(X); hi <- max(X)
  if (hi - lo < 1e-8) hi <- lo + 1
  L <- kan_init_cpp(c(ncol(X), nout), G, k, 0, lo, hi, 1L)[[1]]
  L$wb[] <- 0; L$ws[] <- 1; L$bias[] <- 0
  nb <- dim(L$coef)[2]
  xi <- vapply(seq_len(ncol(X)), function(i) {
    kn <- L$knots[, i]
    vapply(seq_len(nb), function(b) mean(kn[(b + 1):(b + k)]), 0)
  }, numeric(nb))
  xi <- matrix(xi, nb, ncol(X))
  p0 <- length(head)
  nk <- nout - 1L
  set_par <- function(par) {
    if (nk > 0L) L$bias[-1] <- par[p0 + seq_len(nk)]
    th <- matrix(par[-seq_len(p0 + nk)], nout, ncol(X))
    for (i in seq_len(ncol(X))) L$coef[, , i] <- outer(th[, i], xi[, i])
    L
  }
  memo <- new.env()
  eval_at <- function(par) {
    if (!identical(memo$par, par)) {
      memo$par <- par
      memo$res <- kan_loss_grad_cpp(list(set_par(par)), X, Y, task_code,
                                    0, 1, 1, threads, par[seq_len(p0)], tve = tve)
    }
    memo$res
  }
  fn <- function(par) eval_at(par)$loss
  gr <- function(par) {
    g <- eval_at(par)
    gc <- g$grad[[1]]$coef
    gt <- vapply(seq_len(ncol(X)), function(i) as.vector(matrix(gc[, , i], nout, nb) %*% xi[, i]),
                 numeric(nout))
    c(g$grad_head, g$grad[[1]]$bias[-1], as.vector(matrix(gt, nout, ncol(X))))
  }
  opt <- stats::optim(c(head, numeric(nk + nout * ncol(X))), fn, gr, method = "BFGS",
                      control = list(maxit = 1000, reltol = 1e-10))
  list(layer = set_par(opt$par), head = opt$par[seq_len(p0)], loss = opt$value)
}

fp_val_loss <- function(layers, X, Y, task_code, head, threads) {
  kan_loss_grad_cpp(layers, X, Y, task_code, 0, 1, 1, threads, head)$loss
}

# Trains one FP-KAN on rows tr_idx, early stopping on rows val_idx. With a
# warm start the additive network starts at the linear Royston-Parmar fit
# (the hidden-layer network only takes its baseline), and if no epoch
# improves the validation loss on that start, the start is kept.
fp_train <- function(prep, tr_idx, val_idx, scale, hidden, grid, k, settings, warm_start,
                     noise_scale, seed) {
  hidden <- as.integer(hidden)
  grid <- as.integer(grid)
  if (any(hidden < 1L)) stop("`hidden` widths must be positive.", call. = FALSE)
  task_code <- 4L + fp_scale_code(scale)
  Xtr <- prep$X[tr_idx, , drop = FALSE]
  Ytr <- prep$Y[tr_idx, , drop = FALSE]
  Xva <- prep$X[val_idx, , drop = FALSE]
  Yva <- prep$Y[val_idx, , drop = FALSE]
  nout <- 1L + prep$K
  sizes <- c(ncol(prep$X), hidden, nout)
  head <- fp_start_head(prep$time[tr_idx], prep$status[tr_idx], prep$tb, scale)
  layers <- kan_init_cpp(sizes, grid[1], as.integer(k), noise_scale, -2, 2, seed)
  layers[[length(layers)]]$wb[] <- 0
  tau <- if (is.null(settings$tve)) 0 else settings$tve
  tve_w <- NULL
  if (warm_start) {
    gamma <- if (is.null(settings$tve_adaptive)) 0 else settings$tve_adaptive
    if (tau > 0 && gamma > 0 && nout > 1L && !length(hidden)) {
      pilot <- fp_linear_start(Xtr, Ytr, task_code, head, nout, grid[1], as.integer(k),
                               settings$threads, 0)
      tve_w <- fp_adaptive_weights(pilot$layer, gamma)
      settings$tve <- tau * tve_w
    }
    lin <- fp_linear_start(Xtr, Ytr, task_code, head, nout, grid[1], as.integer(k), settings$threads,
                           settings$tve)
    head <- lin$head
    if (!length(hidden)) layers <- list(lin$layer)
  }
  start <- list(layers = layers, head = head)
  start_val <- if (length(val_idx)) fp_val_loss(layers, Xva, Yva, task_code, head, settings$threads) else NA_real_
  history <- list()
  best_epoch <- 0L
  for (s in seq_along(grid)[settings$epochs > 0L]) {
    if (s > 1L) layers <- kan_regrid_cpp(layers, Xtr, grid[s], settings$grid_eps, settings$threads)
    res <- kan_run_training(layers, Xtr, Ytr, Xva, Yva, task_code, settings, seed + s - 1L, head)
    layers <- res$layers
    head <- res$head
    best_epoch <- best_epoch + res$best_epoch
    history[[s]] <- data.frame(stage = s, grid = grid[s], epoch = seq_along(res$train_loss),
                               train_loss = res$train_loss,
                               val_loss = if (length(res$val_loss)) res$val_loss else NA_real_)
  }
  history <- if (length(history)) do.call(rbind, history) else
    data.frame(stage = integer(0), grid = integer(0), epoch = integer(0),
               train_loss = numeric(0), val_loss = numeric(0))
  val_loss <- if (length(val_idx)) fp_val_loss(layers, Xva, Yva, task_code, head, settings$threads) else NA_real_
  kept_start <- FALSE
  if (warm_start && !length(hidden) && length(val_idx) && isTRUE(settings$early_stopping) &&
      start_val <= val_loss) {
    layers <- start$layers
    head <- start$head
    val_loss <- start_val
    best_epoch <- 0L
    kept_start <- TRUE
  }
  list(layers = layers, head = head, sizes = sizes, task_code = task_code, history = history,
       best_epoch = best_epoch, val_loss = val_loss, kept_start = kept_start, tve_weights = tve_w)
}

# Adaptive group-lasso weights 1 / ||theta_j||^gamma of the time-varying
# edges of each covariate in an unpenalized linear fit (floored to stay finite).
fp_adaptive_weights <- function(layer, gamma) {
  C <- layer$coef
  g <- vapply(seq_len(dim(C)[3]), function(i) sqrt(sum(C[-1, , i]^2)), numeric(1))
  1 / pmax(g, 1e-3)^gamma
}

fp_object <- function(prep, res, tr_idx, val_idx, scale, hidden, grid, k, settings,
                      warm_start, call, tuning = NULL, noise_scale = 0.1) {
  structure(list(
    layers = res$layers, head = res$head, sizes = res$sizes, task = "fpsurv",
    task_code = res$task_code, scale = scale, time_basis = prep$tb,
    knots = prep$tb$knots0, tve_knots = prep$tb$knotsK, tve.df = prep$tve.df,
    blueprint = prep$blueprint, grid = as.integer(grid), k = as.integer(k),
    warm_start = warm_start, linear = res$kept_start, history = res$history,
    train = list(x = prep$X[tr_idx, , drop = FALSE], y = prep$Y[tr_idx, , drop = FALSE],
                 x_val = prep$X[val_idx, , drop = FALSE], y_val = prep$Y[val_idx, , drop = FALSE]),
    surv = list(time = prep$time, status = prep$status, entry = prep$entry),
    index = list(train = tr_idx, val = val_idx), noise_scale = noise_scale,
    tve_weights = res$tve_weights,
    settings = settings, tuning = tuning, call = call
  ), class = c("fpkan", "kan"))
}

#' Tune an FP-KAN by cross-validation
#'
#' Chooses between proportional (`tve.df = 0`) and time-varying effects and
#' the smoothness penalty `smooth` by K-fold cross-validated log-likelihood,
#' then refits the chosen model on all rows for the median best number of
#' epochs over the folds. Every candidate starts at the linear
#' Royston-Parmar fit, and a large `smooth` shrinks every edge back to
#' linear, so the grid spans the Royston-Parmar model (proportional or with
#' linear time-varying effects) as well as the nonlinear FP-KAN, and the
#' data decide how far to move from it.
#'
#' @inheritParams fpkan
#' @param smooth Candidate smoothness penalties.
#' @param tve.df Candidate time-varying degrees of freedom (`0` for
#'   proportional effects).
#' @param tve.penalty Candidate time-varying group penalties (see
#'   [fpkan()]); only used with `tve.df > 0`.
#' @param folds Number of cross-validation folds.
#' @param ... Further arguments to [fpkan()] (training controls).
#' @return A fitted `fpkan` object; its `tuning` element holds the
#'   cross-validated deviance (per row) of every candidate.
#' @examples
#' \donttest{
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   fit <- tunefpkan(survival::Surv(time, status) ~ age + karno, survival::veteran,
#'                     smooth = c(0, 1), folds = 3, epochs = 50)
#'   fit$tuning
#' }
#' }
#' @export
tunefpkan <- function(formula, data, smooth = c(0, 1e-3, 1e-2, 1e-1, 1, 10), tve.df = c(0L, 2L),
                       tve.penalty = 0.03, df = 3L, scale = c("hazard", "odds", "normal"), hidden = integer(0),
                       folds = 5L, seed = 1L, ...) {
  call <- match.call()
  scale <- match.arg(scale)
  dots <- list(...)
  bad <- intersect(names(dots), c("validation", "warm_start", "smooth", "tve.df", "tve.penalty"))
  if (length(bad)) stop(sprintf("`%s` cannot be set in tunefpkan().", bad[1]), call. = FALSE)
  args <- utils::modifyList(as.list(formals(fpkan))[c("grid", "k", "epochs", "batch_size", "lr",
    "lambda", "mu1", "mu2", "grid_update", "grid_eps", "early_stopping", "patience",
    "min_delta", "min_epochs", "noise_scale", "threads", "verbose", "tve.adaptive")], dots)
  args$lr_schedule <- if (is.null(dots$lr_schedule)) "none" else dots$lr_schedule
  preps <- lapply(stats::setNames(as.list(tve.df), tve.df),
                  function(v) fp_prepare(formula, data, df, v, seed))
  n <- length(preps[[1]]$time)
  status <- preps[[1]]$status
  fold <- kan_with_seed(seed, {
    f <- integer(n)
    for (st in 0:1) {
      ix <- which(status == st)
      f[ix] <- sample(rep_len(seq_len(folds), length(ix)))
    }
    f
  })
  settings_for <- function(sm, tp, epochs = args$epochs, early = args$early_stopping) {
    fp_settings(epochs, args$batch_size, args$lr, args$lambda, args$mu1, args$mu2,
                args$grid_update, args$grid_eps, early, args$patience, args$min_delta,
                args$min_epochs, args$lr_schedule, seed, args$threads, args$verbose, sm, tp,
                args$tve.adaptive)
  }
  cand <- expand.grid(smooth = smooth, tve.penalty = tve.penalty, tve.df = as.integer(tve.df))
  cand <- cand[cand$tve.df > 0L | cand$tve.penalty == min(tve.penalty), , drop = FALSE]
  rownames(cand) <- NULL
  cand$cv_deviance <- NA_real_
  cand$epochs <- NA_integer_
  for (r in seq_len(nrow(cand))) {
    prep <- preps[[as.character(cand$tve.df[r])]]
    st <- settings_for(cand$smooth[r], cand$tve.penalty[r])
    loss <- numeric(folds); ep <- integer(folds)
    for (f in seq_len(folds)) {
      va <- which(fold == f)
      res <- fp_train(prep, which(fold != f), va, scale, hidden, args$grid, args$k, st,
                      TRUE, args$noise_scale, seed + f)
      loss[f] <- res$val_loss * length(va)
      ep[f] <- res$best_epoch
    }
    cand$cv_deviance[r] <- 2 * sum(loss) / n
    cand$epochs[r] <- as.integer(stats::median(ep))
  }
  best <- which.min(cand$cv_deviance)
  prep <- preps[[as.character(cand$tve.df[best])]]
  ep <- cand$epochs[best]
  all <- seq_len(n)
  st <- settings_for(cand$smooth[best], cand$tve.penalty[best], epochs = ep, early = FALSE)
  if (ep == 0L && length(hidden)) st$epochs <- 1L
  st$min_epochs <- min(st$min_epochs, st$epochs)
  res <- fp_train(prep, all, integer(0), scale, hidden, args$grid, args$k, st, TRUE,
                  args$noise_scale, seed)
  if (st$epochs == 0L) res$kept_start <- TRUE
  fp_object(prep, res, all, integer(0), scale, hidden, args$grid, args$k, st, TRUE, call,
            tuning = cand, noise_scale = args$noise_scale)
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
#' @param interval `"none"`, or `"confidence"` for pointwise bootstrap
#'   percentile intervals (needs [bootfpkan()] first).
#' @param level Confidence level of the intervals.
#' @param ... Unused.
#' @return An `n x length(times)` matrix, or a vector for `type = "risk"`.
#'   With `interval = "confidence"`, a list with elements `fit`, `lower` and
#'   `upper` of that shape.
#' @export
predict.fpkan <- function(object, newdata = NULL, times = NULL,
                          type = c("survival", "cumhaz", "hazard", "link", "risk"),
                          interval = c("none", "confidence"), level = 0.95, ...) {
  type <- match.arg(type)
  interval <- match.arg(interval)
  X <- kan_data_matrix(object, newdata)
  ev <- object$surv$time[object$surv$status == 1]
  if (type == "risk") {
    if (is.null(times)) times <- stats::median(ev)
    if (length(times) != 1L) stop("`type = \"risk\"` takes a single time.", call. = FALSE)
  }
  if (is.null(times)) times <- stats::quantile(ev, seq(0.05, 0.95, length.out = 20), names = FALSE)
  if (any(times <= 0)) stop("`times` must be positive.", call. = FALSE)
  out <- fp_predict_matrix(object, X, times, type)
  if (interval == "none") return(out)
  lim <- fp_boot_limits(object, function(o) fp_predict_matrix(o, X, times, type), level)
  shape <- function(v) {
    if (is.matrix(out)) v <- matrix(v, nrow(out), ncol(out), dimnames = dimnames(out))
    v
  }
  list(fit = out, lower = shape(lim$lower), upper = shape(lim$upper))
}

fp_predict_matrix <- function(object, X, times, type) {
  e <- fp_eta(object, X, times)
  if (type == "risk") return(e$eta[, 1])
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
#' @param interval `"none"`, or `"confidence"` for pointwise bootstrap
#'   percentile intervals (needs [bootfpkan()] first).
#' @param level Confidence level of the intervals.
#' @return A data frame with columns `value`, `time`, `effect` (surface) or
#'   `time`, `ame`, plus `lower` and `upper` with
#'   `interval = "confidence"`.
#' @export
kaneffect <- function(object, feature, times = NULL, values = NULL,
                      type = c("surface", "ame"), newdata = NULL,
                      interval = c("none", "confidence"), level = 0.95) {
  stopifnot(inherits(object, "fpkan"))
  type <- match.arg(type)
  interval <- match.arg(interval)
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
    f <- function(o) colMeans((fp_eta(o, Xp, times)$eta - fp_eta(o, Xm, times)$eta) / (2 * h)) / info$scale
    out <- data.frame(time = times, ame = f(object))
  } else {
    xs <- X[, col] * info$scale + info$center
    if (is.null(values)) values <- seq(min(xs), max(xs), length.out = 25)
    ref <- stats::median(xs)
    Zs <- lapply(c(ref, values), function(v) {
      Z <- X
      Z[, col] <- (v - info$center) / info$scale
      Z
    })
    f <- function(o) {
      pd <- vapply(Zs, function(Z) colMeans(fp_eta(o, Z, times)$eta), numeric(length(times)))
      pd <- matrix(pd, length(times))
      as.vector(t(pd[, -1, drop = FALSE] - pd[, 1]))
    }
    out <- data.frame(value = rep(values, times = length(times)),
                      time = rep(times, each = length(values)),
                      effect = f(object))
  }
  if (interval == "confidence") {
    lim <- fp_boot_limits(object, f, level)
    out$lower <- lim$lower
    out$upper <- lim$upper
  }
  out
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
  if (x$settings$smooth > 0) cat(sprintf("  smooth:  %g\n", x$settings$smooth))
  if (isTRUE(x$settings$tve > 0)) cat(sprintf("  tve pen: %g%s\n", x$settings$tve,
    if (isTRUE(x$settings$tve_adaptive > 0)) sprintf(" (adaptive, gamma %g)", x$settings$tve_adaptive) else ""))
  if (!is.null(x$boot)) cat(sprintf("  boot:    %d replicates\n", length(x$boot$fits)))
  if (isTRUE(x$linear) && nrow(x$history)) cat("  fit:     kept the linear Royston-Parmar start (no epoch improved on it)\n")
  h <- x$history
  if (!nrow(h)) {
    cat("  fit:     linear Royston-Parmar (no training epochs kept)\n")
  } else if (all(is.na(h$val_loss))) {
    cat(sprintf("  epochs:  %d, final train loss %.5g\n", nrow(h), h$train_loss[nrow(h)]))
  } else {
    b <- h[which.min(h$val_loss), ]
    cat(sprintf("  epochs:  %d, best val loss %.5g (stage %d, epoch %d)\n", nrow(h), b$val_loss, b$stage, b$epoch))
  }
  invisible(x)
}
