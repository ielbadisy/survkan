#' Fit a Kolmogorov-Arnold network
#'
#' Fits a Kolmogorov-Arnold network (KAN; Liu et al., 2024) for tabular
#' regression, binary or multiclass classification, or survival analysis.
#' Every edge of the network carries its own learnable univariate function
#' \deqn{\phi(x) = w_b \, \mathrm{silu}(x) + w_s \sum_b c_b B_b(x),}
#' where \eqn{B_b} are degree-`k` B-splines on an adaptive grid of `grid`
#' intervals, and every node sums its incoming edges. Training, grid updates
#' and regularization run in native C++.
#'
#' @param x Predictor data.frame or matrix (`x`/`y` interface).
#' @param y Outcome: numeric for regression, a factor/character (2 levels
#'   for binary, 3+ for multiclass) for classification, or, for survival, a
#'   [survival::Surv()] object or a two-column `(time, event)` matrix.
#' @param formula,data Formula interface, e.g. `y ~ .` or
#'   `survival::Surv(time, status) ~ .`, as an alternative to `x`/`y`. A
#'   formula may also be passed as the first positional argument.
#' @param task `"auto"` (inferred from `y`), `"regression"`, `"binary"`,
#'   `"multiclass"` or `"survival"`.
#' @param hidden Integer vector of hidden layer widths. `integer(0)` gives
#'   a single KAN layer (an additive model of univariate splines).
#' @param grid Number of spline grid intervals. A vector, e.g.
#'   `c(5, 10, 20)`, trains in stages and extends the grid between stages by
#'   least-squares refitting (grid extension).
#' @param k Spline degree (0 to 8; 3 is cubic).
#' @param epochs Maximum number of epochs per grid stage.
#' @param batch_size Mini-batch size. Values larger than the training set
#'   give full-batch training.
#' @param lr Adam learning rate.
#' @param lambda Overall strength of the sparsity penalty (0 disables it).
#' @param mu1,mu2 Relative weights of the L1 and entropy parts of the
#'   penalty.
#' @param grid_update Number of initial epochs (per stage) at the start of
#'   which every grid is re-placed on the current layer inputs.
#' @param grid_eps Mixing weight between a uniform grid (1) and a
#'   sample-quantile grid (0).
#' @param validation Fraction held out for early stopping (0 disables).
#' @param early_stopping Logical; stop when validation loss stops improving
#'   and restore the best parameters.
#' @param patience,min_delta Early-stopping patience (epochs) and minimal
#'   improvement.
#' @param min_epochs Minimum epochs before early stopping can trigger.
#'   Defaults to `min(20, epochs)`.
#' @param lr_schedule `"none"`, `"cosine"` or `"step"`.
#' @param noise_scale Standard deviation of the initial spline
#'   coefficients.
#' @param seed Integer seed. The caller's random number stream is left
#'   untouched.
#' @param threads Number of OpenMP threads used by the engine.
#' @param verbose Logical; print losses every 10 epochs.
#'
#' @details
#' The network has shape `c(p, hidden, q)` where `p` is the number of
#' encoded predictors (numeric predictors are standardized, factors are
#' one-hot encoded) and `q` is 1 for regression, binary and survival
#' outcomes and the number of classes for multiclass outcomes. Losses are
#' half mean squared error (on a standardized outcome), binary
#' cross-entropy, categorical cross-entropy, and the batch-wise Breslow Cox
#' partial likelihood.
#'
#' Following the paper, each activation is initialized with small random
#' spline coefficients, `ws = 1 / sqrt(p)` and a uniform `wb`. The grid of
#' every input node is re-placed on its current inputs for the first
#' `grid_update` epochs; each re-placement refits every outgoing spline so
#' the function is preserved. With `lambda > 0`, training adds the penalty
#' \eqn{\lambda \sum_l (\mu_1 |\Phi_l|_1 + \mu_2 S(\Phi_l))} of eq. 2.20,
#' which drives unimportant edges to zero so that [kan_prune()] can remove
#' them.
#'
#' Because B-splines have local support, only `k + 1` basis functions are
#' evaluated per input and sample. A training step costs
#' `O(n * sum(width_l * width_{l+1}) * (k + 1))`, whatever the grid size.
#'
#' @references Liu, Z., Wang, Y., Vaidya, S., Ruehle, F., Halverson, J.,
#'   Soljacic, M., Hou, T. Y. and Tegmark, M. (2024). KAN:
#'   Kolmogorov-Arnold Networks. arXiv:2404.19756.
#'
#' @return An object of class `kan`.
#' @examples
#' set.seed(1)
#' n <- 400
#' df <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1))
#' df$y <- exp(sin(pi * df$x1) + df$x2^2) + rnorm(n, sd = 0.05)
#' fit <- kan(y ~ ., df, hidden = 2, epochs = 60)
#' fit
#' plot(fit)
#' @export
kan <- function(x = NULL, y = NULL, formula = NULL, data = NULL,
                task = c("auto", "regression", "binary", "multiclass", "survival"),
                hidden = 5L, grid = 5L, k = 3L, epochs = 200L, batch_size = 128L,
                lr = 0.01, lambda = 0, mu1 = 1, mu2 = 1, grid_update = 10L,
                grid_eps = 0.02, validation = 0.2, early_stopping = TRUE,
                patience = 20L, min_delta = 1e-6, min_epochs = NULL,
                lr_schedule = c("none", "cosine", "step"), noise_scale = 0.1,
                seed = 1L, threads = 1L, verbose = FALSE) {
  call <- match.call()
  task <- match.arg(task)
  lr_schedule <- match.arg(lr_schedule)
  if (inherits(x, "formula")) {
    formula <- x
    if (is.null(data) && !is.null(y)) data <- y
    x <- NULL
    y <- NULL
  }
  if (!is.null(formula)) {
    if (is.null(data)) stop("`data` is required with `formula`.", call. = FALSE)
    mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
    y <- stats::model.response(mf)
    terms <- attr(mf, "terms")
    x <- mf[, attr(terms, "term.labels"), drop = FALSE]
    if (length(attr(terms, "term.labels")) == 0L) stop("The formula has no predictors.", call. = FALSE)
  }
  if (is.null(x) || is.null(y)) stop("Supply either `x` and `y` or `formula` and `data`.", call. = FALSE)
  n <- kan_n_obs(y)
  if (NROW(x) != n) stop("`x` and `y` have different numbers of rows.", call. = FALSE)

  hidden <- as.integer(hidden)
  grid <- as.integer(grid)
  k <- as.integer(k)
  if (any(hidden < 1L)) stop("`hidden` widths must be positive.", call. = FALSE)
  if (length(grid) < 1L || any(grid < 1L)) stop("`grid` must contain positive integers.", call. = FALSE)
  if (k < 0L || k > 8L) stop("`k` must be between 0 and 8.", call. = FALSE)
  if (validation < 0 || validation >= 1) stop("`validation` must be in [0, 1).", call. = FALSE)
  if (lambda < 0) stop("`lambda` must be non-negative.", call. = FALSE)
  if (is.null(min_epochs)) min_epochs <- min(20L, as.integer(epochs))

  # --- outcome ------------------------------------------------------------
  if (task == "auto") {
    task <- if (inherits(y, "Surv")) "survival"
      else if (is.factor(y) || is.character(y) || is.logical(y)) {
        if (length(unique(stats::na.omit(y))) <= 2L) "binary" else "multiclass"
      } else if (is.matrix(y) && ncol(y) == 2L) "survival"
      else "regression"
  }
  levels <- NULL
  y_center <- 0
  y_scale <- 1
  if (task == "regression") {
    yv <- as.numeric(y)
    y_center <- mean(yv, na.rm = TRUE)
    y_scale <- stats::sd(yv, na.rm = TRUE)
    if (!is.finite(y_scale) || y_scale == 0) y_scale <- 1
    Y <- matrix((yv - y_center) / y_scale, ncol = 1L)
    n_out <- 1L
  } else if (task %in% c("binary", "multiclass")) {
    yf <- factor(y)
    levels <- levels(yf)
    if (task == "binary" && length(levels) != 2L) stop("Binary outcomes need exactly two levels.", call. = FALSE)
    if (task == "multiclass" && length(levels) < 3L) stop("Multiclass outcomes need at least three levels.", call. = FALSE)
    if (task == "binary") {
      Y <- matrix(as.numeric(yf == levels[2]), ncol = 1L)
      n_out <- 1L
    } else {
      Y <- matrix(0, n, length(levels))
      Y[cbind(seq_len(n), as.integer(yf))] <- 1
      n_out <- length(levels)
    }
  } else {
    Y <- kan_as_time_event(y)
    n_out <- 1L
  }
  keep <- stats::complete.cases(Y)
  if (!all(keep)) {
    x <- x[keep, , drop = FALSE]
    Y <- Y[keep, , drop = FALSE]
    n <- nrow(Y)
  }

  # --- predictors ---------------------------------------------------------
  blueprint <- kan_train_blueprint(x)
  X <- kan_apply_blueprint(blueprint, x)
  sizes <- c(ncol(X), hidden, n_out)

  # --- split --------------------------------------------------------------
  val_idx <- integer(0)
  if (validation > 0) {
    n_val <- max(1L, floor(n * validation))
    val_idx <- kan_with_seed(seed, sample.int(n, n_val))
  }
  tr_idx <- setdiff(seq_len(n), val_idx)
  Xtr <- X[tr_idx, , drop = FALSE]
  Ytr <- Y[tr_idx, , drop = FALSE]
  Xva <- X[val_idx, , drop = FALSE]
  Yva <- Y[val_idx, , drop = FALSE]

  # --- train (one stage per grid size) ------------------------------------
  layers <- kan_init_cpp(sizes, grid[1], k, noise_scale, -2, 2, seed)
  history <- list()
  settings <- list(epochs = as.integer(epochs), batch_size = as.integer(batch_size), lr = lr,
                   lambda = lambda, mu1 = mu1, mu2 = mu2, grid_update = as.integer(grid_update),
                   grid_eps = grid_eps, early_stopping = early_stopping, patience = as.integer(patience),
                   min_delta = min_delta, min_epochs = as.integer(min_epochs),
                   lr_schedule = lr_schedule, seed = seed, threads = as.integer(threads),
                   verbose = verbose)
  task_code <- kan_task_code(task)
  for (s in seq_along(grid)) {
    if (s > 1L) layers <- kan_regrid_cpp(layers, Xtr, grid[s], grid_eps, threads)
    res <- kan_run_training(layers, Xtr, Ytr, Xva, Yva, task_code, settings, seed + s - 1L)
    layers <- res$layers
    history[[s]] <- data.frame(stage = s, grid = grid[s], epoch = seq_along(res$train_loss),
                               train_loss = res$train_loss,
                               val_loss = if (length(res$val_loss)) res$val_loss else NA_real_)
  }

  fit <- structure(list(
    layers = layers, sizes = sizes, task = task, task_code = task_code,
    levels = levels, y_center = y_center, y_scale = y_scale,
    blueprint = blueprint, grid = grid, k = k,
    history = do.call(rbind, history),
    train = list(x = Xtr, y = Ytr, x_val = Xva, y_val = Yva),
    settings = settings, call = call
  ), class = "kan")
  kan_finalize(fit)
}

kan_run_training <- function(layers, Xtr, Ytr, Xva, Yva, task_code, settings, seed,
                             head = numeric(0)) {
  kan_train_cpp(layers, Xtr, Ytr, Xva, Yva, task_code,
                settings$epochs, settings$batch_size, settings$lr,
                settings$lambda, settings$mu1, settings$mu2,
                settings$grid_update, settings$grid_eps,
                isTRUE(settings$early_stopping) && nrow(Xva) > 0L,
                settings$patience, settings$min_delta, settings$min_epochs,
                settings$lr_schedule, seed, settings$verbose, settings$threads, head,
                if (is.null(settings$smooth)) 0 else settings$smooth)
}

# Recomputes quantities that depend on the fitted layers (baseline hazard).
kan_finalize <- function(fit) {
  if (fit$task == "survival") {
    lp <- kan_forward_cpp(fit$layers, fit$train$x, fit$settings$threads)[, 1]
    fit$baseline <- kan_breslow(fit$train$y[, 1], fit$train$y[, 2], lp)
  }
  fit
}

#' Continue training a fitted KAN
#'
#' Resumes training from the current parameters on the stored training
#' data, optionally after changing the grid size (grid extension) or the
#' regularization strength. Useful after [kan_prune()].
#'
#' @param object A fitted `kan` object.
#' @param epochs Number of additional epochs.
#' @param grid Optional new grid size; the splines are refit onto the new
#'   grid before training.
#' @param ... Other training settings to override (for example `lr`,
#'   `lambda`, `grid_update`, `batch_size`).
#' @return The updated `kan` object.
#' @export
kan_continue <- function(object, epochs = 100L, grid = NULL, ...) {
  stopifnot(inherits(object, "kan"))
  settings <- object$settings
  overrides <- list(...)
  unknown <- setdiff(names(overrides), names(settings))
  if (length(unknown)) stop(sprintf("Unknown setting(s): %s.", paste(unknown, collapse = ", ")), call. = FALSE)
  settings[names(overrides)] <- overrides
  settings$epochs <- as.integer(epochs)
  settings$min_epochs <- min(settings$min_epochs, settings$epochs)
  tr <- object$train
  layers <- object$layers
  if (!is.null(grid)) {
    layers <- kan_regrid_cpp(layers, tr$x, as.integer(grid), settings$grid_eps, settings$threads)
    object$grid <- c(object$grid, as.integer(grid))
  }
  stage <- max(object$history$stage) + 1L
  res <- kan_run_training(layers, tr$x, tr$y, tr$x_val, tr$y_val, object$task_code, settings,
                          settings$seed + stage, if (is.null(object$head)) numeric(0) else object$head)
  object$layers <- res$layers
  if (!is.null(object$head)) object$head[] <- res$head
  object$history <- rbind(object$history, data.frame(
    stage = stage, grid = object$grid[length(object$grid)], epoch = seq_along(res$train_loss),
    train_loss = res$train_loss,
    val_loss = if (length(res$val_loss)) res$val_loss else NA_real_))
  kan_finalize(object)
}

#' @export
print.kan <- function(x, ...) {
  cat("Kolmogorov-Arnold network\n")
  cat(sprintf("  task:    %s\n", x$task))
  cat(sprintf("  shape:   [%s]\n", paste(x$sizes, collapse = ", ")))
  cat(sprintf("  grid:    %s (spline degree %d)\n", paste(x$grid, collapse = " -> "), x$k))
  n_par <- sum(vapply(x$layers, function(l) length(l$coef) + length(l$wb) + length(l$ws) + length(l$bias), numeric(1)))
  cat(sprintf("  params:  %d\n", as.integer(n_par)))
  h <- x$history
  last <- h[nrow(h), ]
  if (all(is.na(h$val_loss))) {
    cat(sprintf("  epochs:  %d, final train loss %.5g\n", nrow(h), last$train_loss))
  } else {
    best <- h[which.min(h$val_loss), ]
    cat(sprintf("  epochs:  %d, best val loss %.5g (stage %d, epoch %d)\n",
                nrow(h), best$val_loss, best$stage, best$epoch))
  }
  invisible(x)
}
