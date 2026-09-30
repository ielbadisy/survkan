#' Bootstrap an FP-KAN for confidence intervals
#'
#' Refits the model on `B` nonparametric bootstrap resamples of its rows,
#' with the same settings, spline knots and covariate scaling as the
#' original fit. When the original fit held out a validation set for early
#' stopping, each replicate stops on its out-of-bag rows; a fit without one
#' (from [tunefpkan()]) is refit for its fixed number of epochs. The
#' replicates are stored in the object, and [predict.fpkan()] and
#' [kaneffect()] then return pointwise percentile intervals with
#' `interval = "confidence"`.
#'
#' The intervals reflect the sampling variability of the whole fitting
#' procedure, penalties and early stopping included, given the knots. As
#' for any penalized fit, they are centred on the smoothed estimate, so
#' they cover the smoothed rather than the true curve where the penalty
#' bites.
#'
#' @param object A fitted `fpkan` object.
#' @param B Number of bootstrap replicates.
#' @param seed Seed of the resampling.
#' @param cores Number of replicates fitted in parallel (forked processes,
#'   so `1` on Windows). Each replicate uses the object's `threads`.
#' @return `object` with a `boot` element holding the replicate fits.
#' @examples
#' \donttest{
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   fit <- fpkan(survival::Surv(time, status) ~ age + karno, survival::veteran,
#'                epochs = 50)
#'   fit <- bootfpkan(fit, B = 20)
#'   kaneffect(fit, "karno", type = "ame", interval = "confidence")
#' }
#' }
#' @export
bootfpkan <- function(object, B = 200L, seed = 1L, cores = 1L) {
  stopifnot(inherits(object, "fpkan"))
  B <- as.integer(B)
  if (B < 2L) stop("`B` must be at least 2.", call. = FALSE)
  prep <- fp_prep_from_object(object)
  n <- length(prep$time)
  hidden <- object$sizes[-c(1L, length(object$sizes))]
  use_val <- length(object$index$val) > 0L
  samples <- kan_with_seed(seed, lapply(seq_len(B), function(b) sample.int(n, n, replace = TRUE)))
  one <- function(b) {
    idx <- samples[[b]]
    val <- if (use_val) setdiff(seq_len(n), idx) else integer(0)
    res <- tryCatch(
      fp_train(prep, idx, val, object$scale, hidden, object$grid, object$k, object$settings,
               object$warm_start, object$noise_scale, object$settings$seed + b),
      error = function(e) NULL)
    if (is.null(res)) NULL else list(layers = res$layers, head = res$head)
  }
  cores <- if (.Platform$OS.type == "windows") 1L else max(1L, as.integer(cores))
  fits <- if (cores > 1L) parallel::mclapply(seq_len(B), one, mc.cores = cores) else
    lapply(seq_len(B), one)
  ok <- !vapply(fits, function(f) is.null(f) || inherits(f, "try-error"), logical(1))
  if (sum(ok) < 2L) stop("Fewer than two bootstrap replicates could be fitted.", call. = FALSE)
  if (!all(ok)) warning(sprintf("%d of %d bootstrap replicates failed and were dropped.",
                                sum(!ok), B), call. = FALSE)
  object$boot <- list(fits = fits[ok], B = B, seed = seed)
  object
}

# Rebuilds the fitting inputs of an fpkan object, rows in their original order.
fp_prep_from_object <- function(object) {
  ord <- order(c(object$index$train, object$index$val))
  X <- rbind(object$train$x, object$train$x_val)[ord, , drop = FALSE]
  Y <- rbind(object$train$y, object$train$y_val)[ord, , drop = FALSE]
  list(X = X, Y = Y, blueprint = object$blueprint, tb = object$time_basis,
       tve.df = object$tve.df, K = object$sizes[length(object$sizes)] - 1L,
       time = object$surv$time, status = object$surv$status, entry = object$surv$entry)
}

# Applies f to every bootstrap replicate of object and returns pointwise
# percentile limits, shaped like f(object).
fp_boot_limits <- function(object, f, level) {
  if (is.null(object$boot)) stop("No bootstrap replicates: run `bootfpkan()` first.", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || level <= 0 || level >= 1)
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  reps <- lapply(object$boot$fits, function(r) {
    object$layers <- r$layers
    object$head <- r$head
    as.vector(f(object))
  })
  M <- do.call(cbind, reps)
  a <- (1 - level) / 2
  q <- apply(M, 1, stats::quantile, probs = c(a, 1 - a), names = FALSE, na.rm = TRUE)
  list(lower = q[1, ], upper = q[2, ])
}
