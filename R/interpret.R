# Node labels for the inputs of layer `l` (1-based).
kan_node_names <- function(object, l) {
  if (l == 1L) return(object$blueprint$columns)
  if (l > length(object$layers)) {
    if (object$task == "multiclass") return(object$levels)
    if (object$task == "fpsurv") return(c("f0", if (length(object$tve_knots)) paste0("tve", seq_len(length(object$tve_knots) - 1L))))
    return("output")
  }
  paste0("h", l - 1L, ".", seq_len(object$sizes[l]))
}

kan_data_matrix <- function(object, newdata) {
  if (is.null(newdata)) object$train$x else kan_apply_blueprint(object$blueprint, newdata)
}

#' Edge magnitudes of a fitted KAN
#'
#' Computes \eqn{|\phi_{l,j,i}|_1}, the mean absolute value of every edge
#' function over the data (eq. 2.17 of Liu et al., 2024). These drive
#' pruning, feature importance and the transparency of edges in
#' [plot.kan()].
#'
#' @param object A fitted `kan` object.
#' @param newdata Data to evaluate on; defaults to the training data.
#' @return A list with one `nout x nin` matrix per layer.
#' @export
kan_edge_scale <- function(object, newdata = NULL) {
  X <- kan_data_matrix(object, newdata)
  A <- kan_edge_scale_cpp(object$layers, X, object$settings$threads)
  for (l in seq_along(A)) dimnames(A[[l]]) <- list(kan_node_names(object, l + 1L), kan_node_names(object, l))
  A
}

#' Learned edge functions
#'
#' Evaluates every univariate edge function of one layer on a grid spanning
#' the range of that layer's inputs on the training data. For the first
#' layer, `x_original` is on the scale of the original predictor.
#'
#' @param object A fitted `kan` object.
#' @param layer Layer index (1 = the edges leaving the predictors).
#' @param n_points Number of grid points per edge.
#' @return A data.frame with columns `layer`, `input`, `output`, `x`,
#'   `x_original`, `phi` and `scale` (the edge magnitude).
#' @export
kan_edges <- function(object, layer = 1L, n_points = 101L) {
  layer <- as.integer(layer)
  if (layer < 1L || layer > length(object$layers)) stop("`layer` is out of range.", call. = FALSE)
  acts <- kan_activations_cpp(object$layers, object$train$x, object$settings$threads)
  Ain <- acts[[layer]]
  rng <- apply(Ain, 2, range)
  xgrid <- vapply(seq_len(ncol(Ain)), function(i) seq(rng[1, i], rng[2, i], length.out = n_points),
                  numeric(n_points))
  xgrid <- matrix(xgrid, nrow = n_points)
  vals <- kan_edge_values_cpp(object$layers[[layer]], xgrid)
  scale <- kan_edge_scale(object)[[layer]]
  in_names <- kan_node_names(object, layer)
  out_names <- kan_node_names(object, layer + 1L)
  rows <- vector("list", length(in_names) * length(out_names))
  r <- 0L
  for (i in seq_along(in_names)) {
    xo <- if (layer == 1L) kan_unscale_column(object$blueprint, i, xgrid[, i]) else xgrid[, i]
    for (j in seq_along(out_names)) {
      r <- r + 1L
      rows[[r]] <- data.frame(layer = layer, input = in_names[i], output = out_names[j],
                              x = xgrid[, i], x_original = xo, phi = vals[, j, i],
                              scale = scale[j, i])
    }
  }
  do.call(rbind, rows)
}

#' Plot the learned edge functions of a KAN
#'
#' Draws one panel per input node of a layer, with one curve per outgoing
#' edge. Curve opacity is \eqn{\tanh(3 A / \max A)} of the edge magnitude,
#' as in Liu et al. (2024), so edges that contribute little fade out.
#'
#' @param x A fitted `kan` object.
#' @param layer Layer index (1 = the edges leaving the predictors).
#' @param max_panels Maximum number of input nodes shown (the most
#'   important ones).
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.kan <- function(x, layer = 1L, max_panels = 12L, ...) {
  ed <- kan_edges(x, layer)
  inputs <- unique(ed$input)
  score <- tapply(ed$scale, ed$input, max)[inputs]
  inputs <- inputs[order(-score)][seq_len(min(length(inputs), max_panels))]
  amax <- max(ed$scale)
  outputs <- unique(ed$output)
  cols <- grDevices::hcl.colors(max(length(outputs), 2L), "Dark 3")[seq_along(outputs)]
  nc <- ceiling(sqrt(length(inputs)))
  nr <- ceiling(length(inputs) / nc)
  op <- graphics::par(mfrow = c(nr, nc), mar = c(4, 4, 2, 1))
  on.exit(graphics::par(op))
  for (nm in inputs) {
    d <- ed[ed$input == nm, ]
    graphics::plot(range(d$x_original), range(d$phi), type = "n", xlab = nm,
                   ylab = expression(phi(x)), main = nm, ...)
    for (j in seq_along(outputs)) {
      dj <- d[d$output == outputs[j], ]
      alpha <- if (amax > 0) tanh(3 * dj$scale[1] / amax) else 1
      graphics::lines(dj$x_original, dj$phi, lwd = 2,
                      col = grDevices::adjustcolor(cols[j], alpha.f = max(alpha, 0.05)))
    }
  }
  invisible(x)
}

#' Feature importance of a KAN
#'
#' Propagates edge magnitudes from the output back to the inputs: the
#' score of a node is the sum over its outgoing edges of the edge magnitude,
#' relative to the spread of the receiving node, times the receiving node's
#' score (output nodes score 1). Scores of one-hot columns are summed per
#' original predictor.
#'
#' @param object A fitted `kan` object.
#' @param newdata Data to evaluate on; defaults to the training data.
#' @return A data.frame of predictors and importance scores (normalized to
#'   sum to 1), sorted in decreasing order.
#' @export
kan_importance <- function(object, newdata = NULL) {
  X <- kan_data_matrix(object, newdata)
  A <- kan_edge_scale_cpp(object$layers, X, object$settings$threads)
  acts <- kan_activations_cpp(object$layers, X, object$settings$threads)
  L <- length(A)
  s <- rep(1, object$sizes[L + 1L])
  for (l in L:1) {
    sd_out <- apply(acts[[l + 1L]], 2, stats::sd)
    E <- A[[l]] * ((s / (sd_out + 1e-4)))
    s <- colSums(E)
  }
  by_feature <- tapply(s, factor(object$blueprint$source, levels = object$blueprint$feature_names), sum)
  total <- sum(by_feature)
  imp <- if (total > 0) by_feature / total else by_feature
  out <- data.frame(feature = names(imp), importance = as.numeric(imp))
  out <- out[order(-out$importance), ]
  rownames(out) <- NULL
  out
}

#' Prune hidden nodes of a KAN
#'
#' Node pruning of Liu et al. (2024, eq. 2.21): a hidden node is kept only
#' if both its largest incoming and largest outgoing edge magnitudes exceed
#' `threshold`. Works best after training with `lambda > 0`. Follow with
#' [kan_continue()] to fine-tune the smaller network.
#'
#' @param object A fitted `kan` object.
#' @param threshold Magnitude threshold.
#' @return The pruned `kan` object.
#' @export
kan_prune <- function(object, threshold = 1e-2) {
  L <- length(object$layers)
  if (L < 2L) return(object)
  A <- kan_edge_scale_cpp(object$layers, object$train$x, object$settings$threads)
  layers <- object$layers
  kept <- vector("list", L - 1L)
  for (l in seq_len(L - 1L)) {
    incoming <- apply(A[[l]], 1, max)
    outgoing <- apply(A[[l + 1L]], 2, max)
    keep <- which(incoming > threshold & outgoing > threshold)
    if (length(keep) == 0L) keep <- which.max(pmin(incoming, outgoing))
    kept[[l]] <- keep
  }
  for (l in seq_len(L - 1L)) {
    keep <- kept[[l]]
    a <- layers[[l]]
    a$coef <- a$coef[keep, , , drop = FALSE]
    a$wb <- a$wb[keep, , drop = FALSE]
    a$ws <- a$ws[keep, , drop = FALSE]
    a$bias <- a$bias[keep]
    layers[[l]] <- a
    b <- layers[[l + 1L]]
    b$knots <- b$knots[, keep, drop = FALSE]
    b$coef <- b$coef[, , keep, drop = FALSE]
    b$wb <- b$wb[, keep, drop = FALSE]
    b$ws <- b$ws[, keep, drop = FALSE]
    layers[[l + 1L]] <- b
  }
  object$layers <- layers
  object$sizes <- c(object$sizes[1], vapply(kept, length, integer(1)), object$sizes[L + 1L])
  object$pruned <- kept
  kan_finalize(object)
}

kan_symbolic_library <- function() {
  list(
    x = function(z) z,
    `x^2` = function(z) z^2,
    `x^3` = function(z) z^3,
    exp = function(z) exp(z),
    sin = function(z) sin(z),
    tanh = function(z) tanh(z),
    sigmoid = function(z) 1 / (1 + exp(-z)),
    abs = function(z) abs(z),
    gaussian = function(z) exp(-z^2),
    log = function(z) { out <- rep(NA_real_, length(z)); ok <- z > 0; out[ok] <- log(z[ok]); out },
    sqrt = function(z) { out <- rep(NA_real_, length(z)); ok <- z >= 0; out[ok] <- sqrt(z[ok]); out },
    `1/x` = function(z) { out <- rep(NA_real_, length(z)); ok <- abs(z) > 1e-3; out[ok] <- 1 / z[ok]; out }
  )
}

# Best (a, b) on a grid for y ~ c f(a x + b) + d, by squared correlation.
kan_symbolic_fit <- function(x, y, f, a_grid, b_grid) {
  comb <- expand.grid(a = a_grid, b = b_grid)
  Z <- f(outer(x, comb$a) + rep(comb$b, each = length(x)))
  Z <- matrix(Z, nrow = length(x))
  ok <- colSums(!is.finite(Z)) == 0
  if (!any(ok)) return(NULL)
  Z <- Z[, ok, drop = FALSE]
  comb <- comb[ok, , drop = FALSE]
  zc <- sweep(Z, 2, colMeans(Z))
  yc <- y - mean(y)
  szz <- colSums(zc^2)
  szy <- colSums(zc * yc)
  r2 <- ifelse(szz > 1e-12, szy^2 / (szz * sum(yc^2)), 0)
  best <- which.max(r2)
  c_hat <- szy[best] / szz[best]
  list(a = comb$a[best], b = comb$b[best], c = c_hat,
       d = mean(y) - c_hat * mean(Z[, best]), r2 = r2[best])
}

#' Suggest symbolic formulas for edge functions
#'
#' For every edge of a layer, fits \eqn{y \approx c f(a x + b) + d} for each
#' candidate function \eqn{f} (grid search over `a`, `b` with two
#' refinement rounds, least squares for `c`, `d`), as in the
#' symbolification step of Liu et al. (2024). Reports the simplest candidate
#' whose \eqn{R^2} is within `tol` of the best one.
#'
#' @param object A fitted `kan` object.
#' @param layer Layer index.
#' @param candidates Names of candidate functions; defaults to all of
#'   `x`, `x^2`, `x^3`, `exp`, `sin`, `tanh`, `sigmoid`, `abs`,
#'   `gaussian`, `log`, `sqrt`, `1/x` (in order of preference).
#' @param min_scale Edges with magnitude below this are skipped.
#' @param tol \eqn{R^2} tolerance for preferring a simpler candidate.
#' @return A data.frame with one row per edge: the chosen function, its
#'   parameters, its \eqn{R^2} and a formula string (in the layer-input
#'   scale, i.e. standardized predictors for layer 1).
#' @export
kan_symbolic <- function(object, layer = 1L, candidates = NULL, min_scale = 1e-2, tol = 1e-3) {
  lib <- kan_symbolic_library()
  if (!is.null(candidates)) {
    bad <- setdiff(candidates, names(lib))
    if (length(bad)) stop(sprintf("Unknown candidate(s): %s.", paste(bad, collapse = ", ")), call. = FALSE)
    lib <- lib[candidates]
  }
  ed <- kan_edges(object, layer)
  keys <- unique(ed[, c("input", "output", "scale")])
  keys <- keys[keys$scale >= min_scale, , drop = FALSE]
  rows <- vector("list", nrow(keys))
  for (r in seq_len(nrow(keys))) {
    d <- ed[ed$input == keys$input[r] & ed$output == keys$output[r], ]
    fits <- lapply(names(lib), function(nm) {
      f <- lib[[nm]]
      if (nm == "x") return(kan_symbolic_fit(d$x, d$phi, f, 1, 0))
      best <- kan_symbolic_fit(d$x, d$phi, f, seq(-5, 5, by = 0.25), seq(-5, 5, by = 0.25))
      if (is.null(best)) return(NULL)
      step <- 0.25
      for (round in 1:2) {
        step <- step / 5
        ref <- kan_symbolic_fit(d$x, d$phi, f,
                                best$a + seq(-5, 5) * step, best$b + seq(-5, 5) * step)
        if (!is.null(ref) && ref$r2 >= best$r2) best <- ref
      }
      best
    })
    names(fits) <- names(lib)
    fits <- fits[!vapply(fits, is.null, logical(1))]
    r2 <- vapply(fits, function(f) f$r2, numeric(1))
    pick <- names(fits)[which(r2 >= max(r2) - tol)[1]]
    p <- fits[[pick]]
    inner <- if (pick == "x") "x" else sprintf("%s(%.3g*x%+.3g)", pick, p$a, p$b)
    if (pick == "x^2") inner <- sprintf("(%.3g*x%+.3g)^2", p$a, p$b)
    if (pick == "x^3") inner <- sprintf("(%.3g*x%+.3g)^3", p$a, p$b)
    if (pick == "1/x") inner <- sprintf("1/(%.3g*x%+.3g)", p$a, p$b)
    rows[[r]] <- data.frame(layer = layer, input = keys$input[r], output = keys$output[r],
                            scale = keys$scale[r], fun = pick, a = p$a, b = p$b, c = p$c, d = p$d,
                            r2 = p$r2, formula = sprintf("%.3g*%s%+.3g", p$c, inner, p$d))
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) return(data.frame())
  out[order(-out$scale), , drop = FALSE]
}
