knots_uniform <- function(G, k, lo = -1, hi = 1) {
  h <- (hi - lo) / G
  lo + (seq_len(G + 2 * k + 1) - 1 - k) * h
}

test_that("B-spline basis is a partition of unity with correct derivatives", {
  for (k in 0:4) {
    t <- knots_uniform(6, k)
    x <- seq(-0.999, 0.999, length.out = 301)
    b <- kan_bspline_cpp(t, k, x)
    expect_equal(rowSums(b$basis), rep(1, length(x)), tolerance = 1e-10)
    expect_true(all(b$basis >= -1e-14))
    if (k >= 1) {
      # derivatives of low-degree splines jump at knots; compare off-knot
      x <- x[apply(abs(outer(x, t, "-")), 1, min) > 1e-4]
      b <- kan_bspline_cpp(t, k, x)
      eps <- 1e-6
      num <- (kan_bspline_cpp(t, k, x + eps)$basis - kan_bspline_cpp(t, k, x - eps)$basis) / (2 * eps)
      expect_equal(b$deriv, num, tolerance = 1e-5)
    }
  }
})

test_that("B-spline basis matches splines::splineDesign", {
  skip_if_not_installed("splines")
  t <- sort(c(-1.3, -1.1, -1, -0.4, 0.1, 0.2, 0.9, 1, 1.2, 1.5))
  x <- seq(-0.99, 0.99, length.out = 50)
  ours <- kan_bspline_cpp(t, 3, x)$basis
  ref <- splines::splineDesign(t, x, ord = 4, outer.ok = TRUE)
  expect_equal(ours, ref, tolerance = 1e-10, ignore_attr = TRUE)
})

flat_params <- function(layers) {
  unlist(lapply(layers, function(l) c(l$coef, l$wb, l$ws, l$bias)))
}

set_flat <- function(layers, theta) {
  pos <- 0
  for (a in seq_along(layers)) {
    for (nm in c("coef", "wb", "ws", "bias")) {
      len <- length(layers[[a]][[nm]])
      layers[[a]][[nm]][] <- theta[pos + seq_len(len)]
      pos <- pos + len
    }
  }
  layers
}

flat_grad <- function(g) unlist(lapply(g, function(l) c(l$coef, l$wb, l$ws, l$bias)))

grad_check <- function(task, Y, lam = 0, sizes = c(3, 4, ncol(Y)), n = 25) {
  set.seed(2)
  X <- matrix(rnorm(n * sizes[1]), n)
  layers <- kan_init_cpp(sizes, 5L, 3L, 0.3, -2, 2, 11)
  layers <- kan_regrid_cpp(layers, X, 5L, 0.3, 1L)
  analytic <- kan_loss_grad_cpp(layers, X, Y, task, lam, 1, 1, 1L)
  theta <- flat_params(layers)
  loss_at <- function(th) kan_loss_grad_cpp(set_flat(layers, th), X, Y, task, lam, 1, 1, 1L)$loss
  eps <- 1e-6
  idx <- seq(1, length(theta), length.out = min(60, length(theta)))
  idx <- unique(round(idx))
  num <- vapply(idx, function(p) {
    tp <- theta; tm <- theta
    tp[p] <- tp[p] + eps; tm[p] <- tm[p] - eps
    (loss_at(tp) - loss_at(tm)) / (2 * eps)
  }, numeric(1))
  list(analytic = flat_grad(analytic$grad)[idx], numeric = num)
}

test_that("analytic gradients match finite differences for every task", {
  n <- 25
  set.seed(3)
  reg <- grad_check(0L, matrix(rnorm(n), n))
  expect_equal(reg$analytic, reg$numeric, tolerance = 1e-5)
  bin <- grad_check(1L, matrix(rbinom(n, 1, 0.5), n))
  expect_equal(bin$analytic, bin$numeric, tolerance = 1e-5)
  cls <- sample(1:3, n, replace = TRUE)
  Ym <- matrix(0, n, 3); Ym[cbind(1:n, cls)] <- 1
  mc <- grad_check(2L, Ym)
  expect_equal(mc$analytic, mc$numeric, tolerance = 1e-5)
  surv <- grad_check(3L, cbind(rexp(n), rbinom(n, 1, 0.7)), sizes = c(3, 4, 1))
  expect_equal(surv$analytic, surv$numeric, tolerance = 1e-5)
})

test_that("gradients of the sparsity penalty match finite differences", {
  n <- 25
  set.seed(4)
  g <- grad_check(0L, matrix(rnorm(n), n), lam = 0.05)
  expect_equal(g$analytic, g$numeric, tolerance = 1e-4)
})

test_that("threads do not change results", {
  set.seed(5)
  layers <- kan_init_cpp(c(4, 6, 2), 7L, 3L, 0.2, -2, 2, 3)
  X <- matrix(rnorm(200 * 4), 200)
  Y <- matrix(rnorm(400), 200)
  a <- kan_loss_grad_cpp(layers, X, Y, 0L, 0.01, 1, 1, 1L)
  b <- kan_loss_grad_cpp(layers, X, Y, 0L, 0.01, 1, 1, 4L)
  expect_equal(a$loss, b$loss, tolerance = 1e-12)
  expect_equal(flat_grad(a$grad), flat_grad(b$grad), tolerance = 1e-12)
})

test_that("grid extension preserves the fitted function", {
  set.seed(6)
  X <- matrix(runif(500 * 2, -1, 1), 500)
  layers <- kan_init_cpp(c(2, 3, 1), 5L, 3L, 0.5, -2, 2, 1)
  layers <- kan_regrid_cpp(layers, X, 5L, 0.02, 1L)
  before <- kan_forward_cpp(layers, X, 1L)
  finer <- kan_regrid_cpp(layers, X, 20L, 0.02, 1L)
  after <- kan_forward_cpp(finer, X, 1L)
  expect_equal(dim(finer[[1]]$coef), c(3L, 23L, 2L))
  expect_lt(max(abs(before - after)), 1e-2 * max(abs(before)))
})
