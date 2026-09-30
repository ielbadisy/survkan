fp_sim <- function(n = 400, seed = 1) {
  set.seed(seed)
  x1 <- runif(n, -1, 1); x2 <- runif(n, -1, 1)
  u <- -log(runif(n))
  t <- exp((log(u) - sin(pi * x1) + x2 - 1.5 * log(0.1)) / (1.5 + x2))
  cens <- runif(n, 0, stats::quantile(t, 0.9))
  data.frame(time = pmin(t, cens), status = as.integer(t <= cens), x1 = x1, x2 = x2)
}

# Linear-edge layer: each spline holds theta * (Greville abscissae), which
# B-splines reproduce exactly as theta * x.
fp_linear_layer <- function(X, theta, G = 5L, k = 3L) {
  L <- kan_init_cpp(c(ncol(X), nrow(theta)), G, k, 0, -1, 1, 1L)[[1]]
  for (i in seq_len(ncol(X))) {
    lo <- min(X[, i]) - 1; hi <- max(X[, i]) + 1; h <- (hi - lo) / G
    kn <- lo + (seq_len(G + 2 * k + 1) - 1 - k) * h
    L$knots[, i] <- kn
    xi <- vapply(seq_len(G + k), function(b) mean(kn[(b + 1):(b + k)]), 0)
    for (o in seq_len(nrow(theta))) L$coef[o, , i] <- theta[o, i] * xi
  }
  L$wb[] <- 0; L$ws[] <- 1; L$bias[] <- 0
  L
}

test_that("FP-KAN gradients match finite differences on every scale, with entry times", {
  d <- fp_sim(60)
  entry <- ifelse(seq_len(60) %% 3 == 0, d$time * 0.5, 0)
  X <- as.matrix(d[, c("x1", "x2")])
  ev <- log(d$time[d$status == 1])
  tb <- fp_time_basis(ev, fp_default_knots(ev, 3), fp_default_knots(ev, 2))
  Y <- fp_design(d$time, d$status, entry, rev(d$time), tb)
  for (task in 4:6) {
    layers <- kan_init_cpp(c(2L, 2L, 3L), 4L, 3L, 0.3, -2, 2, 3L)
    head <- fp_start_head(d$time, d$status, tb, c("hazard", "odds", "normal")[task - 3])
    g <- kan_loss_grad_cpp(layers, X, Y, task, 0, 1, 1, 1L, head)
    f <- function(L, h) kan_loss_grad_cpp(L, X, Y, task, 0, 1, 1, 1L, h)$loss
    e <- 1e-6
    for (i in seq_along(head)) {
      hp <- head; hm <- head; hp[i] <- hp[i] + e; hm[i] <- hm[i] - e
      expect_equal(g$grad_head[i], (f(layers, hp) - f(layers, hm)) / (2 * e), tolerance = 1e-5)
    }
    for (l in 1:2) for (nm in c("coef", "wb", "ws", "bias")) for (i in c(1L, length(layers[[l]][[nm]]))) {
      Lp <- layers; Lm <- layers
      Lp[[l]][[nm]][i] <- Lp[[l]][[nm]][i] + e; Lm[[l]][[nm]][i] <- Lm[[l]][[nm]][i] - e
      expect_equal(g$grad[[l]][[nm]][i], (f(Lp, head) - f(Lm, head)) / (2 * e), tolerance = 1e-5)
    }
  }
})

test_that("linear edges reproduce the Royston-Parmar likelihood exactly", {
  skip_if_not_installed("survival")
  skip_if_not_installed("rpsurv")
  d <- survival::veteran
  X <- as.matrix(d[, c("age", "karno")])
  for (sc in c("hazard", "odds", "normal")) {
    f <- rpsurv::rpsurv(survival::Surv(time, status) ~ age + karno, d, df = 3,
                        tve = c("age", "karno"), tve.df = 2, scale = sc)
    b <- stats::coef(f)
    theta <- rbind(b[c("age", "karno")], b[c("age:s(logt)1", "karno:s(logt)1")],
                   b[c("age:s(logt)2", "karno:s(logt)2")])
    layers <- list(fp_linear_layer(X, theta))
    expect_equal(kan_forward_cpp(layers, X, 1L), X %*% t(theta), tolerance = 1e-10, ignore_attr = TRUE)
    tb <- fp_time_basis(0, f$knots, f$tve_knots$age, orthogonal = FALSE)
    Y <- fp_design(d$time, d$status, rep(0, nrow(d)), d$time, tb)
    g <- kan_loss_grad_cpp(layers, X, Y, 4L + fp_scale_code(sc), 0, 1, 1, 1L, unname(b[1:4]))
    expect_equal(-nrow(d) * g$loss, f$loglik, tolerance = 1e-8)
    expect_lt(max(abs(g$grad_head)), 1e-3)
  }
})

test_that("orthonormal time bases span the raw spline space", {
  ev <- log(fp_sim(300)$time)
  k0 <- fp_default_knots(ev, 4); kK <- fp_default_knots(ev, 3)
  raw <- fp_time_bases(ev, fp_time_basis(ev, k0, kK, orthogonal = FALSE))
  orth <- fp_time_bases(ev, fp_time_basis(ev, k0, kK))
  expect_equal(crossprod(orth$B0) / length(ev), diag(ncol(orth$B0)), tolerance = 1e-8)
  res <- function(A, B) max(abs(stats::lm.fit(A, B)$residuals))
  expect_lt(res(orth$B0, raw$B0), 1e-8)
  expect_lt(res(cbind(1, orth$BK), raw$BK), 1e-8)
})

test_that("fpkan fits, predicts and recovers a time-varying effect", {
  skip_if_not_installed("survival")
  d <- fp_sim(1500)
  fit <- fpkan(survival::Surv(time, status) ~ x1 + x2, d, df = 3, tve.df = 2,
               epochs = 300, validation = 0, seed = 1)
  expect_s3_class(fit, "fpkan")
  expect_output(print(fit), "FP-KAN")
  S <- predict(fit, d[1:5, ], times = c(1, 5, 10))
  expect_equal(dim(S), c(5L, 3L))
  expect_true(all(S >= 0 & S <= 1))
  expect_true(all(apply(S, 1, function(s) all(diff(s) <= 1e-12))))
  h <- predict(fit, d[1:5, ], times = c(1, 5), type = "hazard")
  expect_true(all(h > 0))
  expect_length(predict(fit, d, type = "risk"), nrow(d))
  ame <- fpkan_effect(fit, "x2", times = c(1, exp(1), 8), type = "ame", newdata = d)$ame
  expect_equal(ame, log(c(1, exp(1), 8)) - 1, tolerance = 0.35)
  e <- fpkan_effect(fit, "x1", times = 2, values = c(-0.5, 0.5))
  expect_lt(e$effect[1], -0.4)
  expect_gt(e$effect[2], 0.4)
  expect_equal(kan_node_names(fit, 2L), c("f0", "tve1", "tve2"))
})

test_that("fpkan handles proportional models, other scales and left truncation", {
  skip_if_not_installed("survival")
  d <- fp_sim(500, seed = 3)
  d$start <- ifelse(seq_len(nrow(d)) %% 4 == 0, d$time * 0.3, 0)
  for (sc in c("hazard", "odds", "normal")) {
    fit <- fpkan(survival::Surv(start, time, status) ~ x1 + x2, d, tve.df = 0, scale = sc,
                 epochs = 50, seed = 2)
    expect_equal(fit$sizes, c(2L, 1L))
    expect_true(all(is.finite(fit$history$train_loss)))
    S <- predict(fit, d[1:3, ], times = c(2, 6))
    expect_true(all(S > 0 & S < 1))
  }
  more <- kan_continue(fit, epochs = 5)
  expect_equal(length(more$head), length(fit$head))
})
