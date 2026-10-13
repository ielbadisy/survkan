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
               tve.penalty = 0, epochs = 300, validation = 0, seed = 1)
  expect_s3_class(fit, "fpkan")
  expect_output(print(fit), "FP-KAN")
  S <- predict(fit, d[1:5, ], times = c(1, 5, 10))
  expect_equal(dim(S), c(5L, 3L))
  expect_true(all(S >= 0 & S <= 1))
  expect_true(all(apply(S, 1, function(s) all(diff(s) <= 1e-12))))
  h <- predict(fit, d[1:5, ], times = c(1, 5), type = "hazard")
  expect_true(all(h > 0))
  expect_length(predict(fit, d, type = "risk"), nrow(d))
  ame <- kaneffect(fit, "x2", times = c(1, exp(1), 8), type = "ame", newdata = d)$ame
  expect_equal(ame, log(c(1, exp(1), 8)) - 1, tolerance = 0.35)
  e <- kaneffect(fit, "x1", times = 2, values = c(-0.5, 0.5))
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
  more <- kancontinue(fit, epochs = 5)
  expect_equal(length(more$head), length(fit$head))
})

test_that("the smoothness penalty gradient matches finite differences", {
  set.seed(1)
  X <- matrix(runif(120, -1, 1), 40); Y <- cbind(rexp(40), rbinom(40, 1, 0.7))
  L <- kan_init_cpp(c(3L, 2L, 1L), 4L, 3L, 0.3, -2, 2, 3L)
  g <- kan_loss_grad_cpp(L, X, Y, 3L, 0, 1, 1, 1L, numeric(0), smooth = 0.7)
  f <- function(L) kan_loss_grad_cpp(L, X, Y, 3L, 0, 1, 1, 1L, numeric(0), smooth = 0.7)$loss
  expect_gt(g$reg, 0)
  for (l in 1:2) for (nm in c("coef", "wb", "ws")) for (i in unique(pmin(c(1L, 7L, 1e6L), length(L[[l]][[nm]])))) {
    Lp <- L; Lm <- L
    Lp[[l]][[nm]][i] <- Lp[[l]][[nm]][i] + 1e-6; Lm[[l]][[nm]][i] <- Lm[[l]][[nm]][i] - 1e-6
    expect_equal(g$grad[[l]][[nm]][i], (f(Lp) - f(Lm)) / 2e-6, tolerance = 1e-5)
  }
  # linear edges are in the null space of the penalty
  lin <- fp_linear_layer(X, matrix(c(0.5, -1, 2), 1))
  expect_equal(kan_loss_grad_cpp(list(lin), X, Y, 3L, 0, 1, 1, 1L, numeric(0), smooth = 5)$reg, 0)
})

test_that("the warm start is the Royston-Parmar maximum likelihood fit", {
  skip_if_not_installed("survival")
  skip_if_not_installed("rpsurv")
  d <- survival::veteran
  fit <- fpkan(survival::Surv(time, status) ~ age + karno + diagtime, d, df = 3, tve.df = 0,
               epochs = 0, validation = 0, early_stopping = FALSE)
  rp <- rpsurv::rpsurv(survival::Surv(time, status) ~ age + karno + diagtime, d, df = 3)
  ll <- -nrow(d) * fp_val_loss(fit$layers, fit$train$x, fit$train$y, fit$task_code, fit$head, 1L)
  expect_equal(ll, rp$loglik, tolerance = 1e-6)
  p <- predict(rp, d[1:4, ], times = c(30, 100))
  expect_equal(predict(fit, d[1:4, ], times = c(30, 100)),
               matrix(p$est, 4, 2, byrow = TRUE), tolerance = 1e-5, ignore_attr = TRUE)
})

test_that("the warm start contains the time-varying Royston-Parmar fit for any centering", {
  skip_if_not_installed("survival")
  skip_if_not_installed("rpsurv")
  d <- survival::veteran
  dc <- d
  dc$age <- d$age - mean(d$age)
  dc$karno <- d$karno - mean(d$karno)
  f <- survival::Surv(time, status) ~ age + karno
  ll <- function(fit) -nrow(d) * fp_val_loss(fit$layers, fit$train$x, fit$train$y, fit$task_code, fit$head, 1L)
  rp <- function(data, df, tdf, sc) {
    rpsurv::rpsurv(f, data, df = df, tve = c("age", "karno"), tve.df = tdf, scale = sc)$loglik
  }
  fp <- function(df, tdf, sc) {
    ll(fpkan(f, d, df = df, tve.df = tdf, tve.penalty = 0, scale = sc, epochs = 0,
             validation = 0, early_stopping = FALSE))
  }
  # time-varying knots nested in the baseline knots: the same model
  for (sc in c("hazard", "odds")) expect_equal(fp(4, 2, sc), rp(d, 4, 2, sc), tolerance = 1e-6)
  # default knots (not nested): RP-TVE depends on the centering, FP-KAN contains every version
  expect_gt(abs(rp(d, 3, 2, "hazard") - rp(dc, 3, 2, "hazard")), 1e-3)
  expect_gte(fp(3, 2, "hazard"), max(rp(d, 3, 2, "hazard"), rp(dc, 3, 2, "hazard")) - 1e-6)
})

test_that("tunefpkan cross-validates smoothness and proportionality", {
  skip_if_not_installed("survival")
  d <- fp_sim(300, seed = 5)
  fit <- tunefpkan(survival::Surv(time, status) ~ x1 + x2, d, smooth = c(0, 10),
                    tve.df = c(0, 2), df = 3, folds = 3, epochs = 40)
  expect_s3_class(fit, "fpkan")
  expect_equal(nrow(fit$tuning), 4L)
  expect_true(all(is.finite(fit$tuning$cv_deviance)))
  best <- fit$tuning[which.min(fit$tuning$cv_deviance), ]
  expect_equal(fit$tve.df, best$tve.df)
  expect_equal(fit$settings$smooth, best$smooth)
  S <- predict(fit, d[1:3, ], times = c(2, 6))
  expect_true(all(S > 0 & S < 1))
  expect_error(tunefpkan(survival::Surv(time, status) ~ x1, d, validation = 0.1), "cannot be set")
})

test_that("the time-varying group penalty gradient matches finite differences", {
  d <- fp_sim(60)
  X <- as.matrix(d[, c("x1", "x2")])
  ev <- log(d$time[d$status == 1])
  tb <- fp_time_basis(ev, fp_default_knots(ev, 3), fp_default_knots(ev, 2))
  Y <- fp_design(d$time, d$status, rep(0, 60), rev(d$time), tb)
  layers <- kan_init_cpp(c(2L, 2L, 3L), 4L, 3L, 0.3, -2, 2, 3L)
  head <- fp_start_head(d$time, d$status, tb, "hazard")
  f <- function(L) kan_loss_grad_cpp(L, X, Y, 4L, 0, 1, 1, 1L, head, tve = 0.2)
  g <- f(layers)
  expect_gt(g$reg, 0)
  e <- 1e-6
  for (l in 1:2) for (nm in c("coef", "wb", "ws")) for (i in unique(pmin(c(1L, 5L, 1e6L), length(layers[[l]][[nm]])))) {
    Lp <- layers; Lm <- layers
    Lp[[l]][[nm]][i] <- Lp[[l]][[nm]][i] + e; Lm[[l]][[nm]][i] <- Lm[[l]][[nm]][i] - e
    expect_equal(g$grad[[l]][[nm]][i], (f(Lp)$loss - f(Lm)$loss) / (2 * e), tolerance = 1e-5)
  }
  # only the edges into the time-varying outputs (rows 2, 3 of the last layer)
  expect_equal(unname(g$grad[[2]]$wb[1, ]),
               unname(kan_loss_grad_cpp(layers, X, Y, 4L, 0, 1, 1, 1L, head)$grad[[2]]$wb[1, ]))
  # per-input weights: tve = c(a, b) is the sum of the two one-input penalties
  fw <- function(w) kan_loss_grad_cpp(layers, X, Y, 4L, 0, 1, 1, 1L, head, tve = w)$reg
  expect_equal(fw(c(0.2, 0.2)), g$reg)
  expect_equal(fw(c(0.3, 0.7)), fw(c(0.3, 0)) + fw(c(0, 0.7)))
  gw <- function(L) kan_loss_grad_cpp(L, X, Y, 4L, 0, 1, 1, 1L, head, tve = c(0.3, 0.7))
  gg <- gw(layers)
  Lp <- layers; Lm <- layers
  Lp[[2]]$coef[2, 1, 2] <- Lp[[2]]$coef[2, 1, 2] + e; Lm[[2]]$coef[2, 1, 2] <- Lm[[2]]$coef[2, 1, 2] - e
  expect_equal(gg$grad[[2]]$coef[2, 1, 2], (gw(Lp)$loss - gw(Lm)$loss) / (2 * e), tolerance = 1e-5)
  expect_error(fw(c(0.1, 0.2, 0.3)), "length 1")
  # the Cox task ignores it
  cox <- kan_init_cpp(c(2L, 1L), 4L, 3L, 0.3, -2, 2, 3L)
  expect_equal(kan_loss_grad_cpp(cox, X, cbind(d$time, d$status), 3L, 0, 1, 1, 1L,
                                 tve = 5)$reg, 0)
})

test_that("the time-varying penalty removes spurious time-varying effects", {
  skip_on_cran()
  d <- fp_sim(800, seed = 4)
  set.seed(4)
  d$x3 <- runif(nrow(d), -1, 1)
  tt <- exp(stats::quantile(log(d$time[d$status == 1]), c(0.05, 0.5, 0.95)))
  spread <- function(fit, v) diff(range(kaneffect(fit, v, times = tt, type = "ame")$ame))
  f0 <- fpkan(survival::Surv(time, status) ~ x1 + x2 + x3, d, tve.penalty = 0)
  f1 <- fpkan(survival::Surv(time, status) ~ x1 + x2 + x3, d, tve.penalty = 0.05)
  f2 <- fpkan(survival::Surv(time, status) ~ x1 + x2 + x3, d, tve.penalty = 0.05, tve.adaptive = 2)
  expect_lt(spread(f1, "x3"), 0.1)
  expect_lt(spread(f1, "x3"), spread(f0, "x3"))
  expect_gt(spread(f1, "x2"), 0.5)
  # the adaptive penalty keeps more of the real time-varying effect
  expect_null(f1$tve_weights)
  expect_length(f2$tve_weights, 3)
  expect_lt(f2$tve_weights[2], min(f2$tve_weights[-2]))
  expect_lt(spread(f2, "x3"), 0.1)
  expect_gt(spread(f2, "x2"), spread(f1, "x2"))
  expect_output(print(f2), "adaptive, gamma 2")
  expect_error(fpkan(survival::Surv(time, status) ~ x1, d, tve.penalty = -1), "non-negative")
  expect_error(fpkan(survival::Surv(time, status) ~ x1, d, tve.adaptive = -1), "non-negative")
})

test_that("bootfpkan gives percentile intervals for predictions and effects", {
  skip_if_not_installed("survival")
  d <- survival::veteran
  fit <- fpkan(survival::Surv(time, status) ~ age + karno, d, df = 3, tve.df = 2,
               epochs = 30, seed = 2)
  expect_error(predict(fit, d[1:2, ], times = 50, interval = "confidence"), "bootfpkan")
  fit <- bootfpkan(fit, B = 12, seed = 3)
  expect_length(fit$boot$fits, 12)
  expect_output(print(fit), "12 replicates")
  p <- predict(fit, d[1:4, ], times = c(30, 90), interval = "confidence")
  expect_named(p, c("fit", "lower", "upper"))
  expect_equal(dim(p$lower), c(4L, 2L))
  expect_true(all(p$lower <= p$upper))
  expect_true(all(p$lower >= 0 & p$upper <= 1))
  expect_equal(p$fit, predict(fit, d[1:4, ], times = c(30, 90)))
  r <- predict(fit, d[1:4, ], type = "risk", interval = "confidence", level = 0.8)
  expect_length(r$lower, 4)
  a <- kaneffect(fit, "karno", type = "ame", times = c(30, 90), interval = "confidence")
  expect_named(a, c("time", "ame", "lower", "upper"))
  expect_true(all(a$lower <= a$upper))
  s <- kaneffect(fit, "karno", times = c(30, 90), values = c(40, 60, 80), interval = "confidence")
  expect_equal(nrow(s), 6L)
  expect_equal(s$effect, kaneffect(fit, "karno", times = c(30, 90), values = c(40, 60, 80))$effect)
  expect_true(all(s$lower <= s$upper))
  # the reference value has zero effect in every replicate
  s0 <- kaneffect(fit, "karno", times = 50, values = stats::median(d$karno), interval = "confidence")
  expect_equal(c(s0$lower, s0$upper), c(0, 0))
})

test_that("bootfpkan refits tuned fits and runs replicates in parallel", {
  skip_if_not_installed("survival")
  skip_on_os("windows")
  d <- survival::veteran
  fit <- tunefpkan(survival::Surv(time, status) ~ age + karno, d, smooth = c(0, 1),
                   tve.df = 0L, folds = 2, epochs = 20)
  b1 <- bootfpkan(fit, B = 4, seed = 5)
  b2 <- bootfpkan(fit, B = 4, seed = 5, cores = 2)
  p1 <- predict(b1, d[1:3, ], times = 60, interval = "confidence")
  p2 <- predict(b2, d[1:3, ], times = 60, interval = "confidence")
  expect_equal(p1$lower, p2$lower)
  expect_error(bootfpkan(fit, B = 1), "at least 2")
})
