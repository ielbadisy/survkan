make_reg <- function(n = 600, seed = 1) {
  set.seed(seed)
  df <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1), noise = rnorm(n))
  df$y <- exp(sin(pi * df$x1) + df$x2^2) + rnorm(n, sd = 0.05)
  df
}

test_that("regression recovers a smooth compositional function", {
  df <- make_reg()
  fit <- kan(y ~ ., df, hidden = 2, epochs = 150, lr = 0.02)
  expect_s3_class(fit, "kan")
  expect_equal(fit$task, "regression")
  te <- make_reg(400, seed = 2)
  truth <- exp(sin(pi * te$x1) + te$x2^2)
  rmse <- sqrt(mean((predict(fit, te) - truth)^2))
  expect_lt(rmse, 0.2 * sd(truth))
  imp <- kan_importance(fit)
  expect_equal(imp$feature[3], "noise")
  expect_equal(sum(imp$importance), 1)
})

test_that("x/y and formula interfaces agree and the RNG stream is untouched", {
  df <- make_reg(200)
  set.seed(10)
  before <- runif(1)
  set.seed(10)
  f1 <- kan(y ~ x1 + x2, df, hidden = 3, epochs = 20)
  after <- runif(1)
  expect_identical(before, after)
  f2 <- kan(df[, c("x1", "x2")], df$y, hidden = 3, epochs = 20)
  expect_equal(predict(f1, df), predict(f2, df))
})

test_that("binary classification works with factors and categorical inputs", {
  set.seed(3)
  n <- 600
  df <- data.frame(x1 = rnorm(n), x2 = rnorm(n), g = sample(c("a", "b", "c"), n, TRUE))
  eta <- 2 * sin(2 * df$x1) - df$x2^2 + ifelse(df$g == "c", 1.5, 0)
  df$y <- factor(ifelse(runif(n) < plogis(eta), "yes", "no"))
  fit <- kan(y ~ ., df, hidden = 3, epochs = 100)
  expect_equal(fit$task, "binary")
  p <- predict(fit, df, type = "prob")
  expect_equal(dim(p), c(n, 2L))
  expect_equal(unname(rowSums(p)), rep(1, n))
  acc <- mean(predict(fit, df, type = "class") == df$y)
  expect_gt(acc, 0.7)
  expect_true("g" %in% kan_importance(fit)$feature)
})

test_that("multiclass classification works", {
  set.seed(4)
  n <- 600
  x <- matrix(rnorm(n * 2), n)
  cls <- ifelse(x[, 1]^2 + x[, 2]^2 < 1, "in", ifelse(x[, 1] > 0, "right", "left"))
  fit <- kan(x, factor(cls), hidden = 4, epochs = 150)
  expect_equal(fit$task, "multiclass")
  expect_gt(mean(predict(fit, x, type = "class") == cls), 0.85)
  expect_equal(ncol(predict(fit, x, type = "prob")), 3L)
})

test_that("survival fits a Cox KAN with survival curves", {
  skip_if_not_installed("survival")
  set.seed(5)
  n <- 800
  df <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1), x3 = rnorm(n))
  lp <- sin(pi * df$x1) + df$x2^2
  t_event <- rexp(n, exp(lp))
  t_cens <- rexp(n, 0.3)
  df$time <- pmin(t_event, t_cens)
  df$status <- as.integer(t_event <= t_cens)
  fit <- kan(survival::Surv(time, status) ~ ., df, hidden = 2, epochs = 100)
  expect_equal(fit$task, "survival")
  risk <- predict(fit, df)
  expect_gt(kan:::kan_cindex(df$time, df$status, risk), 0.65)
  S <- predict(fit, df[1:5, ], type = "survival", times = c(0.1, 0.5, 1, 2))
  expect_equal(dim(S), c(5L, 4L))
  expect_true(all(S >= 0 & S <= 1))
  expect_true(all(apply(S, 1, function(s) all(diff(s) <= 1e-12))))
})

test_that("grid schedule, sparsity, pruning and continued training", {
  df <- make_reg(500)
  fit <- kan(y ~ ., df, hidden = 6, grid = c(3, 6), epochs = 80, lambda = 0.01)
  expect_equal(fit$grid, c(3L, 6L))
  expect_equal(dim(fit$layers[[1]]$coef), c(6L, 9L, 3L))
  pruned <- kan_prune(fit, threshold = 0.05)
  expect_lte(pruned$sizes[2], 6L)
  expect_equal(dim(pruned$layers[[2]]$wb), c(1L, pruned$sizes[2]))
  more <- kan_continue(pruned, epochs = 20, grid = 10, lambda = 0)
  expect_equal(dim(more$layers[[1]]$coef)[2], 13L)
  expect_true(all(is.finite(predict(more, df))))
})

test_that("edges, plot and symbolic suggestions", {
  set.seed(7)
  n <- 500
  df <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1))
  df$y <- sin(2 * df$x1) + df$x2^2
  fit <- kan(y ~ ., df, hidden = integer(0), grid = 8, epochs = 200, lr = 0.02)
  ed <- kan_edges(fit, 1)
  expect_setequal(unique(ed$input), c("x1", "x2"))
  expect_equal(range(ed$x_original[ed$input == "x1"]), range(df$x1))
  pdf(NULL)
  expect_invisible(plot(fit))
  dev.off()
  sym <- kan_symbolic(fit)
  expect_equal(nrow(sym), 2L)
  expect_true(all(sym$r2 > 0.99))
  expect_equal(sym$fun[sym$input == "x2"], "x^2")
})
