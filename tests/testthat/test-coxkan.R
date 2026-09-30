make_surv <- function(n = 800, seed = 1, lp = function(d) sin(pi * d$x1) + d$x2^2) {
  set.seed(seed)
  df <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1), noise = rnorm(n))
  t_event <- rexp(n, exp(lp(df)))
  t_cens <- rexp(n, 0.3)
  df$time <- pmin(t_event, t_cens)
  df$status <- as.integer(t_event <= t_cens)
  df
}

test_that("Cox KAN recovers a nonlinear risk and gives survival curves", {
  df <- make_surv()
  fit <- coxkan(survival::Surv(time, status) ~ ., df, hidden = 2, epochs = 100)
  expect_s3_class(fit, "kan")
  te <- make_surv(600, seed = 2)
  truth <- sin(pi * te$x1) + te$x2^2
  expect_gt(cor(predict(fit, te), truth), 0.85)
  expect_gt(survkan:::kan_cindex(te$time, te$status, predict(fit, te)), 0.65)
  S <- predict(fit, df[1:5, ], type = "survival", times = c(0.1, 0.5, 1, 2))
  expect_equal(dim(S), c(5L, 4L))
  expect_true(all(S >= 0 & S <= 1))
  expect_true(all(apply(S, 1, function(s) all(diff(s) <= 1e-12))))
  imp <- kanimportance(fit)
  expect_equal(imp$feature[3], "noise")
  expect_equal(sum(imp$importance), 1)
})

test_that("x/y and formula interfaces agree and the RNG stream is untouched", {
  df <- make_surv(300)
  set.seed(10)
  before <- runif(1)
  set.seed(10)
  f1 <- coxkan(survival::Surv(time, status) ~ x1 + x2, df, hidden = 3, epochs = 20)
  after <- runif(1)
  expect_identical(before, after)
  f2 <- coxkan(df[, c("x1", "x2")], cbind(df$time, df$status), hidden = 3, epochs = 20)
  expect_equal(predict(f1, df), predict(f2, df))
})

test_that("categorical predictors are one-hot encoded", {
  df <- make_surv(600, seed = 3, lp = function(d) d$x1)
  set.seed(3)
  df$g <- sample(c("a", "b", "c"), nrow(df), TRUE)
  fit <- coxkan(survival::Surv(time, status) ~ x1 + g, df, hidden = integer(0), epochs = 30)
  expect_true(all(c("ga", "gb", "gc") %in% fit$blueprint$columns))
  expect_true("g" %in% kanimportance(fit)$feature)
})

test_that("non-survival outcomes and left truncation are rejected", {
  df <- make_surv(100)
  expect_error(coxkan(df[, c("x1", "x2")], df$time), "Surv")
  df$start <- 0
  expect_error(coxkan(survival::Surv(start, time, status) ~ x1, df), "fpkan")
})

test_that("grid schedule, sparsity, pruning and continued training", {
  df <- make_surv(600)
  fit <- coxkan(survival::Surv(time, status) ~ ., df, hidden = 6, grid = c(3, 6),
             epochs = 60, lambda = 0.01)
  expect_equal(fit$grid, c(3L, 6L))
  expect_equal(dim(fit$layers[[1]]$coef), c(6L, 9L, 3L))
  pruned <- kanprune(fit, threshold = 0.05)
  expect_lte(pruned$sizes[2], 6L)
  expect_equal(dim(pruned$layers[[2]]$wb), c(1L, pruned$sizes[2]))
  more <- kancontinue(pruned, epochs = 20, grid = 10, lambda = 0)
  expect_equal(dim(more$layers[[1]]$coef)[2], 13L)
  expect_true(all(is.finite(predict(more, df))))
  expect_true(all(is.finite(predict(more, df, type = "survival"))))
})

test_that("edges, plot and symbolic suggestions", {
  df <- make_surv(2000, seed = 7, lp = function(d) 2 * d$x2^2 + d$x1)
  fit <- coxkan(survival::Surv(time, status) ~ x1 + x2, df, hidden = integer(0), grid = 6,
             epochs = 200, lr = 0.02)
  ed <- kanedges(fit, 1)
  expect_setequal(unique(ed$input), c("x1", "x2"))
  expect_equal(range(ed$x_original[ed$input == "x1"]), range(df$x1))
  pdf(NULL)
  expect_invisible(plot(fit))
  dev.off()
  sym <- kansymbolic(fit, candidates = c("x", "x^2", "sin"))
  expect_equal(nrow(sym), 2L)
  expect_equal(sym$fun[sym$input == "x2"], "x^2")
})
