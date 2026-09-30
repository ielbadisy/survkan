# Timing benchmark matching bench_python.py (efficient-kan and pykan):
# n = 20000, p = 10, Adam, batch 256, 5 epochs, float64, no grid updates.
library(survkan)
set.seed(1)
n <- 20000
p <- 10
X <- matrix(runif(n * p, -1, 1), n)
y <- sin(pi * X[, 1]) + X[, 2]^2 + X[, 3] * X[, 4] + rnorm(n, sd = 0.1)
for (th in c(1, 8)) {
  cat("kan threads =", th, "\n")
  for (cfg in list(list(16, 10), list(16, 50), list(c(32, 32), 10))) {
    t <- system.time(coxkan(X, y, hidden = cfg[[1]], grid = cfg[[2]], validation = 0,
                         grid_update = 0, epochs = 5, batch_size = 256, threads = th))[["elapsed"]]
    cat(sprintf("  [%s] G=%3d  %6.2fs\n", paste(c(10, cfg[[1]], 1), collapse = ","), cfg[[2]], t))
  }
}
