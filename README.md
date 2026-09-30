
# kan

Kolmogorov-Arnold networks (KANs) for tabular regression, classification
and survival analysis in R. Every edge of a KAN carries its own
learnable univariate function (a B-spline plus a SiLU base term) and
nodes simply add their inputs, following Liu et al. (2024), *KAN:
Kolmogorov-Arnold Networks*,
[arXiv:2404.19756](https://arxiv.org/abs/2404.19756).

The engine is native C++ (RcppArmadillo, optional OpenMP). It exploits
the local support of B-splines, so only `k + 1` basis functions are
evaluated per input and the cost of a training step does not grow with
the grid size. No `torch` or Python is needed.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("ielbadisy/kan")
```

## Example

``` r
library(kan)
set.seed(1)
n <- 1000
df <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1), x3 = runif(n, -1, 1))
df$y <- exp(sin(pi * df$x1) + df$x2^2) + rnorm(n, sd = 0.05)

fit <- kan(y ~ ., df, hidden = 2, grid = c(5, 10), epochs = 200, lr = 0.02)
fit
#> Kolmogorov-Arnold network
#>   task:    regression
#>   shape:   [3, 2, 1]
#>   grid:    5 -> 10 (spline degree 3)
#>   params:  123
#>   epochs:  112, best val loss 0.00080286 (stage 2, epoch 32)
kan_importance(fit)
#>   feature importance
#> 1      x1 0.59372999
#> 2      x2 0.34393754
#> 3      x3 0.06233247
plot(fit)
```

<img src="man/figures/README-example-1.png" alt="" width="100%" />

Classification uses a factor outcome and survival a `survival::Surv()`
outcome (Cox partial likelihood):

``` r
set.seed(2)
d <- data.frame(age = rnorm(500), marker = runif(500, -1, 1))
t_event <- rexp(500, exp(sin(pi * d$marker) + 0.5 * d$age))
t_cens <- rexp(500, 0.3)
d$time <- pmin(t_event, t_cens)
d$status <- as.integer(t_event <= t_cens)
sfit <- kan(survival::Surv(time, status) ~ ., d, hidden = integer(0), grid = 6)
predict(sfit, d[1:3, ], type = "survival", times = c(0.5, 1, 2))
#>            0.5        1.0          2.0
#> [1,] 0.8854627 0.75521368 0.5966390402
#> [2,] 0.7011158 0.44064115 0.2214628072
#> [3,] 0.1319143 0.00932496 0.0001841628
kan_symbolic(sfit)[, c("input", "fun", "r2")]
#>    input fun        r2
#> 2 marker sin 0.9830076
#> 1    age   x 0.9902427
```

## Interpretability toolkit

- `plot(fit, layer)` and `kan_edges()` show every learned edge function.
- `kan_importance()` propagates edge magnitudes back to the predictors.
- `lambda > 0` adds the L1 plus entropy sparsity penalty; `kan_prune()`
  then removes weak hidden nodes and `kan_continue()` fine-tunes.
- `kan_symbolic()` suggests closed-form expressions `c f(a x + b) + d`
  per edge.
