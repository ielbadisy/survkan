
# survkan

Kolmogorov-Arnold networks (KANs) for survival analysis in R. Every edge
of a KAN carries its own learnable univariate function (a B-spline plus
a SiLU base term) and nodes simply add their inputs (Liu et al., 2024,
[arXiv:2404.19756](https://arxiv.org/abs/2404.19756)).

Two models:

- `fpkan()`: flexible parametric KAN (FP-KAN). A generalization of the
  Royston-Parmar model in which a KAN replaces the linear predictor of
  the log cumulative hazard (or log cumulative odds, or probit), so
  every covariate effect can be nonlinear and time-varying. With linear
  edges it reproduces the Royston-Parmar likelihood exactly. Supports
  left truncation.
- `coxkan()`: Cox KAN, a nonlinear risk score fitted by the partial
  likelihood, with Breslow survival curves.

The engine is native C++ (RcppArmadillo, optional OpenMP). It exploits
the local support of B-splines, so the cost of a training step does not
grow with the grid size. No `torch` or Python is needed.

## Installation

``` r
# install.packages("remotes")
remotes::install_github("ielbadisy/survkan")
```

## Flexible parametric KAN

``` r
library(survkan)
set.seed(1)
n <- 1500
d <- data.frame(x1 = runif(n, -1, 1), x2 = runif(n, -1, 1), x3 = runif(n, -1, 1))
# log H(t | x) = (1.5 + 0.8 x2) log(0.1 t) + sin(pi x1): x1 nonlinear, x2 time-varying
k <- 1.5 + 0.8 * d$x2
t_event <- exp((log(-log(runif(n))) - sin(pi * d$x1)) / k) / 0.1
t_cens <- runif(n, 0, quantile(t_event, 0.9))
d$time <- pmin(t_event, t_cens)
d$status <- as.integer(t_event <= t_cens)

fit <- fpkan(survival::Surv(time, status) ~ x1 + x2 + x3, d, df = 3, tve.df = 2)
fit
#> Flexible parametric Kolmogorov-Arnold network (FP-KAN)
#>   scale:   hazard
#>   shape:   [3, 3] (outputs: f0 + 2 time-varying)
#>   splines: baseline df 3, grid 5 (degree 3)
#>   data:    1500 rows, 899 events
#>   epochs:  33, best val loss 1.8087 (stage 1, epoch 3)
predict(fit, d[1:3, ], times = c(2, 5, 10))
#>              2         5        10
#> [1,] 0.8085601 0.6654839 0.5231526
#> [2,] 0.9667414 0.8154071 0.4838791
#> [3,] 0.7778414 0.5277937 0.2683882
ame <- kaneffect(fit, "x2", times = c(2, 5, 10), type = "ame")$ame
ame
#> [1] -1.25438766 -0.53594114 -0.04836915
```

`tunefpkan()` chooses the smoothness penalty and proportional vs
time-varying effects by cross-validation.

## Cox KAN

``` r
cfit <- coxkan(survival::Surv(time, status) ~ ., d, hidden = integer(0), grid = 6)
predict(cfit, d[1:3, ], type = "survival", times = c(2, 5, 10))
#>              2         5        10
#> [1,] 0.9335413 0.7965362 0.5490510
#> [2,] 0.9440463 0.8265725 0.6053156
#> [3,] 0.8356972 0.5522652 0.2091185
kanimportance(cfit)
#>   feature importance
#> 1      x1 0.76271572
#> 2      x2 0.20171038
#> 3      x3 0.03557389
```

## Interpretability toolkit

- `plot(fit, layer)` and `kanedges()` show every learned edge function.
- `kaneffect()` gives partial-dependence surfaces over covariate value
  and time, and average marginal effects over time.
- `kanimportance()` propagates edge magnitudes back to the predictors.
- `lambda > 0` adds the L1 plus entropy sparsity penalty; `kanprune()`
  then removes weak hidden nodes and `kancontinue()` fine-tunes.
- `kansymbolic()` suggests closed-form expressions `c f(a x + b) + d`
  per edge.
