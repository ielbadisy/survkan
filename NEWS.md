# survkan 0.7.1

* `fpkan()`: the linear warm start now fits the biases of the time-varying
  outputs. Before, it was the time-varying Royston-Parmar fit on the
  standardized covariates, which differs from the fit on the original scale
  when the time-varying knots are not among the baseline knots (the default
  `df = 3`, `tve.df = 2`). The warm start and the fallback now contain the
  time-varying Royston-Parmar fit for any centering of the covariates, and
  equal it when the knots are nested.

# survkan 0.7.0

* `fpkan()` defaults: `smooth` is now one over the number of training
  events and `tve.penalty` is 0.03, with `df = 3` and `tve.df = 2`
  (`tunefpkan()` follows). This removes the loss against the
  Royston-Parmar model on small data with many covariates (pbc) and the
  instability on flchain, and lowers the error on nonlinear effects.
* New `tve.adaptive` argument to `fpkan()`: an adaptive group penalty that
  weights each covariate by the inverse of its time-varying effect in the
  linear Royston-Parmar fit, so real time-varying effects are nearly
  unbiased while noise covariates are still shrunk to proportional ones.
* New vignette, "Survival analysis with Kolmogorov-Arnold networks".

# survkan 0.6.0

* New `bootfpkan()`: nonparametric bootstrap of an FP-KAN fit, with the
  same settings, knots and covariate scaling, out-of-bag early stopping and
  optional forked parallelism.
* `predict.fpkan()` and `kaneffect()` gain `interval = "confidence"` and
  `level` for pointwise bootstrap percentile intervals of survival curves,
  hazards, effect surfaces and average marginal effects.

# survkan 0.5.0

* New `tve.penalty` argument to `fpkan()`: a group-lasso penalty on the
  time-varying part of every covariate (the edges into the time-varying
  outputs), leaving its proportional part alone. It removes the spurious
  early-time effects that noise covariates otherwise pick up, and
  `tunefpkan()` can choose it by cross-validation. Off by default.

# survkan 0.4.0

* The package is renamed from kan to survkan and restricted to survival
  outcomes. The regression, binary and multiclass tasks are removed.
* `kan()` is renamed `coxkan()`: a Cox KAN for right-censored
  `Surv(time, status)` outcomes. `predict()` returns the risk score
  (`type = "risk"`, the default) or survival curves (`type = "survival"`).
* Exported helpers lose their underscores: `kanedges()`, `kanscale()`,
  `kanimportance()`, `kanprune()`, `kancontinue()`, `kansymbolic()`,
  `kaneffect()` (was `fpkan_effect()`) and `tunefpkan()` (was
  `fpkan_tune()`).

# kan 0.3.0

* `fpkan()` now starts from the linear Royston-Parmar fit (warm start) and
  keeps it when training does not improve the validation loss, so FP-KAN is
  never worse than the linear model on held-out data.
* New `smooth` argument to `fpkan()`: a second-difference penalty on the
  edge splines whose null space is linear edges, shrinking FP-KAN toward
  Royston-Parmar. `grid_eps` now defaults to 1 (uniform grid) so the
  penalty is exact.
* New `fpkan_tune()`: K-fold cross-validation over the smoothness penalty
  and `tve.df` (PH vs time-varying effects), then a refit on all data.
* The additive network (`hidden = integer(0)`) is the default; hidden
  layers are opt-in for large samples.

# kan 0.2.0

* New `fpkan()`: flexible parametric Kolmogorov-Arnold networks (FP-KAN),
  a generalization of the Royston-Parmar survival model in which a KAN
  replaces the linear predictor and every covariate effect can be nonlinear
  and time-varying. Fit by the full likelihood on the log cumulative hazard,
  log odds or probit scale, with left truncation (`Surv(start, stop, status)`).
  With linear edges it reproduces the Royston-Parmar likelihood exactly.
* `predict()` for FP-KAN gives survival, cumulative hazard, hazard,
  link-scale predictions and a risk score at any times.
* New `fpkan_effect()`: partial-dependence surfaces of a covariate over
  value and time, and average marginal effects over time.
* The time bases are orthonormalized restricted cubic splines of log time,
  which keeps training stable at usual learning rates.

# kan 0.1.0

* Initial release: Kolmogorov-Arnold networks (Liu et al., 2024) with a
  native C++ engine (RcppArmadillo + OpenMP) that exploits the local
  support of B-splines, so training cost does not grow with the grid size.
* Regression, binary and multiclass classification, and Cox survival
  (with Breslow survival curves), through a formula or x/y interface.
* Adaptive spline grids, staged grid extension (`grid = c(5, 10, 20)`),
  L1 plus entropy sparsity regularization, node pruning (`kan_prune()`),
  continued training (`kan_continue()`).
* Interpretability: `plot()` of the learned edge functions, `kan_edges()`,
  `kan_edge_scale()`, `kan_importance()` and symbolic formula suggestions
  (`kan_symbolic()`).
