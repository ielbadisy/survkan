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
