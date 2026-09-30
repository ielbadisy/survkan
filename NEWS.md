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
