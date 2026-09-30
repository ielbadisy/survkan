// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif
using namespace Rcpp;
using namespace arma;

// Kolmogorov-Arnold network (Liu et al., 2024, arXiv:2404.19756).
//
// A KAN layer with nin inputs and nout outputs holds one learnable
// univariate function per edge,
//   phi_{j,i}(x) = wb[j,i] * silu(x) + ws[j,i] * sum_b C[j,b,i] B_b(x),
// and node j of the next layer is bias[j] + sum_i phi_{j,i}(x_i). B_b are
// degree-k B-splines on a per-input knot vector of G intervals extended by
// k knots on each side, so there are nb = G + k bases per input and every
// edge that leaves input i shares the same knots.
//
// Speed comes from the local support of B-splines: at any x only k + 1 bases
// are non-zero, so the forward and backward passes cost
// O(N * nin * nout * (k + 1)) instead of the O(N * nin * nout * (G + k)) of a
// dense basis tensor, independently of the grid size G. The basis values of
// an input are computed once and reused by every outgoing edge. Coefficients
// are stored as an arma::cube(nout, nb, nin) so the innermost loop over
// output nodes j is contiguous (and vectorizable) for a fixed (b, i).
// Activations use a feature-by-sample layout (column n = sample n).
//
// The forward pass is parallel over samples; the backward pass is parallel
// over input nodes, so each thread owns the gradient slices of its inputs
// and no reduction or atomic is needed.
//
// Task codes (survival only): 3 = Cox KAN (batch-wise Breslow Cox partial
// likelihood on a single risk score), 4/5/6 = flexible parametric
// (Royston-Parmar) survival on the hazard / odds / probit scale (see the
// FP-KAN section below). Codes 0-2 were the regression and classification
// losses removed in 0.4.0.

static const int KMAX = 8;

// ---------------------------------------------------------------------------
// Portable RNG (identical streams on every platform/compiler).

struct Rng {
  uint64_t s;
  explicit Rng(uint64_t seed) : s(seed * 0x9E3779B97F4A7C15ULL + 0x632BE59BD9B4E019ULL) {}
  uint64_t next() { // splitmix64
    uint64_t z = (s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
  }
  double unif() { return (next() >> 11) * (1.0 / 9007199254740992.0); }
  double norm() {
    double u1 = unif(), u2 = unif();
    if (u1 < 1e-300) u1 = 1e-300;
    return std::sqrt(-2.0 * std::log(u1)) * std::cos(6.283185307179586 * u2);
  }
  void shuffle(std::vector<uword> &v) {
    for (size_t i = v.size(); i > 1; --i) {
      size_t j = (size_t)(next() % i);
      std::swap(v[i - 1], v[j]);
    }
  }
};

// ---------------------------------------------------------------------------
// B-spline kernel.

// Evaluates the k + 1 degree-k B-splines that can be non-zero at x on the
// knot vector t[0..nk-1], plus their first derivatives. Returns the index of
// the first of those bases; entries whose basis index falls outside
// [0, nk - k - 2] are zero. Returns INT32_MIN (all values zero) when x lies
// outside [t[0], t[nk-1]).
static inline int bspline_eval(const double *t, int nk, int k, double x,
                               double *val, double *der) {
  for (int m = 0; m <= k; ++m) { val[m] = 0.0; der[m] = 0.0; }
  if (!(x >= t[0] && x < t[nk - 1])) return INT32_MIN;
  int s = (int)(std::upper_bound(t, t + nk, x) - t) - 1;
  // prev[m] holds B_{s-d+m, d} for the current degree d.
  double prev[KMAX + 1], cur[KMAX + 1];
  prev[0] = 1.0;
  for (int d = 1; d <= k; ++d) {
    for (int m = 0; m <= d; ++m) {
      int b = s - d + m;
      double v = 0.0;
      if (b >= 0 && b + d + 1 <= nk - 1) {
        if (m >= 1) {
          double den = t[b + d] - t[b];
          if (den > 1e-12) v += (x - t[b]) / den * prev[m - 1];
        }
        if (m <= d - 1) {
          double den = t[b + d + 1] - t[b + 1];
          if (den > 1e-12) v += (t[b + d + 1] - x) / den * prev[m];
        }
      }
      cur[m] = v;
    }
    if (d == k) {
      // derivative from the degree k-1 values still in prev
      for (int m = 0; m <= k; ++m) {
        int b = s - k + m;
        double dv = 0.0;
        if (b >= 0 && b + k + 1 <= nk - 1) {
          if (m >= 1) {
            double den = t[b + k] - t[b];
            if (den > 1e-12) dv += k * prev[m - 1] / den;
          }
          if (m <= k - 1) {
            double den = t[b + k + 1] - t[b + 1];
            if (den > 1e-12) dv -= k * prev[m] / den;
          }
        }
        der[m] = dv;
      }
    }
    for (int m = 0; m <= d; ++m) prev[m] = cur[m];
  }
  if (k == 0) {
    val[0] = 1.0;
    return s;
  }
  for (int m = 0; m <= k; ++m) val[m] = prev[m];
  return s - k;
}

static inline double sigm(double x) { return 1.0 / (1.0 + std::exp(-x)); }
static inline double silu(double x) { return x * sigm(x); }
static inline double dsilu(double x) {
  double s = sigm(x);
  return s * (1.0 + x * (1.0 - s));
}

// ---------------------------------------------------------------------------
// Layer containers.

struct Layer {
  int k = 3;
  mat knots; // nk x nin
  cube C;    // nout x nb x nin
  mat wb;    // nout x nin
  mat ws;    // nout x nin
  vec bias;  // nout
  uword nin() const { return wb.n_cols; }
  uword nout() const { return wb.n_rows; }
  uword nb() const { return C.n_cols; }
  uword nk() const { return knots.n_rows; }
};

struct Grad {
  cube C;
  mat wb, ws;
  vec bias;
  void zeros_like(const Layer &L) {
    C.zeros(L.C.n_rows, L.C.n_cols, L.C.n_slices);
    wb.zeros(L.wb.n_rows, L.wb.n_cols);
    ws.zeros(L.ws.n_rows, L.ws.n_cols);
    bias.zeros(L.bias.n_elem);
  }
};

struct Cache {
  mat X;                   // nin x N layer input
  std::vector<int> first;  // nin * N
  std::vector<double> B;   // (k+1) * nin * N
  std::vector<double> dB;  // (k+1) * nin * N
};

static Layer layer_from_list(const List &l) {
  Layer L;
  L.k = as<int>(l["k"]);
  L.knots = as<mat>(l["knots"]);
  L.C = as<cube>(l["coef"]);
  L.wb = as<mat>(l["wb"]);
  L.ws = as<mat>(l["ws"]);
  L.bias = as<vec>(l["bias"]);
  return L;
}

static List layer_to_list(const Layer &L) {
  return List::create(_["k"] = L.k, _["knots"] = L.knots, _["coef"] = L.C,
                      _["wb"] = L.wb, _["ws"] = L.ws, _["bias"] = L.bias);
}

static std::vector<Layer> layers_from_list(const List &ls) {
  std::vector<Layer> out;
  for (int l = 0; l < ls.size(); ++l) out.push_back(layer_from_list(ls[l]));
  return out;
}

static List layers_to_list(const std::vector<Layer> &ls) {
  List out(ls.size());
  for (size_t l = 0; l < ls.size(); ++l) out[l] = layer_to_list(ls[l]);
  return out;
}

// ---------------------------------------------------------------------------
// Forward.

static void layer_forward(const Layer &L, const mat &X, mat &Y, Cache *cache,
                          int threads) {
  const int nin = (int)L.nin(), nout = (int)L.nout(), nb = (int)L.nb();
  const int nk = (int)L.nk(), k = L.k, kp = k + 1;
  const int N = (int)X.n_cols;
  Y.set_size(nout, N);
  if (cache) {
    cache->X = X;
    cache->first.assign((size_t)nin * N, INT32_MIN);
    cache->B.assign((size_t)kp * nin * N, 0.0);
    cache->dB.assign((size_t)kp * nin * N, 0.0);
  }
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> sv(nout);
    double val[KMAX + 1], der[KMAX + 1];
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int n = 0; n < N; ++n) {
      double *y = Y.colptr(n);
      for (int j = 0; j < nout; ++j) y[j] = L.bias[j];
      for (int i = 0; i < nin; ++i) {
        const double x = X(i, n);
        const double si = silu(x);
        const int f = bspline_eval(L.knots.colptr(i), nk, k, x, val, der);
        if (cache) {
          size_t off = ((size_t)n * nin + i);
          cache->first[off] = f;
          for (int m = 0; m < kp; ++m) {
            cache->B[off * kp + m] = val[m];
            cache->dB[off * kp + m] = der[m];
          }
        }
        std::fill(sv.begin(), sv.end(), 0.0);
        if (f != INT32_MIN) {
          for (int m = 0; m < kp; ++m) {
            const int b = f + m;
            if (b < 0 || b >= nb || val[m] == 0.0) continue;
            const double *c = L.C.slice(i).colptr(b);
            const double vm = val[m];
            for (int j = 0; j < nout; ++j) sv[j] += vm * c[j];
          }
        }
        const double *wbc = L.wb.colptr(i), *wsc = L.ws.colptr(i);
        for (int j = 0; j < nout; ++j) y[j] += wbc[j] * si + wsc[j] * sv[j];
      }
    }
  }
}

static mat net_forward(const std::vector<Layer> &net, const mat &X, int threads) {
  mat A = X, Y;
  for (size_t l = 0; l < net.size(); ++l) {
    layer_forward(net[l], A, Y, nullptr, threads);
    A.swap(Y);
  }
  return A;
}

// ---------------------------------------------------------------------------
// Sparsity regularization (paper eq. 2.17-2.20).
//
// A[j,i] = mean_n |phi_{j,i}(x_n)|, T = sum A, p = A / T,
// reg = mu1 * T + mu2 * S with S = -sum p log(p + eps). The derivative of
// reg with respect to phi_{j,i}(x_n) is G[j,i] * sign(phi) / N with
// G = mu1 + mu2 * (q - sum p q) / T, q = -(log(p + eps) + p / (p + eps)).

static const double ENT_EPS = 1e-4;

static mat layer_edge_scale(const Layer &L, const Cache &c, int threads) {
  const int nin = (int)L.nin(), nout = (int)L.nout(), nb = (int)L.nb(), kp = L.k + 1;
  const int N = (int)c.X.n_cols;
  mat A(nout, nin, fill::zeros);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> sv(nout);
#ifdef _OPENMP
#pragma omp for schedule(static)
#endif
    for (int i = 0; i < nin; ++i) {
      double *a = A.colptr(i);
      const double *wbc = L.wb.colptr(i), *wsc = L.ws.colptr(i);
      for (int n = 0; n < N; ++n) {
        size_t off = (size_t)n * nin + i;
        const int f = c.first[off];
        const double si = silu(c.X(i, n));
        std::fill(sv.begin(), sv.end(), 0.0);
        if (f != INT32_MIN) {
          for (int m = 0; m < kp; ++m) {
            const int b = f + m;
            const double vm = c.B[off * kp + m];
            if (b < 0 || b >= nb || vm == 0.0) continue;
            const double *cc = L.C.slice(i).colptr(b);
            for (int j = 0; j < nout; ++j) sv[j] += vm * cc[j];
          }
        }
        for (int j = 0; j < nout; ++j) a[j] += std::fabs(wbc[j] * si + wsc[j] * sv[j]);
      }
    }
  }
  A /= (double)N;
  return A;
}

// Returns the regularization value and fills Gr (nout x nin) with the
// per-edge derivative of the penalty with respect to A.
static double reg_value_grad(const mat &A, double lam, double mu1, double mu2, mat &Gr) {
  double T = accu(A);
  Gr.zeros(A.n_rows, A.n_cols);
  if (T <= 0.0) return 0.0;
  mat p = A / T;
  mat lg = arma::log(p + ENT_EPS);
  double S = -accu(p % lg);
  mat q = -(lg + p / (p + ENT_EPS));
  double pq = accu(p % q);
  Gr = lam * (mu1 + mu2 * (q - pq) / T);
  return lam * (mu1 * T + mu2 * S);
}

// ---------------------------------------------------------------------------
// Backward.
//
// dY: nout x N upstream gradient. Gr: per-edge regularization gradient
// (empty when lam = 0). Writes dX (nin x N) when want_dx.

static void layer_backward(const Layer &L, const Cache &c, const mat &dY,
                           const mat &Gr, Grad &g, mat &dX, bool want_dx,
                           int threads) {
  const int nin = (int)L.nin(), nout = (int)L.nout(), nb = (int)L.nb(), kp = L.k + 1;
  const int N = (int)c.X.n_cols;
  const bool use_reg = Gr.n_elem > 0;
  const double invN = 1.0 / (double)N;
  g.bias += arma::sum(dY, 1);
  if (want_dx) dX.set_size(nin, N);
#ifdef _OPENMP
#pragma omp parallel num_threads(threads)
#endif
  {
    std::vector<double> sv(nout), dsv(nout), u(nout);
#ifdef _OPENMP
#pragma omp for schedule(dynamic, 1)
#endif
    for (int i = 0; i < nin; ++i) {
      const double *wbc = L.wb.colptr(i), *wsc = L.ws.colptr(i);
      double *gwb = g.wb.colptr(i), *gws = g.ws.colptr(i);
      const double *gr = use_reg ? Gr.colptr(i) : nullptr;
      for (int n = 0; n < N; ++n) {
        size_t off = (size_t)n * nin + i;
        const int f = c.first[off];
        const double x = c.X(i, n);
        const double si = silu(x), dsi = dsilu(x);
        std::fill(sv.begin(), sv.end(), 0.0);
        std::fill(dsv.begin(), dsv.end(), 0.0);
        if (f != INT32_MIN) {
          for (int m = 0; m < kp; ++m) {
            const int b = f + m;
            if (b < 0 || b >= nb) continue;
            const double vm = c.B[off * kp + m], dm = c.dB[off * kp + m];
            const double *cc = L.C.slice(i).colptr(b);
            for (int j = 0; j < nout; ++j) {
              sv[j] += vm * cc[j];
              dsv[j] += dm * cc[j];
            }
          }
        }
        const double *dy = dY.colptr(n);
        for (int j = 0; j < nout; ++j) {
          double uj = dy[j];
          if (use_reg) {
            double phi = wbc[j] * si + wsc[j] * sv[j];
            if (phi > 0.0) uj += gr[j] * invN;
            else if (phi < 0.0) uj -= gr[j] * invN;
          }
          u[j] = uj;
          gwb[j] += uj * si;
          gws[j] += uj * sv[j];
        }
        if (f != INT32_MIN) {
          for (int m = 0; m < kp; ++m) {
            const int b = f + m;
            const double vm = c.B[off * kp + m];
            if (b < 0 || b >= nb || vm == 0.0) continue;
            double *gc = g.C.slice(i).colptr(b);
            for (int j = 0; j < nout; ++j) gc[j] += vm * wsc[j] * u[j];
          }
        }
        if (want_dx) {
          double dx = 0.0;
          for (int j = 0; j < nout; ++j) dx += u[j] * (wbc[j] * dsi + wsc[j] * dsv[j]);
          dX(i, n) = dx;
        }
      }
    }
  }
}

// ---------------------------------------------------------------------------
// Losses. O: nout x N network output, Y: q x N targets. Returns the loss and
// fills dO with its gradient.

static double cox_loss_and_grad(const vec &eta, const vec &time, const vec &event, vec &grad_eta) {
  uword n = eta.n_elem;
  uvec order = arma::sort_index(time, "descend");
  vec eta_s = eta(order);
  vec ev_s = event(order);
  double n_events = arma::accu(ev_s);
  grad_eta = arma::zeros(n);
  if (n_events < 1.0) return 0.0;
  double eta_max = eta_s.max();
  vec exp_eta = arma::exp(eta_s - eta_max);
  vec cumsum_exp = arma::cumsum(exp_eta);
  vec log_risk = arma::log(cumsum_exp) + eta_max;
  double loss = -arma::accu(ev_s % (eta_s - log_risk)) / n_events;
  vec term = ev_s / cumsum_exp;
  vec rev_cumsum(n);
  double running = 0.0;
  for (int i = (int)n - 1; i >= 0; --i) {
    running += term[(uword)i];
    rev_cumsum[(uword)i] = running;
  }
  vec grad_s = (exp_eta % rev_cumsum - ev_s) / n_events;
  grad_eta(order) = grad_s;
  return loss;
}

// ---------------------------------------------------------------------------
// FP-KAN: flexible parametric (Royston-Parmar) survival head.
//
// The network output O = (f0, f1, ..., fK) and a head vector gamma (p0
// baseline coefficients) define, on the link scale g(S) (log cumulative
// hazard, log odds or probit),
//   eta(t, x) = B0(log t) gamma + f0(x) + sum_k fK_k(x) BK_k(log t),
// with B0 = [1, restricted cubic splines of log t] and BK the restricted
// cubic spline basis of the time-varying part (no intercept), exactly as in
// the Royston-Parmar model: with linear edges this is rpsurv(..., tve = ).
// d eta / d log t is analytic in the same bases. The log-likelihood of a row
// with exit time t, event d and optional entry time t0 is
//   d * [log(d eta / d log t) - log t + g(eta)] + log S(eta) - log S(eta0).
// Positivity of d eta / d log t is enforced by a C1 log barrier on event
// rows (log is continued linearly below FP_DETA_EPS) plus a quadratic
// penalty on d eta / d log t at every exit time and at one monitor time per
// row. Y rows (per sample): d, has_entry, log t, then the p0-column blocks
// B0, dB0, B0(entry), dB0(monitor) and the K-column blocks BK, dBK,
// BK(entry), dBK(monitor).

static const double FP_DETA_EPS = 1e-3;
static const double FP_MONO_PEN = 100.0;

struct ScaleTerms {
  double logS, dlogS_deta, g, gprime;
};

static inline double softplus(double eta) {
  if (eta > 0) return eta + std::log1p(std::exp(-eta));
  return std::log1p(std::exp(eta));
}

static inline ScaleTerms fp_scale_terms(double eta, int scale) {
  ScaleTerms t;
  if (scale == 0) {
    double H = std::exp(eta);
    t.logS = -H; t.dlogS_deta = -H; t.g = eta; t.gprime = 1.0;
  } else if (scale == 1) {
    double sp = softplus(eta), S = std::exp(-sp);
    t.logS = -sp; t.dlogS_deta = -(1.0 - S); t.g = eta - sp; t.gprime = S;
  } else {
    double logS = R::pnorm(eta, 0.0, 1.0, 0, 1);
    double logphi = R::dnorm(eta, 0.0, 1.0, 1);
    double mills = std::exp(logphi - logS);
    t.logS = logS; t.dlogS_deta = -mills; t.g = logphi - logS; t.gprime = -eta + mills;
  }
  return t;
}

static double fp_loss_and_grad(int scale, const mat &O, const mat &Y, const vec &head,
                               mat &dO, vec *dhead) {
  const uword N = O.n_cols, K = O.n_rows - 1, p0 = head.n_elem;
  const uword oB0 = 3, odB0 = oB0 + p0, oB0e = odB0 + p0, odB0m = oB0e + p0;
  const uword oBK = odB0m + p0, odBK = oBK + K, oBKe = odBK + K, odBKm = oBKe + K;
  if (Y.n_rows != 3 + 4 * p0 + 4 * K) stop("FP-KAN design has the wrong number of rows.");
  dO.zeros(O.n_rows, N);
  vec dh(p0, fill::zeros);
  const double invN = 1.0 / (double)N;
  double loss = 0.0;
  for (uword n = 0; n < N; ++n) {
    const double *y = Y.colptr(n);
    const double *o = O.colptr(n);
    const double d = y[0];
    const bool entry = y[1] > 0.0;
    double eta = o[0], deta = 0.0, eta_e = o[0], deta_m = 0.0;
    for (uword a = 0; a < p0; ++a) {
      eta += y[oB0 + a] * head[a];
      deta += y[odB0 + a] * head[a];
      eta_e += y[oB0e + a] * head[a];
      deta_m += y[odB0m + a] * head[a];
    }
    for (uword k = 0; k < K; ++k) {
      eta += y[oBK + k] * o[k + 1];
      deta += y[odBK + k] * o[k + 1];
      eta_e += y[oBKe + k] * o[k + 1];
      deta_m += y[odBKm + k] * o[k + 1];
    }
    ScaleTerms ts = fp_scale_terms(eta, scale);
    double ll = ts.logS;
    double g_eta = ts.dlogS_deta, g_deta = 0.0, g_eta_e = 0.0;
    if (d > 0.0) {
      double logdeta, dlog;
      if (deta > FP_DETA_EPS) { logdeta = std::log(deta); dlog = 1.0 / deta; }
      else { logdeta = std::log(FP_DETA_EPS) + (deta - FP_DETA_EPS) / FP_DETA_EPS; dlog = 1.0 / FP_DETA_EPS; }
      ll += d * (logdeta - y[2] + ts.g);
      g_eta += d * ts.gprime;
      g_deta += d * dlog;
    }
    if (entry) {
      ScaleTerms te = fp_scale_terms(eta_e, scale);
      ll -= te.logS;
      g_eta_e = -te.dlogS_deta;
    }
    // loss = -ll / N + penalties; convert log-likelihood slopes to loss slopes
    loss -= ll * invN;
    double L_eta = -g_eta * invN, L_deta = -g_deta * invN, L_eta_e = -g_eta_e * invN;
    double L_deta_m = 0.0;
    double v = FP_DETA_EPS - deta;
    if (v > 0.0) { loss += FP_MONO_PEN * v * v * invN; L_deta -= 2.0 * FP_MONO_PEN * v * invN; }
    v = FP_DETA_EPS - deta_m;
    if (v > 0.0) { loss += FP_MONO_PEN * v * v * invN; L_deta_m = -2.0 * FP_MONO_PEN * v * invN; }
    dO(0, n) = L_eta + L_eta_e;
    for (uword k = 0; k < K; ++k)
      dO(k + 1, n) = L_eta * y[oBK + k] + L_deta * y[odBK + k] + L_eta_e * y[oBKe + k] +
                     L_deta_m * y[odBKm + k];
    for (uword a = 0; a < p0; ++a)
      dh[a] += L_eta * y[oB0 + a] + L_deta * y[odB0 + a] + L_eta_e * y[oB0e + a] +
               L_deta_m * y[odB0m + a];
  }
  if (dhead) *dhead = dh;
  return loss;
}

// Task 3: Cox KAN. Y row 0 = time, row 1 = event.
static double cox_task_loss(const mat &O, const mat &Y, mat &dO) {
  vec eta = O.row(0).t(), g;
  double loss = cox_loss_and_grad(eta, Y.row(0).t(), Y.row(1).t(), g);
  dO = g.t();
  return loss;
}

// Dispatch including the tasks with head parameters (FP-KAN).
static double loss_and_grad_head(int task, const mat &O, const mat &Y, const vec &head,
                                 mat &dO, vec *dhead) {
  if (task >= 4) return fp_loss_and_grad(task - 4, O, Y, head, dO, dhead);
  if (task != 3) Rcpp::stop("Unknown task code %d.", task);
  if (dhead) dhead->zeros(head.n_elem);
  return cox_task_loss(O, Y, dO);
}

// Smoothness penalty shrinking every edge toward a linear function:
// P = smooth * sum_edges [ sum_b (ws * D2 c)_b^2 + wb^2 ], where D2 takes
// second differences of the spline coefficients along the basis index. On a
// uniform grid the null space of D2 is the linear functions (B-splines
// reproduce x exactly with Greville-abscissa coefficients), and wb carries
// the nonlinear silu base term, so as smooth grows the network tends to a
// linear predictor. The product ws * D2 c is penalized so the penalty
// cannot be dodged by rescaling c against ws. Adds its gradient to G.
static double smooth_value_grad(const Layer &L, double smooth, Grad &G) {
  const uword nout = L.nout(), nin = L.nin(), nb = L.nb();
  double pen = 0.0;
  for (uword i = 0; i < nin; ++i) {
    for (uword o = 0; o < nout; ++o) {
      const double w = L.ws(o, i);
      double ssq = 0.0;
      for (uword b = 0; b + 2 < nb; ++b) {
        const double d2 = L.C(o, b, i) - 2.0 * L.C(o, b + 1, i) + L.C(o, b + 2, i);
        ssq += d2 * d2;
        const double g = 2.0 * smooth * w * w * d2;
        G.C(o, b, i) += g;
        G.C(o, b + 1, i) -= 2.0 * g;
        G.C(o, b + 2, i) += g;
      }
      const double wb = L.wb(o, i);
      pen += w * w * ssq + wb * wb;
      G.ws(o, i) += 2.0 * smooth * w * ssq;
      G.wb(o, i) += 2.0 * smooth * wb;
    }
  }
  return smooth * pen;
}

// Group penalty shrinking time-varying effects toward proportional ones
// (FP-KAN only). Outputs 1..K of the last layer multiply the time bases
// s_k(log t), so the edges from input i into those outputs form input i's
// time-varying part. With e_{k,i} = ws^2 |c|^2 + wb^2 for edge (k, i),
//   P = sum_i tve_i * sqrt(sum_{k >= 1} e_{k,i} + eps),
// a group lasso: a whole input's time-varying part is shrunk at once, and
// its proportional part (output 0) is left alone. In the additive network
// the inputs are the covariates. tve holds one weight per input (adaptive
// group lasso) or a single weight for all. Adds its gradient to G.
static double tve_value_grad(const Layer &L, const vec &tve, Grad &G) {
  const uword nout = L.nout(), nin = L.nin(), nb = L.nb();
  const double eps = 1e-8;
  if (tve.n_elem != 1 && tve.n_elem != nin)
    Rcpp::stop("`tve` must have length 1 or the number of last-layer inputs.");
  double pen = 0.0;
  for (uword i = 0; i < nin; ++i) {
    const double ti = tve.n_elem == 1 ? tve[0] : tve[i];
    if (ti <= 0.0) continue;
    double e = 0.0;
    for (uword o = 1; o < nout; ++o) {
      double csq = 0.0;
      for (uword b = 0; b < nb; ++b) csq += L.C(o, b, i) * L.C(o, b, i);
      e += L.ws(o, i) * L.ws(o, i) * csq + L.wb(o, i) * L.wb(o, i);
    }
    const double g = std::sqrt(e + eps);
    pen += ti * g;
    const double f = ti / g;  // d(ti * g) / d(e) = ti / (2 g); times the 2 of d(e)
    for (uword o = 1; o < nout; ++o) {
      const double w = L.ws(o, i);
      double csq = 0.0;
      for (uword b = 0; b < nb; ++b) {
        csq += L.C(o, b, i) * L.C(o, b, i);
        G.C(o, b, i) += f * w * w * L.C(o, b, i);
      }
      G.ws(o, i) += f * w * csq;
      G.wb(o, i) += f * L.wb(o, i);
    }
  }
  return pen;
}

// Full loss (data + regularization) and gradients for one batch.
static double batch_step(const std::vector<Layer> &net, const vec &head, const mat &X,
                         const mat &Y, int task, double lam, double mu1, double mu2,
                         std::vector<Grad> &grads, vec &dhead, std::vector<Cache> &caches,
                         int threads, double *reg_out, double smooth = 0.0,
                         const vec &tve = vec()) {
  const size_t L = net.size();
  mat A = X, Z;
  for (size_t l = 0; l < L; ++l) {
    layer_forward(net[l], A, Z, &caches[l], threads);
    A.swap(Z);
  }
  mat dO;
  double loss = loss_and_grad_head(task, A, Y, head, dO, &dhead);
  double reg = 0.0;
  mat dY = dO, dX;
  for (size_t l = L; l-- > 0;) {
    grads[l].zeros_like(net[l]);
    mat Gr;
    if (lam > 0.0) {
      mat Aedge = layer_edge_scale(net[l], caches[l], threads);
      reg += reg_value_grad(Aedge, lam, mu1, mu2, Gr);
    }
    layer_backward(net[l], caches[l], dY, Gr, grads[l], dX, l > 0, threads);
    if (smooth > 0.0) reg += smooth_value_grad(net[l], smooth, grads[l]);
    if (tve.n_elem && tve.max() > 0.0 && task >= 4 && l + 1 == L) reg += tve_value_grad(net[l], tve, grads[l]);
    if (l > 0) dY.swap(dX);
  }
  if (reg_out) *reg_out = reg;
  return loss + reg;
}

// ---------------------------------------------------------------------------
// Grid update / extension (paper section 2.4 and implementation note 3).
//
// For input i, the new grid mixes G+1 sample quantiles with a uniform grid
// over the sample range (weight grid_eps on the uniform part), is extended by
// k knots on each side with the average step, and every outgoing spline is
// refit by ridge-stabilized least squares so the new spline matches the old
// one on the sample. All nout splines of an input share one basis, hence one
// Cholesky factorization with nout right-hand sides.

static void layer_regrid(Layer &L, const mat &X, int G, double grid_eps) {
  const int nin = (int)L.nin(), nout = (int)L.nout(), k = L.k, kp = k + 1;
  const int N = (int)X.n_cols;
  const int nk_new = G + 2 * k + 1, nb_new = G + k;
  const int nk_old = (int)L.nk(), nb_old = (int)L.nb();
  mat knots_new(nk_new, nin);
  cube C_new(nout, nb_new, nin, fill::zeros);
  double val[KMAX + 1], der[KMAX + 1];
  for (int i = 0; i < nin; ++i) {
    vec xs = sort(X.row(i).t());
    double lo = xs[0], hi = xs[N - 1];
    vec grid(G + 1);
    if (hi - lo < 1e-8) {
      lo -= 1.0;
      hi += 1.0;
      for (int g = 0; g <= G; ++g) grid[g] = lo + (hi - lo) * g / G;
    } else {
      for (int g = 0; g <= G; ++g) {
        uword idx = (uword)std::floor((double)g * (N - 1) / G + 0.5);
        double adaptive = xs[idx];
        double uniform = lo + (hi - lo) * g / G;
        grid[g] = grid_eps * uniform + (1.0 - grid_eps) * adaptive;
      }
    }
    double h = (grid[G] - grid[0]) / G;
    double *t = knots_new.colptr(i);
    for (int a = 0; a < k; ++a) t[a] = grid[0] - (k - a) * h;
    for (int g = 0; g <= G; ++g) t[k + g] = grid[g];
    for (int a = 1; a <= k; ++a) t[k + G + a] = grid[G] + a * h;
    // make the right-most knot slightly larger so the sample max is inside
    t[nk_new - 1] += 1e-9 * (1.0 + std::fabs(t[nk_new - 1]));

    // old spline values (spline part only, without ws) and new normal equations
    mat BtB(nb_new, nb_new, fill::zeros);
    mat BtY(nb_new, nout, fill::zeros);
    std::vector<double> yold(nout);
    const double *told = L.knots.colptr(i);
    for (int n = 0; n < N; ++n) {
      const double x = X(i, n);
      std::fill(yold.begin(), yold.end(), 0.0);
      int f = bspline_eval(told, nk_old, k, x, val, der);
      if (f != INT32_MIN) {
        for (int m = 0; m < kp; ++m) {
          int b = f + m;
          if (b < 0 || b >= nb_old || val[m] == 0.0) continue;
          const double *cc = L.C.slice(i).colptr(b);
          for (int j = 0; j < nout; ++j) yold[j] += val[m] * cc[j];
        }
      }
      f = bspline_eval(t, nk_new, k, x, val, der);
      if (f == INT32_MIN) continue;
      for (int m = 0; m < kp; ++m) {
        int b = f + m;
        if (b < 0 || b >= nb_new || val[m] == 0.0) continue;
        for (int m2 = 0; m2 < kp; ++m2) {
          int b2 = f + m2;
          if (b2 < 0 || b2 >= nb_new) continue;
          BtB(b, b2) += val[m] * val[m2];
        }
        for (int j = 0; j < nout; ++j) BtY(b, j) += val[m] * yold[j];
      }
    }
    double ridge = 1e-6 * (arma::trace(BtB) / nb_new) + 1e-10;
    BtB.diag() += ridge;
    mat sol;
    bool ok = arma::solve(sol, BtB, BtY, solve_opts::likely_sympd + solve_opts::no_approx);
    if (!ok) sol = arma::pinv(BtB) * BtY;
    C_new.slice(i) = sol.t();
  }
  L.knots = knots_new;
  L.C = C_new;
}

static void net_regrid(std::vector<Layer> &net, const mat &X, int G, double grid_eps,
                       int threads) {
  mat A = X, Z;
  for (size_t l = 0; l < net.size(); ++l) {
    layer_regrid(net[l], A, G, grid_eps);
    if (l + 1 < net.size()) {
      layer_forward(net[l], A, Z, nullptr, threads);
      A.swap(Z);
    }
  }
}

// ---------------------------------------------------------------------------
// Adam.

struct AdamState {
  std::vector<Grad> m, v;
  vec hm, hv;
  long t = 0;
  void init(const std::vector<Layer> &net, uword n_head) {
    m.resize(net.size());
    v.resize(net.size());
    for (size_t l = 0; l < net.size(); ++l) {
      m[l].zeros_like(net[l]);
      v[l].zeros_like(net[l]);
    }
    hm.zeros(n_head);
    hv.zeros(n_head);
  }
};

static inline void adam_block(double *p, const double *g, double *m, double *v, size_t n,
                              double lr_t, double b1, double b2, double eps) {
  for (size_t a = 0; a < n; ++a) {
    m[a] = b1 * m[a] + (1.0 - b1) * g[a];
    v[a] = b2 * v[a] + (1.0 - b2) * g[a] * g[a];
    p[a] -= lr_t * m[a] / (std::sqrt(v[a]) + eps);
  }
}

static void adam_step(std::vector<Layer> &net, const std::vector<Grad> &grads, vec &head,
                      const vec &dhead, AdamState &st, double lr) {
  const double b1 = 0.9, b2 = 0.999, eps = 1e-8;
  st.t += 1;
  double lr_t = lr * std::sqrt(1.0 - std::pow(b2, (double)st.t)) / (1.0 - std::pow(b1, (double)st.t));
  for (size_t l = 0; l < net.size(); ++l) {
    Layer &L = net[l];
    const Grad &g = grads[l];
    adam_block(L.C.memptr(), g.C.memptr(), st.m[l].C.memptr(), st.v[l].C.memptr(), L.C.n_elem, lr_t, b1, b2, eps);
    adam_block(L.wb.memptr(), g.wb.memptr(), st.m[l].wb.memptr(), st.v[l].wb.memptr(), L.wb.n_elem, lr_t, b1, b2, eps);
    adam_block(L.ws.memptr(), g.ws.memptr(), st.m[l].ws.memptr(), st.v[l].ws.memptr(), L.ws.n_elem, lr_t, b1, b2, eps);
    adam_block(L.bias.memptr(), g.bias.memptr(), st.m[l].bias.memptr(), st.v[l].bias.memptr(), L.bias.n_elem, lr_t, b1, b2, eps);
  }
  if (head.n_elem)
    adam_block(head.memptr(), dhead.memptr(), st.hm.memptr(), st.hv.memptr(), head.n_elem, lr_t, b1, b2, eps);
}

// ---------------------------------------------------------------------------
// Exported entry points.

// [[Rcpp::export]]
List kan_init_cpp(IntegerVector sizes, int G, int k, double noise_scale,
                  double grid_lo, double grid_hi, double seed) {
  if (k < 0 || k > KMAX) stop("`k` must be between 0 and %d.", KMAX);
  if (G < 1) stop("`grid` must be at least 1.");
  Rng rng((uint64_t)seed);
  std::vector<Layer> net;
  for (int l = 0; l + 1 < sizes.size(); ++l) {
    Layer L;
    const int nin = sizes[l], nout = sizes[l + 1];
    const int nb = G + k, nk = G + 2 * k + 1;
    L.k = k;
    L.knots.set_size(nk, nin);
    double h = (grid_hi - grid_lo) / G;
    for (int i = 0; i < nin; ++i)
      for (int a = 0; a < nk; ++a) L.knots(a, i) = grid_lo + (a - k) * h;
    L.C.set_size(nout, nb, nin);
    for (uword a = 0; a < L.C.n_elem; ++a) L.C[a] = noise_scale * rng.norm();
    L.wb.set_size(nout, nin);
    double sc = 1.0 / std::sqrt((double)nin);
    for (uword a = 0; a < L.wb.n_elem; ++a) L.wb[a] = sc * (2.0 * rng.unif() - 1.0);
    L.ws.set_size(nout, nin);
    L.ws.fill(sc);
    L.bias.zeros(nout);
    net.push_back(L);
  }
  return layers_to_list(net);
}

// [[Rcpp::export]]
arma::mat kan_forward_cpp(List layers, const arma::mat &X, int threads) {
  std::vector<Layer> net = layers_from_list(layers);
  mat O = net_forward(net, X.t(), threads);
  return O.t();
}

// [[Rcpp::export]]
List kan_regrid_cpp(List layers, const arma::mat &X, int G, double grid_eps, int threads) {
  std::vector<Layer> net = layers_from_list(layers);
  net_regrid(net, X.t(), G, grid_eps, threads);
  return layers_to_list(net);
}

// Per-layer edge magnitudes A[j,i] = mean_n |phi_{j,i}(x_n)| on data X.
// [[Rcpp::export]]
List kan_edge_scale_cpp(List layers, const arma::mat &X, int threads) {
  std::vector<Layer> net = layers_from_list(layers);
  List out(net.size());
  mat A = X.t(), Z;
  for (size_t l = 0; l < net.size(); ++l) {
    Cache c;
    layer_forward(net[l], A, Z, &c, threads);
    out[l] = layer_edge_scale(net[l], c, threads);
    A.swap(Z);
  }
  return out;
}

// Activations entering every layer (list of n x nin matrices; the last
// element is the network output).
// [[Rcpp::export]]
List kan_activations_cpp(List layers, const arma::mat &X, int threads) {
  std::vector<Layer> net = layers_from_list(layers);
  List out(net.size() + 1);
  mat A = X.t(), Z;
  out[0] = X;
  for (size_t l = 0; l < net.size(); ++l) {
    layer_forward(net[l], A, Z, nullptr, threads);
    A.swap(Z);
    out[l + 1] = A.t();
  }
  return out;
}

// Edge functions of one layer on a grid: xgrid is npts x nin, returns an
// npts x nout x nin array of phi_{j,i}(xgrid[, i]).
// [[Rcpp::export]]
arma::cube kan_edge_values_cpp(List layer, const arma::mat &xgrid) {
  Layer L = layer_from_list(layer);
  const int nin = (int)L.nin(), nout = (int)L.nout(), nb = (int)L.nb();
  const int nk = (int)L.nk(), kp = L.k + 1;
  const int P = (int)xgrid.n_rows;
  cube out(P, nout, nin, fill::zeros);
  double val[KMAX + 1], der[KMAX + 1];
  for (int i = 0; i < nin; ++i) {
    for (int p = 0; p < P; ++p) {
      const double x = xgrid(p, i);
      const double si = silu(x);
      int f = bspline_eval(L.knots.colptr(i), nk, L.k, x, val, der);
      for (int j = 0; j < nout; ++j) {
        double sv = 0.0;
        if (f != INT32_MIN) {
          for (int m = 0; m < kp; ++m) {
            int b = f + m;
            if (b < 0 || b >= nb) continue;
            sv += val[m] * L.C(j, b, i);
          }
        }
        out(p, j, i) = L.wb(j, i) * si + L.ws(j, i) * sv;
      }
    }
  }
  return out;
}

// B-spline basis matrix (length(x) x nb) on a knot vector; used by tests.
// [[Rcpp::export]]
List kan_bspline_cpp(const arma::vec &knots, int k, const arma::vec &x) {
  const int nk = (int)knots.n_elem, nb = nk - k - 1;
  mat Bm(x.n_elem, nb, fill::zeros), Dm(x.n_elem, nb, fill::zeros);
  double val[KMAX + 1], der[KMAX + 1];
  for (uword r = 0; r < x.n_elem; ++r) {
    int f = bspline_eval(knots.memptr(), nk, k, x[r], val, der);
    if (f == INT32_MIN) continue;
    for (int m = 0; m <= k; ++m) {
      int b = f + m;
      if (b < 0 || b >= nb) continue;
      Bm(r, b) = val[m];
      Dm(r, b) = der[m];
    }
  }
  return List::create(_["basis"] = Bm, _["deriv"] = Dm);
}

// Loss and gradients on one batch; used by the gradient-check tests.
// [[Rcpp::export]]
List kan_loss_grad_cpp(List layers, const arma::mat &X, const arma::mat &Y, int task,
                       double lam, double mu1, double mu2, int threads,
                       Rcpp::NumericVector head = Rcpp::NumericVector::create(),
                       double smooth = 0.0,
                       Rcpp::NumericVector tve = Rcpp::NumericVector::create(0.0)) {
  std::vector<Layer> net = layers_from_list(layers);
  const vec tv = as<vec>(tve);
  std::vector<Grad> grads(net.size());
  std::vector<Cache> caches(net.size());
  vec h = as<vec>(head), dh;
  double reg = 0.0;
  double loss = batch_step(net, h, X.t(), Y.t(), task, lam, mu1, mu2, grads, dh, caches, threads, &reg, smooth, tv);
  List g(net.size());
  for (size_t l = 0; l < net.size(); ++l)
    g[l] = List::create(_["coef"] = grads[l].C, _["wb"] = grads[l].wb,
                        _["ws"] = grads[l].ws, _["bias"] = grads[l].bias);
  return List::create(_["loss"] = loss, _["reg"] = reg, _["grad"] = g,
                      _["grad_head"] = NumericVector(dh.begin(), dh.end()));
}

// [[Rcpp::export]]
List kan_train_cpp(List layers, const arma::mat &X, const arma::mat &Y,
                   const arma::mat &Xval, const arma::mat &Yval, int task,
                   int epochs, int batch_size, double lr, double lam, double mu1,
                   double mu2, int grid_update, double grid_eps,
                   bool early_stopping, int patience, double min_delta,
                   int min_epochs, std::string lr_schedule, double seed,
                   bool verbose, int threads,
                   Rcpp::NumericVector head = Rcpp::NumericVector::create(),
                   double smooth = 0.0,
                   Rcpp::NumericVector tve = Rcpp::NumericVector::create(0.0)) {
  std::vector<Layer> net = layers_from_list(layers);
  const vec tv = as<vec>(tve);
  vec hd = as<vec>(head), dhead;
  const mat Xt = X.t(), Yt = Y.t();
  const mat Xvt = Xval.t(), Yvt = Yval.t();
  const bool has_val = Xval.n_rows > 0;
  const uword N = Xt.n_cols;
  const int G = (int)net[0].nb() - net[0].k;
  Rng rng((uint64_t)seed + 7919ULL);
  AdamState adam;
  adam.init(net, hd.n_elem);
  std::vector<Grad> grads(net.size());
  std::vector<Cache> caches(net.size());
  std::vector<uword> idx(N);
  for (uword a = 0; a < N; ++a) idx[a] = a;
  if (batch_size <= 0 || (uword)batch_size > N) batch_size = (int)N;

  std::vector<double> hist_train, hist_val;
  std::vector<Layer> best = net;
  vec best_head = hd;
  double best_val = arma::datum::inf;
  int best_epoch = 0, wait = 0, epochs_run = 0;
  // grid updates are spread over the first grid_update epochs
  for (int e = 0; e < epochs; ++e) {
    Rcpp::checkUserInterrupt();
    if (e < grid_update) {
      net_regrid(net, Xt, G, grid_eps, threads);
      adam.init(net, hd.n_elem);
      adam.t = 0;
    }
    double lr_e = lr;
    if (lr_schedule == "cosine") lr_e = 0.5 * lr * (1.0 + std::cos(M_PI * e / (double)epochs));
    else if (lr_schedule == "step") lr_e = lr * std::pow(0.5, std::floor(e / (double)std::max(5, epochs / 3)));
    rng.shuffle(idx);
    double tot = 0.0;
    for (uword start = 0; start < N; start += batch_size) {
      uword end = std::min<uword>(N, start + batch_size);
      uvec bi(end - start);
      for (uword a = start; a < end; ++a) bi[a - start] = idx[a];
      mat Xb = Xt.cols(bi), Yb = Yt.cols(bi);
      double loss = batch_step(net, hd, Xb, Yb, task, lam, mu1, mu2, grads, dhead, caches,
                               threads, nullptr, smooth, tv);
      tot += loss * (double)(end - start);
      adam_step(net, grads, hd, dhead, adam, lr_e);
    }
    double train_loss = tot / (double)N;
    hist_train.push_back(train_loss);
    epochs_run = e + 1;
    double vloss = NA_REAL;
    if (has_val) {
      mat O = net_forward(net, Xvt, threads), dO;
      vloss = loss_and_grad_head(task, O, Yvt, hd, dO, nullptr);
      hist_val.push_back(vloss);
      if (vloss < best_val - min_delta) {
        best_val = vloss;
        best = net;
        best_head = hd;
        best_epoch = e + 1;
        wait = 0;
      } else {
        ++wait;
      }
    }
    if (verbose && (e == 0 || (e + 1) % 10 == 0)) {
      if (has_val) Rprintf("epoch %4d  train %.6f  val %.6f\n", e + 1, train_loss, vloss);
      else Rprintf("epoch %4d  train %.6f\n", e + 1, train_loss);
    }
    if (has_val && early_stopping && e + 1 >= min_epochs && wait >= patience) break;
  }
  if (has_val && early_stopping && best_epoch > 0) { net = best; hd = best_head; }
  else best_epoch = epochs_run;
  NumericVector hv(0);
  if (has_val) hv = wrap(hist_val);
  return List::create(_["layers"] = layers_to_list(net),
                      _["head"] = NumericVector(hd.begin(), hd.end()),
                      _["train_loss"] = wrap(hist_train),
                      _["val_loss"] = hv,
                      _["best_epoch"] = best_epoch,
                      _["epochs_run"] = epochs_run);
}
