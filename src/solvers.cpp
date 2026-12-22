// Native inner loops of the exact solvers, called with .Call() from R:
//   ebs_matern_band()  1-d Matern: marginal likelihood, gradient, posterior
//   ebs_exp_vem()      variational EM of veb_reg()'s exponential families
//   ebs_bm_*()         recursions of the binary Markov solver
// Work space comes from R_alloc() (released by R when .Call() returns), so an
// R error or a user interrupt inside these functions cannot leak memory.

#include <R.h>
#include <Rinternals.h>
#include <Rmath.h>
#include <R_ext/Utils.h>
#include <algorithm>
#include <cmath>

namespace {

double* dbl_alloc(R_xlen_t n) {
  double* p = (double*) R_alloc((size_t) std::max<R_xlen_t>(n, 1), sizeof(double));
  std::fill(p, p + n, 0.0);
  return p;
}

SEXP named_list(int n, const char** names) {
  SEXP out = PROTECT(Rf_allocVector(VECSXP, n));
  SEXP nm = PROTECT(Rf_allocVector(STRSXP, n));
  for (int i = 0; i < n; i++) SET_STRING_ELT(nm, i, Rf_mkChar(names[i]));
  Rf_setAttrib(out, R_NamesSymbol, nm);
  UNPROTECT(2);
  return out;
}

// Allocate a numeric vector (or nr x nc matrix) stored as element i of `lst`.
double* put_vec(SEXP lst, int i, R_xlen_t n) {
  SET_VECTOR_ELT(lst, i, Rf_allocVector(REALSXP, n));
  double* p = REAL(VECTOR_ELT(lst, i));
  std::fill(p, p + n, 0.0);
  return p;
}

double* put_mat(SEXP lst, int i, int nr, int nc) {
  SET_VECTOR_ELT(lst, i, Rf_allocMatrix(REALSXP, nr, nc));
  double* p = REAL(VECTOR_ELT(lst, i));
  std::fill(p, p + (R_xlen_t) nr * nc, 0.0);
  return p;
}

// ---- symmetric banded matrices ------------------------------------------
// Lower band storage: entry (i, j), 0 <= i - j <= b, is M[(i - j) + j * (b + 1)].

struct Band {
  int m, b, w;
  Band(int m_, int b_) : m(m_), b(b_), w(b_ + 1) {}
  R_xlen_t size() const { return (R_xlen_t) m * w; }
  R_xlen_t at(int i, int j) const { return (i - j) + (R_xlen_t) j * w; }

  // In-place Cholesky factorization M = L L'; false if M is not positive definite.
  bool chol(double* M, double* logdet) const {
    long double ld = 0;
    for (int j = 0; j < m; j++) {
      double d = M[at(j, j)];
      for (int k = std::max(0, j - b); k < j; k++) d -= M[at(j, k)] * M[at(j, k)];
      if (!(d > 0) || !R_FINITE(d)) return false;
      d = std::sqrt(d);
      M[at(j, j)] = d;
      ld += std::log(d);
      const int last = std::min(m - 1, j + b);
      for (int i = j + 1; i <= last; i++) {
        double v = M[at(i, j)];
        for (int k = std::max(0, i - b); k < j; k++) v -= M[at(i, k)] * M[at(j, k)];
        M[at(i, j)] = v / d;
      }
    }
    *logdet = (double) (2 * ld);
    return true;
  }

  // Solve L L' z = z in place.
  void solve(const double* L, double* z) const {
    for (int i = 0; i < m; i++) {
      double v = z[i];
      for (int k = std::max(0, i - b); k < i; k++) v -= L[at(i, k)] * z[k];
      z[i] = v / L[at(i, i)];
    }
    for (int i = m - 1; i >= 0; i--) {
      double v = z[i];
      const int last = std::min(m - 1, i + b);
      for (int k = i + 1; k <= last; k++) v -= L[at(k, i)] * z[k];
      z[i] = v / L[at(i, i)];
    }
  }

  // Entries of (L L')^{-1} inside the band (Takahashi's recursion).
  void selinv(const double* L, double* S) const {
    for (int i = m - 1; i >= 0; i--) {
      const double lii = L[at(i, i)];
      const int last = std::min(m - 1, i + b);
      for (int j = last; j >= i; j--) {
        double v = (i == j) ? 1 / lii : 0.0;
        for (int k = i + 1; k <= last; k++) {
          v -= L[at(k, i)] * (k >= j ? S[at(k, j)] : S[at(j, k)]);
        }
        S[at(j, i)] = v / lii;
      }
    }
  }

  void multiply(const double* M, const double* z, double* out) const {
    std::fill(out, out + m, 0.0);
    for (int j = 0; j < m; j++) {
      out[j] += M[at(j, j)] * z[j];
      const int last = std::min(m - 1, j + b);
      for (int i = j + 1; i <= last; i++) {
        out[i] += M[at(i, j)] * z[j];
        out[j] += M[at(i, j)] * z[i];
      }
    }
  }

  // tr(S M) for symmetric S and M, using the entries of S inside the band.
  double trace(const double* S, const double* M) const {
    long double t = 0;
    for (int j = 0; j < m; j++) {
      t += S[at(j, j)] * M[at(j, j)];
      const int last = std::min(m - 1, j + b);
      for (int i = j + 1; i <= last; i++) t += 2 * S[at(i, j)] * M[at(i, j)];
    }
    return (double) t;
  }
};

double dot(const double* a, const double* b, int n) {
  long double t = 0;
  for (int i = 0; i < n; i++) t += (long double) a[i] * b[i];
  return (double) t;
}

double wdot(const double* w, const double* a, const double* b, int n) {
  long double t = 0;
  for (int i = 0; i < n; i++) t += (long double) w[i] * a[i] * b[i];
  return (double) t;
}

const double LOG_SQRT_2PI = M_LN_SQRT_2PI;

}  // namespace

// ---- 1-d Matern -----------------------------------------------------------
//
// Model: x ~ N(beta + A w, diag(s^2)), w ~ N(0, Q^{-1}) with
//   Q = tau^2 sum_k binom_k kappa^(2 (alpha - k)) G_k,
// all matrices banded. G_: band storage of G_0..G_alpha, one per column.
// At_p, At_i, At_x: the rows of A (t(A) in compressed column form).
// beta_: NULL for the empirical Bayes (profiled) intercept, else its value.
//
// Quadratic forms are in residual form with x centred, as in
// .exact_matern_sufficient_stats(). Returns NULL if a precision matrix is not
// numerically positive definite. `grad` holds the derivatives of the log
// marginal likelihood with respect to log(range), log(sigma), a variance added
// to every s_i^2, and the log of a common factor of s.
extern "C" SEXP ebs_matern_band(SEXP kappa_, SEXP tau_, SEXP nu_, SEXP binom_,
                                SEXP G_, SEXP At_p, SEXP At_i, SEXP At_x,
                                SEXP x_, SEXP s_, SEXP beta_, SEXP posterior_) {
  const int n = LENGTH(x_), K = Rf_ncols(G_), alpha = K - 1;
  const int bw = INTEGER(Rf_getAttrib(G_, Rf_install("bandwidth")))[0];
  const int m = Rf_nrows(G_) / (bw + 1);
  const Band B(m, bw);
  const R_xlen_t nb = B.size();
  const double kappa = Rf_asReal(kappa_), tau = Rf_asReal(tau_), nu = Rf_asReal(nu_);
  const double *binom = REAL(binom_), *G = REAL(G_), *Ax = REAL(At_x), *x = REAL(x_), *s = REAL(s_);
  const int *Ap = INTEGER(At_p), *Ai = INTEGER(At_i);
  const bool eb = Rf_isNull(beta_), want_post = Rf_asLogical(posterior_) == TRUE;

  // Q and dQ / d log(range); d log(kappa) / d log(range) = -1, and tau^2 is
  // proportional to kappa^(-2 nu).
  double *Q = dbl_alloc(nb), *dQ = dbl_alloc(nb);
  for (int k = 0; k < K; k++) {
    const double e = 2.0 * (alpha - k);
    const double c = tau * tau * binom[k] * std::pow(kappa, e);
    const double* g = G + (R_xlen_t) k * nb;
    for (R_xlen_t i = 0; i < nb; i++) {
      Q[i] += c * g[i];
      dQ[i] += c * (2 * nu - e) * g[i];
    }
  }

  double *W = dbl_alloc(n);
  long double sw = 0, swx = 0, logdet_D = 0;
  for (int i = 0; i < n; i++) {
    W[i] = 1 / (s[i] * s[i]);
    sw += W[i];
    swx += (long double) W[i] * x[i];
    logdet_D += 2 * std::log(s[i]);
  }

  double *LQ = dbl_alloc(nb), *LP = dbl_alloc(nb), logdet_Q, logdet_P;
  std::copy(Q, Q + nb, LQ);
  std::copy(Q, Q + nb, LP);
  for (int i = 0; i < n; i++) {
    for (int p = Ap[i]; p < Ap[i + 1]; p++) {
      for (int q = Ap[i]; q <= p; q++) LP[B.at(Ai[p], Ai[q])] += W[i] * Ax[p] * Ax[q];
    }
  }
  if (!B.chol(LQ, &logdet_Q) || !B.chol(LP, &logdet_P)) return R_NilValue;

  // For data v: w = Q_post^{-1} A' W v, r = v - A w and Q w.
  auto residual_form = [&](const double* v, double* w, double* r, double* Qw) {
    std::fill(w, w + m, 0.0);
    for (int i = 0; i < n; i++) {
      for (int p = Ap[i]; p < Ap[i + 1]; p++) w[Ai[p]] += Ax[p] * (W[i] * v[i]);
    }
    B.solve(LP, w);
    for (int i = 0; i < n; i++) {
      double f = 0;
      for (int p = Ap[i]; p < Ap[i + 1]; p++) f += Ax[p] * w[Ai[p]];
      r[i] = v[i] - f;
    }
    B.multiply(Q, w, Qw);
  };

  const double x_bar = (double) (swx / sw);
  double *v = dbl_alloc(n), *w = dbl_alloc(m), *r = dbl_alloc(n), *Qw = dbl_alloc(m);
  for (int i = 0; i < n; i++) v[i] = x[i] - x_bar;
  residual_form(v, w, r, Qw);
  double delta = eb ? 0.0 : Rf_asReal(beta_) - x_bar;
  if (eb || delta != 0) {
    double *w1 = dbl_alloc(m), *r1 = dbl_alloc(n), *Qw1 = dbl_alloc(m);
    std::fill(v, v + n, 1.0);
    residual_form(v, w1, r1, Qw1);
    if (eb) {
      const double quad_u = wdot(W, r1, r1, n) + dot(w1, Qw1, m);
      if (!(quad_u > 0) || !R_FINITE(quad_u)) return R_NilValue;
      delta = (wdot(W, r1, r, n) + dot(w1, Qw, m)) / quad_u;
    }
    for (int i = 0; i < n; i++) r[i] -= delta * r1[i];
    for (int j = 0; j < m; j++) {
      w[j] -= delta * w1[j];
      Qw[j] -= delta * Qw1[j];
    }
  }
  const double beta = eb ? x_bar + delta : Rf_asReal(beta_);
  const double wQw = dot(w, Qw, m);
  const double loglik = -0.5 * (n * M_LN_2PI + (double) logdet_D - logdet_Q + logdet_P +
                                wdot(W, r, r, n) + wQw);

  // Posterior (co)variances of w inside the band, and Var(A w).
  double *SP = dbl_alloc(nb), *fv = dbl_alloc(n);
  B.selinv(LP, SP);
  for (int i = 0; i < n; i++) {
    double t = 0;
    for (int p = Ap[i]; p < Ap[i + 1]; p++) {
      t += Ax[p] * Ax[p] * SP[B.at(Ai[p], Ai[p])];
      for (int q = Ap[i]; q < p; q++) t += 2 * Ax[p] * Ax[q] * SP[B.at(Ai[p], Ai[q])];
    }
    fv[i] = std::max(t, 0.0);
  }

  const char* nms[] = {"log_marginal", "beta", "grad", "latent_mean", "latent_var",
                       "obs_mean", "obs_var"};
  SEXP out = PROTECT(named_list(want_post ? 7 : 3, nms));
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(loglik));
  SET_VECTOR_ELT(out, 1, Rf_ScalarReal(beta));

  // Gradient: the posterior mean and the profiled intercept are stationary, so
  //   d loglik / d eta = (tr(Q^{-1} dQ) - tr(Q_post^{-1} dQ) - w' dQ w) / 2,
  //   d loglik / d s_i^2 = -([Sigma^{-1}]_ii - [Sigma^{-1} (x - beta)]_i^2) / 2,
  // and dQ = -2 Q for log(sigma).
  double *SQ = dbl_alloc(nb), *dQw = dbl_alloc(m), *grad = put_vec(out, 2, 4);
  B.selinv(LQ, SQ);
  B.multiply(dQ, w, dQw);
  grad[0] = 0.5 * (B.trace(SQ, dQ) - B.trace(SP, dQ) - dot(w, dQw, m));
  grad[1] = B.trace(SP, Q) + wQw - m;
  long double g_add = 0, g_mult = 0;
  for (int i = 0; i < n; i++) {
    const double a = W[i] * r[i];
    const double g = -0.5 * (W[i] * (1 - W[i] * fv[i]) - a * a);
    g_add += g;
    g_mult += 2 * g / W[i];
  }
  grad[2] = (double) g_add;
  grad[3] = (double) g_mult;

  if (want_post) {
    double *lm = put_vec(out, 3, m), *lv = put_vec(out, 4, m);
    double *om = put_vec(out, 5, n), *ov = put_vec(out, 6, n);
    for (int j = 0; j < m; j++) {
      lm[j] = w[j];
      lv[j] = std::max(SP[B.at(j, j)], 0.0);
    }
    for (int i = 0; i < n; i++) {
      double f = 0;
      for (int p = Ap[i]; p < Ap[i + 1]; p++) f += Ax[p] * w[Ai[p]];
      om[i] = beta + f;
      ov[i] = fv[i];
    }
  }
  UNPROTECT(1);
  return out;
}

// ---- veb_reg(): point-exponential and scale-mixture-of-exponentials -------
//
// Variational EM for x ~ N(Phi theta, diag(1 / w_obs)) with
//   theta_j ~ wt_0 delta_0 + sum_l wt_l Exp(scale = grid_l).
// G = Phi' W Phi, a = diag(G), b = Phi' W x. Sweeps alternate direction. The
// M-step updates the weights; with est_scale (one exponential) also its scale.
// Component formulas as in .expmix_components(): t = s / scale - z, direct for
// t < 5 and through the Mills-ratio continued fraction otherwise.
extern "C" SEXP ebs_exp_vem(SEXP G_, SEXP a_, SEXP b_, SEXP Phi_, SEXP w_obs_, SEXP x_obs_,
                            SEXP c0_, SEXP mu0_, SEXP wt0_, SEXP grid0_, SEXP fix_g_,
                            SEXP est_scale_, SEXP point_exp_, SEXP scale_min_,
                            SEXP maxiter_, SEXP tol_, SEXP conv0_) {
  const int k = LENGTH(a_), L = LENGTH(grid0_), n = LENGTH(x_obs_);
  const int maxiter = Rf_asInteger(maxiter_);
  const double *G = REAL(G_), *a = REAL(a_), *b = REAL(b_), *Phi = REAL(Phi_);
  const double *w_obs = REAL(w_obs_), *x_obs = REAL(x_obs_);
  const double c0 = Rf_asReal(c0_), tol = Rf_asReal(tol_), scale_min = Rf_asReal(scale_min_);
  const bool fix_g = Rf_asLogical(fix_g_) == TRUE, est_scale = Rf_asLogical(est_scale_) == TRUE;
  const bool point_exp = Rf_asLogical(point_exp_) == TRUE;
  bool conv = Rf_asLogical(conv0_) == TRUE;

  const char* nms[] = {"mu", "va", "Pr", "zl", "Hm", "Vm", "w", "grid", "bound", "trace", "converged"};
  SEXP out = PROTECT(named_list(11, nms));
  double *mu = put_vec(out, 0, k), *va = put_vec(out, 1, k), *Pr = put_mat(out, 2, k, L + 1);
  double *zl = put_vec(out, 3, k), *Hm = put_mat(out, 4, k, L), *Vm = put_mat(out, 5, k, L);
  double *wt = put_vec(out, 6, L + 1), *grid = put_vec(out, 7, L);
  std::copy(REAL(mu0_), REAL(mu0_) + k, mu);
  std::copy(REAL(wt0_), REAL(wt0_) + L + 1, wt);
  std::copy(REAL(grid0_), REAL(grid0_) + L, grid);

  double *st = dbl_alloc(k), *log_st = dbl_alloc(k), *nkl = dbl_alloc(k), *rg = dbl_alloc(k);
  double *lw = dbl_alloc(L + 1), *log_wt = dbl_alloc(L + 1), *log_grid = dbl_alloc(L);
  double *h = dbl_alloc(L), *hv = dbl_alloc(L), *fit = dbl_alloc(n), *mu_prev = dbl_alloc(k);
  double *wt_old = dbl_alloc(L + 1), *trace = dbl_alloc(maxiter);
  double st_max = 0;
  for (int j = 0; j < k; j++) {
    st[j] = 1 / std::sqrt(a[j]);
    log_st[j] = std::log(st[j]);
    st_max = std::max(st_max, st[j]);
  }

  // One pass of coordinate updates at the current prior; returns the ELBO.
  auto sweep = [&](bool forward) {
    for (int i = 0; i < k; i++) rg[i] = b[i];
    for (int j = 0; j < k; j++) {
      const double* g = G + (R_xlen_t) j * k;
      if (mu[j] != 0) for (int i = 0; i < k; i++) rg[i] -= g[i] * mu[j];
    }
    for (int l = 0; l <= L; l++) log_wt[l] = wt[l] > 0 ? std::log(wt[l]) : R_NegInf;
    for (int l = 0; l < L; l++) log_grid[l] = std::log(grid[l]);
    for (int o = 0; o < k; o++) {
      const int j = forward ? o : k - 1 - o;
      const double z = mu[j] + rg[j] / a[j], zs = z / st[j];
      const double base = -LOG_SQRT_2PI - 0.5 * zs * zs;
      lw[0] = log_wt[0] + base - log_st[j];
      double mx = lw[0];
      for (int l = 0; l < L; l++) {
        const double rr = st[j] / grid[l], t = rr - zs;
        double ll;
        if (t < 5) {
          const double lp = Rf_pnorm5(t, 0.0, 1.0, 0, 1);
          const double lam = std::exp(-(lp + LOG_SQRT_2PI + 0.5 * t * t));
          h[l] = lam - t;
          hv[l] = std::max(1 - lam * h[l], 0.0);
          ll = 0.5 * (rr - 2 * zs) * rr + lp - log_grid[l];
        } else {
          double cf = 0;
          for (int q = 30; q >= 2; q--) cf = q / (t + cf);
          h[l] = 1 / (t + cf);
          hv[l] = std::max(h[l] * (cf - h[l]), 0.0);
          ll = base - std::log(t + h[l]) - log_grid[l];
        }
        lw[l + 1] = log_wt[l + 1] + ll;
        if (lw[l + 1] > mx) mx = lw[l + 1];
      }
      double tot = 0, hbar = 0;
      for (int l = 0; l <= L; l++) tot += std::exp(lw[l] - mx);
      const double logm = mx + std::log(tot);
      for (int l = 0; l <= L; l++) Pr[j + (R_xlen_t) l * k] = std::exp(lw[l] - logm);
      for (int l = 0; l < L; l++) hbar += Pr[j + (R_xlen_t) (l + 1) * k] * h[l];
      // Total variance without cancellation: E[Var(Z | l)] + Var(E[Z | l]).
      double vz = Pr[j] * hbar * hbar;
      for (int l = 0; l < L; l++) {
        const double dh = h[l] - hbar;
        vz += Pr[j + (R_xlen_t) (l + 1) * k] * (hv[l] + dh * dh);
        Hm[j + (R_xlen_t) l * k] = h[l];
        Vm[j + (R_xlen_t) l * k] = hv[l];
      }
      const double pm = st[j] * hbar, pv = st[j] * st[j] * vz;
      nkl[j] = logm + LOG_SQRT_2PI + log_st[j] + 0.5 * ((z - pm) * (z - pm) + pv) / (st[j] * st[j]);
      const double d = pm - mu[j];
      if (d != 0) {
        const double* g = G + (R_xlen_t) j * k;
        for (int i = 0; i < k; i++) rg[i] -= g[i] * d;
        mu[j] = pm;
      }
      va[j] = pv;
      zl[j] = z;
    }
    std::fill(fit, fit + n, 0.0);
    for (int j = 0; j < k; j++) {
      const double* p = Phi + (R_xlen_t) j * n;
      if (mu[j] != 0) for (int i = 0; i < n; i++) fit[i] += p[i] * mu[j];
    }
    long double rss = 0, tr = 0, kl = 0;
    for (int i = 0; i < n; i++) rss += w_obs[i] * (x_obs[i] - fit[i]) * (x_obs[i] - fit[i]);
    for (int j = 0; j < k; j++) {
      tr += a[j] * va[j];
      kl += nkl[j];
    }
    return (double) (c0 - 0.5 * (rss + tr) + kl);
  };

  double bound = R_NegInf;
  bool g_changed = false;
  int it = 0;
  while (it < maxiter) {
    if (it % 16 == 15) R_CheckUserInterrupt();
    std::copy(mu, mu + k, mu_prev);
    bound = sweep(it % 2 == 0);
    g_changed = false;
    if (!fix_g) {
      std::copy(wt, wt + L + 1, wt_old);
      const double scale_old = grid[0];
      for (int l = 0; l <= L; l++) {
        long double t = 0;
        for (int j = 0; j < k; j++) t += Pr[j + (R_xlen_t) l * k];
        wt[l] = (double) (t / k);
      }
      if (point_exp) {
        wt[0] = std::min(std::max(wt[0], 1e-8), 1 - 1e-8);
        wt[1] = 1 - wt[0];
      } else {
        double tot = 0;
        for (int l = 0; l <= L; l++) tot += (wt[l] = std::max(wt[l], 1e-15));
        for (int l = 0; l <= L; l++) wt[l] /= tot;
      }
      if (est_scale) {
        long double s1 = 0, sm = 0;
        for (int j = 0; j < k; j++) {
          s1 += 1 - Pr[j];
          sm += mu[j];
        }
        if (s1 > 1e-12) grid[0] = std::max((double) (sm / s1), scale_min);
      }
      // Exact change of the ELBO in the M-step.
      long double adj = 0;
      for (int l = 0; l <= L; l++) {
        if (wt[l] == wt_old[l]) continue;
        g_changed = true;
        const double lr = std::log(wt[l] / wt_old[l]);
        for (int j = 0; j < k; j++) adj += Pr[j + (R_xlen_t) l * k] * lr;
      }
      if (grid[0] != scale_old) {
        g_changed = true;
        const double lr = std::log(grid[0] / scale_old), di = 1 / grid[0] - 1 / scale_old;
        for (int j = 0; j < k; j++) adj -= (1 - Pr[j]) * lr + mu[j] * di;
      }
      bound += (double) adj;
    }
    trace[it++] = bound;
    if (it > 1 && std::fabs(bound - trace[it - 2]) < tol * (1 + std::fabs(bound))) {
      double dmax = 0, mmax = 0;
      for (int j = 0; j < k; j++) {
        dmax = std::max(dmax, std::fabs(mu[j] - mu_prev[j]));
        mmax = std::max(mmax, std::fabs(mu[j]));
      }
      if (dmax <= tol * std::max(mmax, st_max)) {
        conv = true;
        break;
      }
    }
  }
  // Posterior and ELBO at the final prior.
  if (!fix_g && g_changed) {
    bound = sweep(true);
    trace[it - 1] = bound;
  }

  SET_VECTOR_ELT(out, 8, Rf_ScalarReal(bound));
  std::copy(trace, trace + it, put_vec(out, 9, it));
  SET_VECTOR_ELT(out, 10, Rf_ScalarLogical(conv));
  UNPROTECT(1);
  return out;
}

// ---- binary Markov chain ----------------------------------------------------
// E: n x 2 emission likelihoods (row maxima scaled to 1); P: 2 x 2 transition
// matrix; init: initial distribution.

// Scaled forward pass. `alpha` (filtered probabilities) and `scale` are only
// returned if full_ is TRUE; `log_scale` is the sum of log(scale).
extern "C" SEXP ebs_bm_forward(SEXP E_, SEXP P_, SEXP init_, SEXP full_) {
  const int n = Rf_nrows(E_);
  const double *E = REAL(E_), *P = REAL(P_), *init = REAL(init_);
  const double p00 = P[0], p10 = P[1], p01 = P[2], p11 = P[3];
  const bool full = Rf_asLogical(full_) == TRUE;
  const char* nms[] = {"log_scale", "alpha", "scale"};
  SEXP out = PROTECT(named_list(full ? 3 : 1, nms));
  double *alpha = full ? put_mat(out, 1, n, 2) : NULL, *scale = full ? put_vec(out, 2, n) : NULL;
  double a0 = 0, a1 = 0;
  long double ls = 0;
  for (int i = 0; i < n; i++) {
    const double b0 = (i == 0 ? init[0] : a0 * p00 + a1 * p10) * E[i];
    const double b1 = (i == 0 ? init[1] : a0 * p01 + a1 * p11) * E[i + (R_xlen_t) n];
    const double c = b0 + b1;
    a0 = b0 / c;
    a1 = b1 / c;
    ls += std::log(c);
    if (full) {
      alpha[i] = a0;
      alpha[i + (R_xlen_t) n] = a1;
      scale[i] = c;
    }
  }
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal((double) ls));
  UNPROTECT(1);
  return out;
}

extern "C" SEXP ebs_bm_backward(SEXP E_, SEXP P_, SEXP scale_) {
  const int n = Rf_nrows(E_);
  const double *E = REAL(E_), *P = REAL(P_), *scale = REAL(scale_);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, 2));
  double *b0 = REAL(out), *b1 = b0 + n;
  b0[n - 1] = b1[n - 1] = 1;
  for (int i = n - 2; i >= 0; i--) {
    const double e0 = E[i + 1] * b0[i + 1], e1 = E[i + 1 + (R_xlen_t) n] * b1[i + 1];
    b0[i] = (P[0] * e0 + P[2] * e1) / scale[i + 1];
    b1[i] = (P[1] * e0 + P[3] * e1) / scale[i + 1];
  }
  UNPROTECT(1);
  return out;
}

// Most probable state path (0/1); ties go to state 0.
extern "C" SEXP ebs_bm_viterbi(SEXP log_E_, SEXP log_P_, SEXP log_init_) {
  const int n = Rf_nrows(log_E_);
  const double *E = REAL(log_E_), *P = REAL(log_P_), *init = REAL(log_init_);
  int* back = (int*) R_alloc((size_t) n * 2, sizeof(int));
  double d0 = init[0] + E[0], d1 = init[1] + E[(R_xlen_t) n];
  for (int i = 1; i < n; i++) {
    const double c00 = d0 + P[0], c10 = d1 + P[1], c01 = d0 + P[2], c11 = d1 + P[3];
    back[2 * (R_xlen_t) i] = c10 > c00;
    back[2 * (R_xlen_t) i + 1] = c11 > c01;
    d0 = std::max(c00, c10) + E[i];
    d1 = std::max(c01, c11) + E[i + (R_xlen_t) n];
  }
  SEXP out = PROTECT(Rf_allocVector(INTSXP, n));
  int* path = INTEGER(out);
  path[n - 1] = d1 > d0;
  for (int i = n - 1; i > 0; i--) path[i - 1] = back[2 * (R_xlen_t) i + path[i]];
  UNPROTECT(1);
  return out;
}
