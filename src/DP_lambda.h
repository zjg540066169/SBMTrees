/*
 *  SBMTrees: Sequential imputation with Bayesian Trees Mixed-Effects models
 *  Copyright (C) 2024 Jungang Zou
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, a copy is available at
 *  https://www.R-project.org/Licenses/GPL-2
 */

#ifndef ARMADILLO_H_
#define ARMADILLO_H_
#include <RcppArmadillo.h>
// [[Rcpp::depends(RcppArmadillo)]]
#endif

#ifndef DIST_H_
#define DIST_H_
#include <RcppDist.h>
// [[Rcpp::depends(RcppArmadillo, RcppDist)]]
#endif

#include <Rcpp.h>
#ifndef UTILS_H_
#define UTILS_H_
#include "utils.h"
#endif
#include <cmath>
#include <limits>
#include <algorithm>
#include <numeric>
#include <R_ext/Applic.h>
#ifndef DP_SAMPLER_H_
#define DP_SAMPLER_H_
#include "DP_sampler.h"
#endif


using namespace Rcpp;

#ifndef CDP_DP_LAMBDA_H_
#define CDP_DP_LAMBDA_H_
/*
 *  Exact update of a centred DP (CDP) block: one algorithm for both blocks of the model, written against the per-unit
 *  Gaussian kernel of the block's atom.
 *
 *  Model of a block (H atoms, labels h = 0..H-1):  stick-breaking variables V_h ~ Beta(1, M) (h < H-1), V_{H-1} = 1, w = stick-breaking of V;
 *  p(M) prop. to 1/M on [N^L, N^U]; hidden atoms Yt_h iid N_p(0, lambda Sigma); centred atoms eta_h = Yt_h - sum_l w_l Yt_l;
 *  lambda ~ IG(a, b); residual block (p = 1): sigma^2 ~ IG(v/2, kv/2), random-effects block: Sigma ~ IW(d, Psi); allocations C_i ~ Cat(w).
 *  Unit i (an observation of the residual block; a subject of the random-effects block) contributes
 *        log p(data_i | eta) = eta' a_i - eta' A_i eta / 2 + const                                     (kernel in the atom eta)
 *    residual block:        A_i = Sigma^-1,  a_i = Sigma^-1 x_i   (x_i observed)
 *    random-effects block:  b_s latent, r_s | b_s ~ N(Z_s b_s, sigma^2 I), b_s | C_s = h ~ N(eta_h, Sigma), b_s integrated out:
 *                           S_s = Z_s Sigma Z_s' + sigma^2 I,  A_s = Z_s' S_s^-1 Z_s,  a_s = Z_s' S_s^-1 r_s.
 *  One sweep (cdp_sweep):
 *     allocations | atoms, w:  P(C_i = h) prop. to w_h exp(eta_h' a_i - eta_h' A_i eta_h / 2)
 *     stick-breaking variables V_h one at a time by Metropolis-Hastings with the atoms integrated out: proposal
 *         V_h' ~ Beta(1 + n_h, M + sum_{l > h} n_l) (n_h = number of units allocated to h), accepted with the ratio of the
 *         collapsed likelihoods at the proposed and the current weights (the Beta factors cancel);
 *         then M | V ~ Gamma(shape H - 1, rate -sum_{h < H-1} log(1 - V_h)) truncated to [N^L, N^U]
 *     unconstrained (hidden) atoms | C, w, lambda, Sigma, jointly: Gaussian with precision Q, Q mean = l,
 *           Q_hg = delta_hg ((lambda Sigma)^-1 + A^(h)) - w_g A^(h) - w_h A^(g) + w_h w_g A_tot,   l_h = a^(h) - w_h a_tot
 *           (A^(h) = sum_{C_i = h} A_i, a^(h) likewise; the collapsed log-likelihood of the stick-breaking variables is
 *           -log|Q|/2 + l'Q^-1 l / 2 + const);  then the centring eta_h = Yt_h - w' Yt
 *     lambda | hidden atoms, Sigma
 *  then the scale draw (cdp_scale_draw): sigma^2 / Sigma | points, atoms, with the points x_i (residual block) or b_s
 *  (random-effects block: b | rest, update_B, is drawn by the caller between the sweep and the scale draw).
 *  The sweep is one function over the abstract unit set cdp_units. Two unit sets implement its per-unit primitives:
 *  cdp_hunits (A_i = Sigma^-1 for every unit: the kernel is evaluated as -(x_i - eta)' Sigma^-1 (x_i - eta) / 2, the precision
 *  of the hidden atoms is A(w) (x) Sigma^-1, so the collapsed likelihood is cdp_loglik; the allocations are drawn through the
 *  kernel matrix of cdp_kern_build and cdp_kern_alloc) and cdp_gunits (general A_i: the collapsed likelihood with Q of size H p,
 *  dense or by the rank-2p Woodbury form).
 *  Model with both blocks: the joint allocation move (cdp_joint_alloc_sweep, once per iteration) draws the random-effects allocation
 *  of a subject and the residual allocations of its rows jointly, with e_s = b_s - eta_{C_s} held fixed.
 */

struct cdp_ss { arma::vec nh; arma::mat S; arma::rowvec sx; arma::mat Sinv; double lambda = 0.0; double N = 0.0; int p = 0; };

inline arma::vec cdp_weights(const arma::vec& V){
  const int H = V.n_elem; arma::vec w = V;
  if(H > 1) w.tail(H - 1) %= arma::cumprod(1.0 - V.head(H - 1));
  return w;
}

// log p(X | B, w, lambda, Sigma) up to terms that do not depend on w:
//   -(p/2) log|A(w)| + (1/2) tr(Sigma^{-1} (U'X)' A(w)^{-1} (U'X))
inline double cdp_loglik(const arma::vec& w, const cdp_ss& ss, arma::mat* Rout = nullptr, arma::mat* Zout = nullptr){
  arma::mat A = arma::diagmat(ss.nh) - ss.nh * w.t() - w * ss.nh.t() + ss.N * (w * w.t());
  A.diag() += 1.0 / ss.lambda;
  arma::mat R = arma::chol(A);                               // upper, A = R'R
  arma::mat Uw = ss.S - w * ss.sx;                           // H x p
  arma::mat Z = arma::solve(arma::trimatl(R.t()), Uw);       // R'Z = U'X, so Z'Z = (U'X)' A^{-1} (U'X)
  const double logdet = 2.0 * arma::sum(arma::log(R.diag()));
  const double quad = arma::trace(ss.Sinv * (Z.t() * Z));
  if(Rout) *Rout = R;
  if(Zout) *Zout = Z;
  return -0.5 * ss.p * logdet + 0.5 * quad;
}

// speed: the inner loops of the kernel build, on one tile column (restrict pointers so that the compiler vectorises
// them; kept out of line (noinline; "inline" only for linkage): the kernel build is faster with them out of line)
#if defined(__GNUC__) || defined(__clang__)
#define CDP_NOINLINE __attribute__((noinline))
#else
#define CDP_NOINLINE
#endif
// q_r = (x_r - e)^2 / 2 and running row minima (same values and the same minimum as "if(q < m) m = q")
static inline CDP_NOINLINE void cdp_kb_q1(const double* __restrict x, double e, double* __restrict col, double* __restrict mh, long n){
  for(long r = 0; r < n; ++r){ const double d = x[r] - e; const double q = 0.5 * d * d; col[r] = q; mh[r] = std::min(mh[r], q); } }
static inline CDP_NOINLINE void cdp_kb_qacc(const double* __restrict x, double e, double* __restrict col, long n){
  for(long r = 0; r < n; ++r){ const double d = x[r] - e; col[r] += d * d; } }
static inline CDP_NOINLINE void cdp_kb_qfin(double* __restrict col, double* __restrict mh, long n){
  for(long r = 0; r < n; ++r){ const double q = col[r] * 0.5; col[r] = q; mh[r] = std::min(mh[r], q); } }
// col_r = exp(m_r - q_r)
static inline CDP_NOINLINE void cdp_kb_exp(double* __restrict col, const double* __restrict mh, long n){
  for(long r = 0; r < n; ++r) col[r] = std::exp(mh[r] - col[r]); }
// average of rho-bar(m, H) = m/(m+1) [1 - (m/(m+2))^(H-1)] over m = n^u, u ~ Uniform(L, U), by R's integrate() routine (QUADPACK dqags)
// with integrate()'s default tolerances and subdivision limit
inline void cdp_rho_fv(double* u, int k, void* ex){
  const double n = static_cast<const double*>(ex)[0], H = static_cast<const double*>(ex)[1];
  for(int i = 0; i < k; ++i){ const double m = std::pow(n, u[i]); u[i] = m / (m + 1.0) * (1.0 - std::pow(m / (m + 2.0), H - 1.0)); }
}
inline double cdp_rho_bar(double n, double H, double L, double U){
  double ex[2] = {n, H}, a = L, b = U, res = 0.0, abserr = 0.0;
  double tol = std::pow(std::numeric_limits<double>::epsilon(), 0.25);   // integrate(): rel.tol = abs.tol = .Machine$double.eps^0.25
  int limit = 100, lenw = 4 * limit, neval = 0, ier = 0, last = 0;       // integrate(): subdivisions = 100
  std::vector<int> iwork(limit); std::vector<double> work(lenw);
  Rdqags(cdp_rho_fv, ex, &a, &b, &tol, &tol, &res, &abserr, &neval, &ier, &limit, &lenw, &last, iwork.data(), work.data());
  if(ier != 0) Rcpp::stop("cdp_rho_bar: numerical integration failed (QUADPACK code %d)", ier);
  return res / (U - L);
}

// Same value as cdp_loglik(w, ss) (up to rounding), in O(H p^2) instead of O(H^3): A is diagonal plus rank 2,
//   A = D + W C W',  D = diag(n_h + 1/lambda),  W = [n, w] (H x 2),  C = [[0, -1], [-1, N]]   (U'U = diag(n) - n w' - w n' + N w w'),
// so (determinant lemma, Woodbury) with G = C^{-1} + W' D^{-1} W (2 x 2), C^{-1} = [[-N, -1], [-1, 0]], |C| = -1:
//   log|A| = sum_h log D_h + log(-det G),   b' A^{-1} b = b' D^{-1} b - y' G^{-1} y,   y = W' D^{-1} b,  b = U'X = S - w (1'X).
// G is formed without cancellation: G11 = -sum n_h a_h, G12 = -sum w_h a_h, G22 = sum w_h^2 / D_h, a_h = (1/lambda) / D_h
// (using sum n_h = N, sum w_h = 1).
inline double cdp_loglik_lowrank(const arma::vec& w, const cdp_ss& ss){
  const int H = w.n_elem, p = ss.p; const double il = 1.0 / ss.lambda;
  const double* n = ss.nh.memptr(); const double* ww = w.memptr();
  double sld = 0.0, g11 = 0.0, g12 = 0.0, g22 = 0.0;
  arma::mat BDB(p, p, arma::fill::zeros); arma::mat Y(2, p, arma::fill::zeros); std::vector<double> b(p);
  for(int h = 0; h < H; ++h){
    const double Dh = n[h] + il, iD = 1.0 / Dh, ah = il * iD;
    sld += std::log(Dh); g11 -= n[h] * ah; g12 -= ww[h] * ah; g22 += ww[h] * ww[h] * iD;
    for(int c = 0; c < p; ++c) b[c] = ss.S(h, c) - ww[h] * ss.sx(c);
    for(int c = 0; c < p; ++c){ Y(0, c) += n[h] * iD * b[c]; Y(1, c) += ww[h] * iD * b[c]; for(int c2 = 0; c2 <= c; ++c2) BDB(c, c2) += b[c] * b[c2] * iD; }
  }
  const double detG = g11 * g22 - g12 * g12;
  if(!(detG < 0.0)) return -INFINITY;
  const double logdet = sld + std::log(-detG);
  // G^{-1} = [[g22, -g12], [-g12, g11]] / detG
  arma::mat ZZ(p, p);
  for(int c = 0; c < p; ++c) for(int c2 = 0; c2 <= c; ++c2){
    const double corr = (g22 * Y(0, c) * Y(0, c2) - g12 * (Y(0, c) * Y(1, c2) + Y(1, c) * Y(0, c2)) + g11 * Y(1, c) * Y(1, c2)) / detG;
    ZZ(c, c2) = BDB(c, c2) - corr; ZZ(c2, c) = ZZ(c, c2); }
  return -0.5 * p * logdet + 0.5 * arma::accu(ss.Sinv % ZZ);
}

// cdp_loglik value by the O(H) route; false (and no throw) if it is not finite
inline bool cdp_loglik_fsafe(const arma::vec& w, const cdp_ss& ss, double& out){
  out = cdp_loglik_lowrank(w, ss);
  return std::isfinite(out);
}

// ---- kernel matrix for the allocation draw ----
// For the centred atoms eta (H x p) and Sinv = Sigma^-1:
//   Et(i, h) = exp(m_i - q_ih),  q_ih = (x_i - eta_h)' Sinv (x_i - eta_h) / 2,  m_i = min_h q_ih,
// so that P(B_i = h) prop. to w_h Et(i, h) (the factor exp(-m_i) depends only on i and cancels).
// speed: Et is stored N x H (observations contiguous within each atom) and built in tiles of 128 observations.
inline void cdp_kern_build(const arma::mat& Xm, const arma::mat& eta, const arma::mat& Sinv, arma::mat& Et){
  const long N = Xm.n_rows; const int H = eta.n_rows, p = Xm.n_cols;
  Et.set_size(N, H);
  // q_ih = |L'(x_i - eta_h)|^2 / 2 with Sinv = L L' (p = 1: L = sqrt(Sinv)); coordinates transformed once
  const arma::mat Lc = arma::chol(Sinv, "lower");
  const arma::mat Xt = Xm * Lc, Ht = eta * Lc;     // rows: transformed points and atoms
  const double* xp = Xt.memptr(); const double* hp = Ht.memptr();
  const long TB = 128; double mh[128];             // row minima m_i of the current tile
  for(long i0 = 0; i0 < N; i0 += TB){
    const long nb = std::min(TB, N - i0);
    for(long r = 0; r < nb; ++r) mh[r] = INFINITY;
    for(int h = 0; h < H; ++h){                          // q_ih and the row minima m_i
      double* col = Et.colptr(h) + i0;
      if(p == 1) cdp_kb_q1(xp + i0, hp[h], col, mh, nb);
      else{
        for(long r = 0; r < nb; ++r) col[r] = 0.0;
        for(int c = 0; c < p; ++c) cdp_kb_qacc(xp + i0 + (long)c * N, hp[h + (long)c * H], col, nb);
        cdp_kb_qfin(col, mh, nb); }
    }
    for(int h = 0; h < H; ++h) cdp_kb_exp(Et.colptr(h) + i0, mh, nb);   // Et(i, h) = exp(m_i - q_ih)
  }
}
// allocations from the kernel matrix: B_i ~ P(B_i = h) prop. to w_h N(x_i; eta_h, Sigma), one uniform per observation as in the direct draw.
// speed: the running sums of w_h Et(i, h) over h are formed for 128 rows at a time (each row with the same products and additions
// in the same order as the linear scan) and the first h with u <= running sum is found by bisection (the running sums do not
// decrease): the same draws as the linear scan.
inline void cdp_kern_alloc(const arma::mat& Et, const arma::mat& Xm, const arma::mat& eta, const arma::mat& Sinv, const arma::vec& w,
                           Rcpp::IntegerVector& cluster){
  const long N = Xm.n_rows; const int H = eta.n_rows;
  int* cl = cluster.begin();
  const long TB = 128;
  std::vector<double> prob(H), lt(H); arma::rowvec dif(Xm.n_cols);
  std::vector<int> hix(H); std::iota(hix.begin(), hix.end(), 0);
  for(long i0 = 0; i0 < N; i0 += TB){
    const long nb = std::min(TB, N - i0);
    const arma::mat pre = arma::cumsum(arma::mat(Et.rows(i0, i0 + nb - 1)).each_row() % w.t(), 1);   // pre(r, h) = sum_{l <= h} w_l Et(i0 + r, l)
    for(long r = 0; r < nb; ++r){
      const long i = i0 + r; double sm = pre(r, H - 1);
      if(!std::isnormal(sm)){                           // rare (sum zero, subnormal or not finite): direct softmax for this row
        double mx = -INFINITY;
        for(int h = 0; h < H; ++h){ dif = Xm.row(i) - eta.row(h);
          lt[h] = (w(h) > 0.0) ? std::log(w(h)) - 0.5 * arma::as_scalar(dif * Sinv * dif.t()) : -INFINITY; mx = std::max(mx, lt[h]); }
        for(int h = 0; h < H; ++h) prob[h] = std::exp(lt[h] - mx);
        std::partial_sum(prob.begin(), prob.end(), prob.begin());
        const double u = R::unif_rand() * prob.back();
        const int sel = std::min<int>(H - 1, std::find_if(prob.begin(), prob.end(), [u](double c){ return u <= c; }) - prob.begin());
        cl[i] = sel; continue;
      }
      const double u = R::unif_rand() * sm;
      const int sel = *std::partition_point(hix.begin(), hix.end() - 1, [&](int h){ return !(u <= pre(r, h)); });
      cl[i] = sel;
    }
  }
}

// =====================================================================================================================
//  Unit sets: the per-unit kernel (A_i, a_i) behind one interface (see the note at the top of the file)
// =====================================================================================================================
// cluster sufficient statistics of the collapsed likelihood. The base part (nh, S, sx, Sinv, lambda, N, p) is what the
// homogeneous units use (cdp_loglik); the general units add A^(h) = sum_{C_i = h} A_i, a^(h) = sum_{C_i = h} a_i, the totals
// and (lambda Sigma)^-1.
struct cdp_css : public cdp_ss { std::vector<arma::mat> Ah; arma::mat ah; arma::mat Atot; arma::rowvec atot; arma::mat P0; };
// per-unit statistics of the general units at the current Sigma: A_i (p x p), a_i (row i of a) and
// psi_i = (-A_jj / 2 (j = k), -A_jk (j < k); a_j) so that eta' a_i - eta' A_i eta / 2 = phi(eta) . psi_i, phi(eta) = (eta_j eta_k (j <= k); eta_j)
struct cdp_gstats { arma::mat Sinv; std::vector<arma::mat> A; arma::mat a; arma::mat psi; };

struct cdp_units {
  long N = 0; int p = 0;
  virtual ~cdp_units(){}
  virtual const arma::mat& Sinv() const = 0;
  virtual void set_Sigma(const arma::mat& Sigma) = 0;                                      // per-unit statistics at the current scale
  virtual void css_build(const int* cl, int H, double lambda, cdp_css& ss) const = 0;
  // collapsed log-likelihood (atoms integrated out), the (C, w)-dependent part; route 0 = dense reference, 1 = O(H) route; -Inf if not positive definite
  virtual double marg(const arma::vec& w, const cdp_css& ss, int route) const = 0;
  virtual void atoms_draw(const arma::vec& w, const cdp_css& ss, const arma::mat& Sigma, arma::mat& Yt) const = 0;   // hidden atoms | C, w, lambda, Sigma
  virtual void alloc(const arma::mat& eta, const arma::vec& w, Rcpp::IntegerVector& cl) const = 0;   // allocations | centred atoms eta, w
};

// ---- homogeneous units (residual block): x_i observed, A_i = Sigma^-1, a_i = Sigma^-1 x_i ----
struct cdp_hunits : public cdp_units {
  arma::mat X; arma::mat Si;
  explicit cdp_hunits(const arma::mat& Xm) : X(Xm) { N = X.n_rows; p = X.n_cols; }
  const arma::mat& Sinv() const override { return Si; }
  void set_Sigma(const arma::mat& Sigma) override { Si = arma::inv_sympd(Sigma); }
  void css_build(const int* clp, int H, double lambda, cdp_css& ss) const override {
    ss.nh = arma::vec(H, arma::fill::zeros); ss.S = arma::mat(H, p, arma::fill::zeros);
    { double* nhp = ss.nh.memptr(); double* Sp = ss.S.memptr(); const double* xmp = X.memptr();
      for(long i = 0; i < N; ++i){ const int b = clp[i]; nhp[b] += 1.0; for(int c = 0; c < p; ++c) Sp[b + (long)c * H] += xmp[i + (long)c * N]; } }
    ss.sx = arma::sum(X, 0); ss.Sinv = Si; ss.lambda = lambda; ss.N = (double)N; ss.p = p;
  }
  double marg(const arma::vec& w, const cdp_css& ss, int route) const override {
    if(route == 0) return cdp_loglik(w, ss);
    double out; if(!cdp_loglik_fsafe(w, ss, out)) return -INFINITY; return out;
  }
  // hidden atoms: Yt ~ MatrixNormal(A^{-1} U'X, A^{-1}, Sigma) (A = R'R, Z = R'^{-1} U'X from cdp_loglik)
  void atoms_draw(const arma::vec& w, const cdp_css& ss, const arma::mat& Sigma, arma::mat& Yt) const override {
    const int H = w.n_elem; arma::mat R, Z; cdp_loglik(w, ss, &R, &Z);
    arma::mat G(H, p); for(int j = 0; j < p; ++j) for(int h = 0; h < H; ++h) G(h, j) = R::norm_rand();
    arma::mat Lc = arma::chol(Sigma, "lower");
    Yt = arma::solve(arma::trimatu(R), Z) + arma::solve(arma::trimatu(R), G) * Lc.t();
  }
  // allocations: P(C_i = h) prop. to w_h N_p(x_i; eta_h, Sigma), one uniform per observation (inverse cdf); through the kernel
  // matrix Et when H > 1 (same probabilities)
  void alloc(const arma::mat& eta, const arma::vec& w, Rcpp::IntegerVector& cl) const override {
    const int H = eta.n_rows; int* clp = cl.begin();
    if(H > 1){ arma::mat Et; cdp_kern_build(X, eta, Si, Et); cdp_kern_alloc(Et, X, eta, Si, w, cl); return; }
    std::vector<double> logpi(H), logd(H), prob(H);
    for(int j = 0; j < H; ++j) logpi[j] = std::log(w(j));
    arma::rowvec dif(p);
    for(long i = 0; i < N; ++i){
      double mx = -INFINITY;
      if(p == 1){
        const double x = X(i, 0); const double hs = 0.5 * Si(0, 0);
        for(int j = 0; j < H; ++j){ const double dd = x - eta(j, 0); logd[j] = logpi[j] - dd * dd * hs; mx = std::max(mx, logd[j]); }
      }else{
        for(int j = 0; j < H; ++j){
          dif = X.row(i) - eta.row(j);
          logd[j] = logpi[j] - 0.5 * arma::as_scalar(dif * Si * dif.t());
          mx = std::max(mx, logd[j]);
        }
      }
      for(int j = 0; j < H; ++j) prob[j] = std::exp(logd[j] - mx);
      std::partial_sum(prob.begin(), prob.end(), prob.begin());
      const double u = R::unif_rand() * prob.back();
      const int sel = std::min<int>(H - 1, std::find_if(prob.begin(), prob.end(), [u](double c){ return u <= c; }) - prob.begin());
      clp[i] = sel;
    }
  }
};

// ---- general units (random-effects block, b integrated out) ----
// logits L(h, i) = log w_h + phi(eta_h) . psi_i (column i = the H logits of unit i)
inline void cdp_glogits(const arma::mat& eta, const arma::vec& w, const cdp_gstats& g, arma::mat& L){
  const int H = eta.n_rows, p = eta.n_cols, nf = p * (p + 1) / 2 + p;
  arma::mat Phi(H, nf);
  for(int h = 0; h < H; ++h){ int f = 0; for(int j = 0; j < p; ++j) for(int k = j; k < p; ++k) Phi(h, f++) = eta(h, j) * eta(h, k); for(int j = 0; j < p; ++j) Phi(h, f++) = eta(h, j); }
  L = Phi * g.psi.t();
  for(int h = 0; h < H; ++h){ const double lw = (w(h) > 0.0) ? std::log(w(h)) : -INFINITY; L.row(h) += lw; }
}
// C_i drawn from P(C_i = h) prop. to exp L(h, i), units in order, one uniform each (inverse cdf, as the allocation draw of the homogeneous units)
inline void cdp_galloc(const arma::mat& L, int* cl){
  const int H = L.n_rows; const long N = L.n_cols; std::vector<double> prob(H);
  for(long i = 0; i < N; ++i){ const double* o = L.colptr(i); const double mx = L.col(i).max();
    for(int h = 0; h < H; ++h) prob[h] = std::exp(o[h] - mx);
    std::partial_sum(prob.begin(), prob.end(), prob.begin());
    const double u = R::unif_rand() * prob.back();
    const int sel = std::min<int>(H - 1, std::find_if(prob.begin(), prob.end(), [u](double c){ return u <= c; }) - prob.begin());
    cl[i] = sel; }
}
// precision Q (H p x H p) and linear term l (H p) of the atoms given the allocations (atom block h at rows h p .. h p + p - 1)
inline void cdp_gQl(const arma::vec& w, const cdp_css& ss, arma::mat& Q, arma::vec& l){
  const int H = w.n_elem, p = ss.p;
  Q.zeros(H * p, H * p); l.zeros(H * p);
  for(int h = 0; h < H; ++h){
    l.subvec(h * p, h * p + p - 1) = ss.ah.row(h).t() - w(h) * ss.atot.t();
    for(int g = 0; g < H; ++g){
      arma::mat blk = (w(h) * w(g)) * ss.Atot - w(g) * ss.Ah[h] - w(h) * ss.Ah[g];
      if(g == h) blk += ss.P0 + ss.Ah[h];
      Q.submat(h * p, g * p, h * p + p - 1, g * p + p - 1) = blk;
    }
  }
  Q = 0.5 * (Q + Q.t());
}
// -log|Q| / 2 + l' Q^-1 l / 2, dense (Rout, yout: Q = R'R, y = R'^{-1} l, for the atom draw)
inline double cdp_gmarg_dense(const arma::vec& w, const cdp_css& ss, arma::mat* Rout = nullptr, arma::vec* yout = nullptr){
  arma::mat Q, R; arma::vec l; cdp_gQl(w, ss, Q, l);
  if(!arma::chol(R, Q)) return -INFINITY;
  const arma::vec y = arma::solve(arma::trimatl(R.t()), l);
  if(Rout) *Rout = R;
  if(yout) *yout = y;
  const double out = -arma::accu(arma::log(R.diag())) + 0.5 * arma::dot(y, y);
  return std::isfinite(out) ? out : -INFINITY;
}
// the same value in O(H p^3): Q = D + W C W' with D = blockdiag(P0 + A^(h)), W = [E F], E = stack of A^(h), F = w (x) I_p,
// C = [[0, -I], [-I, A_tot]], C^-1 = [[-A_tot, -I], [-I, 0]], |C| = (-1)^p:  log|Q| = log|D| + log|G|, G = C^-1 + W' D^-1 W,
// l' Q^-1 l = l' D^-1 l - y' G^-1 y, y = W' D^-1 l. G is formed without cancellation: A^(h) D_h^-1 - I = -P0 D_h^-1.
inline double cdp_gmarg_lowrank(const arma::vec& w, const cdp_css& ss){
  const int H = w.n_elem, p = ss.p;
  double ldD = 0.0, lDl = 0.0;
  arma::mat EDE(p, p, arma::fill::zeros), EDF(p, p, arma::fill::zeros), FDF(p, p, arma::fill::zeros), Dinv(p, p);
  arma::vec yE(p, arma::fill::zeros), yF(p, arma::fill::zeros), lh(p), Dl(p);
  for(int h = 0; h < H; ++h){
    const arma::mat D = ss.P0 + ss.Ah[h];
    double ldh = 0.0; if(!arma::log_det_sympd(ldh, D)) return -INFINITY;
    ldD += ldh;
    Dinv = arma::inv_sympd(D);
    lh = ss.ah.row(h).t() - w(h) * ss.atot.t(); Dl = Dinv * lh; lDl += arma::dot(lh, Dl);
    EDE -= ss.Ah[h] * (Dinv * ss.P0); EDF -= w(h) * (ss.P0 * Dinv); FDF += (w(h) * w(h)) * Dinv;
    yE += ss.Ah[h] * Dl; yF += w(h) * Dl;
  }
  arma::mat G(2 * p, 2 * p);
  G.submat(0, 0, p - 1, p - 1) = 0.5 * (EDE + EDE.t()); G.submat(0, p, p - 1, 2 * p - 1) = EDF; G.submat(p, 0, 2 * p - 1, p - 1) = EDF.t(); G.submat(p, p, 2 * p - 1, 2 * p - 1) = FDF;
  arma::vec y(2 * p); y.subvec(0, p - 1) = yE; y.subvec(p, 2 * p - 1) = yF;
  double ldG, sg; arma::log_det(ldG, sg, G);
  if(!std::isfinite(ldG) || sg != ((p % 2) ? -1.0 : 1.0)) return -INFINITY;
  arma::vec Gy; if(!arma::solve(Gy, G, y)) return -INFINITY;
  const double out = -0.5 * (ldD + ldG) + 0.5 * (lDl - arma::dot(y, Gy));
  return std::isfinite(out) ? out : -INFINITY;
}

struct cdp_gunits : public cdp_units {
  // raw per-unit data: n_s rows, G_s = Z_s' Z_s (p x p, column-major at G[s p^2]), h_s = Z_s' r_s; the residual scale sigma
  int ns = 0; std::vector<double> G, h, nrow; double sigma = 1.0;
  cdp_gstats S;   // statistics at the current Sigma
  void init(const double* r, const Rcpp::NumericMatrix& Z, const std::vector<int>& row_sub, int nsub, double sig){
    p = Z.ncol(); ns = nsub; N = nsub; sigma = sig;
    G.assign((size_t)ns * p * p, 0.0); h.assign((size_t)ns * p, 0.0); nrow.assign(ns, 0.0);
    const long nr = Z.nrow(); const double* zp = &Z(0, 0);
    for(long i = 0; i < nr; ++i){
      const int s = row_sub[i]; if(s < 0) continue;
      nrow[s] += 1.0;
      double* Gs = &G[(size_t)s * p * p]; double* hs = &h[(size_t)s * p];
      for(int j = 0; j < p; ++j){ const double zj = zp[i + j * nr]; hs[j] += zj * r[i]; for(int k = 0; k < p; ++k) Gs[j + k * p] += zj * zp[i + k * nr]; }
    }
  }
  const arma::mat& Sinv() const override { return S.Sinv; }
  // A_s = P_s V_s Sigma^-1, a_s = Sigma^-1 V_s g_s with P_s = G_s / sigma^2, g_s = h_s / sigma^2, V_s = (Sigma^-1 + P_s)^-1 (Woodbury).
  // A unit without rows has A = 0, a = 0 (its allocation probabilities are the weights).
  void stats(const arma::mat& Sigma, cdp_gstats& g) const {
    const int nf = p * (p + 1) / 2 + p;
    g.Sinv = arma::inv_sympd(Sigma);
    g.A.assign(ns, arma::mat(p, p, arma::fill::zeros)); g.a.zeros(ns, p); g.psi.zeros(ns, nf);
    const double is2 = 1.0 / (sigma * sigma);
    arma::mat P(p, p), V, A; arma::vec gv(p), a;
    for(int s = 0; s < ns; ++s){
      if(nrow[s] == 0.0) continue;
      const double* Gs = &G[(size_t)s * p * p]; const double* hs = &h[(size_t)s * p];
      for(int j = 0; j < p; ++j){ gv(j) = hs[j] * is2; for(int k = 0; k < p; ++k) P(j, k) = Gs[j + k * p] * is2; }
      V = arma::inv_sympd(g.Sinv + P); A = P * V * g.Sinv; A = 0.5 * (A + A.t()); a = g.Sinv * (V * gv);
      g.A[s] = A; g.a.row(s) = a.t();
      int f = 0; for(int j = 0; j < p; ++j) for(int k = j; k < p; ++k) g.psi(s, f++) = (j == k) ? -0.5 * A(j, j) : -A(j, k);
      for(int j = 0; j < p; ++j) g.psi(s, f++) = a(j);
    }
  }
  void set_Sigma(const arma::mat& Sigma) override { stats(Sigma, S); }
  void css_build(const int* clp, int H, double lambda, cdp_css& ss) const override {
    ss.nh = arma::vec(H, arma::fill::zeros); ss.Ah.assign(H, arma::mat(p, p, arma::fill::zeros)); ss.ah.zeros(H, p);
    for(long i = 0; i < N; ++i){ const int b = clp[i]; ss.nh(b) += 1.0; ss.Ah[b] += S.A[i]; ss.ah.row(b) += S.a.row(i); }
    ss.Atot.zeros(p, p); ss.atot.zeros(p); for(int h2 = 0; h2 < H; ++h2){ ss.Atot += ss.Ah[h2]; ss.atot += ss.ah.row(h2); }
    ss.P0 = S.Sinv / lambda; ss.p = p;
  }
  double marg(const arma::vec& w, const cdp_css& ss, int route) const override {
    if(route == 0) return cdp_gmarg_dense(w, ss);
    return cdp_gmarg_lowrank(w, ss);
  }
  // hidden atoms: theta = R^{-1} (R'^{-1} l + z), Q = R'R, z ~ N(0, I_{Hp}), atom h at theta[h p .. h p + p - 1]
  void atoms_draw(const arma::vec& w, const cdp_css& ss, const arma::mat& Sigma, arma::mat& Yt) const override {
    (void)Sigma; const int H = w.n_elem; arma::mat R; arma::vec y;
    if(!std::isfinite(cdp_gmarg_dense(w, ss, &R, &y))) Rcpp::stop("CDP atoms: the atom precision is not positive definite");
    arma::vec z(H * p); for(int k = 0; k < H * p; ++k) z(k) = R::norm_rand();
    const arma::vec th = arma::solve(arma::trimatu(R), y + z);
    Yt = arma::reshape(th, p, H).t();
  }
  void alloc(const arma::mat& eta, const arma::vec& w, Rcpp::IntegerVector& cl) const override {
    arma::mat L; cdp_glogits(eta, w, S, L); cdp_galloc(L, cl.begin()); }
};

// =====================================================================================================================
//  The sweep (one function for both blocks), the scale draw, the block entries, the joint allocation move
// =====================================================================================================================

// One sweep of the CDP update (the steps of the note at the top) on the CDP state tau (the list the package's DP() creates:
// pi, M, y, y_raw, cluster, samples, lambda, sigma | Sigma, parameters) given the unit set U.
// Returns tau with pi, V, M, y, y_raw, cluster, samples and lambda written; the scale is drawn afterwards by cdp_scale_draw.
// M ranges over [N^L, N^Uexp], N = number of units.
inline Rcpp::List cdp_sweep(cdp_units& U, Rcpp::List tau, double L, double Uexp){
  using namespace Rcpp;
  List parameters = tau["parameters"];
  const bool uni = parameters.containsElementNamed("sd");
  const long N = U.N;
  const int p = U.p;
  if(as<int>(parameters["p"]) != p) stop("CDP update: the dimension of the units does not match the state");
  double M = tau["M"];
  double lambda = tau["lambda"];
  arma::mat Sigma(p, p, arma::fill::zeros);
  if(uni){ const double sigma = tau["sigma"]; Sigma(0, 0) = sigma * sigma; }
  else Sigma = as<arma::mat>(as<NumericMatrix>(tau["Sigma"]));
  if(uni){ if(as<double>(parameters["mu"]) != 0.0) stop("exact CDP update requires mu = 0"); }
  else { NumericVector mu0 = parameters["mu"]; if(std::any_of(mu0.begin(), mu0.end(), [](double m){ return m != 0.0; })) stop("exact CDP update requires mu = 0"); }

  IntegerVector cluster = tau["cluster"];
  if((long)cluster.size() != N) stop("CDP update: the allocation vector must have one entry per unit");
  int* clp = cluster.begin();
  NumericVector pi_r = tau["pi"];
  NumericMatrix y_r = tau["y"];
  const int H = y_r.nrow();
  CharacterVector p_names = rownames(y_r);
  arma::mat Yt = as<arma::mat>(as<NumericMatrix>(tau["y_raw"]));
  arma::vec w = as<arma::vec>(pi_r);
  arma::vec V(H);
  if(tau.containsElementNamed("V")) V = as<arma::vec>(as<NumericVector>(tau["V"]));
  else { double rem = 1.0; for(int h = 0; h < H - 1; ++h){ double v = (rem > 0.0) ? w(h) / rem : 0.5; if(v >= 1.0) v = std::nextafter(1.0, 0.0); if(v < std::numeric_limits<double>::min()) v = std::numeric_limits<double>::min(); V(h) = v; rem -= w(h); } V(H - 1) = 1.0; w = cdp_weights(V); }

  U.set_Sigma(Sigma);                                       // per-unit statistics at the current scale
  const double Mlo = std::pow((double)N, L), Mhi = std::pow((double)N, Uexp);

  arma::rowvec cc = w.t() * Yt;
  arma::mat eta = Yt.each_row() - cc;

  // allocations | centred atoms, w
  U.alloc(eta, w, cluster);
  cdp_css ss; U.css_build(clp, H, lambda, ss);

  // stick-breaking variables, one at a time, atoms integrated out: proposal V_h' ~ Beta(1 + n_h, M + n_{>h}), accepted with the
  // ratio of the collapsed likelihoods; then M | V (truncated Gamma)
  if(H > 1){
    const arma::vec tail = arma::accu(ss.nh) - arma::cumsum(ss.nh);
    double ll_cur = U.marg(w, ss, 1); if(!std::isfinite(ll_cur)) ll_cur = U.marg(w, ss, 0);
    for(int h = 0; h < H - 1; ++h){
      arma::vec Vp = V;
      double v = R::rbeta(1.0 + ss.nh(h), M + tail(h));
      if(v >= 1.0) v = std::nextafter(1.0, 0.0);
      Vp(h) = v;
      arma::vec wp = cdp_weights(Vp);
      const double ll_p = U.marg(wp, ss, 1);
      if(std::log(R::unif_rand()) < ll_p - ll_cur){ V = Vp; w = wp; ll_cur = ll_p; }
    }
    double slog = 0.0; for(int h = 0; h < H - 1; ++h) slog += std::log1p(-V(h));
    M = as<NumericVector>(rtgamma(1, H - 1, -1.0 / slog, Mlo, Mhi))[0];
  }else{ w(0) = 1.0; M = 0; }

  // unconstrained (hidden) atoms | C, w, lambda, Sigma, jointly (Gaussian), then the centring
  U.atoms_draw(w, ss, Sigma, Yt);
  cc = w.t() * Yt;
  eta = Yt.each_row() - cc;

  // lambda | hidden atoms, Sigma
  {
    const double qf = arma::trace(U.Sinv() * (Yt.t() * Yt));
    lambda = rinvgamma(as<double>(parameters["a"]) + 0.5 * H * p, as<double>(parameters["b"]) + 0.5 * qf);
  }

  const arma::uvec idx = arma::conv_to<arma::uvec>::from(Rcpp::as<arma::ivec>(cluster));
  NumericMatrix y_out = Rcpp::wrap(eta), yraw_out = Rcpp::wrap(Yt), samples = Rcpp::wrap(arma::mat(eta.rows(idx)));
  rownames(y_out) = p_names; rownames(yraw_out) = p_names;
  NumericVector pi_out(w.begin(), w.end()), V_out(V.begin(), V.end());
  pi_out.names() = p_names;

  tau["pi"] = pi_out; tau["V"] = V_out; tau["M"] = M; tau["y"] = y_out; tau["y_raw"] = yraw_out;
  tau["cluster"] = cluster; tau["samples"] = samples; tau["lambda"] = lambda; parameters["lambda"] = lambda;
  tau["parameters"] = parameters;
  return tau;
}

// The scale given the points X (N x p: the observations of the residual block, or the random effects b just drawn) and the
// atoms:  parameters has "sd" (residual block, p = 1):  sigma^2 ~ IG((N + v + H)/2, (k v + sum_i (x_i - eta_{C_i})^2 + Yt'Yt / lambda) / 2);
//         otherwise Sigma ~ IW(d + N + H, Psi + sum_i (x_i - eta_{C_i})(x_i - eta_{C_i})' + Yt'Yt / lambda).
inline Rcpp::List cdp_scale_draw(const arma::mat& X, Rcpp::List tau){
  using namespace Rcpp;
  List parameters = tau["parameters"];
  const bool uni = parameters.containsElementNamed("sd");
  const long N = X.n_rows;
  IntegerVector cluster = tau["cluster"];
  if((long)cluster.size() != N) stop("CDP scale draw: the allocation vector must have one entry per point");
  const arma::mat eta = as<arma::mat>(as<NumericMatrix>(tau["y"]));
  const arma::mat Yt = as<arma::mat>(as<NumericMatrix>(tau["y_raw"]));
  const int H = eta.n_rows; const double lambda = tau["lambda"];
  const arma::uvec idx = arma::conv_to<arma::uvec>::from(Rcpp::as<arma::ivec>(cluster));
  arma::mat Res = X - eta.rows(idx);
  if(uni){
    const double v = parameters["v"]; const double k = parameters["k"];
    tau["sigma"] = sqrt(rinvgamma((N + v + H) / 2.0, (k * v + arma::accu(Res % Res) + arma::accu(Yt % Yt) / lambda) / 2.0));
    parameters["sigma"] = tau["sigma"];
  }else{
    arma::mat Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"]));
    const double d = parameters["d"];
    arma::mat scale = Psi + Res.t() * Res + (Yt.t() * Yt) / lambda;
    NumericMatrix covariance = wrap(riwishArma(d + N + H, scale));
    tau["Sigma"] = covariance; parameters["Sigma"] = covariance;
  }
  tau["parameters"] = parameters;
  return tau;
}

// residual block (observed points X, N x p): the sweep with the homogeneous units, then the scale draw
inline Rcpp::List update_DP_normal(Rcpp::NumericMatrix X, Rcpp::List tau, double L, double U){
  cdp_hunits units(Rcpp::as<arma::mat>(X));
  tau = cdp_sweep(units, tau, L, U);
  return cdp_scale_draw(units.X, tau);
}

// ---- random-effects block ----
// row -> row of B (subject index) through subject_to_B; -1 if the row's subject is not in the map
inline std::vector<int> cdp_row_index(const Rcpp::CharacterVector& subject_id, const std::unordered_map<std::string, int>& subject_to_B){
  const long N = subject_id.length(); std::vector<int> ix(N, -1);
  for(long i = 0; i < N; ++i){ auto it = subject_to_B.find(std::string(subject_id[i])); if(it != subject_to_B.end()) ix[i] = it->second; }
  return ix;
}
// The CDP sweep for the random-effects distribution with b integrated out: r = partial residuals y - f - eta of the
// rows, Z (rows x d), row_sub = row -> subject, nsub subjects (the units), sigma = the residual scale; B_tau = the CDP state of the
// random-effects distribution (B_tau["Sigma"] = the current Sigma). The caller then draws b | rest (update_B) and Sigma | b, atoms
// (cdp_scale_draw with X = b).
inline Rcpp::List cdp_update_re(const Rcpp::NumericVector& r, const Rcpp::NumericMatrix& Z, const std::vector<int>& row_sub, int nsub, double sigma,
                                Rcpp::List B_tau, double L = 0.0, double U = 0.5){
  cdp_gunits units; units.init(r.begin(), Z, row_sub, nsub, sigma);
  return cdp_sweep(units, B_tau, L, U);
}

/*
 *  Joint allocation move (residual CDP and random-effects CDP both on), once per iteration after
 *  b and Sigma have been drawn. Coordinates (C_s, e_s, k): b_s = eta_{C_s} + e_s, k_j = residual-CDP allocation of row j with
 *  centred residual atom eta^r_{k_j}. Given e_s and everything else, (C_s, k_{rows of s}) has the joint conditional
 *      p(C_s = h, k) prop. to w_h prod_j pi_{k_j} N(y0_j - z_j'(eta_h + e_s); eta^r_{k_j}, sigma^2),  y0 = y - f,
 *  and summing the k_j out:  P(C_s = h | e_s) prop. to w_h prod_j m(y0_j - z_j'(eta_h + e_s)),  m(x) = sum_k pi_k N(x; eta^r_k, sigma^2).
 *  Per subject: one independence proposal h' ~ w, accepted with prod_j m(x_j(h')) / prod_j m(x_j(C_s)) (w_h cancels against the
 *  proposal), b_s = eta_{C_s} + e_s; then k_j | b_s ~ P(k_j = k) prop. to pi_k N(y0_j - z_j'b_s; eta^r_k, sigma^2) for its rows.
 *  One uniform per subject (the proposal), one for the acceptance when h' differs, one per row. Subjects are conditionally
 *  independent given e, so the sweep in order is a valid scan; the residual-CDP parameters are not changed.
 */
struct cdp_resmix { arma::vec lpi, eta; double sigma = 1.0; };   // the residual CDP: log weights, centred atoms, scale
inline double cdp_resmix_lm(double x, const cdp_resmix& X, double* __restrict buf){   // log sum_k pi_k exp(-(x - eta_k)^2 / (2 sigma^2))
  const int K = X.eta.n_elem; const double c = 0.5 / (X.sigma * X.sigma); const double* __restrict et = X.eta.memptr(); const double* __restrict lp = X.lpi.memptr();
  for(int k = 0; k < K; ++k){ const double dd = x - et[k]; buf[k] = lp[k] - c * dd * dd; }
  return ::Rf_logspace_sum(buf, K);
}
// B_tau: the random-effects CDP state (cluster, samples updated); Bm: b (nsub x d, updated); y0: y - f per row; Z; sub_rows: rows of
// every subject; kcl / eta_row: residual allocation and centred residual atom of every row (updated).
inline void cdp_joint_alloc_sweep(Rcpp::List B_tau, arma::mat& Bm, const double* y0, const Rcpp::NumericMatrix& Z, const std::vector<std::vector<long>>& sub_rows,
                                  const cdp_resmix& X, Rcpp::IntegerVector& kcl, Rcpp::NumericVector& eta_row){
  const arma::mat y = Rcpp::as<arma::mat>(Rcpp::as<Rcpp::NumericMatrix>(B_tau["y"]));
  const arma::vec w = Rcpp::as<arma::vec>(Rcpp::as<Rcpp::NumericVector>(B_tau["pi"]));
  Rcpp::IntegerVector cl = Rcpp::clone(Rcpp::as<Rcpp::IntegerVector>(B_tau["cluster"]));
  const int H = y.n_rows, ns = Bm.n_rows, d = y.n_cols, K = X.eta.n_elem;
  const double c = 0.5 / (X.sigma * X.sigma);
  std::vector<double> p(K), buf(K); arma::vec e(d), b(d); const double cum_w = arma::accu(w);
  const arma::vec cw = arma::cumsum(w);
  for(int s = 0; s < ns; ++s){
    const std::vector<long>& rows = sub_rows[s];
    for(int j = 0; j < d; ++j) e(j) = Bm(s, j) - y(cl[s], j);
    auto Lh = [&](int h){ const arma::rowvec v = y.row(h) + e.t(); double l = 0.0; for(long i : rows){ const double zb = std::inner_product(Z.row(i).begin(), Z.row(i).end(), v.begin(), 0.0); l += cdp_resmix_lm(y0[i] - zb, X, buf.data()); } return l; };
    int sel = cl[s];
    { const double u = R::unif_rand(); const int hp = std::min<int>(H - 1, std::lower_bound(cw.begin(), cw.end(), u * cum_w) - cw.begin());
      if(hp != sel && std::log(R::unif_rand()) < Lh(hp) - Lh(sel)) sel = hp; }
    cl[s] = sel;
    for(int j = 0; j < d; ++j){ b(j) = y(sel, j) + e(j); Bm(s, j) = b(j); }
    for(long i : rows){
      const double zb = std::inner_product(Z.row(i).begin(), Z.row(i).end(), b.begin(), 0.0);
      const double x = y0[i] - zb; double m2 = -INFINITY;
      for(int k = 0; k < K; ++k){ const double dd = x - X.eta(k); buf[k] = X.lpi(k) - c * dd * dd; m2 = std::max(m2, buf[k]); }
      for(int k = 0; k < K; ++k) p[k] = std::exp(buf[k] - m2);
      std::partial_sum(p.begin(), p.end(), p.begin());
      const double u2 = R::unif_rand() * p.back();
      const int kk = std::min<int>(K - 1, std::find_if(p.begin(), p.end(), [u2](double c){ return u2 <= c; }) - p.begin());
      kcl[i] = kk; eta_row[i] = X.eta(kk);
    }
  }
  arma::mat Mu = y.rows(arma::conv_to<arma::uvec>::from(Rcpp::as<arma::ivec>(cl)));
  Rcpp::NumericMatrix M2 = Rcpp::wrap(Mu); { SEXP sold = B_tau["samples"]; Rf_setAttrib(M2, R_DimNamesSymbol, Rf_getAttrib(sold, R_DimNamesSymbol)); }
  B_tau["cluster"] = cl; B_tau["samples"] = M2;
}

// Truncation level of a CDP block, floor(sqrt(n)) with n the number of units of the block (rows for a residual block, subjects
// for a random-effects block): the argument of DP() and the width of the posterior storage of the block.
inline long cdp_H(double n){
  const long H = (long)std::sqrt(n);
  if(H < 1) Rcpp::stop("CDP: the block has no units");
  return H;
}

List DP(List parameters, double M, long N_truncated, long N_sample){

  NumericVector p(N_truncated);
  IntegerVector index = seq(0, N_truncated - 1);
  if(N_truncated > 1){
    NumericVector b = rbeta(N_truncated, 1, M);
    p[0] = b[0];
    NumericVector cp = cumprod(1.0 - b);
    for(int i = 1; i <= N_truncated-1; i++){
      p[i] = b[i] * cp[i - 1];
    }
  }else{
    p[0] = 1;
  }
  p.attr("names") = index;
  // lambda prior calibrated by rho-bar
  if(N_truncated > 1) parameters["rho_bar"] = cdp_rho_bar((double)N_sample, (double)N_truncated, 0.0, 0.5);
  List samples_parameters = DP_sampler(N_truncated, parameters);
  NumericMatrix y = samples_parameters["y"];
  NumericMatrix y_raw = clone(y);   // hidden (uncentred) atoms

  int dp = as<int>(parameters["p"]);
  CharacterVector rowname(index.begin(), index.end());
  rownames(y) = rowname;
  IntegerVector cluster = sample(index, N_sample, true, p);
  for(int i = 0; i < dp; ++i){
    y (_,i) = y (_,i) - sum(y(_,i) * p);
  }
  NumericMatrix samples = Rcpp::wrap(arma::mat(Rcpp::as<arma::mat>(y).rows(arma::conv_to<arma::uvec>::from(Rcpp::as<arma::ivec>(cluster)))));
  rownames(samples) = cluster;
  if(parameters.containsElementNamed("sd"))
    return List::create(Named("samples") = samples, Named("cluster") = cluster, Named("pi") = p, Named("parameters") = parameters, Named("y") = y, Named("y_raw") = y_raw, Named("M") = M, Named("lambda") = parameters["lambda"], Named("sigma") = parameters["sigma"]);
  else
    return List::create(Named("samples") = samples, Named("cluster") = cluster, Named("pi") = p, Named("parameters") = parameters, Named("y") = y, Named("y_raw") = y_raw, Named("M") = M, Named("lambda") = parameters["lambda"], Named("Sigma") = parameters["Sigma"]);
}

// one draw from the Polya-urn predictive of a CDP state with scalar atoms (parameters with "sd")
double predict_tau(List tau){
  IntegerVector nk = table(as<IntegerVector>(tau["cluster"]));
  CharacterVector cluster_name = nk.names();
  List parameters = tau["parameters"];
  NumericMatrix center = tau["y"];
  double n = as<NumericMatrix>(tau["samples"]).nrow();
  double M = tau["M"];
  if(runif(1)[0] <= (M / (M + n)))
    return R::rnorm(as<double>(parameters["mu"]), sqrt(as<double>(tau["lambda"])) * as<double>(tau["sigma"]));
  NumericVector prob = as<NumericVector>(nk) / (as<double>(tau["M"]) + n);
  std::string s = as<std::string>(sample(cluster_name, 1, true, prob)[0]);
  return center(std::stoi(s), 0);
}

NumericVector probit_probability_tau(List tau, NumericVector y_input){
  NumericMatrix y = tau["y"];     // K x 1
  NumericVector pi = tau["pi"];   // length K

  int n = y_input.size();
  NumericVector prob(n, 0.0);

  for(int k = 0; k < y.nrow(); ++k){
    prob = prob + pi[k] * Rcpp::pnorm(y_input + y(k,0));
  }
  return prob;
}

#endif
