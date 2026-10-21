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
#include <cstdint>
#include <cstring>
#ifndef DP_SAMPLER_H_
#define DP_SAMPLER_H_
#include "DP_sampler.h"
#endif


using namespace Rcpp;

#ifndef CDP_DP_LAMBDA_H_
#define CDP_DP_LAMBDA_H_
/*
 *  Exact update of a centred DP (CDP) block: ONE algorithm for both blocks of the model, written against the per-unit
 *  Gaussian kernel of the block's atom.
 *
 *  Model of a block (H atoms, labels h = 0..H-1):  sticks V_h ~ Beta(1, M) (h < H-1), V_{H-1} = 1, w = stick-breaking of V;
 *  p(M) prop. to 1/M on [N^L, N^U]; hidden atoms Yt_h iid N_p(0, lambda Sigma); centred atoms eta_h = Yt_h - sum_l w_l Yt_l;
 *  lambda ~ IG(a, b); p = 1: sigma^2 ~ IG(v/2, kv/2), p >= 2: Sigma ~ IW(d, Psi); allocations C_i ~ Cat(w).
 *  Unit i (an observation of the residual block; a subject of the random-effects block) contributes
 *        log p(data_i | eta) = c_i + eta' a_i - eta' A_i eta / 2                                        (kernel in the atom eta)
 *    residual block:        A_i = Sigma^-1,  a_i = Sigma^-1 x_i,  c_i = -x_i' Sigma^-1 x_i / 2 - log|Sigma| / 2   (x_i observed)
 *    random-effects block:  b_s latent, r_s | b_s ~ N(Z_s b_s, sigma^2 I), b_s | C_s = h ~ N(eta_h, Sigma), b_s integrated out:
 *                           S_s = Z_s Sigma Z_s' + sigma^2 I,  A_s = Z_s' S_s^-1 Z_s,  a_s = Z_s' S_s^-1 r_s,
 *                           c_s = -log|S_s| / 2 - r_s' S_s^-1 r_s / 2   (valid for any n_s >= 1).
 *  One sweep (cdp_sweep; settings from cdp_control, all 0 = the plain Gibbs sampler). Tuning-free configuration (SPEC_NOTUNING.md):
 *  cdp_control(sams = "H", mmix_slice = 1, smix_slice = 1, fast = 1, kres = 1): no count or step size except the truncation H.
 *     0s  smix_slice: ONE slice-sampling update of log s along the orbit of the variance-preserving map T_ls (Sigma -> s^2 Sigma,
 *         Yt -> r Yt, lambda -> lambda r^2 / s^2), allocations summed out; 1-D target log pi(T_ls x) + log|det J_ls|,
 *         |det J| = s^{p(p+1)-2} r^{Hp} (Liu and Sabatti 2000), stepping out (width 1) and shrinkage (Neal 2003).
 *         [old: smix random-walk proposals of sd smix_sd, kept as an option]
 *     0m  mmix_slice: ONE slice-sampling update of log M on [log N^L, log N^U] with the sticks non-centred (u_h = (1 - V_h)^M
 *         fixed), allocations summed out; the whole domain is the initial interval, shrinkage only (no width).
 *         [old: mmix proposals from the prior (mmix_prior = 1) or a random walk of sd mmix_sd, kept as options]
 *     1   allocations | atoms, w:  P(C_i = h) prop. to w_h exp(eta_h' a_i - eta_h' A_i eta_h / 2)
 *     1b  split-merge attempts (Dahl 2003) on (C, V) with the atoms integrated out: sams_H = 1 makes H attempts per sweep
 *         (one per component of the truncation, a state-independent count) [old: the count sams]
 *     2   sticks one at a time (atoms integrated out);  3  M | V
 *     5   atoms | C, w, lambda, Sigma: joint Gaussian with precision Q, Q mean = l,
 *           Q_hg = delta_hg ((lambda Sigma)^-1 + A^(h)) - w_g A^(h) - w_h A^(g) + w_h w_g A_tot,   l_h = a^(h) - w_h a_tot
 *           (A^(h) = sum_{C_i = h} A_i, a^(h) likewise; the atoms-integrated marginal of 1b/2 is -log|Q|/2 + l'Q^-1 l / 2 + const)
 *     6   lambda | atoms, Sigma
 *  then the scale draw (cdp_scale_draw, step 8): sigma^2 / Sigma | points, atoms, with the points x_i (residual block) or the
 *  freshly drawn b_s (random-effects block: step 7, update_B, is made by the caller between the sweep and the scale draw).
 *  The sweep is one function over the abstract unit set cdp_units. Two unit sets implement its per-unit primitives:
 *  cdp_hunits (A_i = Sigma^-1 for every unit: the kernel is evaluated as -(x_i - eta)' Sigma^-1 (x_i - eta) / 2, the cluster
 *  marginal factorises as A(w) (x) Sigma^-1 (cdp_loglik), the kernel cache of the allocation-summed moves applies) and
 *  cdp_gunits (general A_i: the cluster marginal in H p dimensions, dense or by the rank-2p Woodbury form). Derivation and
 *  checks: cdpfix/unify/notune/README.md.
 *  Double-CDP model (both blocks): move R (cdp_move_R_sweep, count kres) draws the random-effects allocation of a subject and
 *  the residual allocations of its rows jointly with e_s = b_s - eta_{C_s} carried along (rew/final/DERIVATION.md sec. 5).
 *  smix_slice = 2 (cdpfix/unify/reorbit, author's decision 2026-10-20): in the random-effects block the step-0s orbit is the SAME
 *  scale orbit but the latent b is MOVED ALONG it (b_s -> r eta_{C_s} + s (b_s - eta_{C_s}), C fixed) instead of integrated out
 *  (cdp_orbit_b_slice below; applied by the caller after b | rest and before Sigma | b); the residual block is unchanged (= 1).
 *  smix_slice = 3 (cdpfix/unify/reshape): = 2 plus, in the random-effects block, one slice update per sweep along each of the
 *  p(p+1)/2 - 1 one-parameter subgroups A = exp(delta E_k) (E_k traceless symmetric) acting on the SHAPE of Sigma with b carried along
 *  (Sigma -> A Sigma A', b_s - eta_{C_s} -> A (b_s - eta_{C_s}); hidden atoms and lambda unchanged; cdp_shape_slice below), applied
 *  right after the scalar orbit; nothing for p = 1, so the residual block is again unchanged (= 1).
 */

struct cdp_ss { arma::vec nh; arma::mat S; arma::rowvec sx; arma::mat Sinv; double lambda; double N; int p; };

inline arma::vec cdp_weights(const arma::vec& V){
  const int H = V.n_elem; arma::vec w(H); double rem = 1.0;
  for(int h = 0; h < H; ++h){ w(h) = V(h) * rem; rem *= (1.0 - V(h)); }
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

// ---- speed (agent "speed"): numerical helpers. They change values only at the level of rounding (unit tests in speed/NOTES.md) ----
// exp(x) for x <= 0, written so that the compiler vectorises loops over it (used only for the N x H kernel cache below).
// Cody-Waite reduction x = k ln2 + r, |r| <= ln2/2; exp(r) by its Taylor polynomial of degree 13 (truncation error < 5e-18);
// 2^k from the bits of x log2(e) + 1.5 * 2^52. For -708 <= x <= 0 the value agrees with std::exp to within one unit in the
// last place (unit test V1 in speed/NOTES.md); for x < -708 it returns 0 instead of a value below 3.3e-308. That is below the
// rounding level wherever the cache is used: rows whose weighted sum is below 1e-280 are evaluated directly (log-sum-exp) as before.
static inline double cdp_exp_neg1(double x){
#ifdef __FAST_MATH__
  return (x < -708.0) ? 0.0 : std::exp(x);                    // -ffast-math may remove (y + SHIFT) - SHIFT: use the library exp
#else
  const double LOG2E = 1.4426950408889634074, LN2_HI = 6.93147180369123816490e-01, LN2_LO = 1.90821492927058770002e-10;
  const double SHIFT = 6755399441055744.0;                   // 1.5 * 2^52: t = x log2(e) + SHIFT holds round(x log2(e)) in its low bits
  const double xc = (x < -708.0) ? -708.0 : x;
  const double t = xc * LOG2E + SHIFT;
  const double kd = t - SHIFT;
  const double r = (xc - kd * LN2_HI) - kd * LN2_LO;
  double p = 1.0 / 6227020800.0;                              // 1/13!
  p = p * r + 1.0 / 479001600.0;  p = p * r + 1.0 / 39916800.0; p = p * r + 1.0 / 3628800.0; p = p * r + 1.0 / 362880.0;
  p = p * r + 1.0 / 40320.0;      p = p * r + 1.0 / 5040.0;     p = p * r + 1.0 / 720.0;     p = p * r + 1.0 / 120.0;
  p = p * r + 1.0 / 24.0;         p = p * r + 1.0 / 6.0;        p = p * r + 0.5;             p = p * r + 1.0;
  p = p * r + 1.0;
  uint64_t bt; std::memcpy(&bt, &t, 8); const uint64_t bs = (bt << 52) + (1023ULL << 52);   // bits of 2^k, k in [-1022, 0]
  double sc; std::memcpy(&sc, &bs, 8);
  const double res = p * sc;
  return (x < -708.0) ? 0.0 : res;
#endif
}
static inline void cdp_vexp_neg(double* __restrict a, long n){ for(long j = 0; j < n; ++j) a[j] = cdp_exp_neg1(a[j]); }
// speed: the inner loops of the kernel build and of step 1, on one tile column (restrict pointers so that the compiler vectorises
// them; kept out of line (noinline; "inline" only for linkage) because the build was about 30% slower with them inlined into it - same code, same values)
#if defined(__GNUC__) || defined(__clang__)
#define CDP_NOINLINE __attribute__((noinline))
#else
#define CDP_NOINLINE
#endif
// q_r = (x_r - e)^2 / 2 and running row minima (same values and the same minimum as "if(q < m) m = q")
static inline CDP_NOINLINE void cdp_kb_q1(const double* __restrict x, double e, double* __restrict col, double* __restrict mh, long n){
  for(long r = 0; r < n; ++r){ const double d = x[r] - e; const double q = 0.5 * d * d; col[r] = q; mh[r] = (q < mh[r]) ? q : mh[r]; } }
static inline CDP_NOINLINE void cdp_kb_qacc(const double* __restrict x, double e, double* __restrict col, long n){
  for(long r = 0; r < n; ++r){ const double d = x[r] - e; col[r] += d * d; } }
static inline CDP_NOINLINE void cdp_kb_qfin(double* __restrict col, double* __restrict mh, long n){
  for(long r = 0; r < n; ++r){ const double q = col[r] * 0.5; col[r] = q; mh[r] = (q < mh[r]) ? q : mh[r]; } }
// col_r = exp(m_r - q_r) and z_r += w col_r
static inline CDP_NOINLINE void cdp_kb_exp(double* __restrict col, const double* __restrict mh, double* __restrict z, double wh, long n){
  for(long r = 0; r < n; ++r){ const double e = cdp_exp_neg1(mh[r] - col[r]); col[r] = e; z[r] += wh * e; } }
// step 1: running sums tot_r += w col_r (product and sum as separate operations, as in the original loop), stored in ph
static inline CDP_NOINLINE void cdp_ka_prefix(double wh, const double* __restrict col, double* __restrict tot, double* __restrict ph, long n){
  for(long r = 0; r < n; ++r){ const double pr = wh * col[r]; tot[r] += pr; ph[r] = tot[r]; } }
// sum_j log z_j for normal positive z_j <= ~1e300 without one log per value: the running product is renormalised to [1, 2)
// after every factor and its binary exponent is accumulated (relative rounding of the product <= n 2^-53)
struct cdp_logsum { double m = 1.0; int64_t e = 0;
  inline void add(double z){ m *= z; uint64_t b; std::memcpy(&b, &m, 8); e += (int64_t)((b >> 52) & 0x7ff) - 1023;
                             b = (b & 0x800FFFFFFFFFFFFFULL) | 0x3FF0000000000000ULL; std::memcpy(&m, &b, 8); }
  inline double value() const { return (std::log(m) + (double)e * 6.93147180369123816490e-01) + (double)e * 1.90821492927058770002e-10; } };
// average of rho-bar(m, H) = m/(m+1) [1 - (m/(m+2))^(H-1)] over m = n^u, u ~ Uniform(L, U)
inline double cdp_rho_bar(double n, double H, double L, double U){
  auto f = [&](double u){ const double m = std::pow(n, u); return m / (m + 1.0) * (1.0 - std::pow(m / (m + 2.0), H - 1.0)); };
  const int K = 2000; const double h = (U - L) / K; double s = f(L) + f(U);
  for(int i = 1; i < K; ++i) s += f(L + i * h) * ((i % 2) ? 4.0 : 2.0);
  return s * h / 3.0 / (U - L);
}

// SAMS bookkeeping (counters; the recorder is used by the unit tests only)
struct cdp_sams_diag { double sp = 0, sa = 0, mp = 0, ma = 0, sx = 0, mm = 0, mx = 0; };   // mx (final): merges rejected before computing lq   // split proposed / accepted, merge proposed / accepted, split impossible (no empty label)
struct cdp_sams_rec { int dir = 0; long i = -1, j = -1; int c = -1, e = -1; std::vector<long> mem; std::vector<char> side;
  double u = NAN, lq = NAN, llab = NAN, lalpha = NAN, ll2 = NAN; int acc = 0; arma::vec V2, w2; };

// Context of the SAMS move. sig = 1: Sigma is integrated out of the acceptance ratio (conjugate prior: p = 1 sigma^2 ~
// InvGamma(v/2, k v/2); p >= 2 Sigma ~ InvWishart(d, Psi)) and redrawn from p(Sigma | B, w, lambda, X) after the SAMS block.
struct cdp_sams_ctx { int sig = 0; double v = 0.0, k = 0.0, d = 0.0; arma::mat Psi, XtX; };

// Same value as cdp_loglik(w, ss) (up to rounding), in O(H p^2) instead of O(H^3): A is diagonal plus rank 2,
//   A = D + W C W',  D = diag(n_h + 1/lambda),  W = [n, w] (H x 2),  C = [[0, -1], [-1, N]]   (U'U = diag(n) - n w' - w n' + N w w'),
// so (determinant lemma, Woodbury) with G = C^{-1} + W' D^{-1} W (2 x 2), C^{-1} = [[-N, -1], [-1, 0]], |C| = -1:
//   log|A| = sum_h log D_h + log(-det G),   b' A^{-1} b = b' D^{-1} b - y' G^{-1} y,   y = W' D^{-1} b,  b = U'X = S - w (1'X).
// G is formed without cancellation: G11 = -sum n_h a_h, G12 = -sum w_h a_h, G22 = sum w_h^2 / D_h, a_h = (1/lambda) / D_h
// (using sum n_h = N, sum w_h = 1). Used only inside the SAMS move, for both the current and the proposed state.
// With cx->sig = 1 it returns instead the (B, w)-dependent part of log p(X | B, w, lambda) with Sigma integrated out:
//   p = 1:  -(1/2) log|A| - ((N + v)/2) log(k v + Q);   p >= 2:  -(p/2) log|A| - ((d + N)/2) log|Psi + Q|,
//   Q = X'X - (U'X)' A^{-1} (U'X)  (p x p; returned in Qout when cx is given).
inline double cdp_loglik_lowrank(const arma::vec& w, const cdp_ss& ss, const cdp_sams_ctx* cx = nullptr, arma::mat* Qout = nullptr){
  const int H = w.n_elem, p = ss.p; const double N = ss.N, il = 1.0 / ss.lambda;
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
  if(cx){
    arma::mat Q = cx->XtX - ZZ;
    if(Qout) *Qout = Q;
    if(cx->sig){
      if(p == 1){ const double sc = cx->k * cx->v + Q(0, 0); if(!(sc > 0.0)) return -INFINITY; return -0.5 * logdet - 0.5 * (N + cx->v) * std::log(sc); }
      double ld, sg; arma::log_det(ld, sg, cx->Psi + Q); if(!(sg > 0.0)) return -INFINITY;
      return -0.5 * p * logdet - 0.5 * (cx->d + N) * ld;
    }
  }
  return -0.5 * p * logdet + 0.5 * arma::accu(ss.Sinv % ZZ);
}

// Cholesky route (same quantities as cdp_loglik_lowrank); used when lambda is large, where the low-rank formula loses digits
// (difference ~1e-8 at lambda = 1e4, ~1e-5 at 1e6 for n = 3500; posterior lambda in the test problems is ~0.5-10)
inline double cdp_loglik_chol(const arma::vec& w, const cdp_ss& ss, const cdp_sams_ctx* cx = nullptr, arma::mat* Qout = nullptr){
  arma::mat R, Z; const double base = cdp_loglik(w, ss, &R, &Z);
  if(!cx) return base;
  const int p = ss.p; const double N = ss.N;
  arma::mat Q = cx->XtX - Z.t() * Z; Q = 0.5 * (Q + Q.t());
  if(Qout) *Qout = Q;
  if(!cx->sig) return base;
  const double logdet = 2.0 * arma::sum(arma::log(R.diag()));
  if(p == 1){ const double sc = cx->k * cx->v + Q(0, 0); if(!(sc > 0.0)) return -INFINITY; return -0.5 * logdet - 0.5 * (N + cx->v) * std::log(sc); }
  double ld, sg; arma::log_det(ld, sg, cx->Psi + Q); if(!(sg > 0.0)) return -INFINITY;
  return -0.5 * p * logdet - 0.5 * (cx->d + N) * ld;
}
inline double cdp_loglik_fast(const arma::vec& w, const cdp_ss& ss, const cdp_sams_ctx* cx = nullptr, arma::mat* Qout = nullptr){
  return (ss.lambda > 1e3) ? cdp_loglik_chol(w, ss, cx, Qout) : cdp_loglik_lowrank(w, ss, cx, Qout);
}

// inverse of the allocation scale for sig = 1: Sigma_alloc = (k v + Q) / (N + v) (p = 1), (Psi + Q) / (d + N) (p >= 2), with Q of the
// MERGED state (the same state for a split and for its reverse merge), so the allocation probabilities do not depend on Sigma
inline arma::mat cdp_sams_alloc_sinv(const cdp_sams_ctx& cx, const arma::mat& Qm, double N){
  const int p = Qm.n_rows;
  if(p == 1){ arma::mat S(1, 1); S(0, 0) = (N + cx.v) / (cx.k * cx.v + Qm(0, 0)); return S; }
  return arma::inv_sympd((cx.Psi + Qm) / (cx.d + N));
}

// per-sweep tables for the sequential allocation: lm[m] = log m, lf[m] = (p/2) log(1 + 1/(m + 1/lambda)), m = 0..N;
// speed: also kk[m] = m + 1/lambda and hq[m] = 0.5 / (1 + 1/kk[m]) (the same expressions the allocation evaluated per member)
struct cdp_sams_tab { std::vector<double> lm, lf, kk, hq; };
inline void cdp_sams_mktab(cdp_sams_tab& tb, long N, int p, double lambda){
  const double il = 1.0 / lambda; tb.lm.assign(N + 2, 0.0); tb.lf.assign(N + 2, 0.0); tb.kk.assign(N + 2, 0.0); tb.hq.assign(N + 2, 0.0);
  for(long m = 1; m <= N + 1; ++m){ tb.lm[m] = std::log((double)m); tb.lf[m] = 0.5 * p * std::log(1.0 + 1.0 / ((double)m + il));
    tb.kk[m] = (double)m + il; const double f = 1.0 + 1.0 / tb.kk[m]; tb.hq[m] = 0.5 / f; }
}

inline double cdp_log1pexp(double x){ return (x > 0.0) ? x + std::log1p(std::exp(-x)) : std::log1p(std::exp(x)); }

// sum_{h<H} log Beta(1 + n_h, M + n_{>h}) = log p(B | M) - (H - 1) log M
inline double cdp_logpB(const arma::vec& n, double M){
  const int H = n.n_elem; double s = 0.0, t = n(H - 1);
  for(int h = H - 2; h >= 0; --h){ s += R::lbeta(1.0 + n(h), M + t); t += n(h); }
  return s;
}

// log p(w | M) - (H - 1) log M in the coordinates (w_1, ..., w_{H-1}):  (M - 1) log w_H - sum_{h=2}^{H-1} log r_h,  r_h = sum_{l >= h} w_l
inline double cdp_logpw(const arma::vec& w, double M){
  const int H = w.n_elem; double r = w(H - 1), s = (M - 1.0) * std::log(w(H - 1));
  for(int h = H - 2; h >= 1; --h){ r += w(h); s -= std::log(r); }
  return s;
}

// sticks from weights: V_h = w_h / r_h
inline arma::vec cdp_w2V(const arma::vec& w){
  const int H = w.n_elem; arma::vec V(H), r(H); double s = 0.0;
  for(int h = H - 1; h >= 0; --h){ s += w(h); r(h) = s; }
  for(int h = 0; h < H - 1; ++h) V(h) = w(h) / r(h);
  V(H - 1) = 1.0; return V;
}

// log predictive (up to a constant) of x for a subcluster with m members and sum s; atom prior N(0, lambda Sigma), centring ignored
inline double cdp_sams_lpred1(double x, double m, double s, double sinv, double lambda){
  const double k = m + 1.0 / lambda, f = 1.0 + 1.0 / k, d = x - s / k;
  return -0.5 * std::log(f) - 0.5 * d * d * sinv / f;
}

// Sequential allocation of mem (in the given order) to subcluster 0 (anchor a0) or 1 (anchor a1). draw: side[] is drawn,
// otherwise side[] is given. Returns the log probability of side[]. me_out / Se_out (optional): size and sum of subcluster 1
// (anchor a1 included) after the allocation.
// speed: same probabilities and the same uniforms as before; per-size constants from the table (same values); the log
// probability is accumulated as -log prod_t (1 + e^{-|g_t|}) - sum_{t: less probable side} |g_t| (the same quantity as the sum of
// the log1p terms, rounding-level difference); for p >= 2 the quadratic forms are evaluated without Armadillo temporaries.
// Pipelined: while member t is decided, the subcluster updates for both possible sides and the logit of member t + 1 under each
// are computed (the same expressions as the update after the decision), and the decision selects one of them. The values are
// those of the plain loop; only the dependency chain from one member to the next is shorter.
inline double cdp_sams_alloc(const arma::mat& Xm, long a0, long a1, const std::vector<long>& mem, std::vector<char>& side,
                             const arma::mat& Sinv, double lambda, bool draw, const cdp_sams_tab* tb = nullptr,
                             double* me_out = nullptr, arma::rowvec* Se_out = nullptr){
  // logit of P(side 1) = [log m1 - (p/2) log f1 - (x - s1/k1)' Sinv (x - s1/k1) / (2 f1)] - [same for 0],  k = m + 1/lambda, f = 1 + 1/k.
  const int p = Xm.n_cols; const double il = 1.0 / lambda; double lq = 0.0, lprod = 1.0; int nprod = 0;
  auto cons = [&](double m, double& kk, double& hq, double& cst){     // per-size constants (same values as the former refresh())
    if(tb){ const long mi = (long)m; kk = tb->kk[mi]; hq = tb->hq[mi]; cst = tb->lm[mi] - tb->lf[mi]; }
    else{ kk = m + il; const double f = 1.0 + 1.0 / kk; hq = 0.5 / f; cst = std::log(m) - 0.5 * p * std::log(f); } };
  char* sdp = side.data(); const size_t nm = mem.size();
  auto take = [&](size_t t, double g) -> int {   // g = logit of side 1; draws side[t] if needed and adds its log probability
    const double ag = std::fabs(g), ex = std::exp(-ag), opx = 1.0 + ex;
    if(draw) sdp[t] = (R::unif_rand() < ((g >= 0.0) ? 1.0 / opx : ex / opx)) ? 1 : 0;
    const int sd = sdp[t];
    if((g >= 0.0) != (sd == 1)) lq -= ag;      // the less probable side: log P = -|g| - log(1 + e^{-|g|})
    lprod *= opx; if(++nprod == 512){ lq -= std::log(lprod); lprod = 1.0; nprod = 0; }
    return sd; };
  double m0 = 1.0, m1 = 1.0, kk0, kk1, hq0, hq1, c0, c1;
  cons(m0, kk0, hq0, c0); cons(m1, kk1, hq1, c1);
  if(p == 1){
    const double si = Sinv(0, 0); const double* xp = Xm.memptr();
    double s0 = xp[a0], s1 = xp[a1];
    double mu0 = s0 / kk0, mu1 = s1 / kk1, hs0 = hq0 * si, hs1 = hq1 * si;
    double x = 0.0, g = 0.0;
    if(nm > 0){ x = xp[mem[0]]; const double d0 = x - mu0, d1 = x - mu1; g = (c1 - hs1 * d1 * d1) - (c0 - hs0 * d0 * d0); }
    for(size_t t = 0; t < nm; ++t){
      // member t on side 0 (n) or side 1 (n): updated subcluster, and the logit of member t + 1 in each case
      const double m0n = m0 + 1.0, s0n = s0 + x; double kk0n, hq0n, c0n; cons(m0n, kk0n, hq0n, c0n); const double mu0n = s0n / kk0n, hs0n = hq0n * si;
      const double m1n = m1 + 1.0, s1n = s1 + x; double kk1n, hq1n, c1n; cons(m1n, kk1n, hq1n, c1n); const double mu1n = s1n / kk1n, hs1n = hq1n * si;
      double xn = 0.0, gA = 0.0, gB = 0.0;
      if(t + 1 < nm){ xn = xp[mem[t + 1]];
        { const double d0 = xn - mu0n, d1 = xn - mu1; gA = (c1 - hs1 * d1 * d1) - (c0n - hs0n * d0 * d0); }
        { const double d0 = xn - mu0, d1 = xn - mu1n; gB = (c1n - hs1n * d1 * d1) - (c0 - hs0 * d0 * d0); } }
      if(take(t, g)){ m1 = m1n; s1 = s1n; kk1 = kk1n; hq1 = hq1n; c1 = c1n; mu1 = mu1n; hs1 = hs1n; g = gB; }
      else          { m0 = m0n; s0 = s0n; kk0 = kk0n; hq0 = hq0n; c0 = c0n; mu0 = mu0n; hs0 = hs0n; g = gA; }
      x = xn;
    }
    if(Se_out){ Se_out->set_size(1); (*Se_out)(0) = s1; }
  }else{
    const long N = Xm.n_rows; const double* xp = Xm.memptr(); const double* S = Sinv.memptr();
    std::vector<double> sv(12 * (size_t)p); double* s0 = sv.data(); double* s1 = s0 + p; double* s0n = s1 + p; double* s1n = s0n + p;
    double* d0 = s1n + p; double* d1 = d0 + p; double* xv = d1 + p; double* xnv = xv + p;
    double* mu0 = xnv + p; double* mu1 = mu0 + p; double* mu0n = mu1 + p; double* mu1n = mu0n + p;   // mu = s / kk (as evaluated in the logit)
    for(int c = 0; c < p; ++c){ s0[c] = xp[a0 + (long)c * N]; s1[c] = xp[a1 + (long)c * N]; mu0[c] = s0[c] / kk0; mu1[c] = s1[c] / kk1; }
    auto quad = [&](const double* d){ double q = 0.0; for(int c = 0; c < p; ++c){ double r = 0.0; for(int c2 = 0; c2 < p; ++c2) r += d[c2] * S[c2 + (long)c * p]; q += r * d[c]; } return q; };
    // logit of the member at x given the subcluster means and constants of both sides
    auto logit = [&](const double* x, const double* ma, double ha, double ca, const double* mb, double hb, double cb){
      for(int c = 0; c < p; ++c){ d0[c] = x[c] - ma[c]; d1[c] = x[c] - mb[c]; }
      return (cb - hb * quad(d1)) - (ca - ha * quad(d0)); };
    double g = 0.0;
    if(nm > 0){ for(int c = 0; c < p; ++c) xv[c] = xp[mem[0] + (long)c * N]; g = logit(xv, mu0, hq0, c0, mu1, hq1, c1); }
    for(size_t t = 0; t < nm; ++t){
      const double m0n = m0 + 1.0, m1n = m1 + 1.0; double kk0n, hq0n, c0n, kk1n, hq1n, c1n; cons(m0n, kk0n, hq0n, c0n); cons(m1n, kk1n, hq1n, c1n);
      for(int c = 0; c < p; ++c){ s0n[c] = s0[c] + xv[c]; s1n[c] = s1[c] + xv[c]; mu0n[c] = s0n[c] / kk0n; mu1n[c] = s1n[c] / kk1n; }
      double gA = 0.0, gB = 0.0;
      if(t + 1 < nm){ for(int c = 0; c < p; ++c) xnv[c] = xp[mem[t + 1] + (long)c * N];
        gA = logit(xnv, mu0n, hq0n, c0n, mu1, hq1, c1);
        gB = logit(xnv, mu0, hq0, c0, mu1n, hq1n, c1n); }
      if(take(t, g)){ m1 = m1n; std::swap(s1, s1n); std::swap(mu1, mu1n); kk1 = kk1n; hq1 = hq1n; c1 = c1n; g = gB; }
      else          { m0 = m0n; std::swap(s0, s0n); std::swap(mu0, mu0n); kk0 = kk0n; hq0 = hq0n; c0 = c0n; g = gA; }
      std::swap(xv, xnv);
    }
    if(Se_out){ Se_out->set_size(p); for(int c = 0; c < p; ++c) (*Se_out)(c) = s1[c]; }
  }
  if(me_out) *me_out = m1;
  lq -= std::log(lprod);
  return lq;
}

// wmode 0/1 label weights: lw[k] = log p(B^(e) | M) - log p(B | M), e = E[k]; B = merged state with counts n, its cluster c
// (n_c = mc + me) split into c (mc members) and e (me members).
inline void cdp_sams_labw_B(const arma::vec& n, int c, double mc, double me, double M, const std::vector<int>& E, std::vector<double>& lw){
  const int H = n.n_elem; const double m = mc + me;
  std::vector<double> t(H, 0.0), Cp(H, 0.0), Cm(H, 0.0);
  for(int h = H - 2; h >= 0; --h) t[h] = t[h + 1] + n(h + 1);
  for(int h = c + 1; h <= H - 2; ++h) Cp[h] = (h > c + 1 ? Cp[h - 1] : 0.0) + R::lbeta(1.0 + n(h), M + t[h] + me) - R::lbeta(1.0 + n(h), M + t[h]);
  for(int h = c - 1; h >= 0; --h) Cm[h] = (h < c - 1 ? Cm[h + 1] : 0.0) + R::lbeta(1.0 + n(h), M + t[h] - me) - R::lbeta(1.0 + n(h), M + t[h]);
  lw.assign(E.size(), 0.0);
  for(size_t k = 0; k < E.size(); ++k){
    const int e = E[k]; double s;
    if(e > c){
      s = R::lbeta(1.0 + mc, M + t[c] + me) - R::lbeta(1.0 + m, M + t[c]);
      if(e - 1 >= c + 1) s += Cp[e - 1];
      if(e <= H - 2) s += R::lbeta(1.0 + me, M + t[e]) - R::lbeta(1.0, M + t[e]);
    }else{
      s = R::lbeta(1.0 + me, M + t[e] - me) - R::lbeta(1.0, M + t[e]);
      if(e + 1 <= c - 1) s += Cm[e + 1];
      if(c <= H - 2) s += R::lbeta(1.0 + mc, M + t[c]) - R::lbeta(1.0 + m, M + t[c]);
    }
    lw[k] = s;
  }
}

// wmode 2 label weights: merged state (n, w), cluster c (n_c = mc + me) split into c and e with share u of T_e = w_c + w_e for c.
// lw[k] = log [p(w^(e)|M) prod_h (w^(e)_h)^(n^(e)_h) / (p(w|M) prod_h w_h^(n_h))] + log Beta(w_c/T_e; 1 + n_c, 1) - log Beta(u; 1 + mc, 1 + me)
inline void cdp_sams_labw_w(const arma::vec& n, const arma::vec& w, int c, double mc, double me, double u, double M,
                            const std::vector<int>& E, std::vector<double>& lw){
  // The allocation factors and the two Beta densities do not depend on e: with w^(e)_c = T_e u, w^(e)_e = T_e (1 - u),
  //   mc log w^(e)_c + me log w^(e)_e - m log w_c + log Beta(w_c/T_e; 1 + m, 1) = log(1 + m) + mc log u + me log(1 - u),
  // so lw[k] = [log p(w^(e)|M) - log p(w|M)] + log(1 + m) + mc log u + me log(1 - u) - log Beta(u; 1 + mc, 1 + me)
  //          = [log p(w^(e)|M) - log p(w|M)] + log(1 + m) + log B(1 + mc, 1 + me)        (0 < u < 1; the caller rejects otherwise)
  const int H = w.n_elem; const double m = mc + me;
  std::vector<double> r(H); r[H - 1] = w(H - 1);
  for(int h = H - 2; h >= 0; --h) r[h] = r[h + 1] + w(h);
  const double cst = std::log1p(m) + R::lbeta(1.0 + mc, 1.0 + me);
  lw.assign(E.size(), 0.0);
  for(size_t k = 0; k < E.size(); ++k){
    const int e = E[k];
    const double T = w(c) + w(e), wc2 = T * u, we2 = T * (1.0 - u);
    double s = cst;
    if(c == H - 1) s += (M - 1.0) * (std::log(wc2) - std::log(w(c)));
    if(e == H - 1) s += (M - 1.0) * (std::log(we2) - std::log(w(e)));
    const int lo = std::min(c, e), hi = std::min(std::max(c, e), H - 2);
    const double dlt = (c < e) ? (we2 - w(e)) : (wc2 - w(c));
    double prod = 1.0;                                        // prod_h (r_h + dlt) / r_h, logged in chunks
    for(int h = lo + 1; h <= hi; ++h){ prod *= (r[h] + dlt) / r[h]; if(prod > 1e200 || prod < 1e-200){ s -= std::log(prod); prod = 1.0; } }
    s -= std::log(prod);
    lw[k] = std::isnan(s) ? -INFINITY : s;
  }
}

inline double cdp_logsumexp(const std::vector<double>& a){
  double mx = -INFINITY; for(double v : a) if(v > mx) mx = v;
  if(!std::isfinite(mx)) return mx;
  double s = 0.0; for(double v : a) s += std::exp(v - mx);
  return mx + std::log(s);
}

// refresh sticks h in [lo, hi] (intersected with 0..H-2) from Beta(1 + n_h, M + n_{>h})
inline void cdp_sams_refreshV(arma::vec& V, const arma::vec& n, double M, int lo, int hi){
  const int H = n.n_elem; std::vector<double> t(H, 0.0);
  for(int h = H - 2; h >= 0; --h) t[h] = t[h + 1] + n(h + 1);
  for(int h = std::max(lo, 0); h <= std::min(hi, H - 2); ++h){
    double v = R::rbeta(1.0 + n(h), M + t[h]);
    if(v > 1.0 - 1e-12) v = 1.0 - 1e-12;
    V(h) = v;
  }
}

inline bool cdp_sticks_from_w(const arma::vec& w, arma::vec& V);

// CDP settings: the named list parameters$cdp of the CDP state (set by the model constructors from the cdp_control argument of
// the R functions); a missing element means the default. No R options are read.
inline double cdp_opt(const Rcpp::List& ctl, const char* nm, double def){
  if(ctl.size() == 0 || !ctl.containsElementNamed(nm)) return def;
  SEXP v = ctl[nm]; if(Rf_isNull(v)) return def; return Rcpp::as<double>(v);
}

// sticks from weights by suffix sums; false if some V_h, h < H, is outside (0, 1 - 1e-12]
inline bool cdp_sticks_from_w(const arma::vec& w, arma::vec& V){
  const int H = w.n_elem; V.set_size(H); V(H - 1) = 1.0; double r = w(H - 1);
  for(int h = H - 2; h >= 0; --h){ r += w(h); const double v = w(h) / r; if(!(v > 0.0) || v > 1.0 - 1e-12) return false; V(h) = v; }
  return true;
}

#include <chrono>
#include <map>

// cdp_loglik value by the O(H) route (Cholesky route for lambda > 1e3); false (and no throw) if A is not positive definite
inline bool cdp_loglik_fsafe(const arma::vec& w, const cdp_ss& ss, double& out){
  if(ss.lambda > 1e3){
    arma::mat A = arma::diagmat(ss.nh) - ss.nh * w.t() - w * ss.nh.t() + ss.N * (w * w.t());
    A.diag() += 1.0 / ss.lambda;
    arma::mat R; if(!arma::chol(R, A)) return false;
    arma::mat Z = arma::solve(arma::trimatl(R.t()), ss.S - w * ss.sx);
    out = -0.5 * ss.p * 2.0 * arma::sum(arma::log(R.diag())) + 0.5 * arma::trace(ss.Sinv * (Z.t() * Z));
  }else out = cdp_loglik_lowrank(w, ss);
  return std::isfinite(out);
}

// ---- kernel cache for the moves that sum the allocations out given the hidden atoms (mmix, smix) and for step 1 ----
// Built for hidden atoms Yt, Sigma and reference weights w0 (centring c0 = w0' Yt, centred atoms eta0 = Yt - c0):
//   Et(h, i) = exp(m_i - q_ih),  q_ih = (x_i - eta0_h)' Sinv (x_i - eta0_h) / 2,  m_i = min_h q_ih.
// For other weights w (same Yt, Sigma), centring c = w' Yt, D = c - c0, the centred atoms are eta0_h - D and
//   log sum_h w_h exp(-q'_ih) = -m_i - D' Sinv x_i - D' Sinv D / 2 + amax + log sum_h w_h exp(a_h - amax) Et(h, i),
//   a_h = eta0_h' Sinv D, amax = max_h a_h,
// so the mixture log-likelihood for new weights costs one H x N matrix-vector product, and the allocation probabilities of
// step 1 are P(B_i = h) prop. to w_h exp(a_h - amax) Et(h, i) (the factors that depend only on i cancel).
// speed: the cache is stored as Et(i, h) (N x H, observations contiguous within each atom), built in tiles of 128 observations
// with the exponentials evaluated by the vectorised cdp_exp_neg1 (same arguments m_i - q_ih as before); while each tile is in
// cache the build also forms the B-summed log-likelihood at the reference weights (ll0 = cdp_kern_ll(k, Xm, Yt, w0) up to
// rounding), so the moves need no separate pass for it.
struct cdp_kern { arma::mat Et, SE, eta0, Sinv; arma::rowvec c0, Ssx; arma::vec mh; double ldS = 0.0, msum = 0.0, ll0 = NAN; };
inline double cdp_kern_row_direct(const cdp_kern& k, const arma::mat& Xm, long i, const arma::vec& w, const arma::rowvec& D);
inline void cdp_kern_build(const arma::mat& Xm, const arma::mat& Yt, const arma::vec& w0, const arma::mat& Sigma, cdp_kern& k){
  const long N = Xm.n_rows; const int H = Yt.n_rows, p = Xm.n_cols;
  k.Sinv = arma::inv_sympd(Sigma); double sg; arma::log_det(k.ldS, sg, Sigma);
  k.c0 = w0.t() * Yt; k.eta0 = Yt.each_row() - k.c0;
  k.Et.set_size(N, H); k.mh.set_size(N);
  // q_ih = |L'(x_i - eta0_h)|^2 / 2 with Sinv = L L' (p = 1: L = sqrt(Sinv)); coordinates transformed once
  const arma::mat Lc = arma::chol(k.Sinv, "lower");
  const arma::mat Xt = Xm * Lc, Ht = k.eta0 * Lc;     // rows: transformed points and atoms
  const double* xp = Xt.memptr(); const double* hp = Ht.memptr(); const double* w0p = w0.memptr();
  k.SE = k.eta0 * k.Sinv;                 // H x p, row h = eta0_h' Sinv
  k.Ssx = arma::sum(Xm, 0) * k.Sinv;      // (sum_i x_i)' Sinv
  const arma::rowvec D0(p, arma::fill::zeros);
  cdp_logsum ls; double msum = 0.0, mslow = 0.0, sdir = 0.0; bool fin = true;
  const long TB = 128; double zt[128];
  for(long i0 = 0; i0 < N; i0 += TB){
    const long nb = std::min(TB, N - i0);
    double* mh = k.mh.memptr() + i0;
    for(long r = 0; r < nb; ++r) mh[r] = INFINITY;
    for(int h = 0; h < H; ++h){                          // q_ih and the row minima m_i
      double* col = k.Et.colptr(h) + i0;
      if(p == 1) cdp_kb_q1(xp + i0, hp[h], col, mh, nb);
      else{
        for(long r = 0; r < nb; ++r) col[r] = 0.0;
        for(int c = 0; c < p; ++c) cdp_kb_qacc(xp + i0 + (long)c * N, hp[h + (long)c * H], col, nb);
        cdp_kb_qfin(col, mh, nb); }
    }
    for(long r = 0; r < nb; ++r) zt[r] = 0.0;
    for(int h = 0; h < H; ++h) cdp_kb_exp(k.Et.colptr(h) + i0, mh, zt, w0p[h], nb);   // Et(i, h) = exp(m_i - q_ih), weighted row sums at w0
    for(long r = 0; r < nb; ++r){
      const double z = zt[r]; msum += mh[r];
      if(z > 1e-280 && std::isfinite(z)) ls.add(z);
      else{ const double t = cdp_kern_row_direct(k, Xm, i0 + r, w0, D0); if(!std::isfinite(t)) fin = false; sdir += t; mslow += mh[r]; }
    }
  }
  k.msum = msum;
  k.ll0 = fin ? (ls.value() - (msum - mslow) + sdir - 0.5 * (double)N * k.ldS) : -INFINITY;
}
// log sum_h w_h exp(-q'_ih) for one row, directly (used when the cached product underflows)
inline double cdp_kern_row_direct(const cdp_kern& k, const arma::mat& Xm, long i, const arma::vec& w, const arma::rowvec& D){
  const int H = k.eta0.n_rows, p = Xm.n_cols; double mx = -INFINITY; std::vector<double> lt(H); arma::rowvec dif(p);
  for(int h = 0; h < H; ++h){
    dif = Xm.row(i) - (k.eta0.row(h) - D);
    lt[h] = (w(h) > 0.0) ? std::log(w(h)) - 0.5 * arma::as_scalar(dif * k.Sinv * dif.t()) : -INFINITY;
    if(lt[h] > mx) mx = lt[h];
  }
  if(!std::isfinite(mx)) return -INFINITY;
  double ss = 0.0; for(int h = 0; h < H; ++h) ss += std::exp(lt[h] - mx);
  return mx + std::log(ss);
}
// centring shift D = w'Yt - c0 and the tilted weights wt_h = w_h exp(a_h - amax), a = SE D' (see the comment above cdp_kern)
inline void cdp_kern_tilt(const cdp_kern& k, const arma::mat& Yt, const arma::vec& w, arma::rowvec& D, double& amax, double& dsd, double* wt){
  D = w.t() * Yt - k.c0;
  const arma::vec a = k.SE * D.t();
  amax = a.max(); dsd = arma::as_scalar(D * k.Sinv * D.t());
  const arma::vec e = w % arma::exp(a - amax);
  std::memcpy(wt, e.memptr(), sizeof(double) * e.n_elem);
}
// log-likelihood from the row sums z_i = sum_h wt_h Et(i, h) (rows below 1e-280 directly)
inline double cdp_kern_ll_fin(const cdp_kern& k, const arma::mat& Xm, const arma::vec& w, const arma::rowvec& D, double amax, double dsd, const double* zp){
  const long N = Xm.n_rows; const double* mh = k.mh.memptr();
  cdp_logsum L0, L1, L2, L3; double sdir = 0.0, sx_slow = 0.0, mslow = 0.0; long nfast = 0;
  auto slow = [&](long r) -> bool { const double t = cdp_kern_row_direct(k, Xm, r, w, D); if(!std::isfinite(t)) return false;
    sdir += t; mslow += mh[r]; sx_slow += arma::as_scalar(D * k.Sinv * Xm.row(r).t()); return true; };
  long i = 0;
  for(; i + 4 <= N; i += 4){
    const double z0 = zp[i], z1 = zp[i + 1], z2 = zp[i + 2], z3 = zp[i + 3];
    if(z0 > 1e-280 && z1 > 1e-280 && z2 > 1e-280 && z3 > 1e-280 && z0 < INFINITY && z1 < INFINITY && z2 < INFINITY && z3 < INFINITY){
      L0.add(z0); L1.add(z1); L2.add(z2); L3.add(z3); nfast += 4; continue; }
    for(long r = i; r < i + 4; ++r){ if(zp[r] > 1e-280 && std::isfinite(zp[r])){ L0.add(zp[r]); ++nfast; } else if(!slow(r)) return -INFINITY; }
  }
  for(; i < N; ++i){ if(zp[i] > 1e-280 && std::isfinite(zp[i])){ L0.add(zp[i]); ++nfast; } else if(!slow(i)) return -INFINITY; }
  const double s = ((L0.value() + L1.value()) + (L2.value() + L3.value())) - (k.msum - mslow) + sdir;
  return s + (double)nfast * (amax - 0.5 * dsd) - (arma::as_scalar(k.Ssx * D.t()) - sx_slow) - 0.5 * (double)N * k.ldS;
}
// sum_i log sum_h w_h N_p(x_i; Yt_h - w' Yt, Sigma), without -(Np/2) log(2 pi) (same value as cdp_mixll below)
inline double cdp_kern_ll(const cdp_kern& k, const arma::mat& Xm, const arma::mat& Yt, const arma::vec& w){
  const int H = Yt.n_rows; arma::rowvec D; double amax, dsd; arma::vec wt(H);
  cdp_kern_tilt(k, Yt, w, D, amax, dsd, wt.memptr());
  const arma::vec z = k.Et * wt;
  return cdp_kern_ll_fin(k, Xm, w, D, amax, dsd, z.memptr());
}
// cdp_kern_ll for several weight vectors with one pass over the cache (one matrix product Et Wt)
inline void cdp_kern_ll_multi(const cdp_kern& k, const arma::mat& Xm, const arma::mat& Yt, const std::vector<arma::vec>& ws, std::vector<double>& out){
  const int K = (int)ws.size(), H = Yt.n_rows; out.assign(K, -INFINITY);
  if(K == 0) return;
  if(K == 1){ out[0] = cdp_kern_ll(k, Xm, Yt, ws[0]); return; }
  arma::mat Wt(H, K); std::vector<arma::rowvec> Ds(K); std::vector<double> am(K), ds(K);
  for(int j = 0; j < K; ++j) cdp_kern_tilt(k, Yt, ws[j], Ds[j], am[j], ds[j], Wt.colptr(j));
  const arma::mat Z = k.Et * Wt;
  for(int j = 0; j < K; ++j) out[j] = cdp_kern_ll_fin(k, Xm, ws[j], Ds[j], am[j], ds[j], Z.colptr(j));
}
// step 1 from the cache: B_i ~ P(B_i = h) prop. to w_h N(x_i; eta_h, Sigma), one uniform per observation as in step 1.
// draw = false: fill P (N x H) with the probabilities instead (unit test).
// speed: the running sums of w_h exp(a_h - amax) Et(i, h) over h are formed for 128 rows at a time (each row with the same products
// and additions in the same order as before) and the first h with u <= running sum is found by bisection (the running sums do not
// decrease): the same draws as the linear scan.
inline void cdp_kern_alloc(const cdp_kern& k, const arma::mat& Xm, const arma::mat& Yt, const arma::vec& w, Rcpp::IntegerVector& cluster,
                           bool draw = true, arma::mat* P = nullptr){
  const long N = Xm.n_rows; const int H = Yt.n_rows;
  const arma::rowvec D = w.t() * Yt - k.c0;
  const arma::vec a = k.SE * D.t();
  const double amax = a.max();
  const arma::vec wt = w % arma::exp(a - amax);
  const double* wp = wt.memptr(); int* cl = cluster.begin();
  const long TB = 128; std::vector<double> pre((size_t)TB * H); double tot[128];
  std::vector<double> prob(H), lt(H); arma::rowvec dif(Xm.n_cols);
  for(long i0 = 0; i0 < N; i0 += TB){
    const long nb = std::min(TB, N - i0);
    for(long r = 0; r < nb; ++r) tot[r] = 0.0;
    for(int h = 0; h < H; ++h) cdp_ka_prefix(wp[h], k.Et.colptr(h) + i0, tot, &pre[(size_t)h * TB], nb);
    for(long r = 0; r < nb; ++r){
      const long i = i0 + r; double sm = tot[r];
      if(!(sm > 1e-280 && std::isfinite(sm))){          // rare: direct softmax for this row (same probabilities)
        double mx = -INFINITY;
        for(int h = 0; h < H; ++h){ dif = Xm.row(i) - (k.eta0.row(h) - D);
          lt[h] = (w(h) > 0.0) ? std::log(w(h)) - 0.5 * arma::as_scalar(dif * k.Sinv * dif.t()) : -INFINITY; if(lt[h] > mx) mx = lt[h]; }
        sm = 0.0; for(int h = 0; h < H; ++h){ prob[h] = std::exp(lt[h] - mx); sm += prob[h]; }
        if(!draw){ for(int h = 0; h < H; ++h) (*P)(i, h) = prob[h] / sm; continue; }
        double u = R::unif_rand() * sm;
        int sel = H - 1; double c2 = 0.;
        for(int h = 0; h < H; ++h){ c2 += prob[h]; if(u <= c2){ sel = h; break; } }
        cl[i] = sel; continue;
      }
      if(!draw){ for(int h = 0; h < H; ++h) (*P)(i, h) = (wp[h] * k.Et(i, h)) / sm; continue; }
      const double u = R::unif_rand() * sm;
      int sel = H - 1;
      if(u <= pre[(size_t)(H - 1) * TB + r]){ int lo = 0, hi = H - 1;
        while(lo < hi){ const int mid = (lo + hi) >> 1; if(u <= pre[(size_t)mid * TB + r]) hi = mid; else lo = mid + 1; } sel = lo; }
      cl[i] = sel;
    }
  }
}

// ---- move 0s: variance-preserving scale move, allocations summed out given the hidden atoms ----
// sum_i log sum_h w_h N_p(x_i; Yt_h - w' Yt, Sigma), without the -(Np/2) log(2 pi) constant (direct evaluation)
inline double cdp_mixll(const arma::mat& Xm, const arma::mat& Yt, const arma::vec& w, const arma::mat& Sigma){
  const long N = Xm.n_rows; const int H = Yt.n_rows, p = Xm.n_cols;
  const arma::mat Sinv = arma::inv_sympd(Sigma); double ldS, sg; arma::log_det(ldS, sg, Sigma);
  const arma::mat eta = Yt.each_row() - w.t() * Yt;
  std::vector<double> lw(H), lt(H);
  for(int h = 0; h < H; ++h) lw[h] = (w(h) > 0.0) ? std::log(w(h)) : -INFINITY;
  double s = 0.0; arma::rowvec dif(p);
  for(long i = 0; i < N; ++i){
    double mx = -INFINITY;
    for(int h = 0; h < H; ++h){
      double q;
      if(p == 1){ const double d = Xm(i, 0) - eta(h, 0); q = d * d * Sinv(0, 0); }
      else{ dif = Xm.row(i) - eta.row(h); q = arma::as_scalar(dif * Sinv * dif.t()); }
      lt[h] = lw[h] - 0.5 * q; if(lt[h] > mx) mx = lt[h];
    }
    if(!std::isfinite(mx)) return -INFINITY;
    double sm = 0.0; for(int h = 0; h < H; ++h) sm += std::exp(lt[h] - mx);
    s += mx + std::log(sm);
  }
  return s - 0.5 * (double)N * ldS;
}
// log prior density of Sigma (p = 1: sigma^2 ~ InvGamma(v/2, k v/2); p >= 2: InvWishart(d, Psi)), up to a constant
inline double cdp_lpSigma(const arma::mat& Sigma, bool uni, double v, double k, double d, const arma::mat& Psi){
  if(uni){ const double s2 = Sigma(0, 0); return -(0.5 * v + 1.0) * std::log(s2) - 0.5 * k * v / s2; }
  const int p = Sigma.n_rows; double ld, sg; arma::log_det(ld, sg, Sigma);
  return -0.5 * (d + p + 1.0) * ld - 0.5 * arma::trace(Psi * arma::inv_sympd(Sigma));
}

// smix: priors of Sigma and lambda, the map and the B-summed log target (log prior of Sigma and lambda + mixture log-likelihood)
struct cdp_smix_prior { bool uni = true; double v = 0, k = 0, d = 0, a = 0, b = 0; arma::mat Psi; };
inline double cdp_smix_lprior(const arma::mat& Sigma, double lambda, const cdp_smix_prior& pr){
  return cdp_lpSigma(Sigma, pr.uni, pr.v, pr.k, pr.d, pr.Psi) - (pr.a + 1.0) * std::log(lambda) - pr.b / lambda;
}
// (Sigma, Yt, lambda) -> (s^2 Sigma, r Yt, lambda r^2 / s^2) with log s = ls, r^2 = 1 + (1 - s^2) tr(Sigma) / S, S = sum_h w_h |Yt_h - w'Yt|^2;
// false if r^2 <= 0 (map undefined). The map with -ls applied to the image returns the original state exactly (r -> 1/r).
// The maps T_ls form a one-parameter group on the orbit through a state: T_ls1 (T_ls2 x) = T_{ls1 + ls2} x (tr(Sigma) + S is kept, so
// the share s^2 tr(Sigma) / (tr(Sigma) + S) of the scale in the total variance is multiplied by e^{2 ls}; the orbit is parametrised by
// ls < ls_max(x) = log(1 + S / tr(Sigma)) / 2, where r^2 -> 0, and ls_max(T_ls x) = ls_max(x) - ls). Checked numerically (test/unit_notune.R).
inline bool cdp_smix_map(const arma::mat& Yt, const arma::vec& w, const arma::mat& Sigma, double lambda, double ls, arma::mat& Yt2, arma::mat& Sig2, double& lam2, double* r2out = nullptr){
  const double s2 = std::exp(2.0 * ls);
  const arma::mat eta0 = Yt.each_row() - w.t() * Yt;
  const double S = arma::accu(w.t() * (eta0 % eta0));
  if(!(S > 0.0)) return false;
  const double r2 = 1.0 + (1.0 - s2) * arma::trace(Sigma) / S;
  if(!(r2 > 0.0)) return false;
  lam2 = lambda * r2 / s2; Sig2 = s2 * Sigma; Yt2 = std::sqrt(r2) * Yt;
  if(r2out) *r2out = r2;
  return true;
}

// mmix: sticks non-centred on the prior, u_h = (1 - V_h)^M fixed: V'_h = 1 - (1 - V_h)^(M / M'); false outside (0, 1 - 1e-12]
inline bool cdp_mmix_map(const arma::vec& V, double M, double Mp, arma::vec& Vp){
  const int H = V.n_elem; Vp.set_size(H); Vp(H - 1) = 1.0; const double ratio = M / Mp;
  for(int h = 0; h < H - 1; ++h){ const double v = -std::expm1(ratio * std::log1p(-V(h))); if(!(v > 0.0) || v > 1.0 - 1e-12) return false; Vp(h) = v; }
  return true;
}

// ---- tuning-free updates (cdpfix/unify/SPEC_NOTUNING.md): one slice-sampling update (Neal 2003) of a 1-D coordinate per sweep ----
// Both take the current point x0 with its log target g0 and a functor lg(x) = log target (-Inf allowed), draw the level
// y = g0 + log U, and return the new point; neval = number of target evaluations, and the LAST evaluation was at the returned point
// (the caller keeps whatever it computed during that evaluation). If the iteration cap is hit (never observed; it would need the
// shrinking interval not to reach x0), x0 is returned with neval = -1 and the caller leaves the state unchanged.
// (a) Bounded domain [lo, hi]: the whole domain is the initial interval and shrinkage alone narrows it (Neal 2003, sec. 4.1: a fixed
//     interval that contains every slice, so no width enters). Used for log M on [log N^L, log N^U].
template<class F> inline double cdp_slice_bounded(double lo, double hi, double x0, double g0, F& lg, int& neval, double* g_out = nullptr){
  const double y = g0 + std::log(R::unif_rand());
  double L = lo, R = hi; neval = 0;
  for(int it = 0; it < 2000; ++it){
    const double x1 = L + R::unif_rand() * (R - L); const double g1 = lg(x1); ++neval;
    if(g1 > y){ if(g_out) *g_out = g1; return x1; }
    if(x1 < x0) L = x1; else R = x1;
  }
  neval = -1; if(g_out) *g_out = g0; return x0;
}
// (b) Unbounded (or one-sided) domain: stepping out (Neal 2003, fig. 3, no limit on the number of steps) from an interval of width w
//     placed uniformly at random around x0, then shrinkage. The slice must be bounded (the target decays at both ends). Used for the
//     scale orbit with w = 1 (in log s); the width affects only the number of evaluations, never the invariant distribution.
//     step_right = false restricts the domain to x <= x0 (NEGATIVE CONTROL of the Geweke test only: a state-dependent domain is not a
//     valid kernel).
template<class F> inline double cdp_slice_stepout(double x0, double g0, double w, F& lg, int& neval, double* g_out = nullptr, bool step_right = true){
  const double y = g0 + std::log(R::unif_rand());
  double L = x0 - w * R::unif_rand(), R = step_right ? L + w : x0; neval = 0;
  for(int it = 0; it < 2000; ++it){ const double gL = lg(L); ++neval; if(!(gL > y)) break; L -= w; }
  if(step_right) for(int it = 0; it < 2000; ++it){ const double gR = lg(R); ++neval; if(!(gR > y)) break; R += w; }
  for(int it = 0; it < 2000; ++it){
    const double x1 = L + R::unif_rand() * (R - L); const double g1 = lg(x1); ++neval;
    if(g1 > y){ if(g_out) *g_out = g1; return x1; }
    if(x1 < x0) L = x1; else R = x1;
  }
  neval = -1; if(g_out) *g_out = g0; return x0;
}
// log target along the scale orbit (Liu and Sabatti 2000, generalised Gibbs along the orbit of the group T_ls; Haar measure d ls),
// without the allocation-summed log-likelihood (added by the caller from the kernel rebuilt at Sig2):
//   log p(Sig2) + log p(lam2) + sum_h log N_p(Yt2_h; 0, lam2 Sig2) + log|det J_ls| ,   |det J_ls| = s^{p(p+1)-2} r^{Hp}
// for the image (Sig2, Yt2, lam2) = T_ls(Sigma, Yt, lambda) with r^2 = r2 (cdp_smix_map). Along the orbit the atom prior is
// -(Hp/2) log r^2 + const and cancels the r^{Hp} of the Jacobian, so the net density is p(Sig2) p(lam2) s^{p(p+1)-2} L; both terms
// are kept explicitly. jac = 0 omits the Jacobian (NEGATIVE CONTROL of the Geweke test only).
inline double cdp_orbit_lprior(const arma::mat& Sig2, double lam2, const arma::mat& Yt2, double r2, double ls, const cdp_smix_prior& pr, int jac = 1){
  const int H = Yt2.n_rows, p = Yt2.n_cols;
  double ld, sg; arma::log_det(ld, sg, Sig2); if(!(sg > 0.0) || !std::isfinite(ld)) return -INFINITY;
  const arma::mat Si2 = arma::inv_sympd(Sig2);
  const double lp_atoms = -0.5 * H * p * std::log(lam2) - 0.5 * H * ld - 0.5 * arma::trace(Si2 * (Yt2.t() * Yt2)) / lam2;
  const double ljac = jac ? (p * (p + 1.0) - 2.0) * ls + 0.5 * H * p * std::log(r2) : 0.0;
  return cdp_smix_lprior(Sig2, lam2, pr) + lp_atoms + ljac;
}

// =====================================================================================================================
//  Unit sets: the per-unit kernel (A_i, a_i, c_i) behind one interface (see the note at the top of the file)
// =====================================================================================================================
// cluster sufficient statistics of the atoms-integrated marginal. The base part (nh, S, sx, Sinv, lambda, N, p) is what the
// homogeneous units use (cdp_loglik); the general units add A^(h) = sum_{C_i = h} A_i, a^(h) = sum_{C_i = h} a_i, the totals
// and (lambda Sigma)^-1.
struct cdp_css : public cdp_ss { bool gen = false; std::vector<arma::mat> Ah; arma::mat ah; arma::mat Atot; arma::rowvec atot; arma::mat P0; };
// one subcluster after the SAMS sequential allocation: its size and sums (homogeneous: sum of its points; general: sums of A_i, a_i)
struct cdp_sub { double m = 0.0; arma::rowvec S; arma::mat A; arma::rowvec a; };
// per-unit statistics of the general units at one scale Sigma: A_i (p x p), a_i (row i of a), c_i, and
// psi_i = (-A_jj / 2 (j = k), -A_jk (j < k); a_j) so that eta' a_i - eta' A_i eta / 2 = phi(eta) . psi_i, phi(eta) = (eta_j eta_k (j <= k); eta_j)
struct cdp_gstats { arma::mat Sigma, Sinv; double ldS = 0.0; std::vector<arma::mat> A; arma::mat a; arma::vec c; arma::mat psi; double csum = 0.0; };
// kernel cache of the moves that sum the allocations out (0s, 0m) and of step 1, built for hidden atoms Yt and scale Sigma at
// reference weights w0; ll0 = the allocation-summed log-likelihood at w0. Homogeneous: cdp_kern; general: the statistics at Sigma.
struct cdp_kcache { cdp_kern k; cdp_gstats g; double ll0 = NAN; };

struct cdp_units {
  long N = 0; int p = 0; bool gen = false;
  virtual ~cdp_units(){}
  virtual const arma::mat& Sinv() const = 0;
  virtual void set_Sigma(const arma::mat& Sigma) = 0;                                      // per-unit statistics at a (new) scale
  virtual void css_build(const int* cl, int H, double lambda, cdp_css& ss) const = 0;
  // atoms-integrated log marginal, the (C, w)-dependent part; route 0 = dense reference, 1 = O(H) route; -Inf if not positive definite
  virtual double marg(const arma::vec& w, const cdp_css& ss, int route) const = 0;
  virtual void css_split(cdp_css& ss, int c, int e, double mc, const cdp_sub& sub) const = 0;   // cluster c (count mc + sub.m) -> c (mc) and e (sub)
  virtual void css_merge(cdp_css& ss, int c, int e) const = 0;                                 // cluster e merged into c
  // SAMS sequential allocation of mem to the subclusters of the anchors a0 / a1 (draw = true: side drawn; otherwise given);
  // returns its log probability; out: the subcluster of a1 (anchor included)
  virtual double sams_alloc(long a0, long a1, const std::vector<long>& mem, std::vector<char>& side, double lambda, bool draw,
                            const cdp_sams_tab* tb, cdp_sub* out) const = 0;
  virtual void atoms_draw(const arma::vec& w, const cdp_css& ss, const arma::mat& Sigma, arma::mat& Yt) const = 0;   // step 5
  virtual void kern_build(const arma::mat& Yt, const arma::vec& w0, const arma::mat& Sigma, cdp_kcache& k) const = 0;
  virtual double kern_ll(const cdp_kcache& k, const arma::mat& Yt, const arma::vec& w) const = 0;   // allocation-summed log-likelihood at other weights
  virtual void kern_ll_multi(const cdp_kcache& k, const arma::mat& Yt, const std::vector<arma::vec>& ws, std::vector<double>& out) const = 0;
  virtual void kern_alloc(const cdp_kcache& k, const arma::mat& Yt, const arma::vec& w, Rcpp::IntegerVector& cl) const = 0;   // step 1 from the cache
  virtual void alloc_direct(const arma::mat& eta, const arma::vec& w, Rcpp::IntegerVector& cl) const = 0;                    // step 1 without a cache
};

// ---- homogeneous units (residual block): x_i observed, A_i = Sigma^-1, a_i = Sigma^-1 x_i ----
struct cdp_hunits : public cdp_units {
  arma::mat X; arma::mat Si;
  explicit cdp_hunits(const arma::mat& Xm) : X(Xm) { N = X.n_rows; p = X.n_cols; gen = false; }
  const arma::mat& Sinv() const override { return Si; }
  void set_Sigma(const arma::mat& Sigma) override { Si = arma::inv_sympd(Sigma); }
  void css_build(const int* clp, int H, double lambda, cdp_css& ss) const override {
    ss.gen = false; ss.nh = arma::vec(H, arma::fill::zeros); ss.S = arma::mat(H, p, arma::fill::zeros);
    { double* nhp = ss.nh.memptr(); double* Sp = ss.S.memptr(); const double* xmp = X.memptr();
      for(long i = 0; i < N; ++i){ const int b = clp[i]; nhp[b] += 1.0; for(int c = 0; c < p; ++c) Sp[b + (long)c * H] += xmp[i + (long)c * N]; } }
    ss.sx = arma::sum(X, 0); ss.Sinv = Si; ss.lambda = lambda; ss.N = (double)N; ss.p = p;
  }
  double marg(const arma::vec& w, const cdp_css& ss, int route) const override {
    if(route == 0) return cdp_loglik(w, ss);
    double out; if(!cdp_loglik_fsafe(w, ss, out)) return -INFINITY; return out;
  }
  void css_split(cdp_css& ss, int c, int e, double mc, const cdp_sub& sub) const override {
    ss.nh(c) = mc; ss.nh(e) = sub.m; ss.S.row(c) -= sub.S; ss.S.row(e) = sub.S; }
  void css_merge(cdp_css& ss, int c, int e) const override {
    ss.nh(c) += ss.nh(e); ss.nh(e) = 0.0; ss.S.row(c) += ss.S.row(e); ss.S.row(e).zeros(); }
  double sams_alloc(long a0, long a1, const std::vector<long>& mem, std::vector<char>& side, double lambda, bool draw,
                    const cdp_sams_tab* tb, cdp_sub* out) const override {
    double me = 0.0; arma::rowvec Se;
    const double lq = cdp_sams_alloc(X, a0, a1, mem, side, Si, lambda, draw, tb, out ? &me : nullptr, out ? &Se : nullptr);
    if(out){ out->m = me; out->S = Se; }
    return lq;
  }
  // hidden atoms: Yt ~ MatrixNormal(A^{-1} U'X, A^{-1}, Sigma) (A = R'R, Z = R'^{-1} U'X from cdp_loglik)
  void atoms_draw(const arma::vec& w, const cdp_css& ss, const arma::mat& Sigma, arma::mat& Yt) const override {
    const int H = w.n_elem; arma::mat R, Z; cdp_loglik(w, ss, &R, &Z);
    arma::mat G(H, p); for(int j = 0; j < p; ++j) for(int h = 0; h < H; ++h) G(h, j) = R::norm_rand();
    arma::mat Lc = arma::chol(Sigma, "lower");
    Yt = arma::solve(arma::trimatu(R), Z) + arma::solve(arma::trimatu(R), G) * Lc.t();
  }
  void kern_build(const arma::mat& Yt, const arma::vec& w0, const arma::mat& Sigma, cdp_kcache& k) const override { cdp_kern_build(X, Yt, w0, Sigma, k.k); k.ll0 = k.k.ll0; }
  double kern_ll(const cdp_kcache& k, const arma::mat& Yt, const arma::vec& w) const override { return cdp_kern_ll(k.k, X, Yt, w); }
  void kern_ll_multi(const cdp_kcache& k, const arma::mat& Yt, const std::vector<arma::vec>& ws, std::vector<double>& out) const override { cdp_kern_ll_multi(k.k, X, Yt, ws, out); }
  void kern_alloc(const cdp_kcache& k, const arma::mat& Yt, const arma::vec& w, Rcpp::IntegerVector& cl) const override { cdp_kern_alloc(k.k, X, Yt, w, cl); }
  // step 1 as in the original update: P(C_i = h) prop. to w_h N_p(x_i; eta_h, Sigma), one uniform per observation (inverse cdf)
  void alloc_direct(const arma::mat& eta, const arma::vec& w, Rcpp::IntegerVector& cl) const override {
    const int H = eta.n_rows; int* clp = cl.begin();
    std::vector<double> logpi(H), logd(H), prob(H);
    for(int j = 0; j < H; ++j) logpi[j] = std::log(w(j));
    arma::rowvec dif(p);
    for(long i = 0; i < N; ++i){
      double mx = -INFINITY;
      if(p == 1){
        const double x = X(i, 0); const double hs = 0.5 * Si(0, 0);
        for(int j = 0; j < H; ++j){ const double dd = x - eta(j, 0); logd[j] = logpi[j] - dd * dd * hs; if(logd[j] > mx) mx = logd[j]; }
      }else{
        for(int j = 0; j < H; ++j){
          dif = X.row(i) - eta.row(j);
          logd[j] = logpi[j] - 0.5 * arma::as_scalar(dif * Si * dif.t());
          if(logd[j] > mx) mx = logd[j];
        }
      }
      double sm = 0.;
      for(int j = 0; j < H; ++j){ prob[j] = std::exp(logd[j] - mx); sm += prob[j]; }
      double u = R::unif_rand() * sm;
      int sel = H - 1; double cum = 0.;
      for(int j = 0; j < H; ++j){ cum += prob[j]; if(u <= cum){ sel = j; break; } }
      clp[i] = sel;
    }
  }
};

// ---- general units (random-effects block, b integrated out) ----
// log|P| and v' P^-1 v of a small positive-definite P by its Cholesky factor; false if P is not positive definite
inline bool cdp_ldq(const arma::mat& P, const arma::vec& v, double& ld, double& q){
  arma::mat R; if(!arma::chol(R, P)) return false;
  ld = 2.0 * arma::accu(arma::log(R.diag())); const arma::vec z = arma::solve(arma::trimatl(R.t()), v); q = arma::dot(z, z); return true;
}
// logits L(h, i) = log w_h + phi(eta_h) . psi_i (column i = the H logits of unit i)
inline void cdp_glogits(const arma::mat& eta, const arma::vec& w, const cdp_gstats& g, arma::mat& L){
  const int H = eta.n_rows, p = eta.n_cols, nf = p * (p + 1) / 2 + p;
  arma::mat Phi(H, nf);
  for(int h = 0; h < H; ++h){ int f = 0; for(int j = 0; j < p; ++j) for(int k = j; k < p; ++k) Phi(h, f++) = eta(h, j) * eta(h, k); for(int j = 0; j < p; ++j) Phi(h, f++) = eta(h, j); }
  L = Phi * g.psi.t();
  for(int h = 0; h < H; ++h){ const double lw = (w(h) > 0.0) ? std::log(w(h)) : -INFINITY; L.row(h) += lw; }
}
// sum_i [c_i + log sum_h exp L(h, i)]
inline double cdp_gll(const arma::mat& L, const cdp_gstats& g){
  const int H = L.n_rows; const long N = L.n_cols; double tot = g.csum;
  for(long i = 0; i < N; ++i){ const double* o = L.colptr(i); double mx = -INFINITY; for(int h = 0; h < H; ++h) if(o[h] > mx) mx = o[h];
    if(!std::isfinite(mx)) return -INFINITY; double sm = 0.0; for(int h = 0; h < H; ++h) sm += std::exp(o[h] - mx); tot += mx + std::log(sm); }
  return tot;
}
// C_i drawn from P(C_i = h) prop. to exp L(h, i), units in order, one uniform each (inverse cdf, as step 1 of the homogeneous units)
inline void cdp_galloc(const arma::mat& L, int* cl){
  const int H = L.n_rows; const long N = L.n_cols; std::vector<double> prob(H);
  for(long i = 0; i < N; ++i){ const double* o = L.colptr(i); double mx = -INFINITY; for(int h = 0; h < H; ++h) if(o[h] > mx) mx = o[h];
    double sm = 0.0; for(int h = 0; h < H; ++h){ prob[h] = std::exp(o[h] - mx); sm += prob[h]; }
    const double u = R::unif_rand() * sm; int sel = H - 1; double cum = 0.0;
    for(int h = 0; h < H; ++h){ cum += prob[h]; if(u <= cum){ sel = h; break; } }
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
  arma::mat EDE(p, p, arma::fill::zeros), EDF(p, p, arma::fill::zeros), FDF(p, p, arma::fill::zeros), Dinv(p, p), R;
  arma::vec yE(p, arma::fill::zeros), yF(p, arma::fill::zeros), lh(p), Dl(p);
  for(int h = 0; h < H; ++h){
    const arma::mat D = ss.P0 + ss.Ah[h];
    if(!arma::chol(R, D)) return -INFINITY;
    ldD += 2.0 * arma::accu(arma::log(R.diag()));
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
  // raw per-unit data: n_s rows, G_s = Z_s' Z_s (p x p, column-major at G[s p^2]), h_s = Z_s' r_s, rr_s = r_s' r_s; the residual scale sigma
  int ns = 0; std::vector<double> G, h, rr, nrow; double sigma = 1.0;
  cdp_gstats S;   // statistics at the current Sigma
  void init(const double* r, const Rcpp::NumericMatrix& Z, const std::vector<int>& row_sub, int nsub, double sig){
    p = Z.ncol(); ns = nsub; N = nsub; sigma = sig; gen = true;
    G.assign((size_t)ns * p * p, 0.0); h.assign((size_t)ns * p, 0.0); rr.assign(ns, 0.0); nrow.assign(ns, 0.0);
    const long nr = Z.nrow(); const double* zp = &Z(0, 0);
    for(long i = 0; i < nr; ++i){
      const int s = row_sub[i]; if(s < 0) continue;
      nrow[s] += 1.0; rr[s] += r[i] * r[i];
      double* Gs = &G[(size_t)s * p * p]; double* hs = &h[(size_t)s * p];
      for(int j = 0; j < p; ++j){ const double zj = zp[i + j * nr]; hs[j] += zj * r[i]; for(int k = 0; k < p; ++k) Gs[j + k * p] += zj * zp[i + k * nr]; }
    }
  }
  const arma::mat& Sinv() const override { return S.Sinv; }
  // A_s = P_s V_s Sigma^-1, a_s = Sigma^-1 V_s g_s with P_s = G_s / sigma^2, g_s = h_s / sigma^2, V_s = (Sigma^-1 + P_s)^-1 (Woodbury);
  // c_s = -[n_s log sigma^2 + log|Sigma| - log|V_s|] / 2 - [r_s'r_s / sigma^2 - g_s' V_s g_s] / 2  (= -log|S_s|/2 - r_s'S_s^-1 r_s/2).
  // A unit without rows has A = 0, a = 0, c = 0 (its allocation follows the weights alone).
  virtual void stats(const arma::mat& Sigma, cdp_gstats& g) const {   // virtual: the unit tests derive a unit set with A_i = Sigma^-1 from observed points
    const int nf = p * (p + 1) / 2 + p; double sg;
    g.Sigma = Sigma; g.Sinv = arma::inv_sympd(Sigma); arma::log_det(g.ldS, sg, Sigma);
    g.A.assign(ns, arma::mat(p, p, arma::fill::zeros)); g.a.zeros(ns, p); g.c.zeros(ns); g.psi.zeros(ns, nf); g.csum = 0.0;
    const double is2 = 1.0 / (sigma * sigma), ls2 = std::log(sigma * sigma);
    arma::mat P(p, p), V, A; arma::vec gv(p), a;
    for(int s = 0; s < ns; ++s){
      if(nrow[s] == 0.0) continue;
      const double* Gs = &G[(size_t)s * p * p]; const double* hs = &h[(size_t)s * p];
      for(int j = 0; j < p; ++j){ gv(j) = hs[j] * is2; for(int k = 0; k < p; ++k) P(j, k) = Gs[j + k * p] * is2; }
      V = arma::inv_sympd(g.Sinv + P); A = P * V * g.Sinv; A = 0.5 * (A + A.t()); a = g.Sinv * (V * gv);
      double ldV; arma::log_det(ldV, sg, V);
      g.A[s] = A; g.a.row(s) = a.t();
      g.c(s) = -0.5 * (nrow[s] * ls2 + g.ldS - ldV) - 0.5 * (rr[s] * is2 - arma::dot(gv, V * gv));
      int f = 0; for(int j = 0; j < p; ++j) for(int k = j; k < p; ++k) g.psi(s, f++) = (j == k) ? -0.5 * A(j, j) : -A(j, k);
      for(int j = 0; j < p; ++j) g.psi(s, f++) = a(j);
    }
    g.csum = arma::accu(g.c);
  }
  void set_Sigma(const arma::mat& Sigma) override { stats(Sigma, S); }
  void css_build(const int* clp, int H, double lambda, cdp_css& ss) const override {
    ss.gen = true; ss.nh = arma::vec(H, arma::fill::zeros); ss.Ah.assign(H, arma::mat(p, p, arma::fill::zeros)); ss.ah.zeros(H, p);
    for(long i = 0; i < N; ++i){ const int b = clp[i]; ss.nh(b) += 1.0; ss.Ah[b] += S.A[i]; ss.ah.row(b) += S.a.row(i); }
    ss.Atot.zeros(p, p); ss.atot.zeros(p); for(int h2 = 0; h2 < H; ++h2){ ss.Atot += ss.Ah[h2]; ss.atot += ss.ah.row(h2); }
    ss.P0 = S.Sinv / lambda; ss.Sinv = S.Sinv; ss.lambda = lambda; ss.N = (double)N; ss.p = p;
    ss.S.zeros(H, p); ss.sx.zeros(p);
  }
  double marg(const arma::vec& w, const cdp_css& ss, int route) const override {
    if(route == 0 || ss.lambda > 1e3) return cdp_gmarg_dense(w, ss);
    return cdp_gmarg_lowrank(w, ss);
  }
  void css_split(cdp_css& ss, int c, int e, double mc, const cdp_sub& sub) const override {
    ss.nh(c) = mc; ss.nh(e) = sub.m; ss.Ah[c] -= sub.A; ss.Ah[e] = sub.A; ss.ah.row(c) -= sub.a; ss.ah.row(e) = sub.a; }
  void css_merge(cdp_css& ss, int c, int e) const override {
    ss.nh(c) += ss.nh(e); ss.nh(e) = 0.0; ss.Ah[c] += ss.Ah[e]; ss.Ah[e].zeros(); ss.ah.row(c) += ss.ah.row(e); ss.ah.row(e).zeros(); }
  // sequential allocation with the conjugate predictive of each subcluster (prior N(0, lambda Sigma), centring ignored):
  // a subcluster with sums (Lam = sum A, ell = sum a) has atom posterior N(P^-1 ell, P^-1), P = (lambda Sigma)^-1 + Lam, and
  //   log p(unit j | subcluster) = log|P|/2 - log|P + A_j|/2 + (ell + a_j)'(P + A_j)^-1 (ell + a_j)/2 - ell' P^-1 ell / 2  (+ c_j, common to both sides);
  // P(side 1) = m_1 pred_1 / (m_0 pred_0 + m_1 pred_1). Same sequence of uniforms and the same accumulation of the log probability
  // as cdp_sams_alloc (homogeneous units), to which this reduces when A_j = Sigma^-1.
  double sams_alloc(long a0, long a1, const std::vector<long>& mem, std::vector<char>& side, double lambda, bool draw,
                    const cdp_sams_tab* tb, cdp_sub* out) const override {
    (void)tb;
    const arma::mat P0 = S.Sinv / lambda;
    double m[2] = {1.0, 1.0}, ld[2], q[2]; arma::mat sA[2]; arma::vec sa[2];
    const long anc[2] = {a0, a1};
    for(int g = 0; g < 2; ++g){ sA[g] = S.A[anc[g]]; sa[g] = S.a.row(anc[g]).t(); if(!cdp_ldq(P0 + sA[g], sa[g], ld[g], q[g])) return -INFINITY; }
    double lq = 0.0, lprod = 1.0; int nprod = 0; char* sdp = side.data(); const size_t nm = mem.size();
    auto take = [&](size_t t, double gg) -> int {
      const double ag = std::fabs(gg), ex = std::exp(-ag), opx = 1.0 + ex;
      if(draw) sdp[t] = (R::unif_rand() < ((gg >= 0.0) ? 1.0 / opx : ex / opx)) ? 1 : 0;
      const int sd = sdp[t];
      if((gg >= 0.0) != (sd == 1)) lq -= ag;
      lprod *= opx; if(++nprod == 512){ lq -= std::log(lprod); lprod = 1.0; nprod = 0; }
      return sd; };
    arma::mat An[2]; arma::vec vn[2]; double ldn[2], qn[2], lp[2];
    for(size_t t = 0; t < nm; ++t){
      const long j = mem[t];
      for(int g = 0; g < 2; ++g){
        An[g] = sA[g] + S.A[j]; vn[g] = sa[g] + S.a.row(j).t();
        if(!cdp_ldq(P0 + An[g], vn[g], ldn[g], qn[g])) return -INFINITY;
        lp[g] = std::log(m[g]) + 0.5 * (ld[g] - ldn[g]) + 0.5 * (qn[g] - q[g]);
      }
      const int sd = take(t, lp[1] - lp[0]);
      m[sd] += 1.0; sA[sd] = An[sd]; sa[sd] = vn[sd]; ld[sd] = ldn[sd]; q[sd] = qn[sd];
    }
    if(out){ out->m = m[1]; out->A = sA[1]; out->a = sa[1].t(); }
    lq -= std::log(lprod);
    return lq;
  }
  // hidden atoms: theta = R^{-1} (R'^{-1} l + z), Q = R'R, z ~ N(0, I_{Hp}), atom h at theta[h p .. h p + p - 1]
  void atoms_draw(const arma::vec& w, const cdp_css& ss, const arma::mat& Sigma, arma::mat& Yt) const override {
    (void)Sigma; const int H = w.n_elem; arma::mat R; arma::vec y;
    if(!std::isfinite(cdp_gmarg_dense(w, ss, &R, &y))) Rcpp::stop("CDP atoms: the atom precision is not positive definite");
    arma::vec z(H * p); for(int k = 0; k < H * p; ++k) z(k) = R::norm_rand();
    const arma::vec th = arma::solve(arma::trimatu(R), y + z);
    Yt.set_size(H, p); for(int h2 = 0; h2 < H; ++h2) for(int j = 0; j < p; ++j) Yt(h2, j) = th(h2 * p + j);
  }
  void kern_build(const arma::mat& Yt, const arma::vec& w0, const arma::mat& Sigma, cdp_kcache& k) const override {
    stats(Sigma, k.g); const arma::mat eta = Yt.each_row() - w0.t() * Yt; arma::mat L; cdp_glogits(eta, w0, k.g, L); k.ll0 = cdp_gll(L, k.g); }
  double kern_ll(const cdp_kcache& k, const arma::mat& Yt, const arma::vec& w) const override {
    const arma::mat eta = Yt.each_row() - w.t() * Yt; arma::mat L; cdp_glogits(eta, w, k.g, L); return cdp_gll(L, k.g); }
  void kern_ll_multi(const cdp_kcache& k, const arma::mat& Yt, const std::vector<arma::vec>& ws, std::vector<double>& out) const override {
    out.assign(ws.size(), -INFINITY); for(size_t j = 0; j < ws.size(); ++j) out[j] = kern_ll(k, Yt, ws[j]); }
  void kern_alloc(const cdp_kcache& k, const arma::mat& Yt, const arma::vec& w, Rcpp::IntegerVector& cl) const override {
    const arma::mat eta = Yt.each_row() - w.t() * Yt; arma::mat L; cdp_glogits(eta, w, k.g, L); cdp_galloc(L, cl.begin()); }
  void alloc_direct(const arma::mat& eta, const arma::vec& w, Rcpp::IntegerVector& cl) const override {
    arma::mat L; cdp_glogits(eta, w, S, L); cdp_galloc(L, cl.begin()); }
};

/*
 *  SAMS split-merge move (Dahl 2003) on (C, V) | M, lambda, Sigma, hidden atoms integrated out, for any unit set.
 *  Target: p(C, V | M) m(C, w(V)) = p(C | M) q(V | C, M) m(C, w), m from cdp_units::marg.
 *  Anchors: ordered pair (i, j), i != j. C_i == C_j = c: split; S_i keeps label c, S_j goes to an empty label e.
 *  C_i != C_j: merge into label c = C_i (label C_j becomes empty). Members other than i, j are allocated sequentially in a
 *  uniformly random order with probability prop. to (subcluster size) x (conjugate predictive of the unit under the subcluster's
 *  atom posterior, centring ignored; cdp_units::sams_alloc); the merge evaluates the probability of the actual allocation.
 *  Weights (wmode 2, the package setting): all w_h except w_c, w_e kept, w_c + w_e = T kept and the share of c redrawn
 *  (split: u ~ Beta(1 + n'_c, 1 + n'_e); merge: u ~ Beta(1 + n'_c, 1)). Label of the new cluster (labmode 1): proportional to
 *  the label-dependent part of the target ratio (cdp_sams_labw_w). Anchor scheme: anchor 0 uniform pair, 1 cluster based,
 *  2 the 50/50 mixture (the pair probability enters the ratio). Derivation: cdpfix/sams/derivation_sams.md; the merge is
 *  rejected before its reverse allocation is evaluated when the bound already rejects (same decision, cdpfix/final sec. 5).
 */
inline void cdp_sams_attempt(const cdp_units& U, Rcpp::IntegerVector& cluster, cdp_css& ss, arma::vec& V, arma::vec& w, double& ll_cur,
                             double M, int wmode, int labmode, cdp_sams_diag& dg, cdp_sams_rec* rec = nullptr, int anchor = 0,
                             const cdp_sams_tab* tb = nullptr, std::vector<std::vector<long>>* memb = nullptr){
  int* cl = cluster.begin();
  const long N = U.N; const int H = w.n_elem;
  if(N < 2 || H < 2) return;
  long i = -1, j = -1; double la = 0.0;   // la = log P(i, j | proposed state) - log P(i, j | current state)
  const double rho = (anchor == 0) ? 1.0 : (anchor == 1 ? 0.0 : 0.5);   // weight of the uniform scheme
  double Kc = 0.0, K2c = 0.0;
  bool unif = (anchor == 0);
  if(anchor == 2) unif = (R::unif_rand() < 0.5);
  if(anchor != 0){ for(int h = 0; h < H; ++h){ if(ss.nh(h) > 0.0) Kc += 1.0; if(ss.nh(h) > 1.0) K2c += 1.0; } }
  if(unif){
    i = (long)(R::unif_rand() * N); if(i >= N) i = N - 1;
    j = (long)(R::unif_rand() * (N - 1)); if(j >= N - 1) j = N - 2; if(j >= i) ++j;
  }else{
    std::vector<int> occ, occ2;
    for(int h = 0; h < H; ++h){ if(ss.nh(h) > 0.0) occ.push_back(h); if(ss.nh(h) > 1.0) occ2.push_back(h); }
    auto pick = [&](int lab, long skip){ // uniform member of cluster lab, excluding unit skip
      const long nn = (long)ss.nh(lab) - (skip >= 0 ? 1 : 0); long r = (long)(R::unif_rand() * nn); if(r >= nn) r = nn - 1;
      if(memb){ for(long k : (*memb)[lab]){ if(k == skip) continue; if(r == 0) return k; --r; } return (long)-1; }
      for(long k = 0; k < N; ++k){ if(cl[k] != lab || k == skip) continue; if(r == 0) return k; --r; }
      return (long)-1; };
    if(R::unif_rand() < 0.5){
      if(Kc < 2){ dg.sx += 1.0; return; }
      long a = (long)(R::unif_rand() * Kc); if(a >= Kc) a = (long)Kc - 1;
      long b = (long)(R::unif_rand() * (Kc - 1)); if(b >= Kc - 1) b = (long)Kc - 2; if(b >= a) ++b;
      i = pick(occ[a], -1); j = pick(occ[b], -1);
    }else{
      if(K2c < 1){ dg.sx += 1.0; return; }
      long a = (long)(R::unif_rand() * K2c); if(a >= K2c) a = (long)K2c - 1;
      i = pick(occ2[a], -1); j = pick(occ2[a], i);
    }
  }
  auto lPair = [&](bool same, double Kx, double K2x, double na, double nb){
    const double p1 = same ? 0.5 / (K2x * na * (na - 1.0)) : 0.5 / (Kx * (Kx - 1.0) * na * nb);
    return std::log(rho / ((double)N * (double)(N - 1)) + (1.0 - rho) * p1); };
  const int ci = cl[i], cj = cl[j];
  const bool split = (ci == cj);
  if(rec){ rec->i = i; rec->j = j; rec->dir = 0; }
  std::vector<int> E;                                  // empty labels of the merged state
  for(int h = 0; h < H; ++h) if(ss.nh(h) == 0.0 || (!split && h == cj)) E.push_back(h);
  if(split && E.empty()){ dg.sx += 1.0; return; }
  std::vector<long> mem; std::vector<char> side;
  auto fill_mem = [&](){ mem.reserve((size_t)(ss.nh(ci) + (split ? 0.0 : ss.nh(cj))));
    if(memb){ for(long k : (*memb)[ci]) if(k != i && k != j) mem.push_back(k);
              if(!split) for(long k : (*memb)[cj]) if(k != i && k != j) mem.push_back(k); }
    else for(long k = 0; k < N; ++k){ if(k == i || k == j) continue; const int b = cl[k]; if(b == ci || b == cj) mem.push_back(k); } };
  // lazy (merge on the production path): the uniforms of the random order are drawn here as before, the list is built later
  const bool lazy = (!split && !rec && memb != nullptr);
  std::vector<double> ubuf;
  if(lazy){
    const long nmem = (long)(ss.nh(ci) + ss.nh(cj)) - 2;
    if(nmem > 1){ ubuf.resize((size_t)(nmem - 1)); for(size_t q = 0; q < ubuf.size(); ++q) ubuf[q] = R::unif_rand(); }   // t = nmem-1, ..., 1
  }else{
    fill_mem();
    for(long t = (long)mem.size() - 1; t > 0; --t){ long r = (long)(R::unif_rand() * (t + 1)); if(r > t) r = t; std::swap(mem[t], mem[r]); }
    side.assign(mem.size(), 0);
  }
  auto merge_mem = [&](){     // builds mem in the random order fixed by ubuf (lazy) and the sides of a merge
    if(lazy){ fill_mem(); const long nmem = (long)mem.size();
      for(long t = nmem - 1; t > 0; --t){ long r = (long)(ubuf[(size_t)(nmem - 1 - t)] * (t + 1)); if(r > t) r = t; std::swap(mem[t], mem[r]); }
      side.assign(mem.size(), 0); }
    for(size_t t = 0; t < mem.size(); ++t) side[t] = (cl[mem[t]] == cj) ? 1 : 0; };
  const int c = ci; int e = -1;
  double lq, mc, me, u = NAN, llab = 0.0, lalpha, ll2, lu_pre = 0.0; bool have_lu = false, vok = true;
  cdp_css ss2 = ss; arma::vec V2 = V, w2 = w;
  std::vector<double> lw;
  if(split){
    dg.sp += 1.0;
    cdp_sub sub;
    lq = U.sams_alloc(i, j, mem, side, ss.lambda, true, tb, &sub);
    me = sub.m; mc = ss.nh(c) - me;
    if(wmode == 2) u = R::rbeta(1.0 + mc, 1.0 + me);
    if(labmode == 1){
      if(wmode == 2) cdp_sams_labw_w(ss.nh, w, c, mc, me, u, M, E, lw); else cdp_sams_labw_B(ss.nh, c, mc, me, M, E, lw);
      llab = cdp_logsumexp(lw);                                   // log Omega
      const double r = R::unif_rand(); double cum = 0.0; size_t k = E.size() - 1;
      for(size_t q = 0; q < E.size(); ++q){ cum += std::exp(lw[q] - llab); if(r <= cum){ k = q; break; } }
      e = E[k];
    }else{
      size_t k = (size_t)(R::unif_rand() * E.size()); if(k >= E.size()) k = E.size() - 1;
      e = E[k]; llab = std::log((double)E.size());               // -log P(e)
    }
    U.css_split(ss2, c, e, mc, sub);
    double lt = 0.0;                                              // label-dependent part of the log ratio (labmode 0 only)
    if(wmode == 2){
      const double T = w(c) + w(e); w2(c) = T * u; w2(e) = T * (1.0 - u); vok = cdp_sticks_from_w(w2, V2);
      if(labmode == 0) lt = cdp_logpw(w2, M) - cdp_logpw(w, M) + mc * std::log(w2(c)) + me * std::log(w2(e)) - ss.nh(c) * std::log(w(c))
                            + R::dbeta(w(c) / T, 1.0 + ss.nh(c), 1.0, 1) - R::dbeta(u, 1.0 + mc, 1.0 + me, 1);
    }else{
      if(wmode == 1) cdp_sams_refreshV(V2, ss2.nh, M, std::min(c, e), std::max(c, e)); else cdp_sams_refreshV(V2, ss2.nh, M, 0, H - 2);
      w2 = cdp_weights(V2);
      if(labmode == 0) lt = cdp_logpB(ss2.nh, M) - cdp_logpB(ss.nh, M);
    }
    bool ok = vok; for(int h = 0; h < H; ++h) if(!(w2(h) > 0.0)) ok = false;
    ll2 = ok ? U.marg(w2, ss2, 1) : -INFINITY;
    if(anchor != 0) la = lPair(false, Kc + 1.0, K2c - (ss.nh(c) > 1.0) + (mc > 1.0) + (me > 1.0), mc, me) - lPair(true, Kc, K2c, ss.nh(c), 0.0);
    lalpha = ll2 - ll_cur - lq + llab + lt + la;
    if(!std::isfinite(llab) || (wmode == 2 && !(u > 0.0 && u < 1.0))) lalpha = -INFINITY;
    if(rec){ rec->ll2 = ll2; }
  }else{
    dg.mp += 1.0;
    e = cj;
    if(!lazy) merge_mem();
    mc = ss.nh(c); me = ss.nh(e); const double m = mc + me;
    U.css_merge(ss2, c, e);
    double lt = 0.0;
    if(wmode == 2){
      const double T = w(c) + w(e); u = R::rbeta(1.0 + m, 1.0); w2(c) = T * u; w2(e) = T * (1.0 - u); vok = cdp_sticks_from_w(w2, V2);
      const double urev = w(c) / T;
      if(labmode == 1){ cdp_sams_labw_w(ss2.nh, w2, c, mc, me, urev, M, E, lw); llab = -cdp_logsumexp(lw); }
      else{ llab = -std::log((double)E.size());
        lt = cdp_logpw(w2, M) - cdp_logpw(w, M) + m * std::log(w2(c)) - mc * std::log(w(c)) - me * std::log(w(e))
             + R::dbeta(urev, 1.0 + mc, 1.0 + me, 1) - R::dbeta(u, 1.0 + m, 1.0, 1); }
    }else{
      if(wmode == 1) cdp_sams_refreshV(V2, ss2.nh, M, std::min(c, e), std::max(c, e)); else cdp_sams_refreshV(V2, ss2.nh, M, 0, H - 2);
      w2 = cdp_weights(V2);
      if(labmode == 1){ cdp_sams_labw_B(ss2.nh, c, mc, me, M, E, lw); llab = -cdp_logsumexp(lw); }
      else{ llab = -std::log((double)E.size()); lt = cdp_logpB(ss2.nh, M) - cdp_logpB(ss.nh, M); }
    }
    bool ok = vok; for(int h = 0; h < H; ++h) if(!(w2(h) > 0.0)) ok = false;
    ll2 = ok ? U.marg(w2, ss2, 1) : -INFINITY;
    if(anchor != 0) la = lPair(true, Kc - 1.0, K2c - (mc > 1.0) - (me > 1.0) + 1.0, m, 0.0) - lPair(false, Kc, K2c, mc, me);
    // the reverse-split allocation log probability lq is <= 0, so lalpha = bound + lq <= bound: the uniform is drawn first and
    // the merge is rejected without computing lq when log U >= bound (same decision for the same U)
    const bool bad = (!std::isfinite(llab) || (wmode == 2 && !(u > 0.0 && u < 1.0 && w(c) / (w(c) + w(e)) < 1.0)));   // reverse density 0
    const double bound = ll2 - ll_cur + llab + lt + la;
    if(bad || !std::isfinite(bound)){ lalpha = -INFINITY; lq = NAN; }
    else{
      if(!rec){ lu_pre = std::log(R::unif_rand()); have_lu = true; }
      if(have_lu && lu_pre >= bound){ lalpha = -INFINITY; lq = NAN; dg.mx += 1.0; }
      else{   // reverse-split allocation probability (no random numbers)
        if(lazy) merge_mem();
        lq = U.sams_alloc(i, j, mem, side, ss.lambda, false, tb, nullptr);
        lalpha = bound + lq; }
    }
    if(rec){ rec->ll2 = ll2; }
  }
  const bool acc = have_lu ? (std::isfinite(lalpha) && lu_pre < lalpha) : (std::isfinite(lalpha) ? (std::log(R::unif_rand()) < lalpha) : false);
  if(rec){ rec->dir = split ? 1 : 2; rec->c = c; rec->e = e; rec->mem = mem; rec->side = side; rec->u = u; rec->lq = lq; rec->llab = llab;
           rec->lalpha = lalpha; rec->acc = acc; rec->V2 = V2; rec->w2 = w2; }
  if(acc){
    if(split){ cl[j] = e; for(size_t t = 0; t < mem.size(); ++t) if(side[t]) cl[mem[t]] = e; dg.sa += 1.0; }
    else{ cl[j] = c; for(size_t t = 0; t < mem.size(); ++t) if(side[t]) cl[mem[t]] = c; dg.ma += 1.0; }
    if(memb){ std::vector<long>& Lc = (*memb)[c]; std::vector<long>& Le = (*memb)[e]; Lc.clear(); Le.clear(); Lc.push_back(i);
      if(split){ Le.push_back(j); for(size_t t = 0; t < mem.size(); ++t) (side[t] ? Le : Lc).push_back(mem[t]); }
      else{ Lc.push_back(j); for(size_t t = 0; t < mem.size(); ++t) Lc.push_back(mem[t]); } }
    ll_cur = ll2; ss = ss2; V = V2; w = w2;
  }
}

// =====================================================================================================================
//  The sweep (one function for both blocks), the scale draw, the block entries, move R
// =====================================================================================================================
// settings: the named list parameters$cdp of a CDP state (the cdp_control argument of the R functions, cdp_attach); a missing
// element means the default. All counts and flags 0 = the plain Gibbs sampler.
// Tuning-free configuration (SPEC_NOTUNING.md; cdp_control(sams = "H", mmix_slice = 1, smix_slice = 1, fast = 1, kres = 1)):
//   sams_H = 1      split-merge attempts = H (the truncation of the block) per sweep, a state-independent count;
//   mmix_slice = 1  one slice-sampling update of log M per sweep on [log N^L, log N^U] (shrinkage on the whole domain, no width);
//   smix_slice = 1  one slice-sampling update per sweep along the scale orbit (stepping out with width 1 in log s, shrinkage).
// Old mechanisms, kept as explicit options for comparison: sams (a count), mmix (prior / random-walk proposals), smix (random-walk
// proposals of sd smix_sd). neg: Geweke negative controls only (1 omit the Jacobian of the orbit target; 2 slice domain of log M
// [log N^L, 2 log N^U]; 3 one-sided orbit domain ls <= 0); never set by cdp_control().
struct cdp_opts { double sams = 0, sams_H = 0, sams_anchor = 2, mmix = 0, mmix_slice = 0, mmix_prior = 1, mmix_sd = 0.7, smix = 0, smix_slice = 0, smix_sd = 0.15, fast = 0, kres = 0, neg = 0; };
inline cdp_opts cdp_read_opts(const Rcpp::List& parameters){
  Rcpp::List g; if(parameters.containsElementNamed("cdp") && !Rf_isNull(parameters["cdp"])) g = Rcpp::List(parameters["cdp"]);
  cdp_opts o;
  o.sams = cdp_opt(g, "sams", 0); o.sams_H = cdp_opt(g, "sams_H", 0); o.sams_anchor = cdp_opt(g, "sams_anchor", 2);
  o.mmix = cdp_opt(g, "mmix", 0); o.mmix_slice = cdp_opt(g, "mmix_slice", 0); o.mmix_prior = cdp_opt(g, "mmix_prior", 1); o.mmix_sd = cdp_opt(g, "mmix_sd", 0.7);
  o.smix = cdp_opt(g, "smix", 0); o.smix_slice = cdp_opt(g, "smix_slice", 0); o.smix_sd = cdp_opt(g, "smix_sd", 0.15);
  o.fast = cdp_opt(g, "fast", 0); o.kres = cdp_opt(g, "kres", 0); o.neg = cdp_opt(g, "neg", 0);
  return o;
}
struct cdp_work { cdp_kcache kern, k2; };   // the two kernel caches (kept across the proposals of one sweep)

// The 1-D log target of the slice update along the scale orbit at log s = ls, for the state (Yt, w, Sigma, lambda) of the unit set U:
//   cdp_orbit_lprior(T_ls x) + log L(w, Yt2, Sig2),  L the allocation-summed likelihood with the kernel rebuilt at Sig2 (kern_build:
// the random-effects statistics (A_s, a_s, c_s) are recomputed at Sig2). The image and its kernel cache are left in (Yt2, Sig2, lam2, kc).
// -Inf where the map is undefined (r^2 <= 0) or a factorisation fails (the target is numerically 0 there).
inline double cdp_orbit_ltarget(const cdp_units& U, const arma::mat& Yt, const arma::vec& w, const arma::mat& Sigma, double lambda, double ls,
                                const cdp_smix_prior& pr, cdp_kcache& kc, arma::mat& Yt2, arma::mat& Sig2, double& lam2, int jac = 1){
  double r2; if(!cdp_smix_map(Yt, w, Sigma, lambda, ls, Yt2, Sig2, lam2, &r2)) return -INFINITY;
  try{
    const double lp = cdp_orbit_lprior(Sig2, lam2, Yt2, r2, ls, pr, jac); if(!std::isfinite(lp)) return -INFINITY;
    U.kern_build(Yt2, w, Sig2, kc);
    const double out = lp + kc.ll0; return std::isfinite(out) ? out : -INFINITY;
  }catch(...){ return -INFINITY; }
}

// One sweep of the unified update (steps 0s, 0m, 1, 1b, 2, 3, 5, 6 of the note at the top) on the CDP state tau (the list the
// package's DP() creates: pi, V, M, y, y_raw, cluster, samples, lambda, sigma | Sigma, parameters) given the unit set U.
// Returns tau with pi, V, M, y, y_raw, cluster, samples, lambda and the current scale (changed only by 0s) written; the scale
// draw (step 8) is cdp_scale_draw. M ranges over [N^L, N^Uexp], N = number of units.
inline Rcpp::List cdp_sweep(cdp_units& U, Rcpp::List tau, double L, double Uexp, const cdp_opts& O, cdp_work* wk = nullptr){
  using namespace Rcpp;
  cdp_work w_loc; cdp_work& WK = wk ? *wk : w_loc;
  List parameters = tau["parameters"];
  const bool uni = parameters.containsElementNamed("sd");
  const long N = U.N;
  const int p = U.p;
  if(as<int>(parameters["p"]) != p) stop("CDP update: the dimension of the units does not match the state");
  double M = tau["M"];
  double lambda = tau["lambda"];
  double sigma = 1.0;
  arma::mat Sigma(p, p, arma::fill::zeros);
  if(uni){ sigma = tau["sigma"]; Sigma(0, 0) = sigma * sigma; }
  else Sigma = as<arma::mat>(as<NumericMatrix>(tau["Sigma"]));
  if(uni){ if(as<double>(parameters["mu"]) != 0.0) stop("exact CDP update requires mu = 0"); }
  else { NumericVector mu0 = parameters["mu"]; for(int j = 0; j < mu0.length(); ++j) if(mu0[j] != 0.0) stop("exact CDP update requires mu = 0"); }

  IntegerVector cluster = tau["cluster"];
  if((long)cluster.size() != N) stop("CDP update: the allocation vector must have one entry per unit");
  int* clp = cluster.begin();
  NumericVector pi_r = tau["pi"];
  NumericMatrix y_r = tau["y"];
  const int H = y_r.nrow();
  CharacterVector p_names = rownames(y_r);
  arma::mat Yt = tau.containsElementNamed("y_raw") ? as<arma::mat>(as<NumericMatrix>(tau["y_raw"])) : as<arma::mat>(y_r);
  arma::vec w = as<arma::vec>(pi_r);
  arma::vec V(H);
  if(tau.containsElementNamed("V")) V = as<arma::vec>(as<NumericVector>(tau["V"]));
  else { double rem = 1.0; for(int h = 0; h < H - 1; ++h){ double v = (rem > 0.0) ? w(h) / rem : 0.5; if(v > 1.0 - 1e-12) v = 1.0 - 1e-12; if(v < 1e-300) v = 1e-300; V(h) = v; rem -= w(h); } V(H - 1) = 1.0; w = cdp_weights(V); }

  U.set_Sigma(Sigma);                                       // per-unit statistics at the current scale
  const double Mlo = std::pow((double)N, L), Mhi = std::pow((double)N, Uexp);
  // binary outcome: the residual scale sigma is fixed at 1 by the model (the caller sets tau["sigma_fixed"]); the scale move must not run
  const bool sigma_fixed = tau.containsElementNamed("sigma_fixed") && Rcpp::as<bool>(tau["sigma_fixed"]);
  const int sams_n = (O.sams_H != 0) ? H : (int)O.sams, anchor = (int)O.sams_anchor, o_mmix = (int)O.mmix, o_smix = sigma_fixed ? 0 : (int)O.smix;
  // smix_slice = 2: the orbit slice with the latent b carried along (cdp_orbit_b_slice), applied by the caller of the random-effects
  // block after b | rest; the b-integrated step 0s of this sweep is then skipped for the general units. Homogeneous units (no latent): 2 = 1.
  const int o_mslice = (int)O.mmix_slice, neg = (int)O.neg;
  const int o_sslice = sigma_fixed ? 0 : (((int)O.smix_slice == 1 || ((int)O.smix_slice >= 2 && !U.gen)) ? 1 : 0);
  const bool o_fast = O.fast != 0, mm_prior = O.mmix_prior != 0;
  const bool any_new = (sams_n > 0 || o_mmix > 0 || o_smix > 0 || o_mslice > 0 || o_sslice > 0);
  double d_mm_acc = 0, d_sm_acc = 0; int d_ms_neval = 0, d_ss_neval = 0; double d_ss_ls = 0.0;

  // kernel cache for the moves that sum the allocations out (0s, 0m) and for step 1 (same probabilities as the direct draw)
  const bool use_kern = (o_smix > 0 || o_mmix > 0 || o_mslice > 0 || o_sslice > 0) && H > 1;
  cdp_kcache& kern = WK.kern;                                // cache for the current (Yt, Sigma); replaced on an accepted 0s proposal
  double ll_kern = NAN;                                      // allocation-summed log-likelihood at the current (Yt, Sigma, w)
  if(use_kern){ U.kern_build(Yt, w, Sigma, kern); ll_kern = kern.ll0; }
  cdp_smix_prior pr; pr.uni = uni;
  if(o_smix > 0 || o_sslice > 0){ pr.a = parameters["a"]; pr.b = parameters["b"];
    if(uni){ pr.v = parameters["v"]; pr.k = parameters["k"]; } else { pr.d = parameters["d"]; pr.Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"])); } }

  // 0s (slice). One slice-sampling update of log s along the orbit of the variance-preserving map T_ls (cdp_smix_map) through the
  //     current state, allocations summed out: 1-D target cdp_orbit_ltarget (priors of Sigma and lambda, atom prior, Jacobian
  //     s^{p(p+1)-2} r^{Hp}, allocation-summed likelihood with the kernel rebuilt at s^2 Sigma). Domain ls < log(1 + S / tr Sigma) / 2
  //     (r^2 > 0; -Inf beyond), stepping out with width 1 and shrinkage (cdp_slice_stepout). The current point is ls = 0.
  if(o_sslice > 0 && use_kern){
    arma::mat Yt2, Sig2; double lam2 = lambda; cdp_kcache& k2 = WK.k2; const int jac = (neg == 1) ? 0 : 1;
    const double g0 = cdp_orbit_lprior(Sigma, lambda, Yt, 1.0, 0.0, pr, jac) + ll_kern;
    if(std::isfinite(g0)){
      auto lg = [&](double ls) -> double { return cdp_orbit_ltarget(U, Yt, w, Sigma, lambda, ls, pr, k2, Yt2, Sig2, lam2, jac); };
      int neval = 0; double g1 = g0;
      const double ls = cdp_slice_stepout(0.0, g0, 1.0, lg, neval, &g1, neg != 3);
      if(neval > 0){   // the last evaluation was at ls: (Yt2, Sig2, lam2, k2) hold the new state and its kernel cache
        Sigma = Sig2; Yt = Yt2; lambda = lam2; std::swap(kern, k2); ll_kern = kern.ll0; d_ss_ls = ls;
        if(uni) sigma = std::sqrt(Sigma(0, 0));
      }
      d_ss_neval = neval;
    }
    U.set_Sigma(Sigma);
  }

  // 0s. variance-preserving scale move: Sigma -> s^2 Sigma, Yt -> r Yt, lambda -> lambda r^2 / s^2, r^2 = 1 + (1 - s^2) tr(Sigma) / S,
  //     S = sum_h w_h |eta_h|^2 (cdp_smix_map); log s ~ N(0, smix_sd^2); log alpha = dlog p(Sigma) + dlog p(lambda) + (p(p+1) - 2) log s
  //     + log L'(w, Yt', Sigma') - log L(w, Yt, Sigma), L = prod_i sum_h w_h exp(c_i + eta_h' a_i - eta_h' A_i eta_h / 2) (the per-unit
  //     statistics are those at the proposed scale: for the general units they depend on Sigma and are rebuilt by kern_build).
  //     Old mechanism (random walk of sd smix_sd), kept as an option for comparison.
  if(o_smix > 0 && use_kern){
    const double sd = O.smix_sd;
    double t_cur = cdp_smix_lprior(Sigma, lambda, pr) + ll_kern;
    arma::mat Yt2, Sig2; double lam2; cdp_kcache& k2 = WK.k2;
    for(int r = 0; r < o_smix; ++r){
      const double ls = sd * R::norm_rand();
      if(!cdp_smix_map(Yt, w, Sigma, lambda, ls, Yt2, Sig2, lam2)) continue;     // map undefined: reject
      U.kern_build(Yt2, w, Sig2, k2);
      const double t_p = cdp_smix_lprior(Sig2, lam2, pr) + k2.ll0;
      const double la = t_p - t_cur + (p * (p + 1.0) - 2.0) * ls;
      if(std::isfinite(la) && std::log(R::unif_rand()) < la){
        Sigma = Sig2; Yt = Yt2; lambda = lam2; t_cur = t_p; d_sm_acc += 1; std::swap(kern, k2); ll_kern = kern.ll0;
        if(uni){ sigma = std::sqrt(Sigma(0, 0)); }
      }
    }
    U.set_Sigma(Sigma);
  }

  // 0m (slice). One slice-sampling update of log M per sweep with the sticks non-centred (u_h = (1 - V_h)^M fixed, cdp_mmix_map) and the
  //     allocations summed out. The prior is uniform in (log M, u) on [log Mlo, log Mhi] x (0, 1)^(H-1), so the 1-D target is
  //     log L(w(V(u, M)), Yt, Sigma): the whole domain is the initial interval and shrinkage narrows it (cdp_slice_bounded, no width).
  //     A point whose sticks leave (0, 1 - 1e-12] has target 0 (the same restriction the proposals apply symmetrically).
  if(o_mslice > 0 && use_kern){
    const double lMlo = std::log(Mlo), lMhi = (neg == 2) ? 2.0 * std::log(Mhi) : std::log(Mhi);
    const double M0 = M; const arma::vec V0 = V; arma::vec Vp, wp;
    auto lg = [&](double lM) -> double { if(!cdp_mmix_map(V0, M0, std::exp(lM), Vp)) return -INFINITY; wp = cdp_weights(Vp); const double v = U.kern_ll(kern, Yt, wp); return std::isfinite(v) ? v : -INFINITY; };
    int neval = 0; double g1 = ll_kern;
    const double lM1 = cdp_slice_bounded(lMlo, lMhi, std::log(M0), ll_kern, lg, neval, &g1);
    if(neval > 0){ M = std::exp(lM1); V = Vp; w = wp; ll_kern = g1; }   // the last evaluation was at lM1: (Vp, wp) are its sticks and weights
    d_ms_neval = neval;
  }

  // 0m. log M with the sticks non-centred on the prior (u_h = (1 - V_h)^M fixed: V'_h = 1 - (1 - V_h)^(M/M'), cdp_mmix_map) and the
  //     allocations summed out: log alpha = log L(w(V'), Yt, Sigma) - log L(w(V), Yt, Sigma). Old mechanism (a count of proposals),
  //     kept as an option for comparison. Proposal from the prior, log M' ~ U(log Mlo,
  //     log Mhi) (mmix_prior = 1): the proposal is independent of the current M, and because u is kept by every accepted proposal the
  //     candidates V'(M') = 1 - u^(1/M') of all mmix proposals are determined up front; their likelihoods are evaluated in one batch and
  //     the acceptances decided in order with the same random numbers (log M' then, when its sticks are in (0, 1 - 1e-12], the uniform)
  //     as the sequential loop. A proposal whose sticks leave (0, 1 - 1e-12] is rejected (symmetric in both directions).
  //     mmix_prior = 0 (comparison only): random walk log M' = log M + mmix_sd z, sequential.
  if(o_mmix > 0 && use_kern){
    double ll_cur = ll_kern;
    if(mm_prior){
      const double lMlo = std::log(Mlo), lMhi = std::log(Mhi); const double M0 = M; const arma::vec V0 = V;
      std::vector<double> Mps(o_mmix), lus(o_mmix, 0.0), lls; std::vector<arma::vec> Vps(o_mmix), wps; std::vector<int> ids;
      for(int r = 0; r < o_mmix; ++r){
        Mps[r] = std::exp(lMlo + (lMhi - lMlo) * R::unif_rand());
        if(cdp_mmix_map(V0, M0, Mps[r], Vps[r])){ lus[r] = std::log(R::unif_rand()); ids.push_back(r); wps.push_back(cdp_weights(Vps[r])); }
      }
      U.kern_ll_multi(kern, Yt, wps, lls);
      for(size_t k = 0; k < ids.size(); ++k){ const int r = ids[k];
        if(std::isfinite(lls[k]) && lus[r] < lls[k] - ll_cur){ M = Mps[r]; V = Vps[r]; w = wps[k]; ll_cur = lls[k]; d_mm_acc += 1; } }
    }else{
      const double sd = O.mmix_sd; arma::vec Vp(H);
      for(int r = 0; r < o_mmix; ++r){
        const double Mp = M * std::exp(sd * R::norm_rand());
        if(Mp < Mlo || Mp > Mhi || !cdp_mmix_map(V, M, Mp, Vp)) continue;
        const arma::vec wp = cdp_weights(Vp); const double ll_p = U.kern_ll(kern, Yt, wp);
        if(std::isfinite(ll_p) && std::log(R::unif_rand()) < ll_p - ll_cur){ M = Mp; V = Vp; w = wp; ll_cur = ll_p; d_mm_acc += 1; }
      }
    }
  }

  arma::rowvec cc = w.t() * Yt;
  arma::mat eta = Yt.each_row() - cc;

  // 1. allocations | centred atoms, w (from the kernel cache when it is built: same probabilities)
  if(use_kern) U.kern_alloc(kern, Yt, w, cluster);
  else U.alloc_direct(eta, w, cluster);
  cdp_css ss; U.css_build(clp, H, lambda, ss);

  // 1b. SAMS split-merge attempts on (C, V) | M, lambda, Sigma, atoms integrated out
  cdp_sams_diag sdg;
  if(sams_n > 0 && H > 1){
    double ll_s = U.marg(w, ss, 1); if(!std::isfinite(ll_s)) ll_s = U.marg(w, ss, 0);
    cdp_sams_tab tb; cdp_sams_mktab(tb, N, p, lambda);
    std::vector<std::vector<long>> memb(H);
    for(long k = 0; k < N; ++k) memb[clp[k]].push_back(k);
    for(int a = 0; a < sams_n; ++a) cdp_sams_attempt(U, cluster, ss, V, w, ll_s, M, 2, 1, sdg, nullptr, anchor, &tb, &memb);
  }

  // 2. sticks, one at a time, atoms integrated out: proposal V_h' ~ Beta(1 + n_h, M + n_{>h}), accepted with the marginal ratio;  3. M | V
  if(H > 1){
    arma::vec tail(H, arma::fill::zeros);
    for(int h = H - 2; h >= 0; --h) tail(h) = tail(h + 1) + ss.nh(h + 1);
    const int route = o_fast ? 1 : 0;
    double ll_cur = U.marg(w, ss, route); if(!std::isfinite(ll_cur)) ll_cur = U.marg(w, ss, 0);
    for(int h = 0; h < H - 1; ++h){
      arma::vec Vp = V;
      double v = R::rbeta(1.0 + ss.nh(h), M + tail(h));
      if(v > 1.0 - 1e-12) v = 1.0 - 1e-12;
      Vp(h) = v;
      arma::vec wp = cdp_weights(Vp);
      const double ll_p = U.marg(wp, ss, route);
      if(std::log(R::unif_rand()) < ll_p - ll_cur){ V = Vp; w = wp; ll_cur = ll_p; }
    }
    double slog = 0.0; for(int h = 0; h < H - 1; ++h) slog += std::log(1.0 - V(h));
    M = as<NumericVector>(rtgamma(1, H - 1, -1.0 / slog, Mlo, Mhi))[0];
  }else{ w(0) = 1.0; M = 0; }

  // 5. hidden atoms | C, w, lambda, Sigma (joint Gaussian), then the centring
  U.atoms_draw(w, ss, Sigma, Yt);
  cc = w.t() * Yt;
  eta = Yt.each_row() - cc;

  // 6. lambda | hidden atoms, Sigma
  {
    const double qf = arma::trace(U.Sinv() * (Yt.t() * Yt));
    lambda = rinvgamma(as<double>(parameters["a"]) + 0.5 * H * p, as<double>(parameters["b"]) + 0.5 * qf);
  }

  NumericMatrix y_out(H, p), yraw_out(H, p), samples(N, p);
  for(int j = 0; j < p; ++j) for(int h = 0; h < H; ++h){ y_out(h, j) = eta(h, j); yraw_out(h, j) = Yt(h, j); }
  for(long i = 0; i < N; ++i){ const int b = clp[i]; for(int j = 0; j < p; ++j) samples(i, j) = eta(b, j); }
  rownames(y_out) = p_names; rownames(yraw_out) = p_names;
  NumericVector pi_out(H), V_out(H);
  for(int h = 0; h < H; ++h){ pi_out[h] = w(h); V_out[h] = V(h); }
  pi_out.names() = p_names;

  tau["pi"] = pi_out; tau["V"] = V_out; tau["M"] = M; tau["y"] = y_out; tau["y_raw"] = yraw_out;
  tau["cluster"] = cluster; tau["samples"] = samples; tau["lambda"] = lambda; parameters["lambda"] = lambda;
  // the current scale (changed only by 0s), for the caller and for the scale draw
  if(uni){ tau["sigma"] = sigma; parameters["sigma"] = sigma; }
  else { NumericMatrix covariance = wrap(Sigma); tau["Sigma"] = covariance; parameters["Sigma"] = covariance; }
  tau["parameters"] = parameters;
  if(any_new){
    if(sams_n > 0){ tau["diag_sams_n"] = (double)sams_n; tau["diag_sams_sp"] = sdg.sp; tau["diag_sams_sa"] = sdg.sa; tau["diag_sams_mp"] = sdg.mp; tau["diag_sams_ma"] = sdg.ma; tau["diag_sams_sx"] = sdg.sx; tau["diag_sams_mx"] = sdg.mx; }
    if(o_mmix > 0) tau["diag_mmix_acc"] = d_mm_acc;
    if(o_smix > 0) tau["diag_smix_acc"] = d_sm_acc;
    if(o_mslice > 0) tau["diag_mslice_neval"] = (double)d_ms_neval;
    if(o_sslice > 0){ tau["diag_sslice_neval"] = (double)d_ss_neval; tau["diag_sslice_ls"] = d_ss_ls; }
  }
  return tau;
}

// Step 8: the scale given the points X (N x p: the observations of the residual block, or the random effects b just drawn) and the
// atoms:  p = 1 (parameters has "sd"):  sigma^2 ~ IG((N + v + H)/2, (k v + sum_i (x_i - eta_{C_i})^2 + Yt'Yt / lambda) / 2);
//         otherwise Sigma ~ IW(d + N + H, Psi + sum_i (x_i - eta_{C_i})(x_i - eta_{C_i})' + Yt'Yt / lambda).
inline Rcpp::List cdp_scale_draw(const arma::mat& X, Rcpp::List tau){
  using namespace Rcpp;
  List parameters = tau["parameters"];
  const bool uni = parameters.containsElementNamed("sd");
  const long N = X.n_rows; const int p = X.n_cols;
  IntegerVector cluster = tau["cluster"]; const int* clp = cluster.begin();
  if((long)cluster.size() != N) stop("CDP scale draw: the allocation vector must have one entry per point");
  const arma::mat eta = as<arma::mat>(as<NumericMatrix>(tau["y"]));
  const arma::mat Yt = as<arma::mat>(as<NumericMatrix>(tau["y_raw"]));
  const int H = eta.n_rows; const double lambda = tau["lambda"];
  arma::mat Res(N, p);
  for(long i = 0; i < N; ++i){ const int b = clp[i]; for(int j = 0; j < p; ++j) Res(i, j) = X(i, j) - eta(b, j); }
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
inline Rcpp::List update_DP_normal_exact(Rcpp::NumericMatrix X, Rcpp::List tau, double L, double U){
  const cdp_opts O = cdp_read_opts(Rcpp::List(tau["parameters"]));
  cdp_hunits units(Rcpp::as<arma::mat>(X)); cdp_work wk;
  tau = cdp_sweep(units, tau, L, U, O, &wk);
  return cdp_scale_draw(units.X, tau);
}

// ---- random-effects block ----
// row -> row of B (subject index) through subject_to_B; -1 if the row's subject is not in the map
inline std::vector<int> cdp_row_index(const Rcpp::CharacterVector& subject_id, const std::unordered_map<std::string, int>& subject_to_B){
  const long N = subject_id.length(); std::vector<int> ix(N, -1);
  for(long i = 0; i < N; ++i){ auto it = subject_to_B.find(std::string(subject_id[i])); if(it != subject_to_B.end()) ix[i] = it->second; }
  return ix;
}
// Steps 0s-6 of the unified update for the random-effects distribution with b integrated out: r = partial residuals y - f - eta of the
// rows, Z (rows x d), row_sub = row -> subject, nsub subjects (the units), sigma = the residual scale; B_tau = the CDP state of the
// random-effects distribution (B_tau["Sigma"] = the current Sigma). The caller then draws b | rest (update_B) and Sigma | b, atoms
// (cdp_scale_draw with X = b).
inline Rcpp::List cdp_update_re(const Rcpp::NumericVector& r, const Rcpp::NumericMatrix& Z, const std::vector<int>& row_sub, int nsub, double sigma,
                                Rcpp::List B_tau, double L = 0.0, double U = 0.5, cdp_work* wk = nullptr){
  const cdp_opts O = cdp_read_opts(Rcpp::List(B_tau["parameters"]));
  cdp_gunits units; units.init(r.begin(), Z, row_sub, nsub, sigma);
  cdp_work w_loc;
  return cdp_sweep(units, B_tau, L, U, O, wk ? wk : &w_loc);
}

/*
 *  Step 0s of the random-effects block with the latent b CARRIED ALONG the orbit (cdp_control smix_slice = 2; author's decision
 *  2026-10-20; derivation and checks: cdpfix/unify/reorbit/DERIVATION_reorbit.md). The scale map of step 0s is extended to b with the
 *  allocations C held fixed (not summed out):
 *      T_ls:  Sigma -> s^2 Sigma,  Yt -> r Yt (so eta -> r eta),  lambda -> lambda r^2 / s^2,  b_s -> r eta_{C_s} + s (b_s - eta_{C_s}),
 *  s = e^ls, r^2 = 1 + (1 - s^2) tr(Sigma) / S, S = sum_h w_h |eta_h|^2 (cdp_smix_map). It is a one-parameter group on the orbit
 *  through the state (r composes multiplicatively along the orbit, s trivially, so b composes: unit test G). The Jacobian of the full
 *  map on (vech Sigma, vec Yt, lambda, vec b) is s^{p(p+1)-2} r^{Hp} (as before) times s^{Np} (b' = s b + terms free of b: block lower
 *  triangular). Along the orbit the atom prior changes by r^{-Hp} and the b prior prod_s N(b'_s; r eta_{C_s}, s^2 Sigma) by s^{-Np}:
 *  both cancel against the Jacobian, and with C fixed only the residual likelihood prod_s N(r_s; Z_s b'_s, sigma^2 I) remains:
 *      g(ls) = log p_Sigma(s^2 Sigma) + log p_lambda(lambda r^2 / s^2) + (p(p+1) - 2) ls - RSS(r, s) / (2 sigma^2) + const,
 *      RSS(r, s) = sum_s |r_s - r Z_s eta_{C_s} - s Z_s e_s|^2,  e_s = b_s - eta_{C_s}
 *                = c0 - 2 r c_rm - 2 s c_rf + r^2 c_mm + 2 r s c_mf + s^2 c_ff,
 *  with c0 = sum_s r_s'r_s, c_rm = sum_s eta_{C_s}' h_s, c_rf = sum_s e_s' h_s, c_mm = sum_s eta_{C_s}' G_s eta_{C_s}, c_mf = sum_s
 *  eta_{C_s}' G_s e_s, c_ff = sum_s e_s' G_s e_s (G_s = Z_s'Z_s, h_s = Z_s'r_s: the per-subject sums of cdp_gunits): one pass over the
 *  subjects, then every target evaluation is O(1) plus the two prior densities (no kernel rebuild). ls is drawn by slice sampling
 *  exactly as in step 0s (cdp_slice_stepout, width 1, shrinkage; domain ls < ls_max = log(1 + S / tr Sigma) / 2 where r^2 > 0; the
 *  slice is bounded: the IW prior sends the target to 0 as s -> 0, the IG prior as r -> 0). The current point is ls = 0.
 *  Placement (bm.h cdp_re_block; harness re_sweep): after b | rest (update_B) and before Sigma | b, atoms (cdp_scale_draw). The move
 *  is a generalised-Gibbs step of the JOINT posterior pi(theta, b | r) along the orbit of a group acting on (theta, b) (Liu and Sabatti
 *  2000; Haar measure d ls), so it leaves pi invariant wherever (theta, b) is a draw from pi; after update_B the pair (theta, b) is
 *  such a draw (b-integrated sweep: pi_m-invariant on theta; b | theta: restores the joint), and Sigma | b, atoms afterwards is a
 *  Gibbs step of the joint. The b-integrated moves of cdp_sweep (0m, 1, 1b, 2, 3, 5, 6) read neither b nor the moved state.
 *  neg (Geweke negative controls only; never set by cdp_control()): 1 omits the (p(p+1) - 2) ls term; 4 leaves b unmoved (the moved
 *  b is not written back, everything else is).
 */
struct cdp_orbit_b_tgt {
  arma::mat Yt, Sigma; arma::vec w; double lambda = 1.0; cdp_smix_prior pr; double c0 = 0, c_rm = 0, c_rf = 0, c_mm = 0, c_mf = 0, c_ff = 0, is2 = 1.0; int jac = 1;
  arma::mat Yt2, Sig2; double lam2 = NAN, r2 = NAN;   // the image of the last evaluation
  double rss(double r, double s) const { return c0 - 2.0 * r * c_rm - 2.0 * s * c_rf + r * r * c_mm + 2.0 * r * s * c_mf + s * s * c_ff; }
  double operator()(double ls){
    if(!cdp_smix_map(Yt, w, Sigma, lambda, ls, Yt2, Sig2, lam2, &r2)) return -INFINITY;
    double lp; try{ lp = cdp_smix_lprior(Sig2, lam2, pr); }catch(...){ return -INFINITY; }
    if(!std::isfinite(lp)) return -INFINITY;
    const double v = lp + (jac ? (Yt.n_cols * (Yt.n_cols + 1.0) - 2.0) * ls : 0.0) - 0.5 * is2 * rss(std::sqrt(r2), std::exp(ls));
    return std::isfinite(v) ? v : -INFINITY;
  }
  double at0() const { return cdp_smix_lprior(Sigma, lambda, pr) - 0.5 * is2 * rss(1.0, 1.0); }   // the target at the current point
};
// the six coefficients of RSS(r, s) from the per-subject sums of U, the centred atoms eta, the allocations cl and b (N x p)
inline void cdp_orbit_b_coef(const cdp_gunits& U, const arma::mat& eta, const int* clp, const arma::mat& Bm, cdp_orbit_b_tgt& T){
  const int p = U.p; const long N = U.N;
  T.c0 = T.c_rm = T.c_rf = T.c_mm = T.c_mf = T.c_ff = 0.0; T.is2 = 1.0 / (U.sigma * U.sigma);
  std::vector<double> m(p), e(p), Gm(p), Ge(p);
  for(long s = 0; s < N; ++s){
    if(U.nrow[s] == 0.0) continue;
    const int c = clp[s]; const double* Gs = &U.G[(size_t)s * p * p]; const double* hs = &U.h[(size_t)s * p];
    for(int j = 0; j < p; ++j){ m[j] = eta(c, j); e[j] = Bm(s, j) - eta(c, j); }
    for(int j = 0; j < p; ++j){ double gm = 0.0, ge = 0.0; for(int k = 0; k < p; ++k){ gm += Gs[j + k * p] * m[k]; ge += Gs[j + k * p] * e[k]; } Gm[j] = gm; Ge[j] = ge; }
    for(int j = 0; j < p; ++j){ T.c_rm += m[j] * hs[j]; T.c_rf += e[j] * hs[j]; T.c_mm += m[j] * Gm[j]; T.c_mf += m[j] * Ge[j]; T.c_ff += e[j] * Ge[j]; }
    T.c0 += U.rr[s];
  }
}
// the move on the CDP state tau (y, y_raw, samples, lambda, Sigma written) and b (Bm, N x p, written in place); diag_sslice_neval, diag_sslice_ls
inline Rcpp::List cdp_orbit_b_slice(const cdp_gunits& U, Rcpp::List tau, arma::mat& Bm, const cdp_opts& O){
  using namespace Rcpp;
  List parameters = tau["parameters"];
  const int p = U.p; const long N = U.N;
  if(parameters.containsElementNamed("sd")) stop("CDP orbit move with b: the random-effects block has a matrix scale");
  if(as<int>(parameters["p"]) != p) stop("CDP orbit move with b: the dimension of the units does not match the state");
  if((long)Bm.n_rows != N || (int)Bm.n_cols != p) stop("CDP orbit move with b: b must be N x p");
  IntegerVector cluster = tau["cluster"]; const int* clp = cluster.begin();
  if((long)cluster.size() != N) stop("CDP orbit move with b: the allocation vector must have one entry per subject");
  NumericMatrix y_r = tau["y"]; const int H = y_r.nrow(); CharacterVector p_names = rownames(y_r);
  cdp_orbit_b_tgt T;
  T.Yt = as<arma::mat>(as<NumericMatrix>(tau["y_raw"])); T.w = as<arma::vec>(as<NumericVector>(tau["pi"]));
  T.Sigma = as<arma::mat>(as<NumericMatrix>(tau["Sigma"])); T.lambda = tau["lambda"];
  T.pr.uni = false; T.pr.a = parameters["a"]; T.pr.b = parameters["b"]; T.pr.d = parameters["d"]; T.pr.Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"]));
  const int neg = (int)O.neg; T.jac = (neg == 1) ? 0 : 1;
  const arma::mat eta = T.Yt.each_row() - T.w.t() * T.Yt;
  const double S = arma::accu(T.w.t() * (eta % eta));
  int neval = 0; double ls = 0.0;
  if(H > 1 && S > 0.0){
    cdp_orbit_b_coef(U, eta, clp, Bm, T);
    const double g0 = T.at0();
    if(std::isfinite(g0)){
      double g1 = g0;
      ls = cdp_slice_stepout(0.0, g0, 1.0, T, neval, &g1, neg != 3);
      if(neval > 0){   // the last evaluation was at ls: (Yt2, Sig2, lam2, r2) are the new state
        const double s = std::exp(ls);
        const arma::mat eta2 = T.Yt2.each_row() - T.w.t() * T.Yt2;   // = r eta up to rounding
        if(neg != 4) for(long i = 0; i < N; ++i){ const int c = clp[i]; for(int j = 0; j < p; ++j) Bm(i, j) = eta2(c, j) + s * (Bm(i, j) - eta(c, j)); }
        NumericMatrix y_out(H, p), yraw_out(H, p), samples(N, p);
        for(int j = 0; j < p; ++j) for(int h = 0; h < H; ++h){ y_out(h, j) = eta2(h, j); yraw_out(h, j) = T.Yt2(h, j); }
        for(long i = 0; i < N; ++i){ const int c = clp[i]; for(int j = 0; j < p; ++j) samples(i, j) = eta2(c, j); }
        rownames(y_out) = p_names; rownames(yraw_out) = p_names;
        { SEXP sold = tau["samples"]; Rf_setAttrib(samples, R_DimNamesSymbol, Rf_getAttrib(sold, R_DimNamesSymbol)); }
        NumericMatrix covariance = wrap(T.Sig2);
        tau["y"] = y_out; tau["y_raw"] = yraw_out; tau["samples"] = samples; tau["lambda"] = T.lam2; parameters["lambda"] = T.lam2;
        tau["Sigma"] = covariance; parameters["Sigma"] = covariance; tau["parameters"] = parameters;
      }else ls = 0.0;
    }
  }
  tau["diag_sslice_neval"] = (double)neval; tau["diag_sslice_ls"] = ls; tau["diag_sslice_b"] = 1.0;
  return tau;
}
/*
 *  Shape orbits of the random-effects block with b carried along (cdp_control smix_slice = 3 = 2 plus the shape generators; agent
 *  reshape, 2026-10-20; derivation and checks: cdpfix/unify/reshape/DERIVATION_reshape.md). The scalar orbit above rescales Sigma; the
 *  shape of Sigma is moved along the one-parameter subgroups generated by a basis E_1..E_K of the traceless symmetric p x p matrices
 *  (K = p(p+1)/2 - 1; p = 2: E_1 = diag(1, -1), E_2 = [[0, 1], [1, 0]]; general p: the p - 1 matrices e_j e_j' - e_{j+1} e_{j+1}', then
 *  the p(p-1)/2 matrices e_j e_k' + e_k e_j', j < k; cdp_shape_generators). For A = exp(delta E_k):
 *      T_delta:  Sigma -> A Sigma A',   b_s -> eta_{C_s} + A (b_s - eta_{C_s}) for every subject;   Yt, lambda, C, V, M unchanged.
 *  A is symmetric, det A = exp(delta tr E_k) = 1 and A_{d1} A_{d2} = A_{d1 + d2}: a one-parameter group action defined for every real
 *  delta. The Jacobian of the map on (vech Sigma, vec Yt, lambda, vec b) is |det A|^{p+1} |det A|^N = 1, and the b prior
 *  prod_s N_p(A e_s; 0, A Sigma A') = |det A|^{-N} prod_s N_p(e_s; 0, Sigma) is unchanged. The hidden atoms are NOT moved but their
 *  prior scale lambda Sigma is, so the atom prior prod_h N_p(Yt_h; 0, lambda A Sigma A') does change and is kept. Hence the 1-D density
 *  of delta along the orbit (Haar measure d delta) is
 *      g_k(delta) = log p_IW(A Sigma A') + sum_h log N_p(Yt_h; 0, lambda A Sigma A') - RSS(A) / (2 sigma^2) + const,
 *      RSS(A) = sum_s |r_s - Z_s eta_{C_s} - Z_s A e_s|^2 = c_0 - 2 tr(A K_1) + vec(A)' K_2 vec(A),
 *      c_0 = sum_s |r_s - Z_s eta_{C_s}|^2,   K_1 = sum_s e_s (h_s - G_s eta_{C_s})',   K_2 = sum_s (e_s e_s') (x) G_s   (p^2 x p^2),
 *  a quadratic in the entries of A whose coefficients come from the per-subject sums of cdp_gunits in one pass (cdp_shape_coef); every
 *  evaluation is then O(p^4) plus two densities. delta is drawn by ONE slice-sampling update per generator per sweep (cdp_slice_stepout,
 *  width 1, shrinkage; the domain is all of R and every slice is bounded: tr(Psi (A Sigma A')^-1) -> infinity as |delta| -> infinity
 *  while the other two terms are bounded above). Placement: after the scalar orbit with b (cdp_orbit_b_slice), before Sigma | b,
 *  atoms. Each generator's update is a generalised-Gibbs step of the joint posterior along the orbit of a group acting on (Sigma, b)
 *  and leaves it invariant on its own, so the order of the generators (and of the scalar orbit) does not affect exactness; the
 *  coefficients are recomputed for every generator because b moves between them. p = 1: no generator, nothing is done.
 *  neg (test harness only; never set by cdp_control()): 5 omits the IW term; 6 leaves b unmoved (the moved b not written back; NOT
 *  detectable by construction: the move then changes Sigma alone and the Sigma | b draw that follows erases it, so the composition stays
 *  exact); 7 omits the atom-prior term (the density without it is NOT the correct one: negative control); 8 skips the scalar orbit
 *  (shape generators only); 9 reverses the order of the generators (8 and 9 are valid samplers: order checks); 10 moves b with A^-1
 *  instead of A (a wrong coupling of b to the moved Sigma: negative control).
 */
inline std::vector<arma::mat> cdp_shape_generators(int p){
  std::vector<arma::mat> E;
  for(int j = 0; j + 1 < p; ++j){ arma::mat M(p, p, arma::fill::zeros); M(j, j) = 1.0; M(j + 1, j + 1) = -1.0; E.push_back(M); }
  for(int j = 0; j < p; ++j) for(int k = j + 1; k < p; ++k){ arma::mat M(p, p, arma::fill::zeros); M(j, k) = 1.0; M(k, j) = 1.0; E.push_back(M); }
  return E;
}
struct cdp_shape_tgt {
  arma::mat Sigma, M;                      // the current Sigma; M = Yt'Yt / lambda (the atom-prior quadratic form)
  cdp_smix_prior pr; double H = 0.0;
  arma::mat V; arma::vec lam;              // the generator E = V diag(lam) V'
  double c0 = 0.0; arma::mat K1, K2; double is2 = 1.0;
  int omit_iw = 0, omit_atoms = 0;
  arma::mat A, Sig2;                       // the image of the last evaluation
  void set_gen(const arma::mat& E){ arma::eig_sym(lam, V, E); }
  arma::mat expA(double delta) const { return V * arma::diagmat(arma::exp(delta * lam)) * V.t(); }
  double rss(const arma::mat& Am) const { const arma::vec a = arma::vectorise(Am); return c0 - 2.0 * arma::accu(Am % K1.t()) + arma::as_scalar(a.t() * K2 * a); }
  double lp_at(const arma::mat& S2) const {   // log p_IW(S2) + sum_h log N_p(Yt_h; 0, lambda S2) up to constants (the lambda-only terms are constant)
    double out = 0.0;
    if(!omit_iw) out += cdp_lpSigma(S2, false, 0.0, 0.0, pr.d, pr.Psi);
    if(!omit_atoms){ double ld, sg; arma::log_det(ld, sg, S2); if(!(sg > 0.0) || !std::isfinite(ld)) return -INFINITY; out += -0.5 * H * ld - 0.5 * arma::trace(arma::inv_sympd(S2) * M); }
    return out;
  }
  double operator()(double delta){
    A = expA(delta); Sig2 = A * Sigma * A.t(); Sig2 = 0.5 * (Sig2 + Sig2.t());
    double lp; try{ lp = lp_at(Sig2); }catch(...){ return -INFINITY; }
    if(!std::isfinite(lp)) return -INFINITY;
    const double v = lp - 0.5 * is2 * rss(A);
    return std::isfinite(v) ? v : -INFINITY;
  }
  double at0(){ A.eye(Sigma.n_rows, Sigma.n_rows); Sig2 = Sigma; double lp; try{ lp = lp_at(Sigma); }catch(...){ return -INFINITY; }
    if(!std::isfinite(lp)) return -INFINITY; const double v = lp - 0.5 * is2 * rss(A); return std::isfinite(v) ? v : -INFINITY; }
};
// the coefficients c_0, K_1, K_2 of RSS(A) from the per-subject sums of U, the centred atoms eta, the allocations cl and b (N x p)
inline void cdp_shape_coef(const cdp_gunits& U, const arma::mat& eta, const int* clp, const arma::mat& Bm, cdp_shape_tgt& T){
  const int p = U.p; const long N = U.N;
  T.c0 = 0.0; T.K1.zeros(p, p); T.K2.zeros(p * p, p * p); T.is2 = 1.0 / (U.sigma * U.sigma);
  arma::mat G(p, p); arma::vec h(p), m(p), e(p), v(p), Gm(p);
  for(long s = 0; s < N; ++s){
    if(U.nrow[s] == 0.0) continue;
    const int c = clp[s]; const double* Gs = &U.G[(size_t)s * p * p]; const double* hs = &U.h[(size_t)s * p];
    for(int j = 0; j < p; ++j){ h(j) = hs[j]; m(j) = eta(c, j); e(j) = Bm(s, j) - eta(c, j); for(int k = 0; k < p; ++k) G(j, k) = Gs[j + k * p]; }
    Gm = G * m; v = h - Gm;
    T.c0 += U.rr[s] - 2.0 * arma::dot(m, h) + arma::dot(m, Gm);
    T.K1 += e * v.t();
    T.K2 += arma::kron(e * e.t(), G);
  }
}
// one slice update per generator on the CDP state tau (Sigma written) and b (Bm, written in place); diag_shape_neval, diag_shape_delta (per generator)
inline Rcpp::List cdp_shape_slice(const cdp_gunits& U, Rcpp::List tau, arma::mat& Bm, const cdp_opts& O){
  using namespace Rcpp;
  List parameters = tau["parameters"];
  const int p = U.p; const long N = U.N;
  if(parameters.containsElementNamed("sd")) stop("CDP shape move with b: the random-effects block has a matrix scale");
  if(as<int>(parameters["p"]) != p) stop("CDP shape move with b: the dimension of the units does not match the state");
  if((long)Bm.n_rows != N || (int)Bm.n_cols != p) stop("CDP shape move with b: b must be N x p");
  IntegerVector cluster = tau["cluster"]; const int* clp = cluster.begin();
  if((long)cluster.size() != N) stop("CDP shape move with b: the allocation vector must have one entry per subject");
  const std::vector<arma::mat> E = cdp_shape_generators(p); const int K = (int)E.size();
  NumericVector nev(K), del(K);
  if(K > 0){
    const arma::mat Yt = as<arma::mat>(as<NumericMatrix>(tau["y_raw"])); const arma::vec w = as<arma::vec>(as<NumericVector>(tau["pi"]));
    const arma::mat eta = Yt.each_row() - w.t() * Yt;   // the centred atoms (= tau["y"] up to rounding)
    arma::mat Sigma = as<arma::mat>(as<NumericMatrix>(tau["Sigma"])); const double lambda = tau["lambda"]; const int H = Yt.n_rows;
    const int neg = (int)O.neg;
    cdp_shape_tgt T; T.pr.uni = false; T.pr.d = parameters["d"]; T.pr.Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"]));
    T.H = (double)H; T.M = (Yt.t() * Yt) / lambda; T.omit_iw = (neg == 5) ? 1 : 0; T.omit_atoms = (neg == 7) ? 1 : 0;
    bool moved = false; arma::vec e(p);
    for(int kk = 0; kk < K; ++kk){
      const int k = (neg == 9) ? K - 1 - kk : kk;
      T.Sigma = Sigma; T.set_gen(E[k]);
      cdp_shape_coef(U, eta, clp, Bm, T);
      const double g0 = T.at0(); int neval = 0; double delta = 0.0;
      if(std::isfinite(g0)){
        double g1 = g0;
        delta = cdp_slice_stepout(0.0, g0, 1.0, T, neval, &g1, true);
        if(neval > 0){   // the last evaluation was at delta: (T.A, T.Sig2) are the new state
          const arma::mat A = (neg == 10) ? T.expA(-delta) : T.A; Sigma = T.Sig2; moved = true;
          if(neg != 6) for(long i = 0; i < N; ++i){ const int c = clp[i]; for(int j = 0; j < p; ++j) e(j) = Bm(i, j) - eta(c, j); const arma::vec Ae = A * e; for(int j = 0; j < p; ++j) Bm(i, j) = eta(c, j) + Ae(j); }
        }else delta = 0.0;
      }
      nev[k] = (double)neval; del[k] = delta;
    }
    if(moved){ NumericMatrix covariance = wrap(Sigma); tau["Sigma"] = covariance; parameters["Sigma"] = covariance; tau["parameters"] = parameters; }
  }
  tau["diag_shape_neval"] = nev; tau["diag_shape_delta"] = del;
  return tau;
}
// the random-effects block's entry (smix_slice >= 2 only; otherwise B_tau is returned unchanged and no random number is drawn):
// r, Z, row_sub, nsub, sigma as in cdp_update_re; B (nsub x d) is updated in place. Called after update_B, before cdp_scale_draw.
// smix_slice = 2: the scalar orbit with b (cdp_orbit_b_slice); 3: the scalar orbit, then the shape generators (cdp_shape_slice).
inline Rcpp::List cdp_orbit_b(const Rcpp::NumericVector& r, const Rcpp::NumericMatrix& Z, const std::vector<int>& row_sub, int nsub, double sigma,
                              Rcpp::List B_tau, Rcpp::NumericMatrix& B){
  const cdp_opts O = cdp_read_opts(Rcpp::List(B_tau["parameters"]));
  if((int)O.smix_slice < 2) return B_tau;
  cdp_gunits units; units.init(r.begin(), Z, row_sub, nsub, sigma);
  arma::mat Bm = Rcpp::as<arma::mat>(B);
  if(!((int)O.smix_slice >= 3 && (int)O.neg == 8)) B_tau = cdp_orbit_b_slice(units, B_tau, Bm, O);
  if((int)O.smix_slice >= 3) B_tau = cdp_shape_slice(units, B_tau, Bm, O);
  for(int s = 0; s < nsub; ++s) for(int j = 0; j < units.p; ++j) B(s, j) = Bm(s, j);
  return B_tau;
}

/*
 *  Move R (double-CDP model: residual CDP and random-effects CDP both on; rew/final/DERIVATION.md sec. 5), once per sweep after
 *  b and Sigma have been drawn. Coordinates (C_s, e_s, k): b_s = eta_{C_s} + e_s, k_j = residual-CDP allocation of row j with
 *  centred residual atom eta^r_{k_j}. Given e_s and everything else, (C_s, k_{rows of s}) has the joint conditional
 *      p(C_s = h, k) prop. to w_h prod_j pi_{k_j} N(y0_j - z_j'(eta_h + e_s); eta^r_{k_j}, sigma^2),  y0 = y - f,
 *  and summing the k_j out:  P(C_s = h | e_s) prop. to w_h prod_j m(y0_j - z_j'(eta_h + e_s)),  m(x) = sum_k pi_k N(x; eta^r_k, sigma^2).
 *  Per subject: one independence proposal h' ~ w, accepted with prod_j m(x_j(h')) / prod_j m(x_j(C_s)) (w_h cancels against the
 *  proposal), b_s = eta_{C_s} + e_s; then k_j | b_s ~ P(k_j = k) prop. to pi_k N(y0_j - z_j'b_s; eta^r_k, sigma^2) for its rows.
 *  One uniform per subject (the proposal), one for the acceptance when h' differs, one per row. Subjects are conditionally
 *  independent given e, so the sweep in order is a valid scan; the residual-CDP parameters are not changed.
 */
struct cdp_resmix { arma::vec lpi, eta; double sigma = 1.0; int neg = 0; };   // the residual CDP: log weights, centred atoms, scale (neg: test harness only, never set by the package)
inline double cdp_resmix_lm(double x, const cdp_resmix& X, double* __restrict buf){   // log sum_k pi_k exp(-(x - eta_k)^2 / (2 sigma^2))
  const int K = X.eta.n_elem; const double c = 0.5 / (X.sigma * X.sigma); const double* __restrict et = X.eta.memptr(); const double* __restrict lp = X.lpi.memptr();
  const bool nw = (X.neg == 2); double mx = -INFINITY;
  for(int k = 0; k < K; ++k){ const double dd = x - et[k]; buf[k] = (nw ? 0.0 : lp[k]) - c * dd * dd; }
  for(int k = 0; k < K; ++k) mx = (buf[k] > mx) ? buf[k] : mx;
  double sm = 0.0; for(int k = 0; k < K; ++k) sm += cdp_exp_neg1(buf[k] - mx);
  return mx + std::log(sm);
}
// B_tau: the random-effects CDP state (cluster, samples updated); Bm: b (nsub x d, updated); y0: y - f per row; Z; sub_rows: rows of
// every subject; kcl / eta_row: residual allocation and centred residual atom of every row (updated). Returns the number of subjects moved.
inline int cdp_move_R_sweep(Rcpp::List B_tau, arma::mat& Bm, const double* y0, const Rcpp::NumericMatrix& Z, const std::vector<std::vector<long>>& sub_rows,
                            const cdp_resmix& X, Rcpp::IntegerVector& kcl, Rcpp::NumericVector& eta_row, int* kmoved = nullptr){
  const arma::mat y = Rcpp::as<arma::mat>(Rcpp::as<Rcpp::NumericMatrix>(B_tau["y"]));
  const arma::vec w = Rcpp::as<arma::vec>(Rcpp::as<Rcpp::NumericVector>(B_tau["pi"]));
  Rcpp::IntegerVector cl = Rcpp::clone(Rcpp::as<Rcpp::IntegerVector>(B_tau["cluster"]));
  const int H = y.n_rows, ns = Bm.n_rows, d = y.n_cols, K = X.eta.n_elem;
  const double c = 0.5 / (X.sigma * X.sigma);
  std::vector<double> p(K), buf(K); arma::vec e(d), b(d); const double cum_w = arma::accu(w);
  int moved = 0, km = 0;
  for(int s = 0; s < ns; ++s){
    const std::vector<long>& rows = sub_rows[s];
    for(int j = 0; j < d; ++j) e(j) = Bm(s, j) - y(cl[s], j);
    auto Lh = [&](int h){ double l = 0.0; for(long i : rows){ double zb = 0.0; for(int j = 0; j < d; ++j) zb += Z(i, j) * (y(h, j) + e(j)); l += cdp_resmix_lm(y0[i] - zb, X, buf.data()); } return l; };
    int sel = cl[s];
    { const double u = R::unif_rand(); int hp = H - 1; double cum = 0.0;
      for(int h = 0; h < H; ++h){ cum += w(h); if(u * cum_w <= cum){ hp = h; break; } }
      if(hp != sel && std::log(R::unif_rand()) < Lh(hp) - Lh(sel)) sel = hp; }
    if(sel != cl[s]){ cl[s] = sel; ++moved; }
    for(int j = 0; j < d; ++j){ b(j) = y(sel, j) + e(j); Bm(s, j) = b(j); }
    if(X.neg == 1) continue;
    for(long i : rows){
      double zb = 0.0; for(int j = 0; j < d; ++j) zb += Z(i, j) * b(j);
      const double x = y0[i] - zb; double m2 = -INFINITY;
      for(int k = 0; k < K; ++k){ const double dd = x - X.eta(k); buf[k] = X.lpi(k) - c * dd * dd; if(buf[k] > m2) m2 = buf[k]; }
      double s2 = 0.0; for(int k = 0; k < K; ++k){ p[k] = std::exp(buf[k] - m2); s2 += p[k]; }
      const double u2 = R::unif_rand() * s2; int kk = K - 1; double c2 = 0.0;
      for(int k = 0; k < K; ++k){ c2 += p[k]; if(u2 <= c2){ kk = k; break; } }
      if(kk != kcl[i]) ++km;
      kcl[i] = kk; eta_row[i] = X.eta(kk);
    }
  }
  arma::mat Mu(ns, d); for(int s = 0; s < ns; ++s) Mu.row(s) = y.row(cl[s]);
  Rcpp::NumericMatrix M2 = Rcpp::wrap(Mu); { SEXP sold = B_tau["samples"]; Rf_setAttrib(M2, R_DimNamesSymbol, Rf_getAttrib(sold, R_DimNamesSymbol)); }
  B_tau["cluster"] = cl; B_tau["samples"] = M2;
  if(kmoved) *kmoved = km;
  return moved;
}

// store the CDP settings (the cdp_control argument of the R functions, a named list) in a CDP state: parameters$cdp
inline void cdp_attach(Rcpp::List& state, const Rcpp::Nullable<Rcpp::List>& cdp_control){
  if(cdp_control.isNull()) return;
  Rcpp::List P = state["parameters"]; P["cdp"] = Rcpp::List(cdp_control); state["parameters"] = P;
}

// [[Rcpp::export]]
List DP(List parameters, double M, long N_truncated, long N_sample, bool CDP = true){

  NumericVector p(N_truncated);
  IntegerVector index = seq(0, N_truncated - 1);
  IntegerVector cluster;
  NumericMatrix samples;
  if(N_truncated > 1){
    NumericVector b = rbeta(N_truncated, 1, M);
    NumericVector index(N_truncated);
    p[0] = b[0];
    for(int i = 1; i <= N_truncated-1; i++){
      p[i] = b[i] * prodC(1.0 - as<NumericVector>(b[seqC(0,i-1)]));
    }
  }else{
    p[0] = 1;
  }
  p.attr("names") = index;
  // lambda prior calibrated by rho-bar (centred DP only)
  if(CDP && N_truncated > 1) parameters["rho_bar"] = cdp_rho_bar((double)N_sample, (double)N_truncated, 0.0, 0.5);
  List samples_parameters = DP_sampler(N_truncated, parameters);
  NumericMatrix y = samples_parameters["y"];
  NumericMatrix y_raw = clone(y);   // hidden (uncentred) atoms
  //Rcout << y << std::endl;
  std::string dist = as<std::string>(parameters["distribution"]);

  if(dist == "normal"){
    int dp = as<int>(parameters["p"]);
    parameters["CDP"] = CDP;
    CharacterVector rowname(index.begin(), index.end());
    rownames(y) = rowname;
    cluster = sample(index, N_sample, true, p);
    if(CDP == true){
      for(int i = 0; i < dp; ++i){
        y (_,i) = y (_,i) - sum(y(_,i) * p);
      }
    }
    NumericMatrix samples(N_sample, dp);
    for(int i = 0; i < N_sample; ++i){
      samples(i,_) = y(cluster[i], _);
    }
    rownames(samples) = cluster;
    if(parameters.containsElementNamed("sd"))
      return List::create(Named("samples") = samples, Named("cluster") = cluster, Named("pi") = p, Named("parameters") = parameters, Named("y") = y, Named("y_raw") = y_raw, Named("M") = M, Named("lambda") = parameters["lambda"], Named("sigma") = parameters["sigma"]);
    else
      return List::create(Named("samples") = samples, Named("cluster") = cluster, Named("pi") = p, Named("parameters") = parameters, Named("y") = y, Named("y_raw") = y_raw, Named("M") = M, Named("lambda") = parameters["lambda"], Named("Sigma") = parameters["Sigma"]);
  }
  return List::create(Named("samples") = samples, Named("cluster") = cluster, Named("index") = index, Named("pi") = p, Named("parameters") = parameters, Named("y") = y, Named("lambda") = parameters["lambda"]);
}

// [[Rcpp::export]]
List update_DP_normal(NumericMatrix X, List tau, double L = 0, double U = 0.5){
  List parameters = tau["parameters"];
  double M = tau["M"];
  long N = X.nrow();
  // centred DP: exact update (the code below is only reached when CDP is false)
  if(strcmp(parameters["distribution"], "normal") == 0 && parameters.containsElementNamed("CDP") && as<bool>(parameters["CDP"]))
    return update_DP_normal_exact(X, tau, L, U);
  if(strcmp(parameters["distribution"], "normal") == 0){
    int p = as<int>(parameters["p"]);
    double sigma = 1;
    NumericMatrix Sigma;
    if(parameters.containsElementNamed("sd")){
      sigma = tau["sigma"];
    }else{
      Sigma = as<NumericMatrix>(tau["Sigma"]);
    }


    IntegerVector cluster = tau["cluster"];
    NumericVector pi = tau["pi"];
    NumericMatrix y = tau["y"];
    bool CDP = parameters["CDP"];
    double lambda = tau["lambda"];
    if(parameters.containsElementNamed("sd")){
      lambda = rinvgamma(y.length() / 2 + as<double>(parameters["a"]), as<double>(parameters["b"]) + innerProduct(y - as<double>(parameters["mu"]), y - as<double>(parameters["mu"])) / 2 / pow(sigma, 2));
    }else{
      lambda = rinvgamma(y.length() / 2 + as<double>(parameters["a"]), as<double>(parameters["b"]) + quadratic_form(y, as<NumericVector>(parameters["mu"]), Sigma) / 2);
    }
   {
     // Hot loop: cluster assignment. sigma/Sigma are shared across clusters,
     // so the normal-density constants cancel in the softmax and only
     // log(pi_h) plus the quadratic term matter; the categorical draw uses a
     // single uniform via inverse CDF. Same conditional distribution as the
     // previous dnorm/dmvnorm + sample() code, evaluated without per-row
     // Rcpp allocations.
     const int H = y.nrow();
     const long Nrow = X.rows();
     const bool uni = parameters.containsElementNamed("sd");
     std::vector<double> logpi(H), logd(H), prob(H);
     for(int j = 0; j < H; ++j) logpi[j] = std::log(pi[j]);
     arma::mat Sinv;
     arma::mat atoms;
     int dp_ = 1;
     if(!uni){
       Sinv = arma::inv_sympd(as<arma::mat>(Sigma));
       atoms = as<arma::mat>(y);
       dp_ = y.ncol();
     }
     const double inv2s2 = uni ? 1.0/(2.0*sigma*sigma) : 0.0;
     arma::rowvec xr(dp_), dif(dp_);
     for(long i = 0 ; i < Nrow; ++i){
       double mx = -INFINITY;
       if(uni){
         const double x = X(i, 0);
         for(int j = 0 ; j < H; ++j){
           const double dd = x - y(j, 0);
           logd[j] = logpi[j] - dd*dd*inv2s2;
           if(logd[j] > mx) mx = logd[j];
         }
       }else{
         for(int c = 0; c < dp_; ++c) xr(c) = X(i, c);
         for(int j = 0 ; j < H; ++j){
           dif = xr - atoms.row(j);
           logd[j] = logpi[j] - 0.5*arma::as_scalar(dif * Sinv * dif.t());
           if(logd[j] > mx) mx = logd[j];
         }
       }
       double sm = 0.;
       for(int j = 0; j < H; ++j){ prob[j] = std::exp(logd[j] - mx); sm += prob[j]; }
       double u = R::unif_rand() * sm;
       int sel = H - 1; double cum = 0.;
       for(int j = 0; j < H; ++j){ cum += prob[j]; if(u <= cum){ sel = j; break; } }
       cluster[i] = sel;
     }
   }

    tau["cluster"] = cluster;
   //Rcout << "complete update cluster probability" << std::endl;
   //Rcout << "update sampling probability pi" << std::endl;

    //Rcout << "update table count" << std::endl;
    IntegerVector nk = table(cluster);
    for(int i = 0; i < y.nrow(); ++i){
      std::string n_str = std::to_string(i);
      const char *n = n_str.c_str();
      if(!nk.containsElementNamed(n)){
        nk[n] = 0;
      }
    }


    CharacterVector p_names = rownames(y);
    nk = nk[p_names];

    //Rcout << "update beta" << std::endl;
    NumericMatrix beta(nk.length() - 1, 2);
    beta(_,0) = as<NumericVector>(nk[seqC(0, (nk.length() - 2))]);
    IntegerVector rev_nk = rev(nk);

    IntegerVector rev_cumsum = cumsum(rev_nk);
    IntegerVector non_rev_cumsum = rev(rev_cumsum);
    beta(_,1) = as<NumericVector>(non_rev_cumsum[seqC(1, (nk.length() - 1))]);
    NumericVector Vh(nk.length() - 1);
    for(int i = 0; i < nk.length() - 1; ++i){
      double new_beta_sample = R::rbeta(1 + beta(i, 0), M + beta(i, 1));
      int beta_count = 0;
      while(new_beta_sample == 1.0 && beta_count < 10){
        //Rcout <<"beta_count:" << beta_count << std::endl;
        beta_count += 1;
        new_beta_sample = R::rbeta(1 + beta(i, 0), M + beta(i, 1));
      }
      if(beta_count >= 10)
        new_beta_sample = (1 + beta(i, 0)) / (1 + beta(i, 0) + M + beta(i, 1));
      Vh[i] = new_beta_sample;
    }
    Vh.push_back(1);
    //Rcout << "finish update beta" << std::endl;

    //Rcout << "update pi" << std::endl;
    pi = NumericVector(nk.length());
    pi[0] = Vh[0];
    NumericVector log_negative_1_cumsum = cumsum(log(1 - Vh));
    //Rcout << negative_1_cumprod << std::endl;
    for(int i = 1; i < nk.length() - 1; ++i){
      pi[i] = Vh[i] * exp(log_negative_1_cumsum[i - 1]);
    }

    if (nk.length() > 1){
      //Rcout << "nk>1" << std::endl;
      pi[nk.length() - 1] = exp(log_negative_1_cumsum[nk.length() - 2]);
      M = as<NumericVector>(rtgamma(1, nk.length() - 1, -1 / log_negative_1_cumsum[nk.length() - 2], pow(N, L), pow(N, U)))[0];
    }else{
      pi[0] = 1;
      M = 0;
    }
    pi.names() = p_names;
    //Rcout << "complete update sampling probability pi" << std::endl;

    //return List::create(Named("Vh") = Vh, Named("nk") = nk, Named("pi") = pi);
    //Rcout << 123 << std::endl;
    //Rcout << p << std::endl;
    if(parameters.containsElementNamed("sd")){
      //Rcout << "update cluster mean" << std::endl;
      for(int i = 0 ; i < y.nrow(); ++i){
        if(nk[i] == 0){
          double var = std::pow(sigma, 2) * lambda;
          double mean = parameters["mu"];

          double sample = rnorm(1, mean, sqrt(var))[0];
          //return List::create(Named("mean") = mean, Named("var") = var, Named("s") = sample);
          y(i,0) = sample;
          //a(i, 0) = mean;
          //a(i, 1) = var;
        }else{

          //Rcout << inv_sigma << std::endl;
          double var = std::pow(sigma, 2) * lambda / (lambda * nk[i] + 1);
          //return List::create(Named("var") = var, Named("parameters") = parameters, Named("inv_sigma") = inv_sigma, Named("nk")=nk);
          LogicalVector cluster_index = (cluster == i);
          double mean = (lambda * colSums(row_matrix(X, cluster_index))[0] + as<double>(parameters["mu"])) / (lambda * nk[i] + 1);

          double sample = rnorm(1, mean, sqrt(var))[0];
          //return List::create(Named("mean") = mean, Named("var") = var, Named("s") = sample);
          y(i,0) = sample;

          //a(i, 0) = mean;
          //a(i, 1) = var;
        }

      }
      //Rcout << "complete update cluster mean" << std::endl;
      //Rcout << 123 << std::endl;
      // dreturn List::create(Named("a") = a,Named("y") = y, Named("nk") = nk, Named("pi") = pi);
    }else{
      //Rcout << y << std::endl;
      //NumericMatrix inv_sigma = solve(Sigma);
      //Rcout << "update cluster mean" << std::endl;
      for(int i = 0 ; i < y.nrow(); ++i){
        //Rcout <<i << " "<< nk[i] << std::endl;
        if(nk[i] == 0){
          //Rcout <<i << " "<< nk[i] << std::endl;
          NumericMatrix var = Sigma;
          NumericVector mean = parameters["mu"];
          NumericMatrix r_sample = wrap(rmvnorm(1, mean, lambda * as<mat>(var)));
          //NumericVector sample = (0, _);
          y(i,_) = r_sample(0, _);
        }else{
          //Rcout <<i << " "<< nk[i] << std::endl;
          //Rcout << inv_sigma << std::endl;
          NumericMatrix var = matrix_mul_scalar(Sigma, lambda / (lambda * nk[i] + 1));
          //NumericMatrix var = solve_pos_def(matrix_add(as<NumericMatrix>(parameters["inv_Sigma"]), matrix_mul_scalar(inv_sigma, nk[i])));
          //Rcout << var << std::endl;
          //var = make_symmetric(var);
          //return List::create(Named("var") = var, Named("parameters") = parameters, Named("inv_sigma") = inv_sigma, Named("nk")=nk);
          LogicalVector cluster_index = (cluster == i);
          //NumericMatrix sums_b_h = NumericMatrix(1, var.nrow(), colSums(row_matrix(X, cluster_index)).begin());
          NumericVector sums_b_h = colSums(row_matrix(X, cluster_index));

          NumericVector mean = (sums_b_h * lambda + as<NumericVector>(parameters["mu"])) / (lambda * nk[i] + 1);


          //NumericMatrix mu_par = NumericMatrix(1, var.nrow(), as<NumericVector>(parameters["mu"]).begin());
          //NumericVector mean = matrix_mul_scalar(Sigma, lambda / (lambda * nk[i] + 1));
          //NumericVector mean = matrix_multiply(matrix_add(matrix_multiply(sums_b_h, inv_sigma), matrix_multiply(mu_par, parameters["inv_Sigma"])), var);
          //NumericVector mean = matrix_multiply(matrix_add(matrix_multiply(sums_b_h, inv_sigma), matrix_multiply(mu_par, parameters["inv_Sigma"])), var);
          //var = solve(solve(tau$parameters$sigma) + nk[h] * solve(sigma))
          //mean = (colSums(X[tau$cluster == h,, drop = FALSE]) %*% solve(sigma) + tau$parameters$mu %*% solve(tau$parameters$sigma)) %*% var
          //return List::create(Named("rows") = colSums(row_matrix(X, cluster_index)), Named("inv_sigma") = inv_sigma, Named("mean") = mean, Named("var") = var, Named("parameters") = parameters);
          //Rcout << mean << var << std::endl;


          NumericMatrix r_sample = wrap(rmvnorm(1, mean, as<mat>(var)));
          //NumericVector sample = (0, _);
          y(i,_) = r_sample(0, _);

          //NumericVector neab = matrix_multiply(matrix_multiply(colSums(row_matrix(X, cluster_index)), inv_sigma) + matrix_multiply(parameters["mu"], parameters["inv_sigma"]), var);
        }

        //NumericVector sample = rmvnorm(1, mean, var);
        //y(i,_) = sample;
      }
      //Rcout << "complete update cluster mean" << std::endl;
    }


    //Rcout << "update centralization" << std::endl;
    if(CDP == true){
      for(int i = 0; i < p; ++i){
        y (_,i) = y (_,i) - sum(y(_,i) * pi);
      }
    }
    //return List::create();
    NumericMatrix samples(N, p);
    for(int i = 0; i < N; ++i){
      samples(i,_) = y(cluster[i], _);
    }

    //Rcout << "complete update centralization" << std::endl;

    tau["pi"] = pi;
    tau["M"] = M;
    tau["y"] = y;
    tau["cluster"] = cluster;
    tau["samples"] = samples;
    tau["lambda"] = lambda;
    parameters["lambda"] = lambda;

    //Rcout << "update Sigma/sigma" << std::endl;

    if(parameters.containsElementNamed("sd")){
      double v = parameters["v"];
      double k = parameters["k"];
      NumericVector X_ = X(_, 0);
      NumericVector samples_ = samples(_, 0);
      NumericVector y_ = y(_, 0);
      tau["sigma"] = sqrt(rinvgamma((N + v + y.length()) / 2, (k*v + innerProduct(X_ - samples_, X_ - samples_) + innerProduct(y_ - as<double>(parameters["mu"]), y_ - as<double>(parameters["mu"])) / lambda)/2));
      parameters["sigma"] = tau["sigma"];
      //parameters["inv_sigma_2"] = 1 / pow(as<double>(tau["sigma"]), 2);
    }else{
      NumericMatrix Psi = parameters["Psi"];
      double d = parameters["d"];
      NumericMatrix X_diff_musi = matrix_add(X, matrix_mul_scalar(samples, -1));
      NumericMatrix B_B_A = matrix_multiply(transpose(X_diff_musi), X_diff_musi);
      //Rcout << B_B_A << std::endl;
      NumericVector mu0 = parameters["mu"];

      NumericMatrix musi_diff_mu0 = wrap(as<arma::mat>(y).each_row() - as<arma::rowvec>(mu0));
      //Rcout << y << std::endl;
      //Rcout << musi_diff_mu0 << std::endl;
      NumericMatrix mu_mu_A = matrix_multiply(transpose(musi_diff_mu0), musi_diff_mu0);
      //Rcout <<  mu_mu_A << std::endl;
      mu_mu_A = matrix_mul_scalar(mu_mu_A, 1 / lambda);
      //Rcout <<  mu_mu_A << std::endl;
      NumericMatrix Iwish_para = matrix_add(matrix_add(Psi, B_B_A), mu_mu_A);
      //Rcout << Iwish_para << std::endl;
      //Rcout << d + N + y.nrow() << std::endl;
      //Rcout << matrix_mul_scalar(Iwish_para, 1 / (d + N + y.nrow() - 4)) << std::endl;
      NumericMatrix covariance = wrap(riwishArma(d + N + y.nrow(), as<arma::mat>(Iwish_para)));
      tau["Sigma"] = covariance;
      parameters["Sigma"] = covariance;
      //parameters["inv_Sigma"] = solve_pos_def(covariance);
    }
    //Rcout << "complete update Sigma/sigma" << std::endl;
    tau["parameters"] = parameters;
    return tau;
  }
  return tau;
}

// [[Rcpp::export]]
List resample_tau(List tau){
  IntegerVector cluster = tau["cluster"];
  NumericVector pi = tau["pi"];
  NumericMatrix y = tau["y"];
  NumericMatrix samples = tau["samples"];
  for(int i = 0; i < cluster.length(); ++i){

    //Rcout << seqC(0, pi.length()-1) << std::endl;
    int c = sample(seqC(0, pi.length()-1), 1, true, pi)[0];
    //Rcout << i << " " << cluster.length() << "   " << c << std::endl;
    cluster[i] = c;
    samples(i, _) = y(cluster[i], _);
  }
  //tau["cluster"] = cluster;
  //tau["samples"] = samples;

  return List::create(Named("cluster") = cluster, Named("samples") = samples);
}


// [[Rcpp::export]]
List resample_tau_prob(List tau, double correct_prob){
  IntegerVector cluster = tau["cluster"];
  NumericVector pi = tau["pi"];
  NumericMatrix y = tau["y"];
  NumericMatrix samples = tau["samples"];
  for(int i = 0; i < cluster.length(); ++i){
    if(pi[cluster[i]] < correct_prob){
      int c = sample(seqC(0, pi.length()-1), 1, true, pi)[0];
      //Rcout << i << " " << cluster.length() << "   " << c << std::endl;
      cluster[i] = c;
      samples(i, _) = y(cluster[i], _);
    }
  }
  //tau["cluster"] = cluster;
  //tau["samples"] = samples;

  return List::create(Named("cluster") = cluster, Named("samples") = samples);
}



// [[Rcpp::export]]
NumericMatrix predict_tau(List tau, long N = 1){
  IntegerVector nk = table(as<IntegerVector>(tau["cluster"]));
  CharacterVector cluster_name = nk.names();
  List parameters = tau["parameters"];
  NumericMatrix center = tau["y"];
  double n = as<NumericMatrix>(tau["samples"]).nrow();

  NumericMatrix predicted_value(N, as<long>(parameters["p"]));
  double M = tau["M"];
  for(long i = 0; i < N; ++i){
    //Rcout << i << ": " << N << std::endl;
    NumericVector sample_vec;
    if(runif(1)[0] <= (M / (M + n))){
      //Rcout << 455 << std::endl;
      if(parameters.containsElementNamed("sd")){
        sample_vec = R::rnorm(as<double>(parameters["mu"]), sqrt(as<double>(tau["lambda"])) * as<double>(tau["sigma"]));
      }else{
        sample_vec = rmvnorm(1, as<vec>(parameters["mu"]), as<double>(tau["lambda"]) * as<mat>(tau["Sigma"]));
      }
    }else{
      //Rcout << 1 << std::endl;
      NumericVector prob = as<NumericVector>(nk) / (as<double>(tau["M"]) + n);

      //Rcout << 12 << std::endl;
      std::string s = as<std::string>(sample(cluster_name, 1, true, prob)[0]);

      //Rcout << 123 << std::endl;
      sample_vec = center(std::stoi(s), _);
      //Rcout << sample_vec << std::endl;
    }
    predicted_value(i, _) = sample_vec;
  }

  return predicted_value;
}

// Proposal draw matching the truncated stick-breaking predictive: sample one
// atom with stick weights pi over all H atoms (occupied or not). This is
// exactly the mixture that predict_probability_log (Table 1) evaluates, so
// using it as the proposal keeps the MH ratio in sequential imputation exact.
inline NumericMatrix predict_tau_stick(List tau, long N = 1){
  NumericVector pi = tau["pi"];
  NumericMatrix y = tau["y"];
  NumericMatrix predicted_value(N, y.ncol());
  for(long i = 0; i < N; ++i){
    int c = sample(seqC(0, pi.length() - 1), 1, true, pi)[0];
    predicted_value(i, _) = y(c, _);
  }
  return predicted_value;
}

// [[Rcpp::export]]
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



// [[Rcpp::export]]
NumericVector normal_probability_tau(List tau, NumericVector y, double sigma){
  NumericVector mu = as<NumericVector>(tau["y"]);
  NumericVector pi = as<NumericVector>(tau["pi"]);
  NumericVector prob(y.length());
  for(int i = 0; i < pi.length(); ++i){
    //sRcout << as<NumericVector>(y + mu[i] << std::endl;
    prob = prob + pi[i] * Rcpp::dnorm(y, mu[i], sigma);
  }
  return prob;
}


// [[Rcpp::export]]
NumericVector normal_loglik_tau(List tau, NumericVector y, double sigma) {
  NumericVector mu = as<NumericVector>(tau["y"]);   // means
  NumericVector pi = as<NumericVector>(tau["pi"]);  // mixture weights
  int n = y.size();
  int K = pi.size();

  NumericVector loglik(n); // log density for each y[i]

  for (int i = 0; i < n; ++i) {
    // store log(pi_k) + log φ(y[i] | mu[k], sigma^2)
    NumericVector log_terms(K);
    for (int k = 0; k < K; ++k) {
      log_terms[k] = std::log(pi[k]) + R::dnorm(y[i], mu[k], sigma, true);
    }
    // log-sum-exp trick
    double m = max(log_terms);
    double sum_exp = 0.0;
    for (int k = 0; k < K; ++k) {
      sum_exp += std::exp(log_terms[k] - m);
    }
    loglik[i] = m + std::log(sum_exp);
  }

  return loglik; // vector of log-densities
}




// [[Rcpp::export]]
double normal_loglik_tau_scalar(List tau, double y, double sigma) {
  NumericMatrix ymat = tau["y"];   // K x 1
  NumericVector pi   = tau["pi"];  // length K
  int K = pi.size();

  NumericVector log_terms(K);
  for(int k = 0; k < K; ++k){
    if(pi[k] <= 0.0){
      log_terms[k] = R_NegInf;
    } else {
      log_terms[k] = std::log(pi[k]) + R::dnorm(y, ymat(k,0), sigma, true);
    }
  }

  double m = max(log_terms);
  if(!R_finite(m)) return m; // all -Inf case
  double sum_exp = 0.0;
  for(int k = 0; k < K; ++k){
    if(R_finite(log_terms[k])) sum_exp += std::exp(log_terms[k] - m);
  }
  return m + std::log(sum_exp);
}


// Unit-test hooks: expose the cluster-assignment softmax probabilities so the
// rewritten hot loop can be verified from R against dnorm/dmvnorm.
// [[Rcpp::export]]
NumericMatrix test_dp_assign_prob_uni(NumericVector x, NumericVector atoms, NumericVector pi, double sigma){
  const int H = atoms.length();
  const int n = x.length();
  NumericMatrix P(n, H);
  std::vector<double> logpi(H), logd(H);
  for(int j = 0; j < H; ++j) logpi[j] = std::log(pi[j]);
  const double inv2s2 = 1.0/(2.0*sigma*sigma);
  for(int i = 0; i < n; ++i){
    double mx = -INFINITY;
    for(int j = 0; j < H; ++j){
      double dd = x[i] - atoms[j];
      logd[j] = logpi[j] - dd*dd*inv2s2;
      if(logd[j] > mx) mx = logd[j];
    }
    double sm = 0.;
    for(int j = 0; j < H; ++j){ P(i,j) = std::exp(logd[j] - mx); sm += P(i,j); }
    for(int j = 0; j < H; ++j) P(i,j) /= sm;
  }
  return P;
}

// [[Rcpp::export]]
NumericMatrix test_dp_assign_prob_mv(NumericMatrix X, NumericMatrix atoms, NumericVector pi, NumericMatrix Sigma){
  const int H = atoms.nrow();
  const int n = X.nrow();
  const int d = atoms.ncol();
  NumericMatrix P(n, H);
  arma::mat Sinv = arma::inv_sympd(as<arma::mat>(Sigma));
  arma::mat A = as<arma::mat>(atoms);
  std::vector<double> logpi(H), logd(H);
  for(int j = 0; j < H; ++j) logpi[j] = std::log(pi[j]);
  arma::rowvec xr(d), dif(d);
  for(int i = 0; i < n; ++i){
    for(int c = 0; c < d; ++c) xr(c) = X(i, c);
    double mx = -INFINITY;
    for(int j = 0; j < H; ++j){
      dif = xr - A.row(j);
      logd[j] = logpi[j] - 0.5*arma::as_scalar(dif * Sinv * dif.t());
      if(logd[j] > mx) mx = logd[j];
    }
    double sm = 0.;
    for(int j = 0; j < H; ++j){ P(i,j) = std::exp(logd[j] - mx); sm += P(i,j); }
    for(int j = 0; j < H; ++j) P(i,j) /= sm;
  }
  return P;
}


#endif
