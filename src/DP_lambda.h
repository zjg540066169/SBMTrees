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

/*
 *  Exact update of the centred DP block.
 *
 *  Hidden atoms eta_t[h] iid N_p(0, lambda * Sigma), h = 1..H; weights w from sticks V; c = sum_h w_h eta_t[h];
 *  centred atoms eta[h] = eta_t[h] - c (so sum_h w_h eta[h] = 0);  x_i | B_i = h ~ N_p(eta[h], Sigma).
 *  For the residual block p = 1 and Sigma = sigma^2; for the random-effects block x_i = b_i and Sigma is q x q.
 *  With u_i = e_{B_i} - w (rows of U):  X = U eta_t + E, rows of E iid N_p(0, Sigma), so
 *     X | B, w, lambda, Sigma ~ MatrixNormal(0, C, Sigma),  C = I + lambda U U',
 *     eta_t | rest ~ MatrixNormal(A^{-1} U'X, A^{-1}, Sigma),  A = I/lambda + U'U,
 *     U'U = diag(n) - n w' - w n' + N w w',   U'X = S - w (1'X),   S[h,] = sum of the rows of X allocated to h.
 *  Sweep:
 *     1 allocations | centred atoms, w, Sigma
 *     2 sticks, one at a time: proposal V_h' ~ Beta(1 + n_h, M + n_{>h}); accepted with the ratio of
 *       p(X | B, w, lambda, Sigma), i.e. with the hidden atoms integrated out
 *     3 M | V
 *     4 eta_t | rest (joint draw)       5 c and centred atoms
 *     6 lambda | eta_t, Sigma           7 Sigma | rest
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

/*
 *  SAMS split-merge move (Dahl 2003) on (B, V) | M, lambda, Sigma, hidden atoms integrated out.
 *  Target: p(B, V | M) p(X | B, w(V), lambda, Sigma) = p(B | M) q(V | B, M) L(B, w), with L from cdp_loglik.
 *  Anchors: ordered pair (i, j), i != j, uniform. B_i == B_j = c: split; S_i keeps label c, S_j goes to an empty label e.
 *  B_i != B_j: merge into label c = B_i (label B_j becomes empty). Members other than i, j are allocated sequentially in a
 *  uniformly random order with probability prop. to (subcluster size) x (conjugate Gaussian predictive that ignores the
 *  centring); the merge evaluates the probability of the actual allocation under the same rule.
 *  Weights (option wmode):  0  all sticks refreshed from q(V | B', M);  1  only the sticks h in [min(c,e), max(c,e)]
 *  (the only ones whose conditional changes) are refreshed;  2  all w_h except w_c, w_e kept, w_c + w_e = T kept and the
 *  share of c redrawn (split: u ~ Beta(1 + n'_c, 1 + n'_e); merge: u ~ Beta(1 + n'_c, 1)).
 *  Label of the new cluster on a split (option labmode):  0  uniform over the empty labels;  1  prop. to the label-dependent
 *  part of the target ratio (p(B'|M) for wmode 0/1, the w-space prior and allocation factors for wmode 2).
 *  The derivation of the acceptance ratios is in sams/derivation_sams.md.
 */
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

// DIAGNOSTIC (outside the SAMS assignment): random-walk MH on log M with all sticks refreshed, V' ~ q(. | B, M'), B fixed.
// Target p(M, V | B, lambda, Sigma, X); with p(B, V | M) = p(B | M) q(V | B, M) and p(M) prop. to 1/M on [Mlo, Mhi]
// (uniform in log M) the ratio is p(B | M') L(B, w') / (p(B | M) L(B, w)); proposals outside [Mlo, Mhi] are rejected.
inline void cdp_sams_mmove(const cdp_ss& ss, arma::vec& V, arma::vec& w, double& ll_cur, double& M, double Mlo, double Mhi, double step,
                           const cdp_sams_ctx* cx, arma::mat* Qcur, double& nacc, double* la_out = nullptr, double* M2_out = nullptr, arma::vec* V2_out = nullptr){
  const int H = w.n_elem;
  const double lM2 = std::log(M) + step * R::norm_rand(), M2 = std::exp(lM2);
  arma::vec V2 = V; cdp_sams_refreshV(V2, ss.nh, M2, 0, H - 2); arma::vec w2 = cdp_weights(V2);
  bool ok = (M2 >= Mlo && M2 <= Mhi); for(int h = 0; h < H; ++h) if(!(w2(h) > 0.0)) ok = false;
  arma::mat Q2; const double ll2 = ok ? cdp_loglik_fast(w2, ss, cx, &Q2) : -INFINITY;
  const double la = ok ? (cdp_logpB(ss.nh, M2) + (H - 1) * lM2 - cdp_logpB(ss.nh, M) - (H - 1) * std::log(M) + ll2 - ll_cur) : -INFINITY;
  if(la_out){ *la_out = la; *M2_out = M2; *V2_out = V2; }
  if(std::isfinite(la) && std::log(R::unif_rand()) < la){ M = M2; V = V2; w = w2; ll_cur = ll2; if(Qcur) *Qcur = Q2; nacc += 1.0; }
}

inline bool cdp_sticks_from_w(const arma::vec& w, arma::vec& V);
// one SAMS attempt; updates cluster, ss, V, w and ll_cur (= cdp_loglik_fast(w, ss)) on acceptance.
// speed: (i) with wmode 2 a proposal whose sticks V' = w' / (suffix sums of w') leave (0, 1 - 1e-12] is rejected, as in the other
// moves that compute sticks from weights (0m, label transpositions, Mnc), so states outside the sampler's stick range are never
// created; (ii) on a merge (production path: member lists, no recorder) the uniforms of the random order are drawn at the same
// point, but the member list is built and permuted only when the early rejection does not decide (same order, same decisions);
// (iii) size and sum of the new subcluster of a split come from the allocation (same additions in the same order).
inline void cdp_sams_attempt(const arma::mat& Xm, Rcpp::IntegerVector& cluster, cdp_ss& ss, arma::vec& V, arma::vec& w, double& ll_cur,
                             double M, int wmode, int labmode, cdp_sams_diag& dg, cdp_sams_rec* rec = nullptr, int anchor = 0,
                             const cdp_sams_tab* tb = nullptr, const cdp_sams_ctx* cx = nullptr, arma::mat* Qcur = nullptr,
                             std::vector<std::vector<long>>* memb = nullptr){   // memb: optional member lists per label (kept up to date)
  const bool sig = (cx && cx->sig);         // sig: Sigma integrated out; Qcur must hold Q of the current state
  int* cl = cluster.begin();
  const long N = Xm.n_rows; const int H = w.n_elem;
  if(N < 2 || H < 2) return;
  // Anchors. anchor 0: uniform ordered pair of observations (Dahl 2003). anchor 1: cluster-based (prob 1/2 an ordered pair of
  // occupied clusters, one member of each; prob 1/2 a cluster of size >= 2 and an ordered pair of its members). anchor 2: the
  // 50/50 mixture of 0 and 1. For anchor 1, 2 the pair probability depends on the state and enters the ratio through la.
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
    auto pick = [&](int lab, long skip){ // uniform member of cluster lab, excluding observation skip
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
  // log P(i, j | state) for a state with Kx occupied clusters, K2x of size >= 2; same = anchors in one cluster of size na,
  // otherwise in two clusters of sizes na, nb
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
  cdp_ss ss2 = ss; arma::vec V2 = V, w2 = w; arma::mat Q2;
  std::vector<double> lw;
  if(split){
    dg.sp += 1.0;
    arma::rowvec Se;
    lq = cdp_sams_alloc(Xm, i, j, mem, side, sig ? cdp_sams_alloc_sinv(*cx, *Qcur, (double)N) : ss.Sinv, ss.lambda, true, tb, &me, &Se);
    mc = ss.nh(c) - me;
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
    ss2.nh(c) = mc; ss2.nh(e) = me; ss2.S.row(e) = Se; ss2.S.row(c) = ss.S.row(c) - Se;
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
    ll2 = ok ? cdp_loglik_fast(w2, ss2, cx, &Q2) : -INFINITY;
    if(anchor != 0) la = lPair(false, Kc + 1.0, K2c - (ss.nh(c) > 1.0) + (mc > 1.0) + (me > 1.0), mc, me) - lPair(true, Kc, K2c, ss.nh(c), 0.0);
    lalpha = ll2 - ll_cur - lq + llab + lt + la;
    if(!std::isfinite(llab) || (wmode == 2 && !(u > 0.0 && u < 1.0))) lalpha = -INFINITY;
    if(rec){ rec->ll2 = ll2; }
  }else{
    dg.mp += 1.0;
    e = cj;
    if(!lazy) merge_mem();
    mc = ss.nh(c); me = ss.nh(e); const double m = mc + me;
    ss2.nh(c) = m; ss2.nh(e) = 0.0; ss2.S.row(c) = ss.S.row(c) + ss.S.row(e); ss2.S.row(e).zeros();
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
    ll2 = ok ? cdp_loglik_fast(w2, ss2, cx, &Q2) : -INFINITY;
    if(anchor != 0) la = lPair(true, Kc - 1.0, K2c - (mc > 1.0) - (me > 1.0) + 1.0, m, 0.0) - lPair(false, Kc, K2c, mc, me);
    // final (change of implementation only): the reverse-split allocation log probability lq is <= 0, so
    // lalpha = bound + lq <= bound. The uniform is drawn first and the merge is rejected without computing lq when
    // log U >= bound: the same accept/reject decision for the same U, hence the same kernel (pairw and rgsm use the same device).
    const bool bad = (!std::isfinite(llab) || (wmode == 2 && !(u > 0.0 && u < 1.0 && w(c) / (w(c) + w(e)) < 1.0)));   // reverse density 0
    const double bound = ll2 - ll_cur + llab + lt + la;
    if(bad || !std::isfinite(bound)){ lalpha = -INFINITY; lq = NAN; }
    else{
      if(!rec){ lu_pre = std::log(R::unif_rand()); have_lu = true; }
      if(have_lu && lu_pre >= bound){ lalpha = -INFINITY; lq = NAN; dg.mx += 1.0; }
      else{   // reverse-split allocation probability (no random numbers); with sig its scale comes from the proposed (merged) state
        if(lazy) merge_mem();
        lq = cdp_sams_alloc(Xm, i, j, mem, side, sig ? cdp_sams_alloc_sinv(*cx, Q2, (double)N) : ss.Sinv, ss.lambda, false, tb);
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
    ll_cur = ll2; ss = ss2; V = V2; w = w2; if(Qcur) *Qcur = Q2;
  }
}
// CDP settings: the named list parameters$cdp of the CDP state (set by the model constructors from the cdp_control argument of
// the R functions); a missing element means the default. No R options are read.
inline double cdp_opt(const Rcpp::List& ctl, const char* nm, double def){
  if(ctl.size() == 0 || !ctl.containsElementNamed(nm)) return def;
  SEXP v = ctl[nm]; if(Rf_isNull(v)) return def; return Rcpp::as<double>(v);
}

// same as cdp_loglik, returns false instead of throwing when A is numerically not positive definite
inline bool cdp_loglik_safe(const arma::vec& w, const cdp_ss& ss, double& out){
  arma::mat A = arma::diagmat(ss.nh) - ss.nh * w.t() - w * ss.nh.t() + ss.N * (w * w.t());
  A.diag() += 1.0 / ss.lambda;
  arma::mat R;
  if(!arma::chol(R, A)) return false;
  arma::mat Uw = ss.S - w * ss.sx;
  arma::mat Z = arma::solve(arma::trimatl(R.t()), Uw);
  out = -0.5 * ss.p * 2.0 * arma::sum(arma::log(R.diag())) + 0.5 * arma::trace(ss.Sinv * (Z.t() * Z));
  return std::isfinite(out);
}

// - sum_{h=2}^{H-1} log r_h,  r_h = sum_{l >= h} w_l (suffix sums, 1-indexed)
inline double cdp_logpw_core(const arma::vec& w){
  const int H = w.n_elem; double r = w(H - 1), s = 0.0;
  for(int h = H - 2; h >= 1; --h){ r += w(h); s += std::log(r); }
  return -s;
}
// log p(w | M) in coordinates (w_1, ..., w_{H-1}), up to a constant (SPEC identity iii)
inline double cdp_logpw_M(const arma::vec& w, double M){
  const int H = w.n_elem; if(H < 2) return 0.0;
  return (H - 1) * std::log(M) + (M - 1.0) * std::log(w(H - 1)) + cdp_logpw_core(w);
}
// log int_lo^hi M^{k-1} exp(-s M) dM  (s > 0)
inline double cdp_logIgam(double s, double k, double lo, double hi){
  const double lg = R::lgammafn(k) - k * std::log(s);
  const double xl = s * lo, xh = s * hi;
  double ld;
  if(xl > k){ const double qa = R::pgamma(xl, k, 1.0, 0, 1), qb = R::pgamma(xh, k, 1.0, 0, 1); ld = qa + std::log1p(-std::exp(qb - qa)); }
  else      { const double pa = R::pgamma(xl, k, 1.0, 1, 1), pb = R::pgamma(xh, k, 1.0, 1, 1); ld = pb + std::log1p(-std::exp(pa - pb)); }
  return lg + ld;
}
// log p(w) = log int p(M) p(w | M) dM, p(M) propto 1/M on [lo, hi], up to a constant
inline double cdp_logpw_marg(const arma::vec& w, double lo, double hi){
  const int H = w.n_elem; if(H < 2) return 0.0;
  const double lwH = std::log(w(H - 1));
  return cdp_logpw_core(w) - lwH + cdp_logIgam(-lwH, H - 1.0, lo, hi);
}
// sticks from weights by suffix sums; false if some V_h, h < H, is outside (0, 1 - 1e-12]
inline bool cdp_sticks_from_w(const arma::vec& w, arma::vec& V){
  const int H = w.n_elem; V.set_size(H); V(H - 1) = 1.0; double r = w(H - 1);
  for(int h = H - 2; h >= 0; --h){ r += w(h); const double v = w(h) / r; if(!(v > 0.0) || v > 1.0 - 1e-12) return false; V(h) = v; }
  return true;
}
// quantile map of one stick: V ~ Beta(a, b) -> V' ~ Beta(a, b2) with F_{a,b2}(V') = F_{a,b}(V); closed form when a = 1
inline double cdp_stick_qmap(double v, double a, double b, double b2){
  if(a == 1.0) return -std::expm1((b / b2) * std::log1p(-v));
  double lu = R::pbeta(v, a, b, 1, 1);
  if(lu > -M_LN2){ lu = R::pbeta(v, a, b, 0, 1); return R::qbeta(lu, a, b2, 0, 1); }
  return R::qbeta(lu, a, b2, 1, 1);
}
// log acceptance ratio of the joint (M, V) move, without the likelihood term (see derivation note):
//   sum_h log(M'/M) + sum_{h in set} [lbeta(1+n_h, M'+t_h) - lbeta(1+n_h, M+t_h)] + sum_{h not in set} (M'-M) log(1-V_h)
inline double cdp_Mnc_prior_lr(const arma::vec& V, const arma::vec& nh, const arma::vec& tl, const std::vector<char>& inset, double M, double Mp){
  const int H = V.n_elem; double lr = 0.0;
  for(int h = 0; h < H - 1; ++h){
    lr += std::log(Mp) - std::log(M);
    if(inset[h]) lr += R::lbeta(1.0 + nh(h), Mp + tl(h)) - R::lbeta(1.0 + nh(h), M + tl(h));
    else lr += (Mp - M) * std::log1p(-V(h));
  }
  return lr;
}
// collapsed log lambda target on eta = log lambda: -(a + pH/2) eta - b exp(-eta) + cdp_loglik(w; lambda = exp(eta))
inline double cdp_lam_logtarget(double eta, const arma::vec& w, cdp_ss& ss, double a, double b){
  const double keep = ss.lambda; ss.lambda = std::exp(eta); double ll;
  const bool ok = cdp_loglik_safe(w, ss, ll); ss.lambda = keep;
  if(!ok) return -INFINITY;
  return -(a + 0.5 * ss.p * w.n_elem) * eta - b * std::exp(-eta) + ll;
}

#include <chrono>
#include <map>

/*
 *  ===== final: combined exact moves for the centred DP block (agent "final") =====
 *  Every move below is off unless its R option is set; with all options unset update_DP_normal_exact is the original
 *  update draw for draw. Derivations: final/DERIVATION.md. One sweep, in order:
 *    0s cdp.smix = k      k variance-preserving scale proposals (Sigma -> s^2 Sigma, hidden atoms -> r eta~, lambda -> lambda r^2/s^2),
 *                         allocations B summed out given the hidden atoms; log s ~ N(0, cdp.smix_sd^2) (default 0.15)
 *    0m cdp.mmix = k      k random-walk proposals on log M (sd cdp.mmix_sd, default 0.7) with the sticks non-centred on the prior,
 *                         u_h = (1 - V_h)^M fixed, B summed out given the hidden atoms
 *                         (0s and 0m are exact because step 1 then redraws B from its full conditional)
 *    1  allocations (original; from the kernel cache of 0s/0m when either is on: same probabilities)
 *    1b cdp.sams = k      SAMS split-merge attempts (agent sams, src_v6; cdp.sams.w / .lab / .anchor / .sig; merges rejected early
 *                         when the bound already rejects: same decision)
 *    A  cdp.perm_adj / cdp.perm_rnd   label transpositions (agent labelM)
 *    2  sticks (original; cdp.fast = 1 evaluates the same ratio with the O(H) likelihood)
 *    3  M | V (original)
 *    B  cdp.Mnc = k       joint (M, V) moves, B fixed (agent labelM; cdp.Mnc_type / _set / _sd)
 *    C  cdp.lam = k       slice updates of log lambda, atoms integrated (agent labelM; cdp.lam_w);
 *       cdp.sig = 1       Sigma | B, w, lambda, X, atoms integrated (agent labelM)
 *    4-7 original.
 *  cdp.inner = r: r sweeps per call, SAMS attempts only in the last one; diag_ counters summed over the r sweeps.
 *  cdp.timing = 1 (diagnostic): wall time of the blocks in diag_t1..diag_t9 (microseconds).
 *  cdp.skip (testing only): bit mask 1 skip step 1 (and 0s, 0m), 2 skip step 2, 4 skip step 3 (and B), 8 skip step 6,
 *  16 skip step 7; cdp.sams.only = 1 is the same as cdp.skip = 7.
 */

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
inline double cdp_lam_logtarget_f(double eta, const arma::vec& w, cdp_ss& ss, double a, double b){
  const double keep = ss.lambda; ss.lambda = std::exp(eta); double ll;
  const bool ok = cdp_loglik_fsafe(w, ss, ll); ss.lambda = keep;
  if(!ok) return -INFINITY;
  return -(a + 0.5 * ss.p * w.n_elem) * eta - b * std::exp(-eta) + ll;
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
inline bool cdp_smix_map(const arma::mat& Yt, const arma::vec& w, const arma::mat& Sigma, double lambda, double ls, arma::mat& Yt2, arma::mat& Sig2, double& lam2){
  const double s2 = std::exp(2.0 * ls);
  const arma::mat eta0 = Yt.each_row() - w.t() * Yt;
  const double S = arma::accu(w.t() * (eta0 % eta0));
  if(!(S > 0.0)) return false;
  const double r2 = 1.0 + (1.0 - s2) * arma::trace(Sigma) / S;
  if(!(r2 > 0.0)) return false;
  lam2 = lambda * r2 / s2; Sig2 = s2 * Sigma; Yt2 = std::sqrt(r2) * Yt;
  return true;
}
// speed (batched mmix): pattern of a proposal with log-M step t from a state with log M = lM, for every possible set of accepted
// earlier proposals of the batch (their steps add a value in [smin, smax] to log M): 1 = in range and stick map defined in every
// case (the sequential loop draws a uniform), 0 = out of range in every case or map undefined in every case (no uniform), -1 = not
// the same in every case. gmin = min_h log(1 - V_h), vmin = min_h V_h (h < H). The map from that state, composed with the maps
// of the accepted proposals, is V'_h = 1 - (1 - V_h)^(M / M') because u_h = (1 - V_h)^M is kept; it is defined iff
// (M / M') log(1 - V_h) >= log(1e-12) for all h (V'_h > 1 - 1e-12 otherwise) and V'_h > 0 (true for vmin >= 1e-290, M / M' >= Mlo / Mhi).
// Margins of 1e-9 (relative) cover the rounding of the sequential updates.
inline int cdp_mmix_pattern(double lM, double t, double smin, double smax, double lMlo, double lMhi, double gmin, double vmin){
  const double eps = 1e-9, L12 = std::log(1e-12), lo = lM + smin + t, hi = lM + smax + t;
  if(hi < lMlo - eps || lo > lMhi + eps) return 0;
  if(!(lo >= lMlo + eps && hi <= lMhi - eps)) return -1;
  if(!(vmin >= 1e-290)) return -1;
  const double rmax = std::exp(lM - lo), rmin = std::exp(lM - hi);
  if(rmax * gmin >= L12 * (1.0 - eps)) return 1;
  if(rmin * gmin < L12 * (1.0 + eps)) return 0;
  return -1;
}
// mmix: sticks non-centred on the prior, u_h = (1 - V_h)^M fixed: V'_h = 1 - (1 - V_h)^(M / M'); false outside (0, 1 - 1e-12]
inline bool cdp_mmix_map(const arma::vec& V, double M, double Mp, arma::vec& Vp){
  const int H = V.n_elem; Vp.set_size(H); Vp(H - 1) = 1.0; const double ratio = M / Mp;
  for(int h = 0; h < H - 1; ++h){ const double v = -std::expm1(ratio * std::log1p(-V(h))); if(!(v > 0.0) || v > 1.0 - 1e-12) return false; Vp(h) = v; }
  return true;
}

// all CDP settings, read once per call of update_DP_normal_exact from the CDP state; same defaults as before
struct cdp_opts { double sams = 0, sams_w = 2, sams_lab = 1, sams_anchor = 2, sams_sig = 0, padj = 0, prnd = 0, Mnc = 0, lam = 0, sig = 0,
  mmix = 0, smix = 0, fast = 0, skip = 0, sams_only = 0, timing = 0, smix_sd = 0.15, mmix_sd = 0.7, Mnc_type = 1, Mnc_set = 0, Mnc_sd = 0.5,
  lam_w = 1.0, inner = 1; };
inline cdp_opts cdp_read_opts(const Rcpp::List& parameters){
  Rcpp::List g; if(parameters.containsElementNamed("cdp") && !Rf_isNull(parameters["cdp"])) g = Rcpp::List(parameters["cdp"]);
  cdp_opts o;
  o.sams = cdp_opt(g, "sams", 0); o.sams_w = cdp_opt(g, "sams_w", 2); o.sams_lab = cdp_opt(g, "sams_lab", 1);
  o.sams_anchor = cdp_opt(g, "sams_anchor", 2); o.sams_sig = cdp_opt(g, "sams_sig", 0);
  o.padj = cdp_opt(g, "perm_adj", 0); o.prnd = cdp_opt(g, "perm_rnd", 0); o.Mnc = cdp_opt(g, "Mnc", 0); o.lam = cdp_opt(g, "lam", 0);
  o.sig = cdp_opt(g, "sig", 0); o.mmix = cdp_opt(g, "mmix", 0); o.smix = cdp_opt(g, "smix", 0); o.fast = cdp_opt(g, "fast", 0);
  o.skip = cdp_opt(g, "skip", 0); o.sams_only = cdp_opt(g, "sams_only", 0); o.timing = cdp_opt(g, "timing", 0);
  o.smix_sd = cdp_opt(g, "smix_sd", 0.15); o.mmix_sd = cdp_opt(g, "mmix_sd", 0.7);
  o.Mnc_type = cdp_opt(g, "Mnc_type", 1); o.Mnc_set = cdp_opt(g, "Mnc_set", 0); o.Mnc_sd = cdp_opt(g, "Mnc_sd", 0.5);
  o.lam_w = cdp_opt(g, "lam_w", 1.0); o.inner = cdp_opt(g, "inner", 1);
  return o;
}
// speed: the two N x H kernel caches are kept for the whole call (no reallocation per sweep)
struct cdp_work { cdp_kern kern, k2; double mm_n = 0.0, mm_acc = 0.0; };   // mm_*: mmix proposals / acceptances in this call (batch size only)

inline Rcpp::List update_DP_normal_exact_core(Rcpp::NumericMatrix X, Rcpp::List tau, double L, double U, bool allow_sams,
                                              const cdp_opts* opt = nullptr, cdp_work* wk = nullptr){
  using namespace Rcpp;
  cdp_opts o_loc; if(!opt){ o_loc = cdp_read_opts(Rcpp::List(tau["parameters"])); opt = &o_loc; }
  const cdp_opts& O = *opt;
  cdp_work w_loc; cdp_work& WK = wk ? *wk : w_loc;
  // SAMS (agent sams, src_v6)
  const int sams_n = allow_sams ? (int)O.sams : 0;
  const int sams_w = (int)O.sams_w;
  const int sams_lab = (int)O.sams_lab;
  const int sams_anchor = (int)O.sams_anchor;
  const int sams_sig = (int)O.sams_sig;
  // labelM
  const int o_padj = (int)O.padj, o_prnd = (int)O.prnd;
  const int o_Mnc = (int)O.Mnc;
  const int o_lam = (int)O.lam;
  // binary outcome: the residual scale sigma is fixed at 1 by the model (bmtrees.h sets tau["sigma_fixed"] = binary before the
  // residual update). Then neither the scale move 0s (Sigma, atoms and lambda moved together) nor the collapsed Sigma draw of
  // block C may run: the caller resets sigma to 1 afterwards, which would leave the atoms inconsistent with sigma.
  const bool sigma_fixed = tau.containsElementNamed("sigma_fixed") && Rcpp::as<bool>(tau["sigma_fixed"]);
  const bool o_sig = sigma_fixed ? false : (O.sig != 0);
  // final
  const int o_mmix = (int)O.mmix;
  const int o_smix = sigma_fixed ? 0 : (int)O.smix;   // binary: no scale move (see sigma_fixed above)
  const bool o_fast = O.fast != 0;
  int o_skip = (int)O.skip;
  if(O.sams_only != 0) o_skip |= 7;
  const bool o_tim = O.timing != 0;         // diagnostic: per-block wall time (microseconds) in diag_t1..diag_t9
  std::vector<double> tims; auto tclk = std::chrono::steady_clock::now();
  auto tim_mark = [&](){ auto t = std::chrono::steady_clock::now(); tims.push_back(std::chrono::duration<double, std::micro>(t - tclk).count()); tclk = t; };
  const bool any_new = (o_tim || sams_n > 0 || o_padj > 0 || o_prnd > 0 || o_Mnc > 0 || o_lam > 0 || o_sig || o_mmix > 0 || o_smix > 0 || o_skip != 0);

  List parameters = tau["parameters"];
  const bool uni = parameters.containsElementNamed("sd");
  const long N = X.nrow();
  const int p = as<int>(parameters["p"]);
  double M = tau["M"];
  double lambda = tau["lambda"];
  double sigma = 1.0;
  arma::mat Sigma(p, p, arma::fill::zeros);
  if(uni){ sigma = tau["sigma"]; Sigma(0, 0) = sigma * sigma; }
  else Sigma = as<arma::mat>(as<NumericMatrix>(tau["Sigma"]));
  if(uni){ if(as<double>(parameters["mu"]) != 0.0) stop("exact CDP update requires mu = 0"); }
  else { NumericVector mu0 = parameters["mu"]; for(int j = 0; j < mu0.length(); ++j) if(mu0[j] != 0.0) stop("exact CDP update requires mu = 0"); }

  IntegerVector cluster = tau["cluster"];
  int* clp = cluster.begin();
  NumericVector pi_r = tau["pi"];
  NumericMatrix y_r = tau["y"];
  const int H = y_r.nrow();
  CharacterVector p_names = rownames(y_r);
  arma::mat Xm = as<arma::mat>(X);
  arma::mat Yt = tau.containsElementNamed("y_raw") ? as<arma::mat>(as<NumericMatrix>(tau["y_raw"])) : as<arma::mat>(y_r);
  arma::vec w = as<arma::vec>(pi_r);
  arma::vec V(H);
  if(tau.containsElementNamed("V")) V = as<arma::vec>(as<NumericVector>(tau["V"]));
  else { double rem = 1.0; for(int h = 0; h < H - 1; ++h){ double v = (rem > 0.0) ? w(h) / rem : 0.5; if(v > 1.0 - 1e-12) v = 1.0 - 1e-12; if(v < 1e-300) v = 1e-300; V(h) = v; rem -= w(h); } V(H - 1) = 1.0; w = cdp_weights(V); }

  arma::mat Sinv = arma::inv_sympd(Sigma);
  const double Mlo = std::pow((double)N, L), Mhi = std::pow((double)N, U);
  double d_mm_acc = 0, d_mm_dl = 0, d_pacc = 0, d_pprop = 0, d_Macc = 0, d_Mprop = 0, d_lnev = 0, d_sm_acc = 0, d_sm_dl = 0;

  if(o_tim) tim_mark();
  // 0s. variance-preserving scale move, B summed out given the hidden atoms (step 1 then redraws B):
  //     Sigma -> s^2 Sigma, hidden atoms -> r Yt, lambda -> lambda r^2 / s^2,  r^2 = 1 + (1 - s^2) tr(Sigma) / S,
  //     S = sum_h w_h |eta_h|^2 (centred atoms); keeps tr(Sigma) + S, the mixture's total variance. log s ~ N(0, sd^2).
  //     log alpha = dlog p(Sigma) + dlog p(lambda) + (p(p+1) - 2) log s + dlog sum_i log sum_h w_h N_p(x_i; eta_h, Sigma).
  const bool use_kern = (o_smix > 0 || o_mmix > 0) && H > 1 && !(o_skip & 1);
  cdp_kern& kern = WK.kern;                        // cache for the current (Yt, Sigma); built once, replaced on an accepted smix proposal
  double ll_kern = NAN;                            // B-summed log-likelihood at the current (Yt, Sigma, w), from the build
  if(use_kern){ cdp_kern_build(Xm, Yt, w, Sigma, kern); ll_kern = kern.ll0; }
  if(o_smix > 0 && use_kern){
    const double sd = O.smix_sd;
    cdp_smix_prior pr; pr.uni = uni; pr.a = parameters["a"]; pr.b = parameters["b"];
    if(uni){ pr.v = parameters["v"]; pr.k = parameters["k"]; } else { pr.d = parameters["d"]; pr.Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"])); }
    double t_cur = cdp_smix_lprior(Sigma, lambda, pr) + ll_kern; const double s0 = std::log(arma::trace(Sigma));
    arma::mat Yt2, Sig2; double lam2; cdp_kern& k2 = WK.k2;
    for(int r = 0; r < o_smix; ++r){
      const double ls = sd * R::norm_rand();
      if(!cdp_smix_map(Yt, w, Sigma, lambda, ls, Yt2, Sig2, lam2)) continue;     // map undefined: reject
      cdp_kern_build(Xm, Yt2, w, Sig2, k2);
      const double t_p = cdp_smix_lprior(Sig2, lam2, pr) + k2.ll0;
      const double la = t_p - t_cur + (p * (p + 1.0) - 2.0) * ls;
      if(std::isfinite(la) && std::log(R::unif_rand()) < la){
        Sigma = Sig2; Yt = Yt2; lambda = lam2; t_cur = t_p; d_sm_acc += 1; std::swap(kern, k2); ll_kern = kern.ll0;
        if(uni){ sigma = std::sqrt(Sigma(0, 0)); }
      }
    }
    Sinv = arma::inv_sympd(Sigma);
    d_sm_dl = std::fabs(std::log(arma::trace(Sigma)) - s0);
  }

  if(o_tim) tim_mark();
  // 0. log M random walk with u_h = (1 - V_h)^M fixed and B summed out given the hidden atoms (step 1 then redraws B)
  // speed: the same proposals, random numbers and decisions as the sequential loop
  //   for r: M' = M exp(sd z_r); if M' out of range or map undefined: next; ll' = ...; if log U_r < ll' - ll: accept,
  // but the likelihoods of several proposals are computed with one pass over the cache (cdp_kern_ll_multi). Random numbers are
  // drawn in the order of the loop (z_r, then U_r if the proposal is in range and its map is defined); a proposal joins a batch
  // only if that pattern is the same whatever the earlier proposals of the batch decide (cdp_mmix_pattern); otherwise it is
  // settled exactly as in the loop once the decisions before it are known. After an acceptance the later proposals of the batch
  // (already drawn, pattern valid) are evaluated again for the new state.
  if(o_mmix > 0 && use_kern){
    const double sd = O.mmix_sd;
    double ll_cur = ll_kern; const double M0 = M;
    const double lMlo = std::log(Mlo), lMhi = std::log(Mhi);
    struct mprop { double z = 0.0, lu = 0.0; int pat = 0; };
    std::vector<mprop> qp; qp.reserve(o_mmix);
    std::vector<arma::vec> wps, Vps; std::vector<double> Mps, lls; std::vector<int> ids;
    int next = 0;
    while(next < o_mmix){
      // batch size (computation only): about 1 / (acceptance rate so far in this call)
      const double ahat = (WK.mm_acc + 1.0) / (WK.mm_n + 2.0);
      const int bmax = std::max(1, std::min(o_mmix - next, (int)std::ceil(1.0 / ahat)));
      const double lM = std::log(M);
      double gmin = 0.0, vmin = 1.0;
      for(int h = 0; h < H - 1; ++h){ const double g = std::log1p(-V(h)); if(g < gmin) gmin = g; if(V(h) < vmin) vmin = V(h); }
      double smin = 0.0, smax = 0.0;
      for(int r = next; r < (int)qp.size(); ++r) if(qp[r].pat == 1){ const double t = sd * qp[r].z; if(t < 0.0) smin += t; else smax += t; }
      bool cut = ((int)qp.size() > next && qp.back().pat < 0);
      while(!cut && (int)qp.size() < std::min(o_mmix, next + bmax)){
        mprop m; m.z = R::norm_rand(); const double t = sd * m.z;
        m.pat = cdp_mmix_pattern(lM, t, smin, smax, lMlo, lMhi, gmin, vmin);
        if(m.pat == 1){ m.lu = std::log(R::unif_rand()); if(t < 0.0) smin += t; else smax += t; }
        if(m.pat < 0) cut = true;
        qp.push_back(m);
      }
      int end = next; while(end < (int)qp.size() && qp[end].pat >= 0) ++end;      // [next, end): pattern known
      wps.clear(); Vps.clear(); Mps.clear(); ids.clear();
      for(int r = next; r < end; ++r) if(qp[r].pat == 1){
        const double Mp = M * std::exp(sd * qp[r].z); arma::vec Vp(H);
        if(!cdp_mmix_map(V, M, Mp, Vp)) Vp.fill(NAN);                        // cannot happen (pattern 1); rejected below
        ids.push_back(r); Mps.push_back(Mp); Vps.push_back(Vp); wps.push_back(cdp_weights(Vp)); }
      cdp_kern_ll_multi(kern, Xm, Yt, wps, lls);
      bool acc = false;
      for(size_t k = 0; k < ids.size(); ++k){
        const int r = ids[k]; WK.mm_n += 1.0;
        if(std::isfinite(lls[k]) && qp[r].lu < lls[k] - ll_cur){ M = Mps[k]; V = Vps[k]; w = wps[k]; ll_cur = lls[k]; d_mm_acc += 1; WK.mm_acc += 1.0;
          acc = true; next = r + 1; break; }
      }
      if(acc) continue;
      next = end;
      if(next < (int)qp.size()){                                               // a proposal whose pattern depended on the batch
        mprop& m = qp[next];
        const double Mp = M * std::exp(sd * m.z); arma::vec Vp(H);
        if(Mp >= Mlo && Mp <= Mhi && cdp_mmix_map(V, M, Mp, Vp)){
          const arma::vec wp = cdp_weights(Vp);
          const double ll_p = cdp_kern_ll(kern, Xm, Yt, wp); WK.mm_n += 1.0;
          if(std::isfinite(ll_p) && std::log(R::unif_rand()) < ll_p - ll_cur){ M = Mp; V = Vp; w = wp; ll_cur = ll_p; d_mm_acc += 1; WK.mm_acc += 1.0; }
        }
        m.pat = 0; ++next;
      }
    }
    d_mm_dl = std::fabs(std::log(M) - std::log(M0));
  }

  arma::rowvec cc = w.t() * Yt;
  arma::mat eta = Yt.each_row() - cc;

  if(o_tim) tim_mark();
  // 1. allocations | centred atoms, w, Sigma (from the kernel cache when it is built: same probabilities, no exponentials)
  if(use_kern) cdp_kern_alloc(kern, Xm, Yt, w, cluster);
  else if(!(o_skip & 1)){
    std::vector<double> logpi(H), logd(H), prob(H);
    for(int j = 0; j < H; ++j) logpi[j] = std::log(w(j));
    arma::rowvec dif(p);
    for(long i = 0; i < N; ++i){
      double mx = -INFINITY;
      if(p == 1){
        const double x = Xm(i, 0); const double hs = 0.5 * Sinv(0, 0);
        for(int j = 0; j < H; ++j){ const double dd = x - eta(j, 0); logd[j] = logpi[j] - dd * dd * hs; if(logd[j] > mx) mx = logd[j]; }
      }else{
        for(int j = 0; j < H; ++j){
          dif = Xm.row(i) - eta.row(j);
          logd[j] = logpi[j] - 0.5 * arma::as_scalar(dif * Sinv * dif.t());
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
  cdp_ss ss; ss.nh = arma::vec(H, arma::fill::zeros); ss.S = arma::mat(H, p, arma::fill::zeros);
  { double* nhp = ss.nh.memptr(); double* Sp = ss.S.memptr(); const double* xmp = Xm.memptr();
    for(long i = 0; i < N; ++i){ const int b = clp[i]; nhp[b] += 1.0; for(int c = 0; c < p; ++c) Sp[b + (long)c * H] += xmp[i + (long)c * N]; } }
  ss.sx = arma::sum(Xm, 0); ss.Sinv = Sinv; ss.lambda = lambda; ss.N = (double)N; ss.p = p;

  if(o_tim) tim_mark();
  // 1b. SAMS split-merge moves on (B, V) | M, lambda, Sigma (agent sams, src_v6)
  cdp_sams_diag sdg;
  if(sams_n > 0 && H > 1){
    cdp_sams_ctx cx; cx.sig = sams_sig; cx.XtX = Xm.t() * Xm;
    if(uni){ cx.v = parameters["v"]; cx.k = parameters["k"]; } else { cx.d = parameters["d"]; cx.Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"])); }
    arma::mat Qs;
    double ll_s = cdp_loglik_fast(w, ss, &cx, &Qs);
    cdp_sams_tab tb; cdp_sams_mktab(tb, N, p, lambda);
    std::vector<std::vector<long>> memb(H);
    for(long k = 0; k < N; ++k) memb[clp[k]].push_back(k);
    for(int a = 0; a < sams_n; ++a) cdp_sams_attempt(Xm, cluster, ss, V, w, ll_s, M, sams_w, sams_lab, sdg, nullptr, sams_anchor, &tb, &cx, &Qs, &memb);
    if(sams_sig){   // Sigma | B, w, lambda, X with the hidden atoms integrated out (SPEC identity (v))
      if(uni){ sigma = std::sqrt(rinvgamma((N + cx.v) / 2.0, (cx.k * cx.v + Qs(0, 0)) / 2.0)); Sigma(0, 0) = sigma * sigma; }
      else Sigma = riwishArma(cx.d + N, cx.Psi + Qs);
      Sinv = arma::inv_sympd(Sigma); ss.Sinv = Sinv;
    }
  }

  if(o_tim) tim_mark();
  // A. label transpositions (agent labelM): (w, B) permuted jointly, accepted with p(w'|M) / p(w|M)
  if(H > 1 && (o_padj > 0 || o_prnd > 0)){
    std::vector<int> pos(H); for(int h = 0; h < H; ++h) pos[h] = h;
    double lcur = cdp_logpw_M(w, M);
    arma::vec wp(H), Vp(H);
    for(int r = 0; r < o_padj + o_prnd; ++r){
      int j, k;
      if(r < o_padj){ j = (int)(R::unif_rand() * (H - 1)); if(j > H - 2) j = H - 2; k = j + 1; }
      else{ j = (int)(R::unif_rand() * H); if(j > H - 1) j = H - 1; k = (int)(R::unif_rand() * (H - 1)); if(k > H - 2) k = H - 2; if(k >= j) ++k; if(j > k) std::swap(j, k); }
      d_pprop += 1;
      wp = w; std::swap(wp(j), wp(k));
      if(!cdp_sticks_from_w(wp, Vp)) continue;
      const double lp = cdp_logpw_M(wp, M);
      if(std::log(R::unif_rand()) < lp - lcur){
        w = wp; V = Vp; lcur = lp; std::swap(pos[j], pos[k]);
        std::swap(ss.nh(j), ss.nh(k)); ss.S.swap_rows(j, k); d_pacc += 1;
      }
    }
    std::vector<int> newlab(H); for(int h = 0; h < H; ++h) newlab[pos[h]] = h;
    for(long i = 0; i < N; ++i) clp[i] = newlab[clp[i]];
  }

  if(o_tim) tim_mark();
  // 2. sticks, one at a time, hidden atoms integrated out;  3. M | V
  if(H > 1){
    arma::vec tail(H, arma::fill::zeros);
    for(int h = H - 2; h >= 0; --h) tail(h) = tail(h + 1) + ss.nh(h + 1);
    if(!(o_skip & 2)){
      double ll_cur;
      if(o_fast){ if(!cdp_loglik_fsafe(w, ss, ll_cur)) ll_cur = cdp_loglik(w, ss); } else ll_cur = cdp_loglik(w, ss);
      for(int h = 0; h < H - 1; ++h){
        arma::vec Vp = V;
        double v = R::rbeta(1.0 + ss.nh(h), M + tail(h));
        if(v > 1.0 - 1e-12) v = 1.0 - 1e-12;
        Vp(h) = v;
        arma::vec wp = cdp_weights(Vp);
        double ll_p;
        if(o_fast){ if(!cdp_loglik_fsafe(wp, ss, ll_p)) ll_p = -INFINITY; } else ll_p = cdp_loglik(wp, ss);
        if(std::log(R::unif_rand()) < ll_p - ll_cur){ V = Vp; w = wp; ll_cur = ll_p; }
      }
    }
    if(!(o_skip & 4)){
      double slog = 0.0; for(int h = 0; h < H - 1; ++h) slog += std::log(1.0 - V(h));
      M = as<NumericVector>(rtgamma(1, H - 1, -1.0 / slog, pow(N, L), pow(N, U)))[0];
    }
    // B. joint (M, V) moves, B fixed (agent labelM)
    if(o_Mnc > 0 && !(o_skip & 4)){
      const int type = (int)O.Mnc_type, set = (int)O.Mnc_set;
      const double sd = O.Mnc_sd;
      std::vector<char> inset(H - 1);
      for(int h = 0; h < H - 1; ++h) inset[h] = (set == 0) ? 1 : ((set == 1) ? (ss.nh(h) == 0) : (ss.nh(h) == 0 && tail(h) == 0));
      double ll_cur; if(!cdp_loglik_fsafe(w, ss, ll_cur)) ll_cur = cdp_loglik(w, ss);
      arma::vec Vp(H);
      for(int r = 0; r < o_Mnc; ++r){
        const double Mp = std::exp(std::log(M) + sd * R::norm_rand());
        d_Mprop += 1;
        if(Mp < Mlo || Mp > Mhi) continue;
        Vp = V; bool ok = true;
        for(int h = 0; h < H - 1 && ok; ++h) if(inset[h]){
          const double a = 1.0 + ss.nh(h);
          const double v = (type == 0) ? R::rbeta(a, Mp + tail(h)) : cdp_stick_qmap(V(h), a, M + tail(h), Mp + tail(h));
          if(!(v > 0.0) || v > 1.0 - 1e-12) ok = false; else Vp(h) = v;
        }
        if(!ok) continue;
        arma::vec wp = cdp_weights(Vp); double ll_p;
        if(!cdp_loglik_fsafe(wp, ss, ll_p)) continue;
        const double lr = cdp_Mnc_prior_lr(V, ss.nh, tail, inset, M, Mp) + ll_p - ll_cur;
        if(std::log(R::unif_rand()) < lr){ M = Mp; V = Vp; w = wp; ll_cur = ll_p; d_Macc += 1; }
      }
    }
  }else{ w(0) = 1.0; M = 0; }

  if(o_tim) tim_mark();
  // C. collapsed scale updates (agent labelM): log lambda by slice sampling, then Sigma | B, w, lambda, X
  if(o_lam > 0 && H > 0){
    const double a = parameters["a"], b = parameters["b"];
    const double W = O.lam_w; const int mmax = 20;
    double e0 = std::log(lambda), f0 = cdp_lam_logtarget_f(e0, w, ss, a, b); d_lnev += 1;
    for(int r = 0; r < o_lam; ++r){
      const double y = f0 + std::log(R::unif_rand());
      double lo = e0 - W * R::unif_rand(), hi = lo + W;
      int J = (int)(mmax * R::unif_rand()), K = mmax - 1 - J;
      while(J > 0 && y < cdp_lam_logtarget_f(lo, w, ss, a, b)){ lo -= W; --J; d_lnev += 1; }
      while(K > 0 && y < cdp_lam_logtarget_f(hi, w, ss, a, b)){ hi += W; --K; d_lnev += 1; }
      d_lnev += 2;
      for(int it = 0; it < 200; ++it){
        const double e1 = lo + R::unif_rand() * (hi - lo); const double f1 = cdp_lam_logtarget_f(e1, w, ss, a, b); d_lnev += 1;
        if(y < f1){ e0 = e1; f0 = f1; break; }
        if(e1 < e0) lo = e1; else hi = e1;
      }
    }
    lambda = std::exp(e0); ss.lambda = lambda;
  }
  if(o_sig){
    arma::mat Rr, Zz; cdp_loglik(w, ss, &Rr, &Zz);
    arma::mat Q = Xm.t() * Xm - Zz.t() * Zz; Q = 0.5 * (Q + Q.t());
    if(uni){ const double v = parameters["v"]; const double k = parameters["k"];
      const double s2 = rinvgamma((N + v) / 2.0, (k * v + Q(0, 0)) / 2.0); sigma = std::sqrt(s2); Sigma(0, 0) = s2; }
    else{ arma::mat Psi = as<arma::mat>(as<NumericMatrix>(parameters["Psi"])); const double d = parameters["d"];
      Sigma = riwishArma(d + N, Psi + Q); Sigma = 0.5 * (Sigma + Sigma.t()); }
    Sinv = arma::inv_sympd(Sigma); ss.Sinv = Sinv;
  }

  if(o_tim) tim_mark();
  // 4. hidden atoms | rest;  5. c and centred atoms
  arma::mat R, Z;
  cdp_loglik(w, ss, &R, &Z);
  arma::mat G(H, p);
  for(int j = 0; j < p; ++j) for(int h = 0; h < H; ++h) G(h, j) = R::norm_rand();
  arma::mat Lc = arma::chol(Sigma, "lower");
  Yt = arma::solve(arma::trimatu(R), Z) + arma::solve(arma::trimatu(R), G) * Lc.t();
  cc = w.t() * Yt;
  eta = Yt.each_row() - cc;

  // 6. lambda | hidden atoms, Sigma
  if(!(o_skip & 8)){
    const double qf = arma::trace(Sinv * (Yt.t() * Yt));
    lambda = rinvgamma(as<double>(parameters["a"]) + 0.5 * H * p, as<double>(parameters["b"]) + 0.5 * qf);
  }

  NumericMatrix y_out(H, p), yraw_out(H, p), samples(N, p);
  for(int j = 0; j < p; ++j) for(int h = 0; h < H; ++h){ y_out(h, j) = eta(h, j); yraw_out(h, j) = Yt(h, j); }
  arma::mat Res(N, p);
  for(long i = 0; i < N; ++i){ const int b = clp[i]; for(int j = 0; j < p; ++j){ samples(i, j) = eta(b, j); Res(i, j) = Xm(i, j) - eta(b, j); } }
  rownames(y_out) = p_names; rownames(yraw_out) = p_names;
  NumericVector pi_out(H), V_out(H);
  for(int h = 0; h < H; ++h){ pi_out[h] = w(h); V_out[h] = V(h); }
  pi_out.names() = p_names;

  tau["pi"] = pi_out; tau["V"] = V_out; tau["M"] = M; tau["y"] = y_out; tau["y_raw"] = yraw_out;
  tau["cluster"] = cluster; tau["samples"] = samples; tau["lambda"] = lambda; parameters["lambda"] = lambda;

  // 7. sigma^2 / Sigma | rest
  if(!(o_skip & 16)){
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
  }else{
    if(uni){ tau["sigma"] = sigma; parameters["sigma"] = sigma; }
    else { NumericMatrix covariance = wrap(Sigma); tau["Sigma"] = covariance; parameters["Sigma"] = covariance; }
  }
  if(o_tim) tim_mark();
  tau["parameters"] = parameters;
  if(any_new){
    if(sams_n > 0){ tau["diag_sams_sp"] = sdg.sp; tau["diag_sams_sa"] = sdg.sa; tau["diag_sams_mp"] = sdg.mp; tau["diag_sams_ma"] = sdg.ma; tau["diag_sams_sx"] = sdg.sx; tau["diag_sams_mx"] = sdg.mx; }
    if(o_padj > 0 || o_prnd > 0){ tau["diag_perm_prop"] = d_pprop; tau["diag_perm_acc"] = d_pacc; }
    if(o_Mnc > 0){ tau["diag_Mnc_prop"] = d_Mprop; tau["diag_Mnc_acc"] = d_Macc; }
    if(o_lam > 0) tau["diag_lam_nev"] = d_lnev;
    if(o_mmix > 0){ tau["diag_mmix_acc"] = d_mm_acc; tau["diag_mmix_absdl"] = d_mm_dl; }
    if(o_smix > 0){ tau["diag_smix_acc"] = d_sm_acc; tau["diag_smix_absdl"] = d_sm_dl; }
    if(o_tim) for(size_t j = 0; j < tims.size(); ++j) tau[std::string("diag_t") + std::to_string(j + 1)] = tims[j];
  }
  return tau;
}

// cdp.inner = r (default 1): r sweeps per call; the SAMS attempts are made only in the last one (the other moves in every one).
// Each sweep leaves the posterior invariant, so their composition does. The diag_ counters are summed over the r sweeps.
inline Rcpp::List update_DP_normal_exact(Rcpp::NumericMatrix X, Rcpp::List tau, double L, double U){
  const cdp_opts O = cdp_read_opts(Rcpp::List(tau["parameters"]));   // settings read once per call; kernel caches kept for the whole call
  cdp_work wk;
  const int inner = std::max(1, (int)O.inner);
  if(inner == 1) return update_DP_normal_exact_core(X, tau, L, U, true, &O, &wk);
  std::map<std::string, double> acc;
  for(int r = 0; r < inner; ++r){
    { Rcpp::CharacterVector nm = tau.names();                        // zero the counters left by the previous sweep
      for(int j = 0; j < nm.size(); ++j){ std::string k = Rcpp::as<std::string>(nm[j]); if(k.rfind("diag_", 0) == 0) tau[k] = 0.0; } }
    tau = update_DP_normal_exact_core(X, tau, L, U, r == inner - 1, &O, &wk);
    Rcpp::CharacterVector nm = tau.names();
    for(int j = 0; j < nm.size(); ++j){ std::string k = Rcpp::as<std::string>(nm[j]); if(k.rfind("diag_", 0) == 0) acc[k] += Rcpp::as<double>(tau[k]); }
  }
  for(auto& kv : acc) tau[kv.first] = kv.second;
  return tau;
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


