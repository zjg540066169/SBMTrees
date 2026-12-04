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

#include <unordered_map>
#include <string>
#include <numeric>
#include <algorithm>
#include <functional>
#include <cmath>
#include <limits>
#include <vector>
#include <R_ext/Applic.h>


using namespace Rcpp;
using namespace arma;

IntegerVector seqC(int x, int y) {
  // length of result vector
  IntegerVector anOut(std::max(0, y - x + 1));

  // compute sequence
  std::iota(anOut.begin(), anOut.end(), x);

  return anOut;
}

double prodC(NumericVector x) {
  return std::accumulate(x.begin(), x.end(), 1.0, std::multiplies<double>());
}

NumericMatrix row_matrix(NumericMatrix X, LogicalVector index){
  long n = X.rows();
  IntegerVector Z_row = seqC(0, n-1)[index];
  const arma::mat Xa(X.begin(), X.nrow(), X.ncol(), false);
  return wrap(arma::mat(Xa.rows(as<arma::uvec>(Z_row))));
}

NumericMatrix matrix_add(NumericMatrix X, NumericMatrix Z){
  return wrap(as<mat>(X) + as<mat>(Z));
}

NumericMatrix matrix_mul_scalar(NumericMatrix X, double scalar){
  return wrap(as<mat>(X) * scalar);
}

NumericMatrix matrix_multiply(NumericMatrix mat1, NumericMatrix mat2) {
  // Convert NumericMatrix to Armadillo matrices
  return wrap(as<mat>(mat1) * as<mat>(mat2));
}

NumericVector rtgamma(int n, double shape, double scale, double lower, double upper) {
  // Compute the CDF at the truncation limits
  double F_lower = R::pgamma(lower, shape, scale, /*lower_tail=*/1, /*log_p=*/0);
  double F_upper = R::pgamma(upper, shape, scale, /*lower_tail=*/1, /*log_p=*/0);

  // Error handling: Ensure that F_lower < F_upper
  if (F_lower >= F_upper) {
    stop("Invalid truncation limits or gamma parameters.");
  }

  // Allocate vector for samples
  NumericVector samples(n);

  // Generate samples
  for (int i = 0; i < n; ++i) {
    // Uniform random number between F_lower and F_upper
    double u = R::runif(F_lower, F_upper);

    // Inverse CDF (quantile function) to get the sample
    samples[i] = R::qgamma(u, shape, scale, /*lower_tail=*/1, /*log_p=*/0);
  }

  return samples;
}

std::unordered_map<std::string, int> create_subject_to_B(CharacterVector subject_id){
  // Rows of B are the subjects in order of first appearance in subject_id (the same order as R's unique()), so the columns of
  // post_B can be matched to subjects.
  std::unordered_map<std::string, int> subject_to_B;
  int next = 0;
  for (long i = 0; i < subject_id.length(); ++i){
    std::string s(subject_id[i]);
    if (subject_to_B.find(s) == subject_to_B.end()) subject_to_B[s] = next++;
  }
  return subject_to_B;
}

double innerProduct(const NumericVector& x, const NumericVector& y) {
  // Convert NumericVector to arma::vec
  arma::vec x_vec = as<arma::vec>(x);
  arma::vec y_vec = as<arma::vec>(y);

  // Calculate the inner product of vectors x and y
  return arma::dot(x_vec, y_vec);
}

// [[Rcpp::export]]
bool isPositiveDefinite(const Rcpp::NumericMatrix& m) {
  // Attempt Cholesky decomposition
  arma::mat arma_mat = Rcpp::as<arma::mat>(m);
  arma::mat chol_result;
  bool success = arma::chol(chol_result, arma_mat);

  return success;
}

arma::mat riwishArma(const int df, const arma::mat& S) {
  return inv_sympd(rwish(df, inv_sympd(S))); // inv_sympd computes the inverse of a positive definite matrix
}

double rinvgamma(double a, double b) {
  double s = R::rgamma(a, 1 / b);
  return 1 / s;
}

double qinvgamma(double p, double shape, double scale) {
  // Get the quantile of the Gamma distribution
  NumericVector quant = {p};
  double gamma_quantile = qgamma(quant, shape, 1 / scale)[0];

  // Transform to Inverse Gamma by taking the reciprocal
  return 1.0 / gamma_quantile;
}

// ---- helpers of the CDP sampler (DP_lambda.h) ----
// stick-breaking weights w_h = V_h prod_{l < h} (1 - V_l)
inline arma::vec cdp_weights(const arma::vec& V){
  const int H = V.n_elem; arma::vec w = V;
  if(H > 1) w.tail(H - 1) %= arma::cumprod(1.0 - V.head(H - 1));
  return w;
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

// row -> row of B (subject index) through subject_to_B; -1 if the row's subject is not in the map
inline std::vector<int> cdp_row_index(const Rcpp::CharacterVector& subject_id, const std::unordered_map<std::string, int>& subject_to_B){
  const long N = subject_id.length(); std::vector<int> ix(N, -1);
  for(long i = 0; i < N; ++i){ auto it = subject_to_B.find(std::string(subject_id[i])); if(it != subject_to_B.end()) ix[i] = it->second; }
  return ix;
}

// Truncation level of a CDP block, floor(sqrt(n)) with n the number of units of the block (rows for a residual block, subjects
// for a random-effects block): the argument of DP() and the width of the posterior storage of the block.
inline long cdp_H(double n){
  const long H = (long)std::sqrt(n);
  if(H < 1) Rcpp::stop("CDP: the block has no units");
  return H;
}
// index k in 0, ..., K - 1 drawn with probability proportional to exp(lw[k]), by the inverse cdf with one uniform; the log weights
// are shifted by their maximum before exponentiation; prob (length K) is workspace
inline int draw_from_log_weights(const double* lw, int K, double* prob){
  double mx = -INFINITY;
  for(int k = 0; k < K; ++k) mx = std::max(mx, lw[k]);
  for(int k = 0; k < K; ++k) prob[k] = std::exp(lw[k] - mx);
  std::partial_sum(prob, prob + K, prob);
  const double u = R::unif_rand() * prob[K - 1];
  return std::min<int>(K - 1, std::find_if(prob, prob + K, [u](double c){ return u <= c; }) - prob);
}
