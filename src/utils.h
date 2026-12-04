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
