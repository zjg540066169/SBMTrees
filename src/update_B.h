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

#ifndef UTILS_H_
#define UTILS_H_
#include "utils.h"
#endif
#include <cmath>

using namespace Rcpp;
using namespace std;

// Per-subject Gibbs draw of b_i | rest ~ MVN(V (Cov^{-1} mu_i + Z_i' r_i / s^2),
// V), V = (Cov^{-1} + Z_i'Z_i/s^2)^{-1}. One pass
// over rows accumulates Z'Z and Z'r per subject; the draw is rmvnorm(1, mu, V) (RcppDist).
inline void updateB_moments(NumericVector& re, NumericMatrix& Z, CharacterVector& subject_id, NumericMatrix& Mu, std::unordered_map<std::string, int>& subject_to_B, NumericMatrix& Covariance, double sigma, std::vector<arma::vec>& means, std::vector<arma::mat>& vars, std::vector<char>& seen){
  const int d = Z.ncol();
  const long N = subject_id.length();
  const int nsub = subject_to_B.size();

  arma::mat invCov = arma::inv_sympd(as<arma::mat>(Covariance));
  const double inv_s2 = 1.0 / (sigma * sigma);

  std::vector<arma::mat> ZtZ(nsub, arma::mat(d, d, arma::fill::zeros));
  std::vector<arma::vec> Ztr(nsub, arma::vec(d, arma::fill::zeros));
  seen.assign(nsub, 0);
  arma::vec z(d);
  for(long i = 0; i < N; ++i){
    auto it = subject_to_B.find(std::string(subject_id[i]));
    if(it == subject_to_B.end()) continue;
    const int s = it->second;
    for(int c = 0; c < d; ++c) z(c) = Z(i, c);
    ZtZ[s] += z * z.t();
    Ztr[s] += z * re[i];
    seen[s] = 1;
  }

  means.assign(nsub, arma::vec(d, arma::fill::zeros));
  vars.assign(nsub, arma::mat(d, d, arma::fill::zeros));
  arma::vec mu0(d);
  for(int s = 0; s < nsub; ++s){
    if(!seen[s]) continue;
    arma::mat prec = invCov + ZtZ[s] * inv_s2;
    arma::mat var = arma::inv_sympd(prec);
    for(int c = 0; c < d; ++c) mu0(c) = Mu(s, c);
    means[s] = var * (invCov * mu0 + Ztr[s] * inv_s2);
    vars[s] = var;
  }
}

NumericMatrix update_B(NumericVector re, NumericMatrix Z, CharacterVector subject_id, NumericMatrix Mu, std::unordered_map<std::string, int> subject_to_B, NumericMatrix Covariance, double sigma){
  const int d = Z.ncol();
  const int nsub = subject_to_B.size();
  NumericMatrix B(nsub, d);

  std::vector<arma::vec> means;
  std::vector<arma::mat> vars;
  std::vector<char> seen;
  updateB_moments(re, Z, subject_id, Mu, subject_to_B, Covariance, sigma, means, vars, seen);

  for(int s = 0; s < nsub; ++s){
    if(!seen[s]) continue;
    const arma::rowvec bs = rmvnorm(1, means[s], vars[s]);
    for(int c = 0; c < d; ++c) B(s, c) = bs(c);
  }
  return B;
}
