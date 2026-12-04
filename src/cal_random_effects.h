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

#ifndef UTILS_H_
#define UTILS_H_
#include "utils.h"
#endif

#ifndef UPDATE_H_
#define UPDATE_H_
#include "DP_lambda.h"
#include <cmath>
#endif


#include <Rcpp.h>
#include <cmath>

using namespace Rcpp;
using namespace arma;

NumericVector cal_random_effects(
    NumericMatrix Z,
    CharacterVector subject_id,
    NumericMatrix B,
    std::unordered_map<std::string, int> subject_to_B
){
  long N = subject_id.length();
  NumericVector re(N);

  for(long i = 0; i < N; ++i){
    std::string sid = Rcpp::as<std::string>(subject_id[i]);
    NumericVector zi = Z(i, _);
    auto it_train = subject_to_B.find(sid);
    if(it_train == subject_to_B.end()) Rcpp::stop("cal_random_effects: subject %s is not a subject of the model", sid);
    NumericVector Bi = B(it_train->second, _);
    re[i] = innerProduct(zi, Bi);
  }

  return re;
}
