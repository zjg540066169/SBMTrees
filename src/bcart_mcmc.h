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

#ifndef BART_M_H_
#define BART_M_H_
#include "bart_model.h"
#endif

#ifndef UTILS_H_
#define UTILS_H_
#include "utils.h"
#endif

// [[Rcpp::depends(RcppProgress)]]
#include <progress.hpp>
#include <progress_bar.hpp>

using namespace Rcpp;

// Cross-sectional BART with a centered-DP residual mixture (no random
// effects, no imputation):
//   y_i = BART(x_i) + eta_i + eps_i,  eta ~ CDP normal mixture,
//   eps ~ N(0, sigma^2)  (probit latent scale with sigma = 1 when binary).
// This is Web Algorithm 1/2 restricted to Steps 1-10. With
// CDP_residual = false it reduces to plain BART, which serves as the
// benchmark. Out-of-sample draws take eta from the truncated
// stick-breaking predictive (predict_tau_stick), matching the density
// used elsewhere in the package; the centering constraint makes
// E[eta] = 0, so the out-of-sample expectation is the BART fit itself.
// [[Rcpp::export]]
List BCART_mcmc(NumericMatrix X, NumericVector Y, LogicalVector obs_ind, bool binary = false,
                long nburn = 0, long npost = 3, bool verbose = true, bool CDP_residual = true,
                Nullable<long> seed = R_NilValue, long ntrees = 200, double pi_CDP = 0.9, double k = 2.0, Nullable<List> cdp_control = R_NilValue){
  NumericVector Y_obs = Y[obs_ind];
  NumericMatrix X_obs = row_matrix(X, obs_ind);
  NumericMatrix X_test = row_matrix(X, !obs_ind);
  long N = Y_obs.length();
  long N_test = X_test.nrow();

  NumericVector Y_original = clone(Y_obs);
  NumericVector Y_lat = clone(Y_obs);
  if(binary)
    for(long i = 0; i < N; ++i) Y_lat[i] = 2 * Y_original[i] - 1;

  // rough residual-sd estimate to calibrate the DP base measure (S1)
  double sig_est = sd(Y_lat);
  {
    long p = X_obs.ncol();
    if(p < N - 1){
      arma::mat xr(X_obs.begin(), N, p, false);
      arma::mat xd(N, p + 1);
      xd.col(0).ones();
      xd.cols(1, p) = xr;
      arma::colvec yr(Y_lat.begin(), N, false);
      arma::colvec coef = arma::solve(xd, yr);
      arma::colvec resid = yr - xd * coef;
      sig_est = std::sqrt(arma::as_scalar(arma::trans(resid) * resid / (N - p - 1)));
    }
  }

  double M = 0;
  List tau;
  NumericVector tau_samples(N);
  if(CDP_residual){
    M = pow((double)N, (double)(runif(1, 0, 0.5)[0]));
    tau = DP(List::create(Named("p") = 1, Named("sd") = binary ? 1.0 : sig_est, Named("pi") = pi_CDP),
             M, sqrt((double)N), N, true);
    cdp_attach(tau, cdp_control);
    tau_samples = NumericVector(as<NumericMatrix>(tau["samples"])(_, 0));
  }

  bart_model* tree = new bart_model(X_obs, Y_lat - tau_samples, 100L, false, false, false, ntrees, R_NilValue, k);
  // leaf prior scale from the range of the response alone (as in bmtrees.h)
  if(max(Y_lat) > min(Y_lat))
    tree->set_leaf_scale(max(Y_lat) - min(Y_lat), k);
  if(binary)
    tree->update(1, 50, 50, 1, false, 10L);
  else
    tree->update(50, 50, 1, false, 10L);
  NumericVector tree_pre = colMeans(tree->predict(X_obs));
  double sigma = binary ? 1.0 : tree->get_sigma();

  arn tn_gen;

  NumericMatrix post_sigma(npost, 1), post_M(npost, 1), post_lambda(npost, 1);
  NumericMatrix post_x_hat(npost, N), post_tau_samples(npost, N);
  int H = (int)sqrt((double)N);
  NumericMatrix post_tau_position(npost, H), post_tau_pi(npost, H);
  NumericMatrix post_y_expectation(npost, N), post_y_sample(npost, N);
  NumericMatrix post_y_expectation_test(npost, N_test), post_y_sample_test(npost, N_test);

  Progress progr(nburn + npost, !verbose);
  for(long it = 0; it < nburn + npost; ++it){
    if(Progress::check_abort()){ delete tree; Rcpp::stop("Interrupted"); }
    progr.increment();
    if(verbose && it % 500 == 0)
      Rcout << it << "/" << nburn + npost << std::endl;

    NumericVector Y_ = Y_lat - tau_samples;
    tree->set_data(X_obs, Y_);
    // two sweeps of the trees, both given the model's sigma
    List tree_obj = tree->update(sigma, 1, 1, 1, false, 1L, false);
    tree_pre = as<NumericVector>(tree_obj["yhat.train.mean"]);

    NumericVector residual_tem = Y_lat - tree_pre;
    if(CDP_residual){
      NumericMatrix residual(N, 1, residual_tem.begin());
      tau["sigma"] = sigma;
      tau["sigma_fixed"] = binary;   // binary: sigma = 1 is not a parameter; the CDP scale move and collapsed sigma draw must not run (DP_lambda.h)
      tau = update_DP_normal(residual, tau, 0, 0.5);
      tau_samples = NumericVector(as<NumericMatrix>(tau["samples"])(_, 0));
      M = tau["M"];
      sigma = binary ? 1.0 : as<double>(tau["sigma"]);
    }else{
      double rss = sum(pow(residual_tem, 2.0));
      sigma = binary ? 1.0 : tree->get_invchi(N, rss);
    }

    if(binary){
      for(long i2 = 0; i2 < N; ++i2){
        double m_i = tree_pre[i2] + tau_samples[i2];
        if(Y_original[i2] == 0)
          Y_lat[i2] = -rtnorm(-m_i, 0., sigma, tn_gen);
        else
          Y_lat[i2] = rtnorm(m_i, 0., sigma, tn_gen);
      }
    }

    if(it >= nburn){
      long r = it - nburn;
      post_sigma(r, 0) = sigma;
      post_M(r, 0) = M;
      post_x_hat(r, _) = tree_pre;
      post_tau_samples(r, _) = tau_samples;
      if(CDP_residual){
        post_tau_position(r, _) = NumericVector(as<NumericMatrix>(tau["y"])(_, 0));
        post_tau_pi(r, _) = as<NumericVector>(tau["pi"]);
        post_lambda(r, 0) = as<double>(tau["lambda"]);
      }

      NumericVector mu_train = tree_pre + tau_samples;
      if(binary){
        post_y_expectation(r, _) = pnorm(mu_train);
        for(long i2 = 0; i2 < N; ++i2)
          post_y_sample(r, i2) = (R::rnorm(mu_train[i2], sigma) >= 0) ? 1.0 : 0.0;
      }else{
        post_y_expectation(r, _) = mu_train;
        for(long i2 = 0; i2 < N; ++i2)
          post_y_sample(r, i2) = R::rnorm(mu_train[i2], sigma);
      }

      if(N_test > 0){
        NumericVector fx = colMeans(tree->predict(X_test));
        if(binary){
          if(CDP_residual)
            post_y_expectation_test(r, _) = probit_probability_tau(tau, fx);
          else
            post_y_expectation_test(r, _) = pnorm(fx);
        }else{
          post_y_expectation_test(r, _) = fx;
        }
        for(long i2 = 0; i2 < N_test; ++i2){
          double eta = CDP_residual ? predict_tau_stick(tau, 1)(0, 0) : 0.0;
          double draw = R::rnorm(fx[i2] + eta, sigma);
          post_y_sample_test(r, i2) = binary ? ((draw >= 0) ? 1.0 : 0.0) : draw;
        }
      }
    }
  }
  delete tree;

  return List::create(
    Named("post_x_hat") = post_x_hat,
    Named("post_sigma") = post_sigma,
    Named("post_M") = post_M,
    Named("post_lambda") = post_lambda,
    Named("post_tau_samples") = post_tau_samples,
    Named("post_tau_position") = post_tau_position,
    Named("post_tau_pi") = post_tau_pi,
    Named("post_y_expectation") = post_y_expectation,
    Named("post_y_sample") = post_y_sample,
    Named("post_y_expectation_test") = post_y_expectation_test,
    Named("post_y_sample_test") = post_y_sample_test
  );
}
