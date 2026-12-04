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

#ifndef RCPP_H_
#define RCPP_H_
#include <Rcpp.h>
#endif

#ifndef BART_M_H_
#define BART_M_H_
#include "bart_model.h"
#endif


#ifndef BM_H_
#define BM_H_
#include "bm.h"
#endif


#ifndef UPDATE_H_
#define UPDATE_H_
#include "DP_lambda.h"
#include "cal_random_effects.h"
#include "update_B.h"
#include "update_Covariance.h"
#include <cmath>
#endif
#include <cstdint>
#include <limits>

using namespace Rcpp;

class bmtrees : public bm{
public:
  ~bmtrees() override { delete tree; }

  bmtrees(NumericVector Y, NumericMatrix X, NumericMatrix Z, CharacterVector subject_id, IntegerVector row_id, bool binary = false, bool CDP_residual = false, bool CDP_re = false, int ntrees = 200, double k = 2.0, double pi_CDP = 0.9, bool train = true, bool no_re = false) : bm(Y, X, Z, subject_id, row_id, binary, CDP_residual, CDP_re, pi_CDP, train, no_re) {     // Constructor
    tree = nullptr;
    if(train){
      tree = new bart_model(this->X, this->Y - re - tau_samples, 100L, false, false, false,  ntrees, k);
      if(binary){
        tree -> update(1, 50, 50, 1);
      }else
        tree -> update(50, 50, 1);

      tree_pre = colMeans(tree->predict(this->X));
      sigma = binary ? 1.0 : tree->get_sigma();
    }
  }

  void update_sigma() override{
    NumericVector Y_hat = re + tau_samples + tree_pre;
    if(!binary){
      double rss = sum(pow(this->Y - Y_hat, 2));
      sigma = tree -> get_invchi(N, rss);
    }else{
      sigma = 1;
    }
  }

  // Binary model: the probit latent y* is drawn at the start of every
  // update from its full conditional given the current trees at the current X (predictors may have been imputed since the
  // last sweep), the current random effects and residual atoms and the current 0/1 (observed or imputed); the trees, the residual CDP and the
  // random effects are then updated given this y*.
  void redraw_latent(){
    if(!binary) return;
    NumericVector f_now = predict_fix(X);
    for(int i = 0; i < N; ++i){
      double m_i = f_now[i] + re[i] + tau_samples[i];
      if(Y_original[i] == 0){
        Y[i] = -rtnorm(-m_i, 0., sigma, tn_gen);
      }else{
        Y[i] = rtnorm(m_i, 0., sigma, tn_gen);
      }
    }
  }

  void update_tree(){
    redraw_latent();
    NumericVector Y_ = Y - re - tau_samples;
    tree->set_data(X, Y_);
    // one sweep of the trees, given the model's sigma
    List tree_obj = tree -> update(sigma, 0, 1, 1, false);
    tree_pre = tree_obj["yhat.train.mean"];
  }

  void update_all(bool verbose = false) override{
    if(verbose)
      Rcout << "update BART" << std::endl;

    update_tree();
    update_after_tree(verbose);
  }

  // Threaded-update split: prep/core/post together do exactly what
  // update_tree() does (set_data and finalize are Rcpp, main thread only; the
  // draws in update_core run off-thread on the rk stream), and update_rest()
  // is the remainder of update_all(). The serial path uses update_all().
  void update_tree_prep() override{
    redraw_latent();   // main thread (R RNG), before the threaded sweep
    NumericVector Y_ = Y - re - tau_samples;
    tree->set_data(X, Y_);
  }

  void update_tree_core() override{
    tree->update_core(sigma);
  }

  void update_tree_post() override{
    tree_pre = tree->finalize_update();
  }

  void update_rest(bool verbose = false) override{
    update_after_tree(verbose);
  }

  void seed_tree_rng() override{
    if(tree)
      tree->seed_rk(static_cast<unsigned long>(R::unif_rand() * static_cast<double>(std::numeric_limits<std::uint32_t>::max())));
  }

  void update_after_tree(bool verbose = false){
    if(verbose)
      Rcout << "update residual" << std::endl;
    NumericVector residual_tem = Y - re - tree_pre;
    NumericMatrix residual(N, 1, residual_tem.begin());

    if(CDP_residual){
      if(verbose)
        Rcout << "update DP residual" << std::endl;
      tau["sigma"] = sigma;
      tau =  update_DP_normal(residual, tau, 0, 0.5);
      tau_samples = tau["samples"];
      M = tau["M"];
      sigma = tau["sigma"];
      if(binary){
        sigma = 1;
        tau["sigma"] = 1.0;   // the scale drawn by cdp_scale_draw is discarded; the Polya-urn draw of new atoms uses tau["sigma"]
      }
    }else{
      if(verbose)
        Rcout << "update sigma" << std::endl;
      update_sigma();
    }

    if(no_re){
      // subject-level model (time-invariant covariate): no random effects, re is 0, B / Covariance are not updated
    }else if(CDP_re){
      if(verbose)
        Rcout << "update DP random effects" << std::endl;
      // random-effects CDP update with b integrated out, then b | rest, then Sigma | b, atoms (bm.h); then the joint allocation move if both blocks are on
      cdp_re_block(Y - tau_samples - tree_pre);
      cdp_joint_alloc(Y - tree_pre);
    }else{
      Covariance = update_Covariance(clone(B), clone(B_tau_samples), inverse_wishart_matrix, d + 2, n_subject);
      cov = as<arma::mat>(Covariance);
      if(verbose)
        Rcout << "update B" << std::endl;
      B = update_B(Y - tau_samples - tree_pre, z, subject_id, B_tau_samples, subject_to_B, Covariance, sigma);
    }
    if(verbose)
      Rcout << "M_re:" << M_re << "  " << "M:" << M << std::endl;

    if(verbose)
      Rcout << "update random effects" << std::endl;
    if(!no_re)
      re = cal_random_effects(z, subject_id, B, subject_to_B);

    // (the probit latent is drawn at the start of the next update, redraw_latent())
    set_row_re(row_id, re);
    new_subject_B.clear();
    invalidate_urn_cache();
  }


  List posterior_sampling() override{
    return List::create(
      Named("tree") = tree->get_tree_object(),
      Named("M") = M,
      Named("M_re") = M_re,
      Named("sigma") = sigma,
      Named("Sigma") = Covariance,
      Named("B") = B,
      Named("tau_samples") = tau_samples,
      Named("B_tau_samples") = B_tau_samples,
      Named("re") = re,
      Named("tree_pre") = tree_pre,
      Named("y_predict") = tree_pre + re + tau_samples,
      Named("tau") = tau,
      Named("B_tau") = B_tau
    );
  }

  NumericVector predict_fix(NumericMatrix X_test) override{
    if(tree == nullptr) Rcpp::stop("predict_fix: this conditional model was not fitted (train = false)");
    NumericVector X_hat_test = colMeans(tree -> predict(X_test, false));
    return X_hat_test;
  };
  bool predict_fix_threadable() override{ return tree != nullptr && tree->predict_threadable(); }
  void predict_fix_into(const double* xt, size_t n_test, double* out) override{ tree->predict_into(xt, n_test, out); }



private:

  bart_model* tree;

  NumericVector tree_pre;

};
