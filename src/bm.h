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




#ifndef UPDATE_H_
#define UPDATE_H_
#include "DP_lambda.h"
#include "cal_random_effects.h"
#include "update_B.h"
#include "update_Covariance.h"
#include <cmath>
#include <limits>
#endif

#include <vector>
using namespace Rcpp;


class bm{
public:
  virtual ~bm() = default;

  bm(NumericVector Y, NumericMatrix X, NumericMatrix Z, CharacterVector subject_id, IntegerVector row_id, bool binary = false, bool CDP_residual = false, bool CDP_re = false, double pi_CDP = 0.9, bool train = true, bool no_re = false) {     // Constructor
    if(train){
      this->CDP_residual = CDP_residual;
      this->CDP_re = CDP_re;

      d = as<NumericMatrix>(Z).ncol();

      this->binary = binary;
      this->Y_original = clone(Y);
      this->Y = clone(Y);
      this->X = clone(X);
      this->z = clone(Z);
      this->subject_id = subject_id;
      this->row_id = row_id;

      N = Y.length();
      n_subject = unique(subject_id).length();

      subject_to_B = create_subject_to_B(subject_id);
      set_row_index(row_id);

      if(binary){
        NumericVector y_ = clone(this->Y);
        y_ = y_ * 2 - 1;
        this->Y = clone(y_);
      }

      tau_samples = NumericVector(N);
      B_tau_samples = NumericMatrix(n_subject, d);
      this->no_re = no_re;
      if(no_re){
        // Subject-level (time-invariant) covariate model: one row per subject and no random effects. The caller
        // passes Z = 0 (one zero column); B, Covariance and re below are placeholders that bmtrees::update_after_tree does not
        // update, and predict_re() returns 0. No mixed-model initialisation (lmer with a zero random-effects design fails).
        if(CDP_re) Rcpp::stop("a subject-level model has no random effects: CDP_re must be false");
        sigma = 1.0;
        if(!binary){
          // the residual sd of an OLS fit on the subject-level predictors takes the role of the mixed-model sigma of the usual
          // initialisation (the scale of the residual CDP, DP_sampler.h); defaults to sd(Y), and to 1 if Y is constant
          const double sd_y = Rcpp::sd(this->Y);
          if(std::isnormal(sd_y)) sigma = sd_y;
          arma::mat Xa = as<arma::mat>(this->X); arma::vec Ya = as<arma::vec>(this->Y); arma::vec coef;
          if(std::isnormal(sd_y) && arma::solve(coef, Xa, Ya)){
            arma::vec res = Ya - Xa * coef;
            double s2 = arma::dot(res, res) / std::max(1.0, (double)Ya.n_elem - (double)Xa.n_cols);
            if(std::isfinite(s2) && s2 > std::numeric_limits<double>::epsilon() * sd_y * sd_y) sigma = std::sqrt(s2);
          }
        }
        inverse_wishart_matrix = NumericMatrix::diag(d, 1.0);
      }else{
        Function get_inverse_wishart_matrix2 = Environment::namespace_env("SBMTrees")["get_inverse_wishart_matrix2"];
        List lmm = get_inverse_wishart_matrix2(this->X, this->Y, z, subject_id);
        sigma = as<double>(lmm["sigma"]);
        inverse_wishart_matrix = as<NumericMatrix>(lmm["covariance"]);
      }
      if(CDP_re){
        re_row_sub = cdp_row_index(subject_id, subject_to_B);
        re_sub_rows.assign(subject_to_B.size(), std::vector<long>());
        for(long i = 0; i < (long)re_row_sub.size(); ++i) if(re_row_sub[i] >= 0) re_sub_rows[re_row_sub[i]].push_back(i);
        M_re = pow(n_subject, (double)(runif(1, 0, 0.5)[0]));
        B_tau = DP(List::create(Named("p") = d, Named("cov") = as<NumericMatrix>(inverse_wishart_matrix), Named("pi") = pi_CDP), M_re, cdp_H(n_subject), n_subject);
        B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
        Covariance = as<NumericMatrix>(B_tau["Sigma"]);
      }
      if(CDP_residual){
        M = pow(N, (double)(runif(1, 0, 0.5)[0]));
        if(binary)
          tau = DP(List::create(Named("p") = 1, Named("sd") = 1, Named("pi") = pi_CDP), M, cdp_H(N), N);
        else
          tau = DP(List::create(Named("p") = 1, Named("sd") = sigma, Named("pi") = pi_CDP), M, cdp_H(N), N);
        tau_samples = NumericVector(as<NumericMatrix>(tau["samples"])(_,0));
      }
      if(!CDP_re)
        Covariance = inverse_wishart_matrix;
      B = NumericMatrix(n_subject, d);
      cov = as<arma::mat>(Covariance);
      re = no_re ? NumericVector(N) : cal_random_effects(z, subject_id, B, subject_to_B);
      set_row_re(row_id, re);
      new_subject_B.clear();
    }
  }


  void update_X_Y(NumericMatrix X, NumericVector Y){
    this->X = clone(X);
    this->Y_original = clone(Y);
    if(!binary){
      this->Y = clone(Y);
      return;
    }
    // Binary models: this->Y holds the probit latent y*, which is redrawn from its full conditional given Y_original (the
    // current 0/1, observed or imputed) at the start of the next update (bmtrees::redraw_latent, bmlmm::update_all), so
    // nothing here depends on its values.
  }


  virtual void update_sigma() = 0;
  virtual void update_all(bool verbose = false) = 0;
  virtual List posterior_sampling() = 0;
  virtual NumericVector predict_fix(NumericMatrix X_test) = 0;
  // Threaded imputation step: a model that can predict without the R API implements these; the caller builds
  // xt (n_test observations x predictors, contiguous per observation) and out on the main thread.
  virtual bool predict_fix_threadable(){ return false; }
  virtual void predict_fix_into(const double* xt, size_t n_test, double* out){ (void)xt; (void)n_test; (void)out; Rcpp::stop("predict_fix_into is not available for this model"); }

  // Threaded-update hooks. Only the tree draws are thread-safe (pure C++ with
  // a per-model rk RNG stream); all R API calls are restricted to the
  // main thread. Models without trees (bmlmm) delegate to update_all(), so
  // prep/core/post default to no-ops and update_rest() to the full update.
  virtual void update_tree_prep() {}
  virtual void update_tree_core() {}
  virtual void update_tree_post() {}
  virtual void update_rest(bool verbose = false) { update_all(verbose); }
  virtual void seed_tree_rng() {}


  // Random-effects block of the CDP update (DP_lambda.h): the sweep with b integrated out on the partial residuals
  // r = y - f - eta, then b | rest (update_B), then Sigma | b, atoms (cdp_scale_draw).
  void cdp_re_block(NumericVector r){
    B_tau["Sigma"] = Covariance;
    B_tau = cdp_update_re(r, z, re_row_sub, (int)subject_to_B.size(), sigma, B_tau, 0, 0.5);
    B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
    M_re = B_tau["M"];
    B = update_B(r, z, subject_id, B_tau_samples, subject_to_B, Covariance, sigma);
    B_tau = cdp_scale_draw(as<arma::mat>(B), B_tau);
    Covariance = as<NumericMatrix>(B_tau["Sigma"]);
    cov = as<arma::mat>(Covariance);
  }
  // Joint allocation move (both CDP blocks on; for a binary outcome y0 holds the probit latent minus f and sigma = 1): the random-effects allocation of every subject and the
  // residual allocations of its rows are drawn jointly with e_s = b_s - eta_{C_s} held fixed; y0 = y - f. B, B_tau (cluster,
  // samples), tau (cluster, samples) and tau_samples are updated.
  void cdp_joint_alloc(NumericVector y0){
    if(!(CDP_residual && CDP_re)) return;
    arma::mat Bm = as<arma::mat>(B);
    cdp_resmix X; X.sigma = sigma;
    X.eta = as<arma::vec>(NumericVector(as<NumericMatrix>(tau["y"])(_, 0)));
    X.lpi = arma::log(as<arma::vec>(as<NumericVector>(tau["pi"])));
    IntegerVector kcl = clone(as<IntegerVector>(tau["cluster"])); NumericVector eta_row = clone(tau_samples);
    cdp_joint_alloc_sweep(B_tau, Bm, y0.begin(), z, re_sub_rows, X, kcl, eta_row);
    B = wrap(Bm); B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
    tau_samples = eta_row; tau["cluster"] = kcl;
    NumericMatrix ts(N, 1); for(long i = 0; i < N; ++i) ts(i, 0) = eta_row[i];
    { SEXP so = tau["samples"]; Rf_setAttrib(ts, R_DimNamesSymbol, Rf_getAttrib(so, R_DimNamesSymbol)); }
    tau["samples"] = ts;
  }

  NumericVector predict_expectation(NumericMatrix X_test, NumericMatrix Z_test, CharacterVector subject_id_test, IntegerVector row_id_test){
    int n = X_test.nrow();

    NumericVector y_pre = predict_fix(X_test);
    for(int i = 0 ; i < n ; ++i){
      y_pre[i] = y_pre[i] + predict_re(Z_test(i,_), std::string(subject_id_test[i]), row_id_test[i]);
    }
    if(this->binary == true){
      if(CDP_residual){
        return probit_probability_tau(tau, y_pre);
      }else{
        return Rcpp::pnorm(y_pre);
      }
    }else{
      return y_pre;
    }
  }

  double predict_re(const NumericVector& Z_test_i,
                    const std::string& subject_id_i,
                    int row_id_i) {

    if (no_re) return 0.0;   // subject-level model: no random effects

    // 1) row-level cache (training or test)
    { double rc; if (re_cached(row_id_i, rc)) return rc; }

    NumericVector Bi;

    // 2) in-sample subject => use fitted B
    if (auto it = subject_to_B.find(subject_id_i); it != subject_to_B.end()) {
      Bi = B(it->second, _);

      // 3) out-of-sample subject but already drawn this iteration
    } else if (auto it = new_subject_B.find(subject_id_i); it != new_subject_B.end()) {
      Bi = it->second;

      // 4) out-of-sample subject => draw once, cache
    } else {
      if (CDP_re) {
        NumericVector mu = urn_draw_mu();
        arma::mat draw = rmvnorm(1, as<arma::vec>(mu), cov);
        Bi = wrap(draw.row(0));
      } else {
        arma::vec mu0(d, arma::fill::zeros);
        arma::mat draw = rmvnorm(1, mu0, cov);
        Bi = wrap(draw.row(0));
      }
      new_subject_B.emplace(subject_id_i, Bi);
    }

    const double re_i = innerProduct(Z_test_i, Bi);
    re_cache(row_id_i, re_i);
    return re_i;
  }



  double predict_eta(int row_id_i) {
    if (CDP_residual){
      // 1) training row: its stored residual atom
      const int idx = row_index(row_id_i);
      if (idx >= 0)
        return tau_samples[idx];
      return urn_draw_eta();
    }else{
      return 0;
    }
  }




  NumericVector predict_sample(NumericMatrix X_test, NumericMatrix Z_test, CharacterVector subject_id_test, IntegerVector row_id_test){
    int n = X_test.nrow();

    NumericVector y_pre = predict_fix(X_test);
    for(int i = 0 ; i < n ; ++i){
      y_pre[i] = y_pre[i] + predict_re(Z_test(i,_), std::string(subject_id_test[i]), row_id_test[i]);
      y_pre[i] = y_pre[i] + predict_eta(row_id_test[i]);
      y_pre[i] = R::rnorm(y_pre[i], sigma);
      if(this->binary == true){
        y_pre[i] = y_pre[i] >= 0;
      }
    }
    return y_pre;
  }

  // log density (binary: log probit probability) of Y_test at a training row of the model, given the fixed part fX_test and
  // the row's stored random effect z'b and residual atom eta
  double predict_probability_log(double Y_test, double fX_test, int row_id_test) {
    const int idx = row_index(row_id_test);
    if (idx < 0) Rcpp::stop("predict_probability_log: row %d is not a training row of the model", row_id_test);

    double re_i = 0.0;
    (void)re_cached(row_id_test, re_i);

    const double eta_i = (CDP_residual ? tau_samples[idx] : 0.0);
    const double mu = fX_test + re_i + eta_i;

    if (!binary) {
      return R::dnorm(Y_test, mu, sigma, true);
    } else {
      if (Y_test != 0.0 && Y_test != 1.0) Rcpp::stop("Y_test must be 0 or 1 for binary probit.");
      const double p = clamp01_s(R::pnorm(mu, 0.0, 1.0, true, false));
      return (Y_test == 1.0) ? std::log(p) : std::log1p(-p);
    }
  }


protected:
  int d;
  bool binary;
  NumericVector Y_original;
  NumericVector Y;
  NumericMatrix X;
  NumericMatrix z;
  CharacterVector subject_id;
  IntegerVector row_id;

  long N;
  int n_subject;

  std::unordered_map<std::string, int> subject_to_B;
  // Row caches keyed by the integer row id: training-row index by row id (-1 = not a training row) and the cached z'b by row id
  std::vector<int> row_idx_by_id;
  std::vector<double> row_re_by_id;
  std::vector<char> row_re_known;
  int row_index(int rid) const { return (rid >= 0 && (size_t)rid < row_idx_by_id.size()) ? row_idx_by_id[rid] : -1; }
  bool re_cached(int rid, double& v) const { if(rid >= 0 && (size_t)rid < row_re_known.size() && row_re_known[rid]){ v = row_re_by_id[rid]; return true; } return false; }
  void re_cache(int rid, double v){ if(rid < 0) return; if((size_t)rid >= row_re_known.size()){ row_re_known.resize(rid + 1, 0); row_re_by_id.resize(rid + 1, 0.0); } row_re_known[rid] = 1; row_re_by_id[rid] = v; }
  void set_row_index(const IntegerVector& rid){ row_idx_by_id.clear(); for(int i = 0; i < rid.length(); ++i){ if(rid[i] < 0) continue; if((size_t)rid[i] >= row_idx_by_id.size()) row_idx_by_id.resize(rid[i] + 1, -1); row_idx_by_id[rid[i]] = i; } }
  void set_row_re(const IntegerVector& rid, const NumericVector& re_){ std::fill(row_re_known.begin(), row_re_known.end(), 0); for(int i = 0; i < rid.length(); ++i) re_cache(rid[i], re_[i]); }

public:
  // Cached pieces of the Polya-urn draws of urn_draw_eta and urn_draw_mu: rebuilt from tau and B_tau after a change of the
  // model state (invalidate_urn_cache() at the end of every update).
  long state_version = 0, urn_cache_version = -1;
  double c_re_M = 0.0, c_re_N = 0.0, c_re_lam = 0.0; arma::mat c_S0;   // Polya-urn draw of a new subject's random-effects atom (CDP_re)
  // the Polya-urn draw of predict_tau(): its cluster table, names, probabilities and parameters, cached per model state
  IntegerVector c_urn_nk; CharacterVector c_urn_names; NumericVector c_urn_prob; NumericMatrix c_urn_center;
  double c_urn_M = 0.0, c_urn_n = 0.0, c_urn_lambda = 0.0, c_urn_sigma = 0.0, c_urn_mu0 = 0.0; bool c_urn_has_sd = false;
  IntegerVector c_urn_re_nk; CharacterVector c_urn_re_names; NumericVector c_urn_re_prob; NumericMatrix c_urn_re_center; arma::vec c_urn_re_mu;
  void invalidate_urn_cache(){ ++state_version; }
  void refresh_urn_cache(){
    if(urn_cache_version == state_version) return;
    if (CDP_re) {
      c_re_M = B_tau["M"]; c_re_N = as<NumericMatrix>(B_tau["samples"]).nrow(); c_re_lam = B_tau["lambda"]; c_S0 = as<arma::mat>(B_tau["Sigma"]);
    }
    if (CDP_residual) {   // predict_tau(tau): the pieces it recomputes at every call
      c_urn_nk = table(as<IntegerVector>(tau["cluster"])); c_urn_names = c_urn_nk.names();
      List parameters = tau["parameters"]; c_urn_center = as<NumericMatrix>(tau["y"]);
      c_urn_n = as<NumericMatrix>(tau["samples"]).nrow(); c_urn_M = tau["M"];
      c_urn_prob = as<NumericVector>(c_urn_nk) / (as<double>(tau["M"]) + c_urn_n);
      c_urn_has_sd = parameters.containsElementNamed("sd");
      c_urn_lambda = as<double>(tau["lambda"]); c_urn_sigma = c_urn_has_sd ? as<double>(tau["sigma"]) : 0.0;
      c_urn_mu0 = c_urn_has_sd ? as<double>(parameters["mu"]) : 0.0;
    }
    if (CDP_re) {         // urn_draw_mu: the same pieces for B_tau
      c_urn_re_nk = table(as<IntegerVector>(B_tau["cluster"])); c_urn_re_names = c_urn_re_nk.names();
      List parameters = B_tau["parameters"]; c_urn_re_center = as<NumericMatrix>(B_tau["y"]);
      c_urn_re_prob = as<NumericVector>(c_urn_re_nk) / (as<double>(B_tau["M"]) + c_re_N);
      c_urn_re_mu = as<arma::vec>(parameters["mu"]);
    }
    urn_cache_version = state_version;
  }
  // Polya-urn draws with the cached tables: urn_draw_eta gives the draw of predict_tau(tau), urn_draw_mu a random-effects atom
  // of B_tau (runif, then rnorm / rmvnorm for a new atom or sample for an occupied one).
  double urn_draw_eta(){
    refresh_urn_cache();
    if(runif(1)[0] <= (c_urn_M / (c_urn_M + c_urn_n))){
      if(c_urn_has_sd) return R::rnorm(c_urn_mu0, sqrt(c_urn_lambda) * c_urn_sigma);
      Rcpp::stop("urn_draw_eta: the residual DP has no scalar sd");
    }
    std::string s = as<std::string>(sample(c_urn_names, 1, true, c_urn_prob)[0]);
    return c_urn_center(std::stoi(s), 0);
  }
  NumericVector urn_draw_mu(){
    refresh_urn_cache();
    if(runif(1)[0] <= (c_re_M / (c_re_M + c_re_N))){
      arma::mat draw = rmvnorm(1, c_urn_re_mu, c_re_lam * c_S0);
      return wrap(draw.row(0));
    }
    std::string s = as<std::string>(sample(c_urn_re_names, 1, true, c_urn_re_prob)[0]);
    return NumericVector(c_urn_re_center(std::stoi(s), _));
  }
  static inline double clamp01_s(double p){ const double eps = 1e-15; if(p < eps) return eps; if(p > 1.0 - eps) return 1.0 - eps; return p; }
  // predict_probability_log without the R API (threaded row loops). Returns false for a non-training
  // row or a binary value other than 0/1; the main thread then calls predict_probability_log, which stops with an error.
  bool density_ts(double Y_test, double fX_test, int row_id_test, double& out) const {
    const int idx = row_index(row_id_test);
    if (idx < 0) return false;
    double re_i = 0.0; (void)re_cached(row_id_test, re_i);
    const double eta_i = (CDP_residual ? tau_samples[idx] : 0.0);
    const double mu = fX_test + re_i + eta_i;
    if (!binary) { out = R::dnorm(Y_test, mu, sigma, true); return true; }
    if (Y_test != 0.0 && Y_test != 1.0) return false;
    const double p = clamp01_s(R::pnorm(mu, 0.0, 1.0, true, false));
    out = (Y_test == 1.0) ? std::log(p) : std::log1p(-p); return true;
  }
protected:
  std::unordered_map<std::string, NumericVector> new_subject_B;

  NumericMatrix inverse_wishart_matrix;
  NumericMatrix Covariance;
  NumericMatrix B;

  double M_re = 0;
  double M = 0;
  double sigma = 1;
  std::vector<int> re_row_sub;                     // training row -> row of B (subject); built in the constructor when CDP_re
  std::vector<std::vector<long>> re_sub_rows;      // row of B -> its training rows
  List tau;

  List B_tau;
  NumericVector tau_samples;
  NumericMatrix B_tau_samples;

  bool CDP_residual;
  bool CDP_re;
  bool no_re = false;   // subject-level model without random effects (constructor flag)
  arn tn_gen;  // R-RNG-backed generator for the probit latent rtnorm draws
  NumericVector re;

  arma::mat cov;

};
