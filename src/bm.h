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
#endif

#include <map>
#include <vector>
using namespace Rcpp;


class bm{
public:
  virtual ~bm() = default;

  bm(NumericVector Y, NumericMatrix X, NumericMatrix Z, CharacterVector subject_id, IntegerVector row_id, bool binary = false, bool CDP_residual = false, bool CDP_re = false, double tol=1e-40, int ntrees = 200, double k = 2.0, double pi_CDP = 0.9, bool train = true, Rcpp::Nullable<Rcpp::List> cdp_control = R_NilValue, bool no_re = false) {     // Constructor
    if(train){
      this->tol = tol;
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
      p = X.ncol();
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
        // Subject-level (time-invariant) covariate model (2026-11-01): one row per subject and NO random effects. The caller
        // passes Z = 0 (one zero column), so z'b and z'Sigma z vanish in predict_re, proposal_log_density and
        // predict_probability_log; B, Covariance and re below are placeholders that bmtrees::update_after_tree never
        // updates and predict_re() returns 0. No mixed-model initialisation (lmer with a zero random-effects design fails).
        if(CDP_re) Rcpp::stop("a subject-level model has no random effects: CDP_re must be false");
        sigma = 1.0;
        if(!binary){
          // the residual sd of an OLS fit on the subject-level predictors takes the role of the mixed-model sigma of the usual
          // initialisation (the scale of the residual CDP, DP_sampler.h); falls back to sd(Y)
          const double sd_y = Rcpp::sd(this->Y);
          sigma = std::max(sd_y, 1e-8);
          arma::mat Xa = as<arma::mat>(this->X); arma::vec Ya = as<arma::vec>(this->Y); arma::vec coef;
          if(arma::solve(coef, Xa, Ya)){
            arma::vec res = Ya - Xa * coef;
            double s2 = arma::dot(res, res) / std::max(1.0, (double)Ya.n_elem - (double)Xa.n_cols);
            if(std::isfinite(s2) && s2 > 1e-16) sigma = std::sqrt(s2);
          }
        }
        inverse_wishart_matrix = NumericMatrix::diag(d, 1.0);
      }else{
        Function get_inverse_wishart_matrix2 = Environment::namespace_env("SBMTrees")["get_inverse_wishart_matrix2"];
        List lmm = get_inverse_wishart_matrix2(this->X, this->Y, z, subject_id, subject_to_B);
        sigma = as<double>(lmm["sigma"]);
        inverse_wishart_matrix = as<NumericMatrix>(lmm["covariance"]);
      }
      if(CDP_re){
        re_row_sub = cdp_row_index(subject_id, subject_to_B);
        re_sub_rows.assign(subject_to_B.size(), std::vector<long>());
        for(long i = 0; i < (long)re_row_sub.size(); ++i) if(re_row_sub[i] >= 0) re_sub_rows[re_row_sub[i]].push_back(i);
        M_re = pow(n_subject, (double)(runif(1, 0, 0.5)[0]));
        B_tau = DP(List::create(Named("p") = d, Named("cov") = as<NumericMatrix>(inverse_wishart_matrix)), M_re, sqrt(n_subject), n_subject, true);
        cdp_attach(B_tau, cdp_control);
        B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
        Covariance = as<NumericMatrix>(B_tau["Sigma"]);
      }
      if(CDP_residual){
        M = pow(N, (double)(runif(1, 0, 0.5)[0]));
        //Rcout << M << std::endl;
        //Rcout <<  (double)lmm["sigma"] << std::endl;
        if(binary){
          if(CDP_re)
            tau = DP(List::create(Named("p") = 1, Named("sd") = 1, Named("pi") = pi_CDP), M, sqrt(N), N, true);
          else
            tau = DP(List::create(Named("p") = 1, Named("sd") = 1, Named("pi") = pi_CDP), M, sqrt(N), N, true);
        }else{
          if(CDP_re)
            tau = DP(List::create(Named("p") = 1, Named("sd") = sigma, Named("pi") = pi_CDP), M, sqrt(N), N, true);
          else
            tau = DP(List::create(Named("p") = 1, Named("sd") = sigma, Named("pi") = pi_CDP), M, sqrt(N), N, true);
        }
        cdp_attach(tau, cdp_control);
        tau_samples = NumericVector(as<NumericMatrix>(tau["samples"])(_,0));
        //Rcout <<tau_samples << std::endl;
      }
      if(!CDP_re)
        Covariance = inverse_wishart_matrix;
      B = NumericMatrix(n_subject, d);
      //B = coe;
      cov = as<arma::mat>(Covariance);
      re = no_re ? NumericVector(N) : cal_random_effects(z, subject_id, B, subject_to_B, Covariance, binary);
      set_row_re(row_id, re);
      new_subject_B.clear();
    }
  }


  NumericVector get_Y(){
    return this->Y;
  }

  NumericVector get_re(){
    return this->re;
  }

  double get_tau_sigma(){
    return sigma;
  }

  long get_R_cluster_number(){
    if(CDP_residual){
      IntegerVector CDP_residual_cluster = as<IntegerVector>(tau["cluster"]);
      //Rcout << CDP_residual_cluster << std::endl;
      IntegerVector nk = table(CDP_residual_cluster);
      long cnt = std::count_if(nk.begin(), nk.end(),
                              [](int v){ return v > 0; });
      //Rcout << nk << std::endl;
      //Rcout << cnt << std::endl;
      return cnt;
    }else{
      return 0;
    }
  }

  long get_RE_cluster_number(){
    if(CDP_re){
      IntegerVector CDP_re_cluster = as<IntegerVector>(B_tau["cluster"]);
      IntegerVector nk = table(CDP_re_cluster);
      long cnt = std::count_if(nk.begin(), nk.end(),
                               [](int v){ return v > 0; });
      //Rcout << cnt << std::endl;
      return cnt;
    }else{
      return 0;
    }
  }

  void update_X_Y(NumericMatrix X, NumericVector Y){
    this->X = clone(X);
    this->Y_original = clone(Y);
    if(!binary){
      this->Y = clone(Y);
      return;
    }
    // Binary models: this->Y holds the probit latent y*, which is redrawn from its full conditional at the start of the next
    // update (bmtrees::redraw_latent, bmlmm::update_all), so nothing here depends on its values; only its length has to follow
    // Y (in sequential imputation the training rows are the observed ones and the length never changes).
    if(this->Y.length() != Y.length()){
      NumericVector y_ = clone(Y);
      this->Y = y_ * 2 - 1;
    }
  }


  virtual void update_sigma() = 0;
  virtual void update_all(bool verbose = false) = 0;
  virtual List posterior_sampling() = 0;
  virtual NumericVector predict_fix(NumericMatrix X_test) = 0;
  // Threaded imputation step (2026-11-01): a model that can predict without the R API implements these; the caller builds
  // xt (n_test observations x predictors, contiguous per observation) and out on the main thread.
  virtual bool predict_fix_threadable(){ return false; }
  virtual void predict_fix_into(const double* xt, size_t n_test, double* out){ (void)xt; (void)n_test; (void)out; Rcpp::stop("predict_fix_into is not available for this model"); }

  // Threaded-update hooks. Only the tree draws are thread-safe (pure C++ with
  // a per-model rk RNG stream); everything touching the R API must stay on the
  // main thread. Models without trees (bmlmm) fall through to update_all(), so
  // prep/core/post default to no-ops and update_rest() to the full update.
  virtual void update_tree_prep() {}
  virtual void update_tree_core() {}
  virtual void update_tree_post() {}
  virtual void update_rest(bool verbose = false) { update_all(verbose); }
  virtual void seed_tree_rng() {}


  List get_tree_training_data(){
    return List::create(Named("X") = X, Named("Y") = Y - re - tau_samples);
  }


  List get_CDP_re_data(bool verbose = false){
    if(CDP_re){
      if(verbose)
        Rcout << "update DP" << std::endl;
      B_tau["Sigma"] = Covariance;
      if(d == 1){
        B_tau["sigma"] = Covariance;
      }
      return(List::create(Named("B") = B, Named("B_tau") = B_tau));
    }else{
      return(List::create());
    }
  }

  void set_CDP_re_data(List B_tau){
    invalidate_density_cache();
    this->B_tau = B_tau;
    B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
    M_re = B_tau["M"];
  }


  // Random-effects block of the unified CDP update (DP_lambda.h): steps 0s-6 with b integrated out on the partial residuals
  // r = y - f - eta, then b | rest (update_B), then Sigma | b, atoms (cdp_scale_draw). Replaces update_DP_normal(B, B_tau) + update_B.
  void cdp_re_block(NumericVector r){
    B_tau["Sigma"] = Covariance;
    B_tau = cdp_update_re(r, z, re_row_sub, (int)subject_to_B.size(), sigma, B_tau, 0, 0.5);
    B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
    M_re = B_tau["M"];
    Covariance = as<NumericMatrix>(B_tau["Sigma"]);
    B = update_B(r, z, subject_id, B_tau_samples, subject_to_B, Covariance, sigma);
    // smix_slice = 2: the scale orbit with b carried along (cdp_orbit_b; no-op and no random number otherwise), between b | rest and
    // Sigma | b, atoms: it reads and writes b, the atoms, lambda and Sigma (DP_lambda.h, cdpfix/unify/reorbit/DERIVATION_reorbit.md);
    // smix_slice = 3: the same, then one slice update per shape generator of Sigma with b carried along (cdpfix/unify/reshape)
    B_tau = cdp_orbit_b(r, z, re_row_sub, (int)subject_to_B.size(), sigma, B_tau, B);
    B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
    B_tau = cdp_scale_draw(as<arma::mat>(B), B_tau);
    Covariance = as<NumericMatrix>(B_tau["Sigma"]);
    cov = as<arma::mat>(Covariance);
  }
  // Move R (both CDP blocks on, continuous outcome; cdp_control field kres): the random-effects allocation of every subject and the
  // residual allocations of its rows drawn jointly with e_s = b_s - eta_{C_s} carried along; y0 = y - f. Updates B, B_tau (cluster,
  // samples), tau (cluster, samples) and tau_samples.
  void cdp_move_R(NumericVector y0){
    if(!(CDP_residual && CDP_re) || binary) return;
    List P = B_tau["parameters"]; if(cdp_read_opts(P).kres <= 0) return;
    arma::mat Bm = as<arma::mat>(B);
    cdp_resmix X; X.sigma = sigma;
    X.eta = as<arma::vec>(NumericVector(as<NumericMatrix>(tau["y"])(_, 0)));
    X.lpi = arma::log(as<arma::vec>(as<NumericVector>(tau["pi"])));
    IntegerVector kcl = clone(as<IntegerVector>(tau["cluster"])); NumericVector eta_row = clone(tau_samples);
    int km = 0; const int mv = cdp_move_R_sweep(B_tau, Bm, y0.begin(), z, re_sub_rows, X, kcl, eta_row, &km);
    B = wrap(Bm); B_tau_samples = as<NumericMatrix>(B_tau["samples"]);
    tau_samples = eta_row; tau["cluster"] = kcl;
    NumericMatrix ts(N, 1); for(long i = 0; i < N; ++i) ts(i, 0) = eta_row[i];
    { SEXP so = tau["samples"]; Rf_setAttrib(ts, R_DimNamesSymbol, Rf_getAttrib(so, R_DimNamesSymbol)); }
    tau["samples"] = ts;
    tau["diag_kres_moved"] = (double)mv; tau["diag_kres_kmoved"] = (double)km;
  }

  NumericVector get_tau_samples(){
    return tau_samples;
  }

  NumericVector get_tau_mu(){
    return tau["y"];
  }

  NumericVector get_tau_pi(){
    return tau["pi"];
  }

  NumericVector get_B_tau_samples(){
    return B_tau_samples;
  }

  NumericVector get_B_tau_mu(){
    return B_tau["y"];
  }

  NumericVector get_B_tau_pi(){
    return B_tau["pi"];
  }

  NumericVector get_B_tau_lambda(){
    return B_tau["lambda"];
  }


  NumericVector predict_expectation(NumericMatrix X_test, NumericMatrix Z_test, CharacterVector subject_id_test, IntegerVector row_id_test, bool keep_re = true){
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
      // 1) row-level cache (training or test)
      const int idx = row_index(row_id_i);
      if (idx >= 0)
        return tau_samples[idx];
      return urn_draw_eta();
    }else{
      return 0;
    }
  }




  NumericVector predict_sample(NumericMatrix X_test, NumericMatrix Z_test, CharacterVector subject_id_test, IntegerVector row_id_test, bool keep_re = true){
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

  // Log density of the value that predict_sample draws for a row (Sec 2.2.4): eta_ij' from the Polya urn
  // predictive (eq. 5) and, for a new subject, mu_i' from the urn of the random-effects DP (eq. 6) with
  // b_i' ~ MVN(mu_i', Sigma), all integrated out. This is the proposal density of the MH step in
  // sequential imputation; predict_probability_log (Table 1) is the density of the target.
  double proposal_log_density(double Y_test, double fX_test, const NumericVector& Zi,
                              const std::string& subject_id_test, int row_id_test) {
    if (row_index(row_id_test) >= 0)
      return predict_probability_log(Y_test, fX_test, Zi, subject_id_test, row_id_test);
    refresh_density_cache();
    // eta components (mean, variance, log weight), as drawn by predict_tau(tau): cached per model state
    const std::vector<double>& em = c_em; const std::vector<double>& ev = c_ev; const std::vector<double>& ew = c_ew;
    // z'b components (mean, variance, log weight), as drawn by predict_re
    std::vector<double> bm_, bv, bw;
    if (auto it = subject_to_B.find(subject_id_test); it != subject_to_B.end()) {
      bm_.push_back(dot_small(Zi, c_B_row[it->second])); bv.push_back(0.0); bw.push_back(0.0);
    } else {
      arma::vec z = as<arma::vec>(Zi);
      const double zSz = arma::as_scalar(z.t() * cov * z);
      if (CDP_re) {
        bm_.push_back(0.0); bv.push_back(zSz + c_re_lam * arma::as_scalar(z.t() * c_S0 * z)); bw.push_back(std::log(c_re_M / (c_re_M + c_re_N)));
        for (size_t h = 0; h < c_re_center.size(); ++h) {
          bm_.push_back(dot_small(Zi, c_re_center[h])); bv.push_back(zSz); bw.push_back(std::log(c_re_count[h] / (c_re_M + c_re_N)));
        }
      } else { bm_.push_back(0.0); bv.push_back(zSz); bw.push_back(0.0); }
    }
    double mx = -INFINITY; std::vector<double> lt;
    for (size_t a = 0; a < em.size(); ++a) for (size_t b = 0; b < bm_.size(); ++b) {
      lt.push_back(ew[a] + bw[b] + R::dnorm(Y_test, fX_test + em[a] + bm_[b], std::sqrt(ev[a] + bv[b] + sigma * sigma), true));
      mx = std::max(mx, lt.back());
    }
    double sm = 0.0; for (double v : lt) sm += std::exp(v - mx);
    return mx + std::log(sm);
  }

  double predict_probability_log(double Y_test,
                                 double fX_test,
                                 const NumericVector& Zi,
                                 const std::string& subject_id_test,
                                 int row_id_test) {

    auto clamp01 = [](double p){
      const double eps = 1e-15;
      if(p < eps) return eps;
      if(p > 1.0 - eps) return 1.0 - eps;
      return p;
    };

    auto logsumexp = [](const std::vector<double>& lt){
      double m = -INFINITY;
      for(double v : lt) m = std::max(m, v);
      if(!R_finite(m)) return m;
      double s = 0.0;
      for(double v : lt) s += std::exp(v - m);
      return m + std::log(s);
    };

    // -------- Case 1: in-sample row y_ij (condition on stored b_i and eta_ij) --------
    if (const int idx = row_index(row_id_test); idx >= 0) {

      double re_i = 0.0;
      (void)re_cached(row_id_test, re_i);

      const double eta_i = (CDP_residual ? tau_samples[idx] : 0.0);
      const double mu = fX_test + re_i + eta_i;

      if (!binary) {
        return R::dnorm(Y_test, mu, sigma, true);
      } else {
        if (Y_test != 0.0 && Y_test != 1.0) Rcpp::stop("Y_test must be 0 or 1 for binary probit.");
        const double p = clamp01(R::pnorm(mu, 0.0, 1.0, true, false));
        return (Y_test == 1.0) ? std::log(p) : std::log1p(-p);
      }
    }

    // Mixture atoms/weights, cached per model state
    refresh_density_cache();
    const std::vector<double>& eta_atom = c_eta_atom; const std::vector<double>& eta_w = c_eta_w;
    const int n_eta = (int)eta_atom.size();

    // -------- Case 2: out-of-sample row but in-sample subject y_ij' (integrate out eta only) --------
    if (auto itB = subject_to_B.find(subject_id_test); itB != subject_to_B.end()) {
      const double re_i = dot_small(Zi, c_B_row[itB->second]);
      const double base = fX_test + re_i;

      if (!binary) {
        std::vector<double> lt(n_eta);
        for (int h = 0; h < n_eta; ++h) {
          const double w = eta_w[h];
          lt[h] = (w <= 0.0) ? -INFINITY
          : std::log(w) + R::dnorm(Y_test, base + eta_atom[h], sigma, true);
        }
        return logsumexp(lt);
      } else {
        if (Y_test != 0.0 && Y_test != 1.0) Rcpp::stop("Y_test must be 0 or 1 for binary probit.");
        double p1 = 0.0;
        for (int h = 0; h < n_eta; ++h) {
          const double w = eta_w[h];
          if (w > 0.0) p1 += w * R::pnorm(base + eta_atom[h], 0.0, 1.0, true, false);
        }
        p1 = clamp01(p1);
        return (Y_test == 1.0) ? std::log(p1) : std::log1p(-p1);
      }
    }

    // -------- Case 3: out-of-sample subject y_i'j' (integrate out eta and b) --------
    arma::vec z = as<arma::vec>(Zi);
    const double zSz = arma::as_scalar(z.t() * cov * z);

    const std::vector<NumericVector>& mu_atom = c_mu_atom; const std::vector<double>& mu_w = c_mu_w;
    const int n_mu = (int)mu_atom.size();

    if (!binary) {
      const double sd = std::sqrt(zSz + sigma * sigma);

      std::vector<double> lt(n_eta * n_mu);
      int t = 0;
      for (int h = 0; h < n_eta; ++h) {
        const double we = eta_w[h];
        if (we <= 0.0) { t += n_mu; continue; }
        const double eta_h = eta_atom[h];

        for (int hb = 0; hb < n_mu; ++hb) {
          const double wb = mu_w[hb];
          if (wb <= 0.0) { lt[t++] = -INFINITY; continue; }

          const double zmu = dot_small(Zi, mu_atom[hb]);
          const double mean = fX_test + zmu + eta_h;

          lt[t++] = std::log(we) + std::log(wb) + R::dnorm(Y_test, mean, sd, true);
        }
      }
      return logsumexp(lt);

    } else {
      if (Y_test != 0.0 && Y_test != 1.0) Rcpp::stop("Y_test must be 0 or 1 for binary probit.");

      const double denom = std::sqrt(zSz + 1.0); // probit: latent variance fixed to 1
      double p1 = 0.0;

      for (int h = 0; h < n_eta; ++h) {
        const double we = eta_w[h];
        if (we <= 0.0) continue;
        const double eta_h = eta_atom[h];

        for (int hb = 0; hb < n_mu; ++hb) {
          const double wb = mu_w[hb];
          if (wb <= 0.0) continue;

          const double zmu = dot_small(Zi, mu_atom[hb]);
          const double arg = (fX_test + zmu + eta_h) / denom;

          p1 += we * wb * R::pnorm(arg, 0.0, 1.0, true, false);
        }
      }

      p1 = clamp01(p1);
      return (Y_test == 1.0) ? std::log(p1) : std::log1p(-p1);
    }
  }

  LogicalVector replace_indicator(double correct_prob){
    LogicalVector replace(X.nrow());
    if(CDP_residual){
      NumericVector CDP_residual_pi = tau["pi"];
      IntegerVector CDP_residual_cluster = tau["cluster"];
      for(int i = 0 ; i < X.nrow(); ++i){
        int k = CDP_residual_cluster[i];
        std::string n_str = std::to_string(k);
        const char *n = n_str.c_str();
        if(CDP_residual_pi.containsElementNamed(n)){
          if(CDP_residual_pi[n] < correct_prob){
            replace[i] = true;
          }
        }
      }
    }
    if(CDP_re){
      NumericVector CDP_re_pi = B_tau["pi"];
      IntegerVector CDP_re_cluster = B_tau["cluster"];
      //Rcout << CDP_re_cluster.length() << std::endl;
      for(int i = 0 ; i < X.nrow(); ++i){
        String name = subject_id[i];
        auto it = subject_to_B.find(std::string(name));
        if (it != subject_to_B.end()){
          long B_position = (int)(it->second);
          int k = CDP_re_cluster[B_position];
          std::string n_str = std::to_string(k);
          const char *n = n_str.c_str();
          if(CDP_re_pi.containsElementNamed(n)){
            if(CDP_re_pi[n] < correct_prob){
              replace[i] = true;
            }
          }
        }
      }
    }
    return replace;
  }


protected:
  double tol;

  Environment G;

  int d;
  bool binary;
  NumericVector Y_original;
  NumericVector Y;
  NumericMatrix X;
  NumericMatrix z;
  CharacterVector subject_id;
  IntegerVector row_id;

  long N;
  int p;
  int n_subject;

  std::unordered_map<std::string, int> subject_to_B;
  // Row caches keyed by the integer row id (2026-11-01; previously unordered_map<std::string, ...> keyed by to_string(row id),
  // which allocated a string per lookup): training-row index by row id (-1 = not a training row) and the cached z'b by row id
  std::vector<int> row_idx_by_id;
  std::vector<double> row_re_by_id;
  std::vector<char> row_re_known;
  int row_index(int rid) const { return (rid >= 0 && (size_t)rid < row_idx_by_id.size()) ? row_idx_by_id[rid] : -1; }
  bool re_cached(int rid, double& v) const { if(rid >= 0 && (size_t)rid < row_re_known.size() && row_re_known[rid]){ v = row_re_by_id[rid]; return true; } return false; }
  void re_cache(int rid, double v){ if(rid < 0) return; if((size_t)rid >= row_re_known.size()){ row_re_known.resize(rid + 1, 0); row_re_by_id.resize(rid + 1, 0.0); } row_re_known[rid] = 1; row_re_by_id[rid] = v; }
  void set_row_index(const IntegerVector& rid){ row_idx_by_id.clear(); for(int i = 0; i < rid.length(); ++i){ if(rid[i] < 0) continue; if((size_t)rid[i] >= row_idx_by_id.size()) row_idx_by_id.resize(rid[i] + 1, -1); row_idx_by_id[rid[i]] = i; } }
  void set_row_re(const IntegerVector& rid, const NumericVector& re_){ std::fill(row_re_known.begin(), row_re_known.end(), 0); for(int i = 0; i < rid.length(); ++i) re_cache(rid[i], re_[i]); }

public:
  // Cached mixture components of the proposal density and of the Table 1 density (2026-11-01): rebuilt from tau, B_tau and B
  // when the model state changed (invalidate_density_cache() at the end of every update), in the same order and with the
  // same arithmetic as the previous per-call extraction (which rebuilt table(cluster) and re-read the R lists at every row).
  long state_version = 0, density_cache_version = -1;
  std::vector<double> c_em, c_ev, c_ew;          // proposal: residual components (the new atom, then the occupied clusters by id)
  std::vector<double> c_eta_atom, c_eta_w;       // Table 1: residual atoms and weights by atom index
  double c_re_M = 0.0, c_re_N = 0.0, c_re_lam = 0.0; arma::mat c_S0;   // proposal: random-effects part (CDP_re)
  std::vector<NumericVector> c_re_center; std::vector<double> c_re_count;
  std::vector<NumericVector> c_mu_atom; std::vector<double> c_mu_w;    // Table 1 Case 3: random-effects atoms and weights
  std::vector<NumericVector> c_B_row;                                 // rows of B by subject index
  // the Polya-urn draw of predict_tau(): its cluster table, names, probabilities and parameters, cached per model state
  IntegerVector c_urn_nk; CharacterVector c_urn_names; NumericVector c_urn_prob; NumericMatrix c_urn_center;
  double c_urn_M = 0.0, c_urn_n = 0.0, c_urn_lambda = 0.0, c_urn_sigma = 0.0, c_urn_mu0 = 0.0; bool c_urn_has_sd = false;
  IntegerVector c_urn_re_nk; CharacterVector c_urn_re_names; NumericVector c_urn_re_prob; NumericMatrix c_urn_re_center; arma::vec c_urn_re_mu;
  void invalidate_density_cache(){ ++state_version; }
  void refresh_density_cache(){
    if(density_cache_version == state_version) return;
    c_em.clear(); c_ev.clear(); c_ew.clear(); c_eta_atom.clear(); c_eta_w.clear();
    if (CDP_residual) {
      const double M = tau["M"], n = as<NumericMatrix>(tau["samples"]).nrow(), lam = tau["lambda"], s = tau["sigma"];
      IntegerVector cl = as<IntegerVector>(tau["cluster"]); NumericMatrix ctr = tau["y"];
      std::map<int, int> counts; for(int i = 0; i < cl.length(); ++i) counts[cl[i]] += 1;   // table(cluster): ascending ids
      c_em.push_back(0.0); c_ev.push_back(lam * s * s); c_ew.push_back(std::log(M / (M + n)));
      for (auto& kv : counts) { c_em.push_back(ctr(kv.first, 0)); c_ev.push_back(0.0); c_ew.push_back(std::log(kv.second / (M + n))); }
      NumericVector ew = as<NumericVector>(tau["pi"]);
      for(int h = 0; h < ctr.nrow(); ++h) c_eta_atom.push_back(ctr(h, 0));
      c_eta_w.assign(ew.begin(), ew.end());
    } else { c_em.push_back(0.0); c_ev.push_back(0.0); c_ew.push_back(0.0); c_eta_atom.push_back(0.0); c_eta_w.push_back(1.0); }
    c_re_center.clear(); c_re_count.clear(); c_mu_atom.clear(); c_mu_w.clear();
    if (CDP_re) {
      c_re_M = B_tau["M"]; c_re_N = as<NumericMatrix>(B_tau["samples"]).nrow(); c_re_lam = B_tau["lambda"]; c_S0 = as<arma::mat>(B_tau["Sigma"]);
      IntegerVector cl = as<IntegerVector>(B_tau["cluster"]); NumericMatrix ctr = B_tau["y"];
      std::map<int, int> counts; for(int i = 0; i < cl.length(); ++i) counts[cl[i]] += 1;
      for (auto& kv : counts) { c_re_center.push_back(NumericVector(ctr(kv.first, _))); c_re_count.push_back((double)kv.second); }
      NumericVector mw = as<NumericVector>(B_tau["pi"]);
      for(int hb = 0; hb < ctr.nrow(); ++hb) c_mu_atom.push_back(NumericVector(ctr(hb, _)));
      c_mu_w.assign(mw.begin(), mw.end());
    } else { NumericVector zero(d); c_mu_atom.push_back(zero); c_mu_w.push_back(1.0); }
    c_B_row.clear(); for(int s2 = 0; s2 < B.nrow(); ++s2) c_B_row.push_back(NumericVector(B(s2, _)));
    if (CDP_residual) {   // predict_tau(tau, 1): the pieces it recomputes at every call
      c_urn_nk = table(as<IntegerVector>(tau["cluster"])); c_urn_names = c_urn_nk.names();
      List parameters = tau["parameters"]; c_urn_center = as<NumericMatrix>(tau["y"]);
      c_urn_n = as<NumericMatrix>(tau["samples"]).nrow(); c_urn_M = tau["M"];
      c_urn_prob = as<NumericVector>(c_urn_nk) / (as<double>(tau["M"]) + c_urn_n);
      c_urn_has_sd = parameters.containsElementNamed("sd");
      c_urn_lambda = as<double>(tau["lambda"]); c_urn_sigma = c_urn_has_sd ? as<double>(tau["sigma"]) : 0.0;
      c_urn_mu0 = c_urn_has_sd ? as<double>(parameters["mu"]) : 0.0;
    }
    if (CDP_re) {         // predict_tau(B_tau, 1)
      c_urn_re_nk = table(as<IntegerVector>(B_tau["cluster"])); c_urn_re_names = c_urn_re_nk.names();
      List parameters = B_tau["parameters"]; c_urn_re_center = as<NumericMatrix>(B_tau["y"]);
      c_urn_re_prob = as<NumericVector>(c_urn_re_nk) / (as<double>(B_tau["M"]) + c_re_N);
      c_urn_re_mu = as<arma::vec>(parameters["mu"]);
    }
    density_cache_version = state_version;
  }
  // The draw of predict_tau(tau, 1)(0, 0) and predict_tau(B_tau, 1)(0, _) with the cached table: the same random calls in
  // the same order (runif; rnorm or rmvnorm; sample), so the same draws as before.
  double urn_draw_eta(){
    refresh_density_cache();
    if(runif(1)[0] <= (c_urn_M / (c_urn_M + c_urn_n))){
      if(c_urn_has_sd) return R::rnorm(c_urn_mu0, sqrt(c_urn_lambda) * c_urn_sigma);
      Rcpp::stop("urn_draw_eta: the residual DP has no scalar sd");
    }
    std::string s = as<std::string>(sample(c_urn_names, 1, true, c_urn_prob)[0]);
    return c_urn_center(std::stoi(s), 0);
  }
  NumericVector urn_draw_mu(){
    refresh_density_cache();
    if(runif(1)[0] <= (c_re_M / (c_re_M + c_re_N))){
      arma::mat draw = rmvnorm(1, c_urn_re_mu, c_re_lam * c_S0);
      return wrap(draw.row(0));
    }
    std::string s = as<std::string>(sample(c_urn_re_names, 1, true, c_urn_re_prob)[0]);
    return NumericVector(c_urn_re_center(std::stoi(s), _));
  }
  // dot product of two vectors of length d (a Z row and a row of B or an atom) with the arithmetic of innerProduct(), which is
  // arma::dot on arma::vec copies: arma::op_dot::direct_dot is the routine arma::dot calls for dense vectors (two accumulators
  // for n <= 32, BLAS beyond). Raw pointers and the model's d, so the threaded density loops touch no Rcpp object.
  double dot_small(const NumericVector& a, const NumericVector& b) const {
    return arma::op_dot::direct_dot<double>((arma::uword)d, a.begin(), b.begin());
  }
  static inline double clamp01_s(double p){ const double eps = 1e-15; if(p < eps) return eps; if(p > 1.0 - eps) return 1.0 - eps; return p; }
  static inline double logsumexp_s(const std::vector<double>& lt){
    double m = -INFINITY; for(double v : lt) m = std::max(m, v);
    if(!R_finite(m)) return m;
    double s = 0.0; for(double v : lt) s += std::exp(v - m);
    return m + std::log(s);
  }
  // Table 1 density for Cases 1 and 2 without the R API (2026-11-01, threaded row loops): refresh_density_cache() must have
  // run on the main thread. Returns false for Case 3 (subject not in the training set) or an invalid binary value, which the
  // main thread then evaluates with predict_probability_log (same arithmetic).
  bool density_ts(double Y_test, double fX_test, const NumericVector& Zi, const std::string& subject_id_test, int row_id_test, double& out) const {
    if (const int idx = row_index(row_id_test); idx >= 0) {
      double re_i = 0.0; (void)re_cached(row_id_test, re_i);
      const double eta_i = (CDP_residual ? tau_samples[idx] : 0.0);
      const double mu = fX_test + re_i + eta_i;
      if (!binary) { out = R::dnorm(Y_test, mu, sigma, true); return true; }
      if (Y_test != 0.0 && Y_test != 1.0) return false;
      const double p = clamp01_s(R::pnorm(mu, 0.0, 1.0, true, false));
      out = (Y_test == 1.0) ? std::log(p) : std::log1p(-p); return true;
    }
    const auto itB = subject_to_B.find(subject_id_test);
    if (itB == subject_to_B.end()) return false;
    const double base = fX_test + dot_small(Zi, c_B_row[itB->second]);
    const int n_eta = (int)c_eta_atom.size();
    if (!binary) {
      std::vector<double> lt(n_eta);
      for (int h = 0; h < n_eta; ++h) { const double w = c_eta_w[h]; lt[h] = (w <= 0.0) ? -INFINITY : std::log(w) + R::dnorm(Y_test, base + c_eta_atom[h], sigma, true); }
      out = logsumexp_s(lt); return true;
    }
    if (Y_test != 0.0 && Y_test != 1.0) return false;
    double p1 = 0.0;
    for (int h = 0; h < n_eta; ++h) { const double w = c_eta_w[h]; if (w > 0.0) p1 += w * R::pnorm(base + c_eta_atom[h], 0.0, 1.0, true, false); }
    p1 = clamp01_s(p1);
    out = (Y_test == 1.0) ? std::log(p1) : std::log1p(-p1); return true;
  }
  // The quadratic forms of the proposal density for one row (main thread: Armadillo on an R vector), after refresh_density_cache()
  void proposal_quad_forms(const NumericVector& Zi, double& zSz, double& zS0z) const {
    arma::vec z = as<arma::vec>(Zi);
    zSz = arma::as_scalar(z.t() * cov * z);
    zS0z = CDP_re ? arma::as_scalar(z.t() * c_S0 * z) : 0.0;
  }
  // proposal_log_density without the R API (threaded q loops), given the row's quadratic forms; same arithmetic
  bool proposal_ts(double Y_test, double fX_test, const NumericVector& Zi, const std::string& subject_id_test, int row_id_test,
                   double zSz, double zS0z, double& out) const {
    if (row_index(row_id_test) >= 0) return density_ts(Y_test, fX_test, Zi, subject_id_test, row_id_test, out);
    std::vector<double> bm_, bv, bw;
    if (const auto it = subject_to_B.find(subject_id_test); it != subject_to_B.end()) {
      bm_.push_back(dot_small(Zi, c_B_row[it->second])); bv.push_back(0.0); bw.push_back(0.0);
    } else {
      if (CDP_re) {
        bm_.push_back(0.0); bv.push_back(zSz + c_re_lam * zS0z); bw.push_back(std::log(c_re_M / (c_re_M + c_re_N)));
        for (size_t h = 0; h < c_re_center.size(); ++h) {
          bm_.push_back(dot_small(Zi, c_re_center[h])); bv.push_back(zSz); bw.push_back(std::log(c_re_count[h] / (c_re_M + c_re_N)));
        }
      } else { bm_.push_back(0.0); bv.push_back(zSz); bw.push_back(0.0); }
    }
    double mx = -INFINITY; std::vector<double> lt;
    for (size_t a = 0; a < c_em.size(); ++a) for (size_t b = 0; b < bm_.size(); ++b) {
      lt.push_back(c_ew[a] + bw[b] + R::dnorm(Y_test, fX_test + c_em[a] + bm_[b], std::sqrt(c_ev[a] + bv[b] + sigma * sigma), true));
      mx = std::max(mx, lt.back());
    }
    double sm = 0.0; for (double v : lt) sm += std::exp(v - mx);
    out = mx + std::log(sm); return true;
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
  List tau_prop;

  List B_tau;
  NumericVector tau_samples;
  NumericMatrix B_tau_samples;

  bool CDP_residual;
  bool CDP_re;
  bool no_re = false;   // subject-level model without random effects (constructor flag)
  arn tn_gen;  // R-RNG-backed generator for the probit latent rtnorm draws
  NumericVector re;
  arma::vec re_arma;

  NumericVector random_test;
  NumericVector re_test;

  arma::mat cov;

};
