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


#ifndef BMTREES_H_
#define BMTREES_H_
#include "bmtrees.h"
#endif


#ifndef BMLMM_H_
#define BMLMM_H_
#include "bmlmm.h"
#endif
#include <set>
#include <string>

#ifndef BM_H_
#define BM_H_
#include "bm.h"
#endif

#ifndef BCART_MCMC_H_
#define BCART_MCMC_H_
#include "bcart_mcmc.h"
#endif

#ifndef UPDATE_H_
#define UPDATE_H_
#include <Rcpp.h>
#include "create_subject_to_B.h"
#include "DP.h"
#include "cal_random_effects.h"
#include "update_B.h"
#include "update_Covariance.h"
#include <cmath>
#endif

#include <vector>
#include <ctime>
#include <thread>
#include <atomic>
#include <chrono>
#include <cstdlib>
// rk_* implementations come from BART/randomkit.cpp, which sourceCpp (and
// R CMD SHLIB) compiles as its own translation unit from the source tree.

// #ifdef _OPENMP
// #include <omp.h>
// #endif

// [[Rcpp::depends(RcppProgress)]]
#include <progress.hpp>
#include <progress_bar.hpp>


using namespace Rcpp;




// [[Rcpp::export]]
List sequential_imputation_cpp(NumericMatrix X, NumericVector Y, LogicalVector type, NumericMatrix Z, CharacterVector subject_id, LogicalMatrix R, bool outcome_BMTrees = true, bool binary_outcome = false, int nburn = 0, int npost = 3, int skip = 1, bool verbose = true, bool CDP_residual = false, bool CDP_re = false, Nullable<long> seed = R_NilValue, double tol = 1e-20, int ncores = 0, int ntrees = 200, double k = 2.0, double pi_CDP = 0.9, double correct_prob = 0, Nullable<List> cdp_control = R_NilValue, Nullable<LogicalVector> time_invariant = R_NilValue) {
  //Rcpp::Environment base("package:base");
  //Rcpp::Environment G = Rcpp::Environment::global_env();

  int n = X.nrow();
  int p = X.cols();
  List imputation_X_DP = List::create();
  List imputation_Y_DP = List::create();
  NumericMatrix posterior_beta(npost, X.cols());
  NumericVector posterior_sigma(npost);
  // state of the outcome model at every kept iteration, for convergence diagnostics: the residual CDP (M, lambda,
  // number of occupied clusters), the random-effects CDP (the same three) and the random-effects covariance Sigma
  int d_re = Z.cols();
  int n_cdp = 3 * (int)CDP_residual + 3 * (int)CDP_re + d_re * (d_re + 1) / 2;
  NumericMatrix posterior_cdp(npost, n_cdp);
  {
    CharacterVector cdp_names(n_cdp); int c = 0;
    if(CDP_residual){ cdp_names[c++] = "M"; cdp_names[c++] = "lambda"; cdp_names[c++] = "K_residual"; }
    if(CDP_re){ cdp_names[c++] = "M_re"; cdp_names[c++] = "B_lambda"; cdp_names[c++] = "K_re"; }
    for(int a = 0; a < d_re; ++a) for(int b = a; b < d_re; ++b) cdp_names[c++] = "Sigma_" + std::to_string(a + 1) + "_" + std::to_string(b + 1);
    colnames(posterior_cdp) = cdp_names;
  }
  auto n_occupied = [](List& t){ IntegerVector cl = t["cluster"]; std::set<int> s(cl.begin(), cl.end()); return (double)s.size(); };
  auto store_cdp = [&](int r, List& ps){
    int c = 0;
    if(CDP_residual){ List t = ps["tau"]; posterior_cdp(r, c++) = (double)t["M"]; posterior_cdp(r, c++) = (double)t["lambda"]; posterior_cdp(r, c++) = n_occupied(t); }
    if(CDP_re){ List bt = ps["B_tau"]; posterior_cdp(r, c++) = (double)bt["M"]; posterior_cdp(r, c++) = (double)bt["lambda"]; posterior_cdp(r, c++) = n_occupied(bt); }
    NumericMatrix S = ps["Sigma"];
    for(int a = 0; a < d_re; ++a) for(int b = a; b < d_re; ++b) posterior_cdp(r, c++) = S(a, b);
  };
  int  skip_indicator = -1;

  std::vector<bm*> chain_collection;
  bool outcome_is_missing = (sum(R(_, p)) != 0);

  if (outcome_is_missing){
    Rcout << "Outcome variable has missing values" << std::endl;
  }

  LogicalVector Y_miss_ind = R(_,p);
  LogicalVector Y_obs_ind = 1 - R(_,p);

  LogicalMatrix replace(n, p);

  bool intercept = (sum(R(_, 0)) == 0) && (0 == sd(X(_, 0)));
  CharacterVector X_names = colnames(X);

  // ---- time-invariant (subject-level) covariates, 2026-11-01 ---------------------------------------------------------------
  // time_invariant[c] marks column c as one value per subject. The R wrapper orders the columns as C (time-invariant and fully
  // observed, incl. the intercept) -> S (time-invariant with missing values) -> visit-level columns -> Y, and fills every row
  // of a subject with its observed value, so for an S column the missingness indicator is constant within subject. An S
  // column gets a subject-level model (one row per subject, no random effects: bmtrees with no_re) and is imputed ONCE per
  // subject, with the likelihood of every later variable summed over the subject's rows; the visit-level loop skips it.
  // Without missing time-invariant covariates (n_S = 0) nothing below changes the sampler.
  LogicalVector ti(p, false);
  if(time_invariant.isNotNull()){
    ti = LogicalVector(time_invariant.get());
    if(ti.length() != p) Rcpp::stop("time_invariant must have one entry per column of X");
  }
  std::vector<int> S_cols;
  int first_visit_col = p;
  for(int c = 0; c < p; ++c){
    if(ti[c]){ if(sum(R(_, c)) > 0) S_cols.push_back(c); }
    else if(first_visit_col == p) first_visit_col = c;
  }
  const int n_S = (int)S_cols.size();
  if(n_S > 0){   // the layout matters only then (without missing time-invariant covariates the R wrapper keeps the old ordering)
    if(S_cols[0] == 0) Rcpp::stop("a time-invariant covariate with missing values cannot be the first column");
    for(int c = first_visit_col; c < p; ++c) if(ti[c]) Rcpp::stop("time-invariant covariates must precede every visit-level covariate");
    for(int c = S_cols[0]; c < first_visit_col; ++c) if(sum(R(_, c)) == 0) Rcpp::stop("fully observed time-invariant covariates must precede the time-invariant ones with missing values");
  }
  if(n_S > 0 && correct_prob > 0) Rcpp::stop("correct_prob > 0 is not supported with missing time-invariant covariates");
  std::unordered_map<std::string, int> subj_index = create_subject_to_B(subject_id);   // subjects in order of first appearance
  const int n_subj = (int)subj_index.size();
  std::vector<std::vector<int>> rows_of(n_subj);
  IntegerVector first_row(n_subj, -1);
  for(int k2 = 0; k2 < n; ++k2){ int s = subj_index[std::string(subject_id[k2])]; rows_of[s].push_back(k2); if(first_row[s] < 0) first_row[s] = k2; }
  CharacterVector subj_names(n_subj);
  for(auto& kv : subj_index) subj_names[kv.second] = kv.first;
  NumericMatrix Xs(n_subj, p);                       // subject-level copy of X: the first row of every subject
  for(int s = 0; s < n_subj; ++s) for(int j = 0; j < p; ++j) Xs(s, j) = X(first_row[s], j);
  NumericMatrix Z0(n_subj, 1);                       // zero random-effects design of the subject-level models
  // per-row random-effects design and subject id as C++ objects, built once (2026-11-01; previously allocated at every density evaluation)
  std::vector<NumericVector> Zrow(n); std::vector<std::string> sid(n);
  for(int k2 = 0; k2 < n; ++k2){ Zrow[k2] = Z(k2, _); sid[k2] = std::string(subject_id[k2]); }
  std::vector<std::string> subj_str(n_subj);
  for(int s = 0; s < n_subj; ++s) subj_str[s] = std::string(subj_names[s]);
  IntegerVector sid_all = seqC(0, n_subj - 1);       // row ids of the subject-level models = subject index
  for(int c = 0; c < p; ++c) if(ti[c]) for(int s = 0; s < n_subj; ++s) for(int k2 : rows_of[s])
    if(X(k2, c) != Xs(s, c) || R(k2, c) != R(first_row[s], c)) Rcpp::stop("time-invariant column %d is not constant within subject", c + 1);
  if(n_S > 0 && verbose) Rcout << "time-invariant covariates with missing values: " << n_S << " (imputed once per subject)" << std::endl;

  // ---- threaded predictions in the imputation step (2026-11-01) ------------------------------------------------------------
  // With ncores > 1 the predict_fix calls of one block (one per model: the column's own model, the downstream covariate
  // models, the outcome model) run in worker threads, pure C++ into preallocated buffers, with the same arithmetic as the
  // serial path, so the results are bitwise identical to ncores = 1; every random draw stays on this thread in its original
  // order. SBMTREES_PAR_IMPUTE_ONLY=1 keeps the tree updates serial and threads only this step (for that check).
  const char* par_env = std::getenv("SBMTREES_PAR_IMPUTE_ONLY");
  const bool par_impute_only = (par_env != nullptr) && std::string(par_env) == "1";
  const int ncores_update = par_impute_only ? 1 : ncores;
  double secs_update = 0.0, secs_impute = 0.0, secs_pred = 0.0, secs_dens = 0.0, secs_prop = 0.0;   // parts of the imputation step: prediction batches, density loops, proposals (draw + proposal density)
  struct PredJob { bm* model; NumericMatrix X; NumericVector out; };
  // joins the threads of a pool when its scope unwinds early (thread creation failed, an exception on the main thread): the
  // destructor of a vector of joinable std::thread objects would otherwise call std::terminate
  struct PoolJoiner { std::vector<std::thread>& p; ~PoolJoiner(){ for(auto& th : p) if(th.joinable()) th.join(); } };
  // row blocks of the threaded density loops: about four blocks per thread (rows differ in cost, Case 1 vs Case 2), at least 16 rows
  auto block_size = [&](size_t nr){ return std::max<size_t>(16, (nr + 4 * (size_t)ncores - 1) / (4 * (size_t)ncores)); };
  // Table 1 densities of one model on a set of rows (global row ids), values yv and fixed parts fv: serial in row order when
  // ncores = 1, else in row blocks on worker threads (Cases 1 and 2, no R API), the Case 3 rows afterwards on this thread.
  auto run_densities = [&](bm* model, const std::vector<int>& rows, const std::vector<double>& yv, const NumericVector& fv, std::vector<double>& out){
    const auto t_d0 = std::chrono::steady_clock::now();
    struct DensTimer { const std::chrono::steady_clock::time_point& t0; double& acc; ~DensTimer(){ acc += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); } } dens_timer{t_d0, secs_dens};
    const size_t nr = rows.size(); out.assign(nr, 0.0);
    if(ncores <= 1 || nr < 64){
      for(size_t t = 0; t < nr; ++t) out[t] = model->predict_probability_log(yv[t], fv[t], Zrow[rows[t]], sid[rows[t]], rows[t]);
      return;
    }
    model->refresh_density_cache();
    std::vector<char> done(nr, 0);
    const size_t blk = block_size(nr), nblk = (nr + blk - 1) / blk;
    const int nt = std::min((int)nblk, ncores);
    std::atomic<size_t> next_blk(0);
    std::atomic<bool> thread_err(false);
    {
      std::vector<std::thread> pool; PoolJoiner joiner{pool}; pool.reserve(nt);
      for(int t = 0; t < nt; ++t)
        pool.emplace_back([&]{
          try {
            size_t b;
            while((b = next_blk.fetch_add(1)) < nblk){
              const size_t lo = b * blk, hi = std::min(nr, lo + blk);
              for(size_t t2 = lo; t2 < hi; ++t2){
                double v;
                if(model->density_ts(yv[t2], fv[t2], Zrow[rows[t2]], sid[rows[t2]], rows[t2], v)){ out[t2] = v; done[t2] = 1; }
              }
            }
          } catch (...) { thread_err = true; }
        });
    }
    if(thread_err) Rcpp::stop("Error inside the threaded density evaluation.");
    for(size_t t = 0; t < nr; ++t) if(!done[t]) out[t] = model->predict_probability_log(yv[t], fv[t], Zrow[rows[t]], sid[rows[t]], rows[t]);
  };
  // proposal densities of one (continuous) model at the proposed and at the current values of its missing rows
  auto run_proposal_densities = [&](bm* model, const std::vector<int>& rows, const std::vector<double>& y_new, const std::vector<double>& y_cur,
                                    const NumericVector& fv, std::vector<double>& q_new, std::vector<double>& q_cur){
    const size_t nr = rows.size(); q_new.assign(nr, 0.0); q_cur.assign(nr, 0.0);
    if(ncores <= 1 || nr < 64){
      for(size_t t = 0; t < nr; ++t){
        q_new[t] = model->proposal_log_density(y_new[t], fv[t], Zrow[rows[t]], sid[rows[t]], rows[t]);
        q_cur[t] = model->proposal_log_density(y_cur[t], fv[t], Zrow[rows[t]], sid[rows[t]], rows[t]);
      }
      return;
    }
    model->refresh_density_cache();
    std::vector<double> zSz(nr), zS0z(nr);
    for(size_t t = 0; t < nr; ++t) model->proposal_quad_forms(Zrow[rows[t]], zSz[t], zS0z[t]);
    std::vector<char> done(nr, 0);
    const size_t blk = block_size(nr), nblk = (nr + blk - 1) / blk;
    const int nt = std::min((int)nblk, ncores);
    std::atomic<size_t> next_blk(0);
    std::atomic<bool> thread_err(false);
    {
      std::vector<std::thread> pool; PoolJoiner joiner{pool}; pool.reserve(nt);
      for(int t = 0; t < nt; ++t)
        pool.emplace_back([&]{
          try {
            size_t b;
            while((b = next_blk.fetch_add(1)) < nblk){
              const size_t lo = b * blk, hi = std::min(nr, lo + blk);
              for(size_t t2 = lo; t2 < hi; ++t2){
                double v1, v2;
                if(model->proposal_ts(y_new[t2], fv[t2], Zrow[rows[t2]], sid[rows[t2]], rows[t2], zSz[t2], zS0z[t2], v1) &&
                   model->proposal_ts(y_cur[t2], fv[t2], Zrow[rows[t2]], sid[rows[t2]], rows[t2], zSz[t2], zS0z[t2], v2)){ q_new[t2] = v1; q_cur[t2] = v2; done[t2] = 1; }
              }
            }
          } catch (...) { thread_err = true; }
        });
    }
    if(thread_err) Rcpp::stop("Error inside the threaded proposal-density evaluation.");
    for(size_t t = 0; t < nr; ++t) if(!done[t]){
      q_new[t] = model->proposal_log_density(y_new[t], fv[t], Zrow[rows[t]], sid[rows[t]], rows[t]);
      q_cur[t] = model->proposal_log_density(y_cur[t], fv[t], Zrow[rows[t]], sid[rows[t]], rows[t]);
    }
  };
  auto run_predictions = [&](std::vector<PredJob>& jobs){
    const auto t_pred0 = std::chrono::steady_clock::now();
    struct PredTimer { const std::chrono::steady_clock::time_point& t0; double& acc; ~PredTimer(){ acc += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); } } pred_timer{t_pred0, secs_pred};
    if(ncores <= 1 || jobs.size() < 2){ for(auto& jb : jobs) jb.out = jb.model->predict_fix(jb.X); return; }
    const size_t J = jobs.size();
    std::vector<std::vector<double>> xt(J), res(J);
    std::vector<size_t> todo;
    for(size_t j = 0; j < J; ++j){
      if(!jobs[j].model->predict_fix_threadable()) continue;
      const int nr = jobs[j].X.nrow(), nc = jobs[j].X.ncol();
      xt[j].resize((size_t)nr * nc); res[j].resize(nr);
      for(int r2 = 0; r2 < nr; ++r2) for(int c2 = 0; c2 < nc; ++c2) xt[j][(size_t)r2 * nc + c2] = jobs[j].X(r2, c2);
      todo.push_back(j);
    }
    if(todo.size() >= 2){
      const int nt = std::min((int)todo.size(), ncores);
      std::atomic<size_t> next_job(0);
      std::atomic<bool> thread_err(false);
      std::vector<std::thread> pool; PoolJoiner joiner{pool}; pool.reserve(nt);
      for(int t = 0; t < nt; ++t)
        pool.emplace_back([&]{
          size_t q;
          while((q = next_job.fetch_add(1)) < todo.size()){
            try { const size_t j = todo[q]; jobs[j].model->predict_fix_into(xt[j].data(), res[j].size(), res[j].data()); }
            catch (...) { thread_err = true; }
          }
        });
      for(auto& th : pool) th.join();
      if(thread_err) Rcpp::stop("Error inside threaded prediction.");
    }else{
      for(size_t j : todo) jobs[j].model->predict_fix_into(xt[j].data(), res[j].size(), res[j].data());
    }
    for(size_t j = 0; j < J; ++j){
      if(res[j].size()) jobs[j].out = NumericVector(res[j].begin(), res[j].end());
      else jobs[j].out = jobs[j].model->predict_fix(jobs[j].X);   // e.g. the linear outcome model: on this thread, as before
    }
    if(std::getenv("SBMTREES_CHECK_PAR") != nullptr){   // debugging: compare the threaded predictions with the serial ones
      for(size_t j = 0; j < J; ++j) if(res[j].size()){
        NumericVector ref = jobs[j].model->predict_fix(jobs[j].X); double md = 0; int first = -1;
        for(int k2 = 0; k2 < ref.length(); ++k2){ double dd = std::fabs(ref[k2] - jobs[j].out[k2]); if(dd > md) md = dd; if(dd > 0 && first < 0) first = k2; }
        if(md > 0) Rcout << "CHECK_PAR job " << j << " rows " << ref.length() << " cols " << jobs[j].X.ncol() << " max diff " << md << " first at " << first << " ref " << ref[first] << " thr " << jobs[j].out[first] << std::endl;
      }
    }
  };
  // Which covariate models are fitted and updated (model i is the conditional model of column i + 1; the outcome model always
  // exists): a column with missing values; every column when outliers are corrected; every visit-level column when some
  // time-invariant column has missing values (its likelihood enters the subject-level draw); and a fully observed column that
  // comes after a column with missing values (possible with reordering = FALSE), whose model is evaluated downstream of that
  // column's update.
  std::vector<bool> has_model(p, true);
  { bool missing_before = false;
    for(int i = 0; i < p - 1; ++i){
      const bool miss_i = sum(R(_, i + 1)) > 0;
      has_model[i] = (correct_prob > 0) || miss_i || (n_S > 0 && !ti[i + 1]) || missing_before;
      if(miss_i) missing_before = true;
    } }
  if (true){
    Rcout << "Start initializing models" << std::endl;
    Rcout << std::endl;
  }
  for(int i = 0; i < p; ++i){
    if(i == p - 1){
      // fit outcome model
      NumericVector Y_obs = Y[Y_obs_ind];

      NumericMatrix X_obs = row_matrix(X, Y_obs_ind);
      NumericMatrix Z_obs = row_matrix(Z, Y_obs_ind);
      CharacterVector subject_id_obs = subject_id[Y_obs_ind];
      IntegerVector row_id_obs = seqC(0, Y.length() - 1)[Y_obs_ind];
      if(outcome_BMTrees){
        chain_collection.push_back(new bmtrees(clone(Y_obs), clone(X_obs), clone(Z_obs), clone(subject_id_obs), clone(row_id_obs), binary_outcome, CDP_residual, CDP_re, tol, ntrees, k, pi_CDP, true, cdp_control));
      }else{
        chain_collection.push_back(new bmlmm(clone(Y_obs), clone(X_obs), clone(Z_obs), clone(subject_id_obs), clone(row_id_obs), binary_outcome, CDP_residual, CDP_re, tol, ntrees, k, pi_CDP, true, cdp_control));
      }
      break;
    }

    if(ti[i + 1] && sum(R(_, i + 1)) > 0){
      // S column: subject-level model, rows = the subjects with the value observed, predictors = columns 0..i of Xs, Z = 0, no random effects
      LogicalVector obs_s(n_subj);
      for(int s = 0; s < n_subj; ++s) obs_s[s] = !R(first_row[s], i + 1);
      NumericMatrix Xs_t = Xs(_, Range(0, i));
      NumericMatrix Xs_train = row_matrix(Xs_t, obs_s);
      NumericVector ys = Xs(_, i + 1);
      NumericVector ys_train = ys[obs_s];
      NumericMatrix Z0_train = row_matrix(Z0, obs_s);
      CharacterVector sid_train = subj_names[obs_s];
      IntegerVector rid_train = sid_all[obs_s];
      bool bin_s = (type[i + 1] == true);
      chain_collection.push_back(new bmtrees(clone(ys_train), clone(Xs_train), clone(Z0_train), clone(sid_train), clone(rid_train), bin_s, CDP_residual, false, tol, ntrees, bin_s ? 2.0 : k, pi_CDP, true, cdp_control, true));
      continue;
    }
    NumericMatrix X_t = X(_, Range(0,i));
    NumericMatrix X_train = row_matrix(X_t, !R(_,i+1));
    NumericVector y_t = X(_, i + 1);
    NumericVector y_train = y_t[!R(_,i+1)];
    NumericMatrix Z_train = row_matrix(Z, !R(_,i+1));
    CharacterVector subject_id_train = subject_id[!R(_,i+1)];
    IntegerVector row_id_obs = seqC(0, y_t.length() - 1)[!R(_,i+1)];
    if(type[i+1] == true){
      chain_collection.push_back(new bmtrees(clone(y_train), clone(X_train), clone(Z_train), clone(subject_id_train), clone(row_id_obs), true, CDP_residual, CDP_re, tol, ntrees, 2.0, pi_CDP, has_model[i], cdp_control));
    }else{
      chain_collection.push_back(new bmtrees(clone(y_train), clone(X_train), clone(Z_train), clone(subject_id_train), clone(row_id_obs), false, CDP_residual, CDP_re, tol, ntrees, k, pi_CDP, has_model[i], cdp_control));
    }

  }

  if (verbose){
    Rcout << std::endl;
    Rcout << "Complete initialization" << std::endl;
    Rcout << std::endl;
  }

  if(ncores_update > 1){
    // Seed each model's rk stream from the R RNG while still serial, so the
    // threaded tree updates are reproducible given the R seed.
    for(size_t c = 0; c < chain_collection.size(); ++c)
      chain_collection[c]->seed_tree_rng();
  }

  Progress progr(nburn + npost, !verbose);
  for (int step = 0; step < nburn + npost; ++step){
    if (Progress::check_abort()) Rcpp::stop("Interrupted");

    progr.increment();
    if(step >= nburn){
      if (step == nburn)
        skip_indicator = 0;
      skip_indicator = skip_indicator + 1;
    }

    const auto t_iter0 = std::chrono::steady_clock::now();
    // start to update model
    if(verbose){
      Rcout << "*********************************************" << std::endl;
      Rcout << step + 1 << "/" << nburn + npost << std::endl;
      Rcout << "Start model training" << std::endl;
    }



    for(int i = 0; i < p; ++i){
      if(i == p - 1 ){
        NumericMatrix X_train = row_matrix(X, Y_obs_ind);
        NumericVector y_train = Y[Y_obs_ind];

        chain_collection[i]->update_X_Y(clone(X_train), clone(y_train));
      }else if(ti[i + 1]){
        if(sum(R(_, i + 1)) != 0){   // S column: subject-level rows with the current imputed values of the preceding columns
          LogicalVector obs_s(n_subj);
          for(int s = 0; s < n_subj; ++s) obs_s[s] = !R(first_row[s], i + 1);
          NumericMatrix Xs_t = Xs(_, Range(0, i));
          NumericMatrix Xs_train = row_matrix(Xs_t, obs_s);
          NumericVector ys = Xs(_, i + 1);
          NumericVector ys_train = ys[obs_s];
          chain_collection[i]->update_X_Y(clone(Xs_train), clone(ys_train));
        }
      }else{
        if(has_model[i]){   // visit-level column with a conditional model (see has_model): rows with the value observed, current predictors
          NumericMatrix X_t = X(_, Range(0,i));
          NumericMatrix X_train = row_matrix(X_t, !R(_,i+1));
          NumericVector y_t = X(_, i + 1);
          NumericVector y_train = y_t[!R(_,i+1)];

          chain_collection[i]->update_X_Y(clone(X_train), clone(y_train));
        }
      }
    }


    if(ncores_update > 1){
      // Threaded update: only the BART draws (pure C++, per-model rk streams)
      // run in the worker pool; every R-API step (set_data prep, Rcpp
      // finalize, DP/B updates, posterior recording) stays on this thread.
      std::vector<int> todo;
      for(int i = 0; i < p; ++i){
        if(i == p - 1)
          todo.push_back(i);
        else if(has_model[i])
          todo.push_back(i);
      }
      for(size_t j = 0; j < todo.size(); ++j)
        chain_collection[todo[j]]->update_tree_prep();
      {
        int nt = std::min((int)todo.size(), ncores_update);
        std::atomic<size_t> next_job(0);
        std::atomic<bool> thread_err(false);
        std::vector<std::thread> pool; PoolJoiner joiner{pool}; pool.reserve(nt);
        for(int t = 0; t < nt; ++t)
          pool.emplace_back([&]{
            size_t j;
            while((j = next_job.fetch_add(1)) < todo.size()){
              try {
                chain_collection[todo[j]]->update_tree_core();
              } catch (...) {
                thread_err = true;
              }
            }
          });
        for(auto& th : pool) th.join();
        if(thread_err)
          Rcpp::stop("Error inside threaded BART update.");
      }
      for(size_t j = 0; j < todo.size(); ++j){
        int i = todo[j];
        chain_collection[i]->update_tree_post();
        chain_collection[i]->update_rest(false);
        if(i == p - 1){
          if(step >= nburn){
            List posterior_s = chain_collection[p - 1]->posterior_sampling();
            posterior_sigma[step - nburn] = as<double>(posterior_s["sigma"]);
            store_cdp(step - nburn, posterior_s);
            if(!outcome_BMTrees){
              posterior_beta(step - nburn, _) = as<NumericVector>(posterior_s["beta"]);
            }
          }
          if(correct_prob > 0)
            replace = replace_column(replace, p - 1, Y_obs_ind, chain_collection[p - 1]->replace_indicator(correct_prob));
        }else{
          if(correct_prob > 0)
            replace = replace_column(replace, i, Y_obs_ind, chain_collection[i]->replace_indicator(correct_prob));
        }
      }
    }else{
    if(verbose)
      Rcout << "single core" << std::endl;
    for(int i = 0; i < p; ++i){
      if(i == p - 1 ){
        if(verbose)
          Rcout << "fit outcome model" << std::endl;
        chain_collection[i]->update_all(false);
        //List posterior_s = chain_collection[p - 1]->posterior_sampling();
        //Rcout << as<NumericVector>(posterior_s["beta"]) << std::endl;
        if(step >= nburn){
          List posterior_s = chain_collection[p - 1]->posterior_sampling();

          posterior_sigma[step - nburn] = as<double>(posterior_s["sigma"]);
          store_cdp(step - nburn, posterior_s);
          if(!outcome_BMTrees){
            posterior_beta(step - nburn, _) = as<NumericVector>(posterior_s["beta"]);
            //Rcout << as<NumericVector>(posterior_s["beta"]) << std::endl;
          }
        }
        if(correct_prob > 0)
         replace = replace_column(replace, p - 1, Y_obs_ind, chain_collection[p - 1]->replace_indicator(correct_prob));
      }else{
        if(has_model[i]){
          if(verbose)
            Rcout << "fit model for " << i + 1 + int(!intercept) << "th covariates" << std::endl;
          chain_collection[i]->update_all(false);
        }
        if(correct_prob > 0)
         replace = replace_column(replace, i, Y_obs_ind, chain_collection[i]->replace_indicator(correct_prob));
      }
    }
    }

    const auto t_mid = std::chrono::steady_clock::now();
    secs_update += std::chrono::duration<double>(t_mid - t_iter0).count();
    if(verbose){
      Rcout << "Finish model training" << std::endl;
      Rcout << std::endl;
      Rcout << "Start imputation:" << std::endl;
    }

    // ---- time-invariant covariates with missing values: one draw per subject (2026-11-01) ----
    // Target: the full conditional of the subject's value = its own (subject-level) model x the later time-invariant models
    // (one term each) x every visit-level model and the outcome model at every row of the subject (their current values,
    // imputed or observed). Binary: Gibbs between the current and the flipped value, exactly as the visit-level update
    // (Table 1 densities). Continuous: the MH step of the visit-level update (proposal = the draw of Sec 2.2.4 from the own
    // model, target = Table 1, no cancellation assumed), one proposal per subject. The draw is written to every row.
    for(int c : S_cols){
      const int im = c - 1;                                   // model index of column c
      std::vector<int> Ms;
      for(int s = 0; s < n_subj; ++s) if(R(first_row[s], c)) Ms.push_back(s);
      const int nM = (int)Ms.size();
      if(nM == 0) continue;
      std::vector<int> rowsM, owner;                          // the rows of these subjects and, per row, its index in Ms
      for(int t = 0; t < nM; ++t) for(int k2 : rows_of[Ms[t]]){ rowsM.push_back(k2); owner.push_back(t); }
      const int nR = (int)rowsM.size();
      NumericVector z0(1);                                    // Z = 0 of the subject-level models
      // total log-likelihood of everything downstream, per subject, with column c set to vals (also returns the own model's f at the subject rows)
      auto loglik = [&](const NumericVector& vals, NumericVector& self_fx) -> NumericVector {
        NumericVector out(nM);
        NumericMatrix XsM(nM, p);
        for(int t = 0; t < nM; ++t){ for(int j = 0; j < p; ++j) XsM(t, j) = Xs(Ms[t], j); XsM(t, c) = vals[t]; }
        NumericMatrix XM(nR, p);
        for(int u = 0; u < nR; ++u){ for(int j = 0; j < p; ++j) XM(u, j) = X(rowsM[u], j); XM(u, c) = vals[owner[u]]; }
        // predictions of every model that depends on the column, one batch (threaded when ncores > 1)
        std::vector<PredJob> jb;
        { NumericMatrix XsM_c = XsM(_, Range(0, c - 1)); jb.push_back({chain_collection[im], XsM_c, NumericVector()}); }
        std::vector<int> later;
        for(int h : S_cols) if(h > c){ later.push_back(h); NumericMatrix XsM_h = XsM(_, Range(0, h - 1)); jb.push_back({chain_collection[h - 1], XsM_h, NumericVector()}); }
        for(int v = first_visit_col; v < p; ++v){ NumericMatrix XM_v = XM(_, Range(0, v - 1)); jb.push_back({chain_collection[v - 1], XM_v, NumericVector()}); }
        jb.push_back({chain_collection[p - 1], XM, NumericVector()});
        run_predictions(jb);
        size_t q = 0;
        { // the column's own model (one term per subject)
          self_fx = jb[q++].out;
          for(int t = 0; t < nM; ++t) out[t] += chain_collection[im]->predict_probability_log(vals[t], self_fx[t], z0, subj_str[Ms[t]], Ms[t]);
        }
        for(int h : later){   // later time-invariant columns with missing values (one term per subject)
          NumericVector fh = jb[q++].out;
          for(int t = 0; t < nM; ++t) out[t] += chain_collection[h - 1]->predict_probability_log(XsM(t, h), fh[t], z0, subj_str[Ms[t]], Ms[t]);
        }
        std::vector<double> yv(nR), dens;
        for(int v = first_visit_col; v < p; ++v){   // every visit-level column (fully observed ones included): one term per row
          for(int u = 0; u < nR; ++u) yv[u] = XM(u, v);
          run_densities(chain_collection[v - 1], rowsM, yv, jb[q++].out, dens);
          for(int u = 0; u < nR; ++u) out[owner[u]] += dens[u];
        }
        { // the outcome model: one term per row
          for(int u = 0; u < nR; ++u) yv[u] = Y[rowsM[u]];
          run_densities(chain_collection[p - 1], rowsM, yv, jb[q++].out, dens);
          for(int u = 0; u < nR; ++u) out[owner[u]] += dens[u];
        }
        return out;
      };
      NumericVector cur(nM), alt(nM);
      for(int t = 0; t < nM; ++t) cur[t] = Xs(Ms[t], c);
      const bool bin_c = (type[c] == true);
      if(bin_c){
        for(int t = 0; t < nM; ++t) alt[t] = 1.0 - cur[t];
      }else{   // the proposal: the draw of Sec 2.2.4 from the column's own model at the subject rows
        NumericMatrix XsM_c(nM, c);
        for(int t = 0; t < nM; ++t) for(int j = 0; j < c; ++j) XsM_c(t, j) = Xs(Ms[t], j);
        CharacterVector sidM(nM); IntegerVector ridM(nM);
        for(int t = 0; t < nM; ++t){ sidM[t] = subj_names[Ms[t]]; ridM[t] = Ms[t]; }
        NumericMatrix Z0M(nM, 1);
        alt = chain_collection[im]->predict_sample(XsM_c, Z0M, sidM, ridM);
      }
      NumericVector fx_cur, fx_alt;
      NumericVector ll_cur = loglik(cur, fx_cur);
      NumericVector ll_alt = loglik(alt, fx_alt);
      int changed = 0;
      for(int t = 0; t < nM; ++t){
        double val;
        if(bin_c){
          const double p_alt = 1.0 / (1.0 + std::exp(ll_cur[t] - ll_alt[t]));   // P(value = alt | rest)
          const double p1 = (alt[t] == 1.0) ? p_alt : 1.0 - p_alt;
          val = R::rbinom(1, p1);
        }else{
          const std::string& sn = subj_str[Ms[t]];
          const double la = (ll_alt[t] - chain_collection[im]->proposal_log_density(alt[t], fx_alt[t], z0, sn, Ms[t]))
                          - (ll_cur[t] - chain_collection[im]->proposal_log_density(cur[t], fx_cur[t], z0, sn, Ms[t]));
          val = (std::log(runif(1)[0]) < la) ? alt[t] : cur[t];
        }
        if(val != cur[t]) ++changed;
        Xs(Ms[t], c) = val;
        for(int k2 : rows_of[Ms[t]]) X(k2, c) = val;
      }
      if(verbose){
        std::string nm = as<std::string>(X_names[c]);
        std::string blank(nm.length() < 30 ? 30 - nm.length() : 1, ' ');
        Rcout << nm << blank << "time-invariant, replace proportion:" << (double)changed / (double)nM << std::endl;
      }
    }

    NumericMatrix prob_collection_dom_log(n, p);
    // NumericMatrix prob_collection_num_log_expectation(n, p);

    // for(int i = 0 ; i < p ; ++i){
    //   if(i == p - 1){
    //     NumericVector fX = chain_collection[i]->predict_fix(clone(X));
    //     for(int j = 0; j < n; ++j){
    //       NumericVector zj = Z(j,_);
    //       if(sum(R(j, _)) != 0 || sum(replace(j, _)) != 0)
    //         prob_collection_dom_log(j, i) = chain_collection[i]->predict_probability_log(Y[j], fX[j], zj, std::string(subject_id[j]), j);
    //     }
    //     break;
    //   }
    //   if(sum(R(_, i + 1)) == 0 && sum(replace(_, i)) == 0){
    //     continue;
    //   }
    //   NumericMatrix X_train = X(_, Range(0,i));
    //   NumericVector y_train = X(_, i + 1);
    //   NumericVector fX = chain_collection[i]->predict_fix(clone(X_train));
    //
    //   for(int j = 0; j < n; ++j){
    //     NumericVector zj = Z(j,_);
    //     if(sum(R(j, _)) != 0 || sum(replace(j, _)) != 0)
    //       prob_collection_dom_log(j, i) = chain_collection[i]->predict_probability_log(y_train[j], fX[j], zj, std::string(subject_id[j]), j);
    //   }
    // }
    //return List::create(Named("prob_collection_dom_log") = prob_collection_dom_log, Named("R") = R);


    // imputation propose
    for (int i = 0; i < p - 1; ++i) {
      if(verbose){
        std::string blank(30 - as<std::string>(X_names[i+1]).length(), ' ');
        Rcout << X_names[i+1] << blank;
      }
      if(ti[i + 1]){
        if(verbose)
          Rcout << (sum(R(_, i + 1)) > 0 ? "time-invariant: imputed once per subject above." : "No missing data.") << std::endl;
        continue;
      }
      if(sum(R(_, i + 1)) == 0 && sum(replace(_, i)) == 0){
        if(verbose)
          Rcout << "No missing data and no outliers." << std::endl;
        continue;
      }

      // Missing-row subset: predictions and proposals below are evaluated
      // only on rows with X_{i+1} missing; per-row quantities are independent,
      // so restricting rows changes nothing statistically.
      LogicalVector miss_mask = R(_, i + 1);
      CharacterVector subject_id_miss = subject_id[miss_mask];
      IntegerVector row_id_miss = seqC(0, Y.length() - 1)[miss_mask];
      NumericMatrix Z_miss = row_matrix(Z, miss_mask);
      int n_miss = row_id_miss.length();
      if(n_miss == 0){
        if(verbose)
          Rcout << "No missing rows." << std::endl;
        continue;
      }

      // predictions at the current values on the missing rows: the column's own model, every downstream covariate model and
      // the outcome model, one batch (threaded when ncores > 1), then the Table 1 densities row by row
      std::vector<PredJob> jobs_dom;
      { NumericMatrix Xi = row_matrix(X(_, Range(0, i)), miss_mask); jobs_dom.push_back({chain_collection[i], Xi, NumericVector()}); }   // predictors for X_{i+1}
      for (int v = i + 2; v < p; ++v) { NumericMatrix Xv = row_matrix(X(_, Range(0, v - 1)), miss_mask); jobs_dom.push_back({chain_collection[v - 1], Xv, NumericVector()}); }
      { NumericMatrix Xy = row_matrix(X, miss_mask); jobs_dom.push_back({chain_collection[p - 1], Xy, NumericVector()}); }
      run_predictions(jobs_dom);
      NumericVector fXi = jobs_dom[0].out;
      std::vector<int> miss_rows; miss_rows.reserve(n_miss);
      for (int k = 0; k < n; ++k) if (R(k, i + 1)) miss_rows.push_back(k);
      std::vector<double> yv(miss_rows.size()), dens;
      { // self model at the current value (Table 1): a Gibbs factor for a binary covariate, part of the MH ratio for a continuous one
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = X(miss_rows[t], i + 1);
        run_densities(chain_collection[i], miss_rows, yv, fXi, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_dom_log(miss_rows[t], i) = dens[t];
      }
      // downstream covariates: columns v = i+2,...,p-1  (model index = v-1)
      for (int v = i + 2; v < p; ++v) {
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = X(miss_rows[t], v);
        run_densities(chain_collection[v - 1], miss_rows, yv, jobs_dom[v - i - 1].out, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_dom_log(miss_rows[t], v - 1) = dens[t];
      }
      // outcome denom
      {
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = Y[miss_rows[t]];
        run_densities(chain_collection[p - 1], miss_rows, yv, jobs_dom.back().out, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_dom_log(miss_rows[t], p - 1) = dens[t];
      }



      // --- end refresh ---









      NumericMatrix prob_collection_num_log(n, p);
      //NumericMatrix prob_collection_dom_log_expectation(n, p);
      NumericMatrix X_train = X(_, Range(0,i));
      NumericVector y_train = X(_, i + 1);
      NumericMatrix X_train_miss = row_matrix(X_train, miss_mask);
      // sample new values for the missing rows only; observed rows keep their
      // current values as fillers (their rows are never evaluated downstream)
      NumericVector new_y_train = clone(y_train);

      const auto t_prop0 = std::chrono::steady_clock::now();
      if(type[i + 1] == 0){
        NumericVector prop_miss = chain_collection[i]->predict_sample(X_train_miss, Z_miss, subject_id_miss, row_id_miss);
        int t = 0;
        for(int k = 0; k < n; ++k) if(R(k, i + 1)){ new_y_train[k] = prop_miss[t]; ++t; }
      }else{
        new_y_train = 1.0 - y_train;
      }
      secs_prop += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_prop0).count();
      //Rcout << 123 << std::endl;
      NumericVector fX = fXi;   // the own model's f on the missing rows: its predictors are not changed by the proposal (same values as predict_fix(X_train_miss))
      {
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = new_y_train[miss_rows[t]];
        run_densities(chain_collection[i], miss_rows, yv, fX, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_num_log(miss_rows[t], i) = dens[t];
      }
      // density of the proposal (the draw of Sec 2.2.4) at the proposed and at the current value: it does not
      // cancel with the self-model term of the target (Table 1) in the MH ratio
      NumericVector q_num_log(n), q_dom_log(n);
      if(type[i + 1] == 0){
        const auto t_q0 = std::chrono::steady_clock::now();
        std::vector<double> y_new(miss_rows.size()), y_cur(miss_rows.size()), q_new, q_cur;
        for (size_t t = 0; t < miss_rows.size(); ++t){ y_new[t] = new_y_train[miss_rows[t]]; y_cur[t] = y_train[miss_rows[t]]; }
        run_proposal_densities(chain_collection[i], miss_rows, y_new, y_cur, fX, q_new, q_cur);
        for (size_t t = 0; t < miss_rows.size(); ++t){ q_num_log[miss_rows[t]] = q_new[t]; q_dom_log[miss_rows[t]] = q_cur[t]; }
        secs_prop += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_q0).count();
      }
      // predictions at the proposed values: every downstream covariate model and the outcome model, one batch
      std::vector<PredJob> jobs_num;
      for(int j = i + 2; j < p; ++j){
        NumericMatrix X_predict;
        if (j == i + 2){
          NumericMatrix X_predict_1 = X(_, Range(0, i));
          X_predict = cbind(X_predict_1, new_y_train);
        }else{
          NumericMatrix X_predict_1 = X(_, Range(0, i));
          NumericMatrix X_predict_2 = X(_, Range(i+2, j-1));
          X_predict = cbind(X_predict_1, new_y_train, X_predict_2);
        }
        NumericMatrix Xj = row_matrix(X_predict, miss_mask);
        jobs_num.push_back({chain_collection[j - 1], Xj, NumericVector()});
      }
      {
        NumericMatrix X_predict;
        if (i + 2 < p){
          NumericMatrix X_predict_1 = X(_, Range(0, i));
          NumericMatrix X_predict_2 = X(_, Range(i+2, p-1));
          X_predict = cbind(X_predict_1, new_y_train, X_predict_2);
        }else{
          NumericMatrix X_predict_1 = X(_, Range(0, i));
          X_predict = cbind(X_predict_1, new_y_train);
        }
        NumericMatrix Xy = row_matrix(X_predict, miss_mask);
        jobs_num.push_back({chain_collection[p - 1], Xy, NumericVector()});
      }
      run_predictions(jobs_num);
      for(int j = i + 2; j < p; ++j){
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = X(miss_rows[t], j);
        run_densities(chain_collection[j - 1], miss_rows, yv, jobs_num[j - i - 2].out, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_num_log(miss_rows[t], j - 1) = dens[t];
      }
      {
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = Y[miss_rows[t]];
        run_densities(chain_collection[p - 1], miss_rows, yv, jobs_num.back().out, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_num_log(miss_rows[t], p - 1) = dens[t];
      }

      //
      //return List::create(Named("i") = i, Named("prob_collection_num_log") = prob_collection_num_log, Named("prob_collection_dom_log") = prob_collection_dom_log);
      int missing = 0;
      int replace_n = 0;
      //LogicalVector accept_vector(n, false);
      for(int k = 0 ; k < n; ++k){
        if (R(k, i + 1) == 1){
          if(type[i + 1] == 0){
            missing++;
            NumericVector num_log = prob_collection_num_log(k, _);// Rcpp::Range(i + 1, p - 1));
            NumericVector dom_log = prob_collection_dom_log(k, _);// Rcpp::Range(i + 1, p - 1));
            num_log = num_log[Range(i + 1, p - 1)];
            dom_log = dom_log[Range(i + 1, p - 1)];
            double log_accept = sum(num_log) - sum(dom_log)
              + (prob_collection_num_log(k, i) - q_num_log[k]) - (prob_collection_dom_log(k, i) - q_dom_log[k]);

            if(log(runif(1)[0]) < log_accept){
              replace_n++;
              X(k, i + 1) = new_y_train[k];
              //accept_vector[k] = true;
            }
          }else{
            missing++;
            NumericVector num_log = prob_collection_num_log(k, _);// Rcpp::Range(i + 1, p - 1));
            NumericVector dom_log = prob_collection_dom_log(k, _);// Rcpp::Range(i + 1, p - 1));
            num_log = num_log[Range(i, p - 1)];
            dom_log = dom_log[Range(i, p - 1)];
            double accept_p = 1.0 / (1.0 + exp(sum(dom_log) - sum(num_log)));
            if(new_y_train[k] == 0){
              accept_p = 1.0 - accept_p;
            }
            int previous = X(k, i + 1);
            X(k, i + 1) = R::rbinom(1, accept_p);
            if(previous != X(k, i + 1)){
              replace_n++;
              //accept_vector[k] = true;
            }
          }
        }
      }
      double ar = (double)replace_n / (double)missing;
      //chain_collection[i].accept_tau(accept_vector);
      if(verbose)
        Rcout << "Replace proportion:" << ar << std::endl;
    }

    if(outcome_is_missing){
      // draw from the posterior predictive for the missing-Y rows only
      NumericMatrix X_ymiss = row_matrix(X, Y_miss_ind);
      NumericMatrix Z_ymiss = row_matrix(Z, Y_miss_ind);
      CharacterVector subject_id_ymiss = subject_id[Y_miss_ind];
      IntegerVector row_id_ymiss = seqC(0, Y.length() - 1)[Y_miss_ind];
      NumericVector new_y_miss = chain_collection[p - 1]->predict_sample(X_ymiss, Z_ymiss, subject_id_ymiss, row_id_ymiss);
      // continuous outcome: MH step with the proposal density (the draw of Sec 2.2.4) against the target density
      // (Table 1); a binary outcome keeps the draw
      NumericVector fY = chain_collection[p - 1]->predict_fix(X_ymiss);

      int missing = 0;
      int replace_n = 0;
      int t = 0;
      for(int k = 0 ; k < n; ++k){
        if (R(k, p) == 1){
          missing++;
          bool accept = true;
          if(!binary_outcome){
            const NumericVector& zk = Zrow[k]; const std::string& sk = sid[k];
            double la = (chain_collection[p - 1]->predict_probability_log(new_y_miss[t], fY[t], zk, sk, k) - chain_collection[p - 1]->proposal_log_density(new_y_miss[t], fY[t], zk, sk, k))
                      - (chain_collection[p - 1]->predict_probability_log(Y[k], fY[t], zk, sk, k) - chain_collection[p - 1]->proposal_log_density(Y[k], fY[t], zk, sk, k));
            accept = log(runif(1)[0]) < la;
          }
          if(accept){ replace_n++; Y[k] = new_y_miss[t]; }
          ++t;
        }
      }
      double ar = (double)replace_n / missing;
      //chain_collection[p - 1].accept_tau(accept_vector);
      if(verbose){
        std::string blank(23, ' ');
        Rcout << "OUTCOME" << blank;
        Rcout << "Replace proportion:" << ar << std::endl;
      }
    }
    {
      const double s_imp = std::chrono::duration<double>(std::chrono::steady_clock::now() - t_mid).count();
      secs_impute += s_imp;
      if(verbose) Rcout << "iteration seconds: model updates " << std::chrono::duration<double>(t_mid - t_iter0).count() << ", imputation " << s_imp << std::endl;
    }
    if (skip_indicator == skip){
      imputation_X_DP.push_back(clone(X));
      imputation_Y_DP.push_back(clone(Y));
      skip_indicator = 0;
    }
  }
  if(verbose) Rcout << "timing: model updates " << secs_update << " s, imputation " << secs_impute << " s (prediction batches " << secs_pred << ", density loops " << secs_dens << ", proposals " << secs_prop << ") (ncores " << ncores << (par_impute_only ? ", imputation step only" : "") << ")" << std::endl;
  NumericVector timing = NumericVector::create(Named("update_sec") = secs_update, Named("impute_sec") = secs_impute, Named("predict_sec") = secs_pred, Named("density_sec") = secs_dens, Named("proposal_sec") = secs_prop, Named("ncores") = (double)ncores);

  for (auto ptr : chain_collection) {
    delete ptr;
  }
  chain_collection.clear();

  if(outcome_BMTrees){
    return List::create(
      Named("imputation_X_DP")=imputation_X_DP, Named("imputation_Y_DP")=imputation_Y_DP, Named("posterior_sigma") = posterior_sigma, Named("posterior_cdp") = posterior_cdp, Named("timing") = timing
    );
  }else{
    return List::create(
      Named("imputation_X_DP")=imputation_X_DP, Named("imputation_Y_DP")=imputation_Y_DP, Named("posterior_beta") = posterior_beta, Named("posterior_sigma") = posterior_sigma, Named("posterior_cdp") = posterior_cdp, Named("timing") = timing
    );
  }

}





// [[Rcpp::export]]
List BMTrees_mcmc(NumericMatrix X, NumericVector Y, NumericMatrix Z, CharacterVector subject_id, LogicalVector obs_ind, bool binary = false, long nburn = 0, long npost = 3, bool verbose = true, bool CDP_residual = false, bool CDP_re = false, Nullable<long> seed = R_NilValue, double tol = 1e-40, long ntrees = 200, double pi_CDP = 0.9, double k = 2.0, Nullable<List> cdp_control = R_NilValue){
  NumericMatrix Z_obs;
  NumericMatrix Z_test;
  NumericVector Y_obs = Y[obs_ind];
  NumericMatrix X_obs = row_matrix(X, obs_ind);
  NumericMatrix z = as<NumericMatrix>(Z);
  Z_obs = row_matrix(z, obs_ind);
  Z_test = row_matrix(z, !obs_ind);

  CharacterVector subject_id_obs = subject_id[obs_ind];
  IntegerVector row_id_obs = seqC(1, Y.length())[obs_ind];
  bmtrees model = bmtrees(clone(Y_obs), clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, binary, CDP_residual, CDP_re, tol, ntrees, k, pi_CDP, true, cdp_control);

  NumericVector Y_test = Y[!obs_ind];
  NumericMatrix X_test = row_matrix(X, !obs_ind);

  CharacterVector subject_id_test = subject_id[!obs_ind];
  IntegerVector row_id_test = seqC(1, Y.length())[!obs_ind];

  int d = as<NumericMatrix>(Z).ncol();
  long N = Y_obs.length();
  long N_test = Y_test.length();
  int n_subject = unique(subject_id_obs).length();
  List post_trees;
  NumericMatrix post_M(npost, 1);
  NumericMatrix post_M_re(npost, 1);
  NumericMatrix post_x_hat(npost, N);
  NumericMatrix post_sigma(npost, 1);
  NumericMatrix post_B_lambda(npost, 1);
  NumericMatrix post_lambda(npost, 1);
  NumericMatrix post_Sigma(npost, d * d);
  NumericMatrix post_B(npost, n_subject * d);
  NumericMatrix post_tau_samples(npost, N);
  NumericMatrix post_B_tau_samples(npost, n_subject * d);
  NumericMatrix post_random_effect(npost, N);
  NumericMatrix post_y_predict(npost, N);
  NumericMatrix post_y_predict_new(npost, N);
  NumericMatrix post_y_expectation(npost, N);
  NumericMatrix post_y_sample(npost, N);
  NumericMatrix post_tau_position(npost, (int)sqrt(N));
  NumericMatrix post_tau_pi(npost, (int)sqrt(N));
  NumericMatrix post_B_tau_pi(npost, (int)sqrt(n_subject));
  NumericMatrix post_B_tau_position(npost, (int)sqrt(n_subject) * d);

  NumericMatrix post_y_expectation_test(npost, N_test);
  NumericMatrix post_y_sample_test(npost, N_test);

  List tau;
  List B_tau;
  Progress progr(nburn + npost, !verbose);
  for(int i = 0 ; i < nburn + npost; ++i){
    if(verbose){
      Rcout << std::endl;
      Rcout << "*********************************************" << std::endl;
    }
    if (Progress::check_abort() )
      return -1.0;
    progr.increment();

    model.update_all(verbose);

    if(verbose)
      Rcout << i << " " << nburn + npost << std::endl;
    List post_sample = model.posterior_sampling();
    if(i >= nburn){

      //post_tree_pre_mean(i - nburn, 0) = post_sample["tree_pre_mean"];

      post_sigma(i - nburn, 0) = post_sample["sigma"];
      post_x_hat(i - nburn, _) = as<NumericVector>(post_sample["tree_pre"]);
      post_Sigma(i - nburn, _) = as<NumericVector>(post_sample["Sigma"]);

      post_B(i - nburn, _) = as<NumericVector>(post_sample["B"]);
      post_random_effect(i - nburn, _) = as<NumericVector>(post_sample["re"]);

      post_y_expectation(i - nburn, _) = model.predict_expectation(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, false);
      post_y_sample(i - nburn, _) = model.predict_sample(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, false);


      post_y_expectation_test(i - nburn, _) = model.predict_expectation(clone(X_test), clone(Z_test), subject_id_test, row_id_test, false);
      post_y_sample_test(i - nburn, _) = model.predict_sample(clone(X_test), clone(Z_test), subject_id_test, row_id_test, false);

      if(CDP_residual){
        tau = post_sample["tau"];
        post_tau_position(i - nburn, _) = as<NumericVector>(tau["y"]);
        post_tau_pi(i - nburn, _) = as<NumericVector>(tau["pi"]);
        post_lambda(i - nburn, 0) = (double)tau["lambda"];
        post_M(i - nburn, 0) = (double)tau["M"];
      }
      if (CDP_re){
        B_tau = post_sample["B_tau"];
        post_B_tau_pi(i - nburn, _) = as<NumericVector>(B_tau["pi"]);
        post_B_tau_position(i - nburn, _) = as<NumericVector>(B_tau["y"]);
        post_B_lambda(i - nburn, 0) = (double)B_tau["lambda"];
        post_M_re(i - nburn, 0) = (double)B_tau["M"];
      }
      post_tau_samples(i - nburn, _) = as<NumericVector>(post_sample["tau_samples"]);
      post_B_tau_samples(i - nburn, _) = as<NumericVector>(post_sample["B_tau_samples"]);
    }

    if(verbose){
      Rcout << "*********************************************" << std::endl;
      Rcout << std::endl;
    }
  }
  return List::create(
    Named("post_x_hat") = post_x_hat,
    Named("post_Sigma") = post_Sigma,
    Named("post_lambda") = post_lambda,
    Named("post_B_lambda") = post_B_lambda,
    Named("post_B") = post_B,
    Named("post_M") = post_M,
    Named("post_M_re") = post_M_re,
    Named("post_random_effect") = post_random_effect,

    Named("post_tau_position") = post_tau_position,
    Named("post_tau_pi") = post_tau_pi,
    Named("post_tau_samples") = post_tau_samples,

    Named("post_B_tau_position") = post_B_tau_position,
    Named("post_B_tau_pi") = post_B_tau_pi,
    Named("post_B_tau_samples") = post_B_tau_samples,

    Named("post_sigma") = post_sigma,
    Named("post_y_expectation") = post_y_expectation,
    Named("post_y_sample") = post_y_sample,
    Named("post_y_expectation_test") = post_y_expectation_test,
    Named("post_y_sample_test") = post_y_sample_test
  );

}



// [[Rcpp::export]]
List BMLMM_mcmc(NumericMatrix X, NumericVector Y, NumericMatrix Z, CharacterVector subject_id, LogicalVector obs_ind, bool binary = false, long nburn = 0, long npost = 3, bool verbose = true, bool CDP_residual = false, bool CDP_re = false, Nullable<long> seed = R_NilValue, double tol = 1e-40, Nullable<List> cdp_control = R_NilValue){
  NumericMatrix Z_obs;
  NumericMatrix Z_test;
  NumericVector Y_obs = Y[obs_ind];
  NumericMatrix X_obs = row_matrix(X, obs_ind);
  NumericMatrix z = as<NumericMatrix>(Z);
  Z_obs = row_matrix(z, obs_ind);
  Z_test = row_matrix(z, !obs_ind);

  CharacterVector subject_id_obs = subject_id[obs_ind];
  IntegerVector row_id_obs = seqC(1, Y.length())[obs_ind];
  bmlmm model = bmlmm(clone(Y_obs), clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, binary, CDP_residual, CDP_re, tol, 200, 2.0, 0.9, true, cdp_control);
  NumericVector Y_test = Y[!obs_ind];
  NumericMatrix X_test = row_matrix(X, !obs_ind);

  CharacterVector subject_id_test = subject_id[!obs_ind];
  IntegerVector row_id_test = seqC(1, Y.length())[!obs_ind];

  int d = as<NumericMatrix>(Z).ncol();
  long N = Y_obs.length();
  long N_test = Y_test.length();
  int n_subject = unique(subject_id_obs).length();
  List post_trees;
  NumericMatrix post_M(npost, 1);
  NumericMatrix post_M_re(npost, 1);
  NumericMatrix post_x_hat(npost, N);
  NumericMatrix post_sigma(npost, 1);
  NumericMatrix post_B_lambda(npost, 1);
  NumericMatrix post_lambda(npost, 1);
  NumericMatrix post_Sigma(npost, d * d);
  NumericMatrix post_B(npost, n_subject * d);
  NumericMatrix post_tau_samples(npost, N);
  NumericMatrix post_B_tau_samples(npost, n_subject * d);
  NumericMatrix post_random_effect(npost, N);
  NumericMatrix post_y_predict(npost, N);
  NumericMatrix post_y_predict_new(npost, N);
  NumericMatrix post_y_expectation(npost, N);
  NumericMatrix post_y_sample(npost, N);
  NumericMatrix post_tau_position(npost, (int)sqrt(N));
  NumericMatrix post_tau_pi(npost, (int)sqrt(N));
  NumericMatrix post_B_tau_pi(npost, (int)sqrt(n_subject));
  NumericMatrix post_B_tau_position(npost, (int)sqrt(n_subject) * d);

  NumericMatrix post_y_expectation_test(npost, N_test);
  NumericMatrix post_y_sample_test(npost, N_test);

  NumericMatrix post_beta(npost, X.cols());

  List tau;
  List B_tau;
  Progress progr(nburn + npost, !verbose);
  for(int i = 0 ; i < nburn + npost; ++i){
    if(verbose){
      Rcout << std::endl;
      Rcout << "*********************************************" << std::endl;
    }
    if (Progress::check_abort() )
      return -1.0;
    progr.increment();

    model.update_all(verbose);

    if(verbose)
      Rcout << i << " " << nburn + npost << std::endl;
    List post_sample = model.posterior_sampling();
    if(i >= nburn){

      //post_tree_pre_mean(i - nburn, 0) = post_sample["tree_pre_mean"];
      post_beta(i - nburn, _) = as<NumericVector>(post_sample["beta"]);
      //Rcout << as<NumericVector>(post_sample["beta"]) << std::endl;
      post_sigma(i - nburn, 0) = post_sample["sigma"];
      post_x_hat(i - nburn, _) = as<NumericVector>(post_sample["lm_pre"]);
      post_Sigma(i - nburn, _) = as<NumericVector>(post_sample["Sigma"]);

      post_B(i - nburn, _) = as<NumericVector>(post_sample["B"]);
      post_random_effect(i - nburn, _) = as<NumericVector>(post_sample["re"]);

      post_y_expectation(i - nburn, _) = model.predict_expectation(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, false);
      post_y_sample(i - nburn, _) = model.predict_sample(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, false);


      post_y_expectation_test(i - nburn, _) = model.predict_expectation(clone(X_test), clone(Z_test), subject_id_test, row_id_test, false);
      post_y_sample_test(i - nburn, _) = model.predict_sample(clone(X_test), clone(Z_test), subject_id_test, row_id_test, false);

      if(CDP_residual){
        tau = post_sample["tau"];
        post_tau_position(i - nburn, _) = as<NumericVector>(tau["y"]);
        post_tau_pi(i - nburn, _) = as<NumericVector>(tau["pi"]);
        post_lambda(i - nburn, 0) = (double)tau["lambda"];
        post_M(i - nburn, 0) = (double)tau["M"];
      }
      if (CDP_re){
        B_tau = post_sample["B_tau"];
        post_B_tau_pi(i - nburn, _) = as<NumericVector>(B_tau["pi"]);
        post_B_tau_position(i - nburn, _) = as<NumericVector>(B_tau["y"]);
        post_B_lambda(i - nburn, 0) = (double)B_tau["lambda"];
        post_M_re(i - nburn, 0) = (double)B_tau["M"];
      }
      post_tau_samples(i - nburn, _) = as<NumericVector>(post_sample["tau_samples"]);
      post_B_tau_samples(i - nburn, _) = as<NumericVector>(post_sample["B_tau_samples"]);
    }

    if(verbose){
      Rcout << "*********************************************" << std::endl;
      Rcout << std::endl;
    }
  }
  return List::create(
    Named("post_x_hat") = post_x_hat,
    Named("post_Sigma") = post_Sigma,
    Named("post_lambda") = post_lambda,
    Named("post_B_lambda") = post_B_lambda,
    Named("post_B") = post_B,
    Named("post_M") = post_M,
    Named("post_M_re") = post_M_re,
    Named("post_random_effect") = post_random_effect,

    Named("post_tau_position") = post_tau_position,
    Named("post_tau_pi") = post_tau_pi,
    Named("post_tau_samples") = post_tau_samples,

    Named("post_B_tau_position") = post_B_tau_position,
    Named("post_B_tau_pi") = post_B_tau_pi,
    Named("post_B_tau_samples") = post_B_tau_samples,

    Named("post_sigma") = post_sigma,
    Named("post_beta") = post_beta,
    Named("post_y_expectation") = post_y_expectation,
    Named("post_y_sample") = post_y_sample,
    Named("post_y_expectation_test") = post_y_expectation_test,
    Named("post_y_sample_test") = post_y_sample_test
  );

}






//
//
//
// // [[Rcpp::export]]
// List sequential_imputation_cpp2(NumericMatrix X, NumericVector Y, LogicalVector type, NumericMatrix Z, CharacterVector subject_id, LogicalMatrix R, bool binary_outcome = false, int nburn = 0, int npost = 3, int skip = 1, bool verbose = true, bool CDP_residual = false, bool CDP_re = false, Nullable<long> seed = R_NilValue, double tol = 1e-20, int ncores = 0, int ntrees = 200, bool fit_loss = false, double k = 2.0, double pi_CDP = 0.99) {
//   //Rcpp::Environment base("package:base");
//   //Rcpp::Environment G = Rcpp::Environment::global_env();
//
//   int n = X.nrow();
//   int p = X.cols();
//   List imputation_X_DP = List::create();
//   List imputation_Y_DP = List::create();
//   int  skip_indicator = -1;
//
//   std::vector<bmtrees> chain_collection;
//   bool outcome_is_missing = (sum(R(_, p)) != 0);
//
//   if (outcome_is_missing){
//     Rcout << "Outcome variable has missing values" << std::endl;
//   }
//
//   LogicalVector Y_miss_ind = R(_,p);
//   LogicalVector Y_obs_ind = 1 - R(_,p);
//   LogicalVector no_loss_ind;
//
//   bool intercept = (sum(R(_, 0)) == 0) && (0 == sd(X(_, 0)));
//   IntegerVector rowSums_R = rowSums_I(as<NumericMatrix>(R));
//   if(intercept){
//     if(fit_loss){
//       no_loss_ind = (1 - (rowSums_R > p));
//     }else{
//       no_loss_ind = (1 - (rowSums_R == p));
//     }
//
//   }else{
//     if(fit_loss){
//       no_loss_ind = (1 - (rowSums_R > p - 1));
//     }else{
//       no_loss_ind = (1 - (rowSums_R == p - 1));
//     }
//   }
//   CharacterVector X_names = colnames(X);
//   if (true){
//     Rcout << "Start initializing models" << std::endl;
//     Rcout << std::endl;
//   }
//   for(int i = 0; i < p; ++i){
//     Rcout << i << std::endl;
//     if(i == p - 1){
//       // fit outcome model
//       NumericVector Y_obs = Y[no_loss_ind];
//
//       NumericMatrix X_obs = row_matrix(X, no_loss_ind);
//       NumericMatrix Z_obs = row_matrix(Z, no_loss_ind);
//       CharacterVector subject_id_obs = subject_id[no_loss_ind];
//       IntegerVector row_id_obs = seqC(1, Y.length())[no_loss_ind];
//       chain_collection.push_back(bmtrees(clone(Y_obs), clone(X_obs), clone(Z_obs), clone(subject_id_obs), clone(row_id_obs), binary_outcome, CDP_residual, CDP_re, tol, ntrees, k, pi_CDP, true));
//       break;
//     }
//
//     NumericMatrix X_t = X(_, Range(0,i));
//     NumericMatrix X_train = row_matrix(X_t, no_loss_ind);
//     NumericVector y_t = X(_, i + 1);
//     NumericVector y_train = y_t[no_loss_ind];
//     NumericMatrix Z_train = row_matrix(Z, no_loss_ind);
//     CharacterVector subject_id_train = subject_id[no_loss_ind];
//     IntegerVector row_id_obs = seqC(0, y_t.length() - 1)[no_loss_ind];
//     chain_collection.push_back(bmtrees(clone(y_train), clone(X_train), clone(Z_train), clone(subject_id_train), clone(row_id_obs), type[i+1], CDP_residual, CDP_re, tol, ntrees, k, pi_CDP, (sum(R(_, i + 1)) != 0)));
//
//   }
//   if (verbose){
//     Rcout << std::endl;
//     Rcout << "Complete initialization" << std::endl;
//     Rcout << std::endl;
//   }
//   Progress progr(nburn + npost, !verbose);
//   for (int step = 0; step < nburn + npost; ++step){
//     if (Progress::check_abort() )
//       return -1.0;
//     progr.increment();
//     if(step >= nburn){
//       if (step == nburn)
//         skip_indicator = 0;
//       skip_indicator = skip_indicator + 1;
//     }
//
//     // start to update model
//     if(verbose){
//       Rcout << "*********************************************" << std::endl;
//       Rcout << step + 1 << "/" << nburn + npost << std::endl;
//       Rcout << "Start model training" << std::endl;
//     }
//
//
//
//     for(int i = 0; i < p; ++i){
//       if(i == p - 1 ){
//         NumericMatrix X_train = row_matrix(X, no_loss_ind);
//         NumericVector y_train = Y[no_loss_ind];
//
//         chain_collection[i].update_X_Y(clone(X_train), clone(y_train));
//       }else{
//         if(sum(R(_, i + 1)) != 0){
//           NumericMatrix X_t = X(_, Range(0,i));
//           NumericMatrix X_train = row_matrix(X_t, no_loss_ind);
//           NumericVector y_t = X(_, i + 1);
//           NumericVector y_train = y_t[no_loss_ind];
//
//           chain_collection[i].update_X_Y(clone(X_train), clone(y_train));
//         }
//       }
//     }
//
//     if(verbose)
//       Rcout << "single core" << std::endl;
//     for(int i = 0; i < p; ++i){
//       if(i == p - 1 ){
//         if(verbose)
//           Rcout << "fit outcome model" << std::endl;
//         chain_collection[i].update_all(false);
//       }else{
//         if(sum(R(_, i + 1)) != 0){
//           if(verbose)
//             Rcout << "fit model for " << i + 1 + int(!intercept) << "th covariates" << std::endl;
//           chain_collection[i].update_all(false);
//         }
//       }
//     }
//
//     if(verbose){
//       Rcout << "Finish model training" << std::endl;
//       Rcout << std::endl;
//       Rcout << "Start imputation:" << std::endl;
//     }
//     NumericMatrix prob_collection_dom_log(n, p);
//     // NumericMatrix prob_collection_num_log_expectation(n, p);
//
//     for(int i = 0 ; i < p ; ++i){
//       if(i == p - 1){
//         NumericVector y_predict_mu = chain_collection[i].predict_expectation(clone(X), clone(Z), clone(subject_id), seqC(1, Y.length()));
//         for(int j = 0; j < n; ++j){
//           if(R(j, i + 1)){
//             prob_collection_dom_log(j, i) = chain_collection[i].predict_probability_log(Y[j], y_predict_mu[j], j);
//             //prob_collection_num_log_expectation(j, i) = chain_collection[i].predict_probability_log_expectation(Y[j], y_predict_mu[j]);
//           }
//         }
//         break;
//       }
//       if(sum(R(_, i + 1)) == 0){
//         continue;
//       }
//       NumericMatrix X_train = X(_, Range(0,i));
//       NumericVector y_train = X(_, i + 1);
//       NumericVector y_predict_mu = chain_collection[i].predict_expectation(clone(X_train), clone(Z), clone(subject_id), seqC(1, Y.length()));
//
//       for(int j = 0; j < n; ++j){
//         if(R(j, i + 1)){
//           prob_collection_dom_log(j, i) = chain_collection[i].predict_probability_log(y_train[j], y_predict_mu[j], j);
//           //prob_collection_num_log_expectation(j, i) = chain_collection[i].predict_probability_log_expectation(y_train[j], y_predict_mu[j]);
//         }
//       }
//     }
//
//     //return List::create();
//
//     //
//     //
//     // imputation propose
//     for (int i = 0; i < p - 1; ++i) {
//       if(verbose){
//         std::string blank(30 - as<std::string>(X_names[i+1]).length(), ' ');
//         Rcout << X_names[i+1] << blank;
//       }
//       if(sum(R(_, i + 1)) == 0){
//         if(verbose)
//           Rcout << "No missing data." << std::endl;
//         continue;
//       }
//
//       NumericMatrix prob_collection_num_log(n, p);
//       //NumericMatrix prob_collection_dom_log_expectation(n, p);
//       NumericMatrix X_train = X(_, Range(0,i));
//       NumericVector y_train = X(_, i + 1);
//       // sample new value
//       NumericVector new_y_train(Y.length());
//       //Rcout << 123 << std::endl;
//       if(type[i + 1] == 0)
//         new_y_train = chain_collection[i].predict_impute(X_train, Z, subject_id, seqC(1, Y.length()));
//       else
//         new_y_train = new_y_train + 1;
//       //Rcout << 123 << std::endl;
//       NumericVector y_predict_mu = chain_collection[i].predict_expectation(X_train, Z, subject_id, seqC(1, Y.length()));
//       for(int j = 0; j < n; ++j){
//         prob_collection_num_log(j,i) = chain_collection[i].predict_probability_log(new_y_train[j], y_predict_mu[j], j);
//         //prob_collection_dom_log_expectation(j,i) = chain_collection[i].predict_probability_log_expectation(new_y_train[j], y_predict_mu[j]);
//       }
//       for(int j = i + 2; j < p; ++j){
//         if (j >= p){
//           break;
//         }
//         NumericMatrix X_predict;
//         if (j == i + 2){
//           NumericMatrix X_predict_1 = X(_, Range(0, i));
//           X_predict = cbind(X_predict_1, new_y_train);
//         }else{
//           NumericMatrix X_predict_1 = X(_, Range(0, i));
//           NumericMatrix X_predict_2 = X(_, Range(i+2, j-1));
//           X_predict = cbind(X_predict_1, new_y_train, X_predict_2);
//         }
//         NumericVector y_predict_mu = chain_collection[j - 1].predict_expectation(X_predict, Z, subject_id, seqC(1, Y.length()));
//
//
//         for(int k = 0; k < n; ++k){
//           if(R(k, j)){
//             prob_collection_num_log(k, j - 1) = chain_collection[j - 1].predict_probability_log(X(k,j), y_predict_mu[k], k);
//           }
//         }
//       }
//       NumericMatrix X_predict;
//       if (i + 2 < p){
//         NumericMatrix X_predict_1 = X(_, Range(0, i));
//         NumericMatrix X_predict_2 = X(_, Range(i+2, p-1));
//         X_predict = cbind(X_predict_1, new_y_train, X_predict_2);
//       }else{
//         NumericMatrix X_predict_1 = X(_, Range(0, i));
//         X_predict = cbind(X_predict_1, new_y_train);
//       }
//       y_predict_mu = chain_collection[p - 1].predict_expectation(X_predict, Z, subject_id, seqC(1, Y.length()));
//       for(int k = 0; k < n; ++k){
//         if(R(k, p)){
//           prob_collection_num_log(k, p - 1) = chain_collection[p - 1].predict_probability_log(Y[k], y_predict_mu[k], k);
//         }
//       }
//       int missing = 0;
//       int replace = 0;
//       LogicalVector accept_vector(n, false);
//       for(int k = 0 ; k < n; ++k){
//         if (R(k, i + 1) == 1){
//           if(type[i + 1] == 0){
//             missing++;
//             NumericVector num_log = prob_collection_num_log(k, _);// Rcpp::Range(i + 1, p - 1));
//             NumericVector dom_log = prob_collection_dom_log(k, _);// Rcpp::Range(i + 1, p - 1));
//             num_log = num_log[Range(i, p - 1)];
//             dom_log = dom_log[Range(i, p - 1)];
//             double log_accept = sum(num_log) - sum(dom_log);// + prob_collection_num_log_expectation(k, i) - prob_collection_dom_log_expectation(k, i);// + prob_collection_num_log(k, i) - prob_collection_dom_log(k, i);
//             if(log(runif(1)[0]) < log_accept){
//               replace++;
//               X(k, i + 1) = new_y_train[k];
//               accept_vector[k] = true;
//             }
//           }else{
//             missing++;
//             NumericVector num_log = prob_collection_num_log(k, _);
//             num_log = exp(num_log[Range(i, p - 1)]);
//             NumericVector zero_num_log = 1 - num_log;
//             double accept_p = sum(num_log) / (sum(num_log) + sum(zero_num_log));
//             int previous = X(k, i + 1);
//             X(k, i + 1) = R::rbinom(1, accept_p);
//             if(previous != X(k, i + 1)){
//               replace++;
//               accept_vector[k] = true;
//             }
//           }
//         }
//       }
//       double ar = replace;
//       ar = ar / missing;
//       chain_collection[i].accept_tau(accept_vector);
//       if(verbose)
//         Rcout << "Replace proportion:" << ar << std::endl;
//     }
//     if(outcome_is_missing){
//       NumericVector new_y_train = chain_collection[p - 1].predict_impute(X, Z, subject_id, seqC(1, Y.length()));  // this is conditional expectation E(Y|X, Z)
//       //NumericVector y_predict_mu = chain_collection[p - 1].predict_expectation(X, Z, subject_id, seqC(1, Y.length()));
//       //NumericVector prob_collection_dom_log_expectation_y(n);
//       //NumericVector prob_collection_num_log_y(n);
//
//       LogicalVector accept_vector(n, false);
//
//       int missing = 0;
//       int replace = 0;
//       for(int k = 0 ; k < n; ++k){
//         if (R(k, p) == 1){
//           //prob_collection_num_log_y[k] = chain_collection[p - 1].predict_probability_log(new_y_train[k], y_predict_mu[k], k);
//           //prob_collection_dom_log_expectation_y[k] = chain_collection[p - 1].predict_probability_log_expectation(new_y_train[k], y_predict_mu[k]);
//           missing++;
//           //double num_log_y = prob_collection_num_log_y[k];
//           //double dom_log_y = prob_collection_dom_log(k, p - 1);
//           //double log_accept = 1*(num_log_y - dom_log_y) + prob_collection_num_log_expectation(k, p - 1) - prob_collection_dom_log_expectation_y[k];
//           //if(log(runif(1)[0]) < log_accept){
//           replace++;
//           Y[k] = new_y_train[k];
//           accept_vector[k] = true;
//           //}
//         }
//       }
//       double ar = replace;
//       ar = ar / missing;
//       chain_collection[p - 1].accept_tau(accept_vector);
//       if(verbose){
//         std::string blank(23, ' ');
//         Rcout << "OUTCOME" << blank;
//         Rcout << "Replace proportion:" << ar << std::endl;
//       }
//     }
//     if (skip_indicator == skip){
//       imputation_X_DP.push_back(clone(X));
//       imputation_Y_DP.push_back(clone(Y));
//       skip_indicator = 0;
//     }
//   }
//
//   return List::create(
//     Named("imputation_X_DP")=imputation_X_DP, Named("imputation_Y_DP")=imputation_Y_DP
//   );
// }
//
//
