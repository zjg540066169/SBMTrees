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

#include <vector>
#include <thread>
#include <atomic>
#include <chrono>
#include <iomanip>
// rk_* functions are defined in BART/randomkit.cpp, which sourceCpp (and
// R CMD SHLIB) compiles as its own translation unit from the source tree.

// [[Rcpp::depends(RcppProgress)]]
#include <progress.hpp>
#include <progress_bar.hpp>


using namespace Rcpp;




// [[Rcpp::export]]
List sequential_imputation_cpp(NumericMatrix X, NumericVector Y, LogicalVector type, NumericMatrix Z, CharacterVector subject_id, LogicalMatrix R, bool outcome_BMTrees = true, bool binary_outcome = false, int nburn = 0, int npost = 3, int skip = 1, bool verbose = true, bool CDP_residual = false, bool CDP_re = false, int ncores = 0, int ntrees = 200, double k = 2.0, double pi_CDP = 0.9, Nullable<LogicalVector> time_invariant = R_NilValue) {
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

  bool intercept = (sum(R(_, 0)) == 0) && (0 == sd(X(_, 0)));
  CharacterVector X_names = colnames(X);

  // ---- time-invariant (subject-level) covariates ---------------------------------------------------------------
  // time_invariant[c] marks column c as one value per subject. The R wrapper orders the columns as C (time-invariant and fully
  // observed, incl. the intercept) -> S (time-invariant with missing values) -> visit-level columns -> Y, and fills every row
  // of a subject with its observed value, so for an S column the missingness indicator is constant within subject. An S
  // column gets a subject-level model (one row per subject, no random effects: bmtrees with no_re) and is imputed once per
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
  if(n_S > 0){   // the layout matters only then (the R wrapper places the time-invariant columns first only when one of them has missing values)
    if(S_cols[0] == 0) Rcpp::stop("a time-invariant covariate with missing values cannot be the first column");
    for(int c = first_visit_col; c < p; ++c) if(ti[c]) Rcpp::stop("time-invariant covariates must precede every visit-level covariate");
    for(int c = S_cols[0]; c < first_visit_col; ++c) if(sum(R(_, c)) == 0) Rcpp::stop("fully observed time-invariant covariates must precede the time-invariant ones with missing values");
  }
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
  IntegerVector sid_all = seqC(0, n_subj - 1);       // row ids of the subject-level models = subject index
  for(int c = 0; c < p; ++c) if(ti[c]) for(int s = 0; s < n_subj; ++s) for(int k2 : rows_of[s])
    if(X(k2, c) != Xs(s, c) || R(k2, c) != R(first_row[s], c)) Rcpp::stop("time-invariant column %d is not constant within subject", c + 1);
  if(n_S > 0 && verbose) Rcout << "time-invariant covariates with missing values: " << n_S << " (imputed once per subject)" << std::endl;

  // ---- threaded predictions in the imputation step ------------------------------------------------------------
  // With ncores > 1 the predict_fix calls of one block (one per model: the downstream covariate models and the outcome
  // model) run in worker threads, pure C++ into preallocated buffers, with the same arithmetic as the
  // serial path, so the results are bitwise identical to ncores = 1; every random draw is made on this thread, in the
  // serial order.
  double secs_update = 0.0, secs_impute = 0.0, secs_pred = 0.0, secs_dens = 0.0, secs_prop = 0.0;   // parts of the imputation step: prediction batches, density loops, proposal draws
  struct PredJob { bm* model; NumericMatrix X; NumericVector out; };
  // joins the threads of a pool when its scope unwinds early (thread creation failed, an exception on the main thread): the
  // destructor of a vector of joinable std::thread objects would otherwise call std::terminate
  struct PoolJoiner { std::vector<std::thread>& p; ~PoolJoiner(){ for(auto& th : p) if(th.joinable()) th.join(); } };
  // row blocks of the threaded density loops: about four blocks per thread, at least 16 rows
  auto block_size = [&](size_t nr){ return std::max<size_t>(16, (nr + 4 * (size_t)ncores - 1) / (4 * (size_t)ncores)); };
  // log densities of one model on a set of rows (global row ids), values yv and fixed parts fv: serial in row order when
  // ncores <= 1 or fewer than 64 rows, else in row blocks on worker threads (no R API). Every row is a training row of every model (see below), so
  // every density is conditional on the row's random effect and residual atom.
  auto run_densities = [&](bm* model, const std::vector<int>& rows, const std::vector<double>& yv, const NumericVector& fv, std::vector<double>& out){
    const auto t_d0 = std::chrono::steady_clock::now();
    struct DensTimer { const std::chrono::steady_clock::time_point& t0; double& acc; ~DensTimer(){ acc += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count(); } } dens_timer{t_d0, secs_dens};
    const size_t nr = rows.size(); out.assign(nr, 0.0);
    if(ncores <= 1 || nr < 64){
      for(size_t t = 0; t < nr; ++t) out[t] = model->predict_probability_log(yv[t], fv[t], rows[t]);
      return;
    }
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
                if(model->density_ts(yv[t2], fv[t2], rows[t2], v)){ out[t2] = v; done[t2] = 1; }
              }
            }
          } catch (...) { thread_err = true; }
        });
    }
    if(thread_err) Rcpp::stop("Error inside the threaded density evaluation.");
    for(size_t t = 0; t < nr; ++t) if(!done[t]) out[t] = model->predict_probability_log(yv[t], fv[t], rows[t]);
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
      else jobs[j].out = jobs[j].model->predict_fix(jobs[j].X);   // e.g. the linear outcome model: on this thread
    }
  };
  // Which covariate models are fitted and updated (model i is the conditional model of column i + 1; the outcome model always
  // exists): a column with missing values; every visit-level column when some
  // time-invariant column has missing values (its likelihood enters the subject-level draw); and a fully observed column that
  // follows a column with missing values (possible with reordering = FALSE), whose model is evaluated downstream of that
  // column's update.
  std::vector<bool> has_model(p, true);
  { bool missing_before = false;
    for(int i = 0; i < p - 1; ++i){
      const bool miss_i = sum(R(_, i + 1)) > 0;
      has_model[i] = miss_i || (n_S > 0 && !ti[i + 1]) || missing_before;
      if(miss_i) missing_before = true;
    } }
  Rcout << "Start initializing models" << std::endl;
  Rcout << std::endl;
  // Every conditional model is fitted on all rows, the imputed values included, so every row is an in-sample row of every
  // model and the imputation step conditions on the row's b_i and eta_ij.
  const IntegerVector row_id_all = seqC(0, n - 1);
  for(int i = 0; i < p; ++i){
    if(i == p - 1){
      // fit outcome model
      if(outcome_BMTrees){
        chain_collection.push_back(new bmtrees(clone(Y), clone(X), clone(Z), clone(subject_id), clone(row_id_all), binary_outcome, CDP_residual, CDP_re, ntrees, k, pi_CDP, true));
      }else{
        chain_collection.push_back(new bmlmm(clone(Y), clone(X), clone(Z), clone(subject_id), clone(row_id_all), binary_outcome, CDP_residual, CDP_re, pi_CDP, true));
      }
      break;
    }

    if(ti[i + 1] && sum(R(_, i + 1)) > 0){
      // S column: subject-level model, rows = all subjects, predictors = columns 0..i of Xs, Z = 0, no random effects
      NumericMatrix Xs_train = Xs(_, Range(0, i));
      NumericVector ys_train = Xs(_, i + 1);
      bool bin_s = (type[i + 1] == true);
      chain_collection.push_back(new bmtrees(clone(ys_train), clone(Xs_train), clone(Z0), clone(subj_names), clone(sid_all), bin_s, CDP_residual, false, ntrees, bin_s ? 2.0 : k, pi_CDP, true, true));
      continue;
    }
    NumericMatrix X_train = X(_, Range(0,i));
    NumericVector y_train = X(_, i + 1);
    if(type[i+1] == true){
      chain_collection.push_back(new bmtrees(clone(y_train), clone(X_train), clone(Z), clone(subject_id), clone(row_id_all), true, CDP_residual, CDP_re, ntrees, 2.0, pi_CDP, has_model[i]));
    }else{
      chain_collection.push_back(new bmtrees(clone(y_train), clone(X_train), clone(Z), clone(subject_id), clone(row_id_all), false, CDP_residual, CDP_re, ntrees, k, pi_CDP, has_model[i]));
    }

  }

  if (verbose){
    Rcout << std::endl;
    Rcout << "Complete initialization" << std::endl;
    Rcout << std::endl;
  }

  if(ncores > 1){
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
        chain_collection[i]->update_X_Y(clone(X), clone(Y));
      }else if(ti[i + 1]){
        if(sum(R(_, i + 1)) != 0){   // S column: all subjects, with the current values of the column and of the preceding columns
          NumericMatrix Xs_train = Xs(_, Range(0, i));
          NumericVector ys_train = Xs(_, i + 1);
          chain_collection[i]->update_X_Y(clone(Xs_train), clone(ys_train));
        }
      }else{
        if(has_model[i]){   // visit-level column with a conditional model (see has_model): all rows, current values
          NumericMatrix X_train = X(_, Range(0,i));
          NumericVector y_train = X(_, i + 1);
          chain_collection[i]->update_X_Y(clone(X_train), clone(y_train));
        }
      }
    }


    if(ncores > 1){
      // Threaded update: only the BART draws (pure C++, per-model rk streams)
      // run in the worker pool; every R-API step (set_data prep, Rcpp
      // finalize, DP/B updates, posterior recording) is on this thread.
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
        int nt = std::min((int)todo.size(), ncores);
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
        if(step >= nburn){
          List posterior_s = chain_collection[p - 1]->posterior_sampling();

          posterior_sigma[step - nburn] = as<double>(posterior_s["sigma"]);
          store_cdp(step - nburn, posterior_s);
          if(!outcome_BMTrees){
            posterior_beta(step - nburn, _) = as<NumericVector>(posterior_s["beta"]);
          }
        }
      }else{
        if(has_model[i]){
          if(verbose)
            Rcout << "fit model for " << i + 1 + int(!intercept) << "th covariates" << std::endl;
          chain_collection[i]->update_all(false);
        }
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

    // ---- time-invariant covariates with missing values: one draw per subject ----
    // Proposal: the in-sample draw from the column's own (subject-level) model, for a binary and a continuous
    // column alike. Acceptance: the ratio of the likelihoods of the later time-invariant models (one term each) and of every
    // visit-level model and the outcome model at every row of the subject (their current values, imputed or observed); the
    // own model's terms cancel. The draw is written to every row of the subject.
    for(int c : S_cols){
      const int im = c - 1;                                   // model index of column c
      std::vector<int> Ms;
      for(int s = 0; s < n_subj; ++s) if(R(first_row[s], c)) Ms.push_back(s);
      const int nM = (int)Ms.size();
      if(nM == 0) continue;
      std::vector<int> rowsM, owner;                          // the rows of these subjects and, per row, its index in Ms
      for(int t = 0; t < nM; ++t) for(int k2 : rows_of[Ms[t]]){ rowsM.push_back(k2); owner.push_back(t); }
      const int nR = (int)rowsM.size();
      // total log-likelihood of everything downstream of column c, per subject, with column c set to vals
      auto loglik = [&](const NumericVector& vals) -> NumericVector {
        NumericVector out(nM);
        NumericMatrix XsM(nM, p);
        for(int t = 0; t < nM; ++t){ for(int j = 0; j < p; ++j) XsM(t, j) = Xs(Ms[t], j); XsM(t, c) = vals[t]; }
        NumericMatrix XM(nR, p);
        for(int u = 0; u < nR; ++u){ for(int j = 0; j < p; ++j) XM(u, j) = X(rowsM[u], j); XM(u, c) = vals[owner[u]]; }
        // predictions of every model downstream of the column, one batch (threaded when ncores > 1)
        std::vector<PredJob> jb;
        std::vector<int> later;
        for(int h : S_cols) if(h > c){ later.push_back(h); NumericMatrix XsM_h = XsM(_, Range(0, h - 1)); jb.push_back({chain_collection[h - 1], XsM_h, NumericVector()}); }
        for(int v = first_visit_col; v < p; ++v){ NumericMatrix XM_v = XM(_, Range(0, v - 1)); jb.push_back({chain_collection[v - 1], XM_v, NumericVector()}); }
        jb.push_back({chain_collection[p - 1], XM, NumericVector()});
        run_predictions(jb);
        size_t q = 0;
        for(int h : later){   // later time-invariant columns with missing values (one term per subject)
          NumericVector fh = jb[q++].out;
          for(int t = 0; t < nM; ++t) out[t] += chain_collection[h - 1]->predict_probability_log(XsM(t, h), fh[t], Ms[t]);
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
      NumericVector cur(nM);
      for(int t = 0; t < nM; ++t) cur[t] = Xs(Ms[t], c);
      // the proposal: the in-sample draw from the column's own model at the subject rows
      NumericMatrix XsM_c(nM, c);
      for(int t = 0; t < nM; ++t) for(int j = 0; j < c; ++j) XsM_c(t, j) = Xs(Ms[t], j);
      CharacterVector sidM(nM); IntegerVector ridM(nM);
      for(int t = 0; t < nM; ++t){ sidM[t] = subj_names[Ms[t]]; ridM[t] = Ms[t]; }
      NumericMatrix Z0M(nM, 1);
      NumericVector alt = chain_collection[im]->predict_sample(XsM_c, Z0M, sidM, ridM);
      NumericVector ll_cur = loglik(cur);
      NumericVector ll_alt = loglik(alt);
      int changed = 0;
      for(int t = 0; t < nM; ++t){
        const double val = (std::log(runif(1)[0]) < ll_alt[t] - ll_cur[t]) ? alt[t] : cur[t];
        if(val != cur[t]) ++changed;
        Xs(Ms[t], c) = val;
        for(int k2 : rows_of[Ms[t]]) X(k2, c) = val;
      }
      if(verbose){
        std::string nm = as<std::string>(X_names[c]);
        Rcout << std::left << std::setw(29) << nm << ' ' << "time-invariant, replace proportion:" << (double)changed / (double)nM << std::endl;
      }
    }

    NumericMatrix prob_collection_dom_log(n, p);

    // ---- visit-level covariates with missing values ----
    // Proposal: the in-sample draw from the column's own model, for a binary and a continuous column alike.
    // Acceptance: the ratio of the likelihoods of the downstream covariate models and of the outcome model at the row;
    // the own model's terms cancel.
    for (int i = 0; i < p - 1; ++i) {
      if(verbose){
        Rcout << std::left << std::setw(30) << as<std::string>(X_names[i+1]);
      }
      if(ti[i + 1]){
        if(verbose)
          Rcout << (sum(R(_, i + 1)) > 0 ? "time-invariant: imputed once per subject above." : "No missing data.") << std::endl;
        continue;
      }
      if(sum(R(_, i + 1)) == 0){
        if(verbose)
          Rcout << "No missing data." << std::endl;
        continue;
      }

      // Missing-row subset: predictions and proposals below are evaluated
      // only on rows with X_{i+1} missing; per-row quantities are independent,
      // so restricting rows changes nothing statistically.
      LogicalVector miss_mask = R(_, i + 1);
      CharacterVector subject_id_miss = subject_id[miss_mask];
      IntegerVector row_id_miss = seqC(0, Y.length() - 1)[miss_mask];
      NumericMatrix Z_miss = row_matrix(Z, miss_mask);

      // predictions at the current values on the missing rows: every downstream covariate model and the outcome model, one
      // batch (threaded when ncores > 1), then the densities row by row
      std::vector<PredJob> jobs_dom;
      for (int v = i + 2; v < p; ++v) { NumericMatrix Xv = row_matrix(X(_, Range(0, v - 1)), miss_mask); jobs_dom.push_back({chain_collection[v - 1], Xv, NumericVector()}); }
      { NumericMatrix Xy = row_matrix(X, miss_mask); jobs_dom.push_back({chain_collection[p - 1], Xy, NumericVector()}); }
      run_predictions(jobs_dom);
      std::vector<int> miss_rows(row_id_miss.begin(), row_id_miss.end());
      std::vector<double> yv(miss_rows.size()), dens;
      // downstream covariates: columns v = i+2,...,p-1  (model index = v-1)
      for (int v = i + 2; v < p; ++v) {
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = X(miss_rows[t], v);
        run_densities(chain_collection[v - 1], miss_rows, yv, jobs_dom[v - i - 2].out, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_dom_log(miss_rows[t], v - 1) = dens[t];
      }
      // outcome denom
      {
        for (size_t t = 0; t < miss_rows.size(); ++t) yv[t] = Y[miss_rows[t]];
        run_densities(chain_collection[p - 1], miss_rows, yv, jobs_dom.back().out, dens);
        for (size_t t = 0; t < miss_rows.size(); ++t) prob_collection_dom_log(miss_rows[t], p - 1) = dens[t];
      }

      NumericMatrix prob_collection_num_log(n, p);
      NumericMatrix X_train = X(_, Range(0,i));
      NumericVector y_train = X(_, i + 1);
      NumericMatrix X_train_miss = row_matrix(X_train, miss_mask);
      // sample new values for the missing rows only; observed rows are left at their
      // current values as fillers (their rows are not evaluated downstream)
      NumericVector new_y_train = clone(y_train);

      const auto t_prop0 = std::chrono::steady_clock::now();
      {   // the proposal: the in-sample draw from the column's own model (binary: the latent draw thresholded at 0)
        NumericVector prop_miss = chain_collection[i]->predict_sample(X_train_miss, Z_miss, subject_id_miss, row_id_miss);
        new_y_train[miss_mask] = prop_miss;
      }
      secs_prop += std::chrono::duration<double>(std::chrono::steady_clock::now() - t_prop0).count();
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

      // MH step (continuous and binary): the downstream models only (columns i+2.., the outcome)
      int missing = 0;
      int replace_n = 0;
      for(int k = 0 ; k < n; ++k){
        if (R(k, i + 1) == 1){
          missing++;
          double log_accept = 0.0;
          for(int m = i + 1; m < p; ++m) log_accept += prob_collection_num_log(k, m) - prob_collection_dom_log(k, m);
          if(log(runif(1)[0]) < log_accept){
            if(X(k, i + 1) != new_y_train[k]) replace_n++;
            X(k, i + 1) = new_y_train[k];
          }
        }
      }
      double ar = (double)replace_n / (double)missing;
      if(verbose)
        Rcout << "Replace proportion:" << ar << std::endl;
    }

    if(outcome_is_missing){
      // draw from the posterior predictive for the missing-Y rows only
      NumericMatrix X_ymiss = row_matrix(X, Y_miss_ind);
      NumericMatrix Z_ymiss = row_matrix(Z, Y_miss_ind);
      CharacterVector subject_id_ymiss = subject_id[Y_miss_ind];
      IntegerVector row_id_ymiss = seqC(0, Y.length() - 1)[Y_miss_ind];
      // the in-sample draw from the outcome model; no model is downstream of Y, so the draw is always accepted
      NumericVector new_y_miss = chain_collection[p - 1]->predict_sample(X_ymiss, Z_ymiss, subject_id_ymiss, row_id_ymiss);
      Y[Y_miss_ind] = new_y_miss;
      if(verbose){
        Rcout << std::left << std::setw(30) << "OUTCOME" << "drawn from the outcome model" << std::endl;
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
  if(verbose) Rcout << "timing: model updates " << secs_update << " s, imputation " << secs_impute << " s (prediction batches " << secs_pred << ", density loops " << secs_dens << ", proposals " << secs_prop << ") (ncores " << ncores << ")" << std::endl;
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
List BMTrees_mcmc(NumericMatrix X, NumericVector Y, NumericMatrix Z, CharacterVector subject_id, LogicalVector obs_ind, bool binary = false, long nburn = 0, long npost = 3, bool verbose = true, bool CDP_residual = false, bool CDP_re = false, long ntrees = 200, double pi_CDP = 0.9, double k = 2.0){
  NumericMatrix Z_obs;
  NumericMatrix Z_test;
  NumericVector Y_obs = Y[obs_ind];
  NumericMatrix X_obs = row_matrix(X, obs_ind);
  NumericMatrix z = as<NumericMatrix>(Z);
  Z_obs = row_matrix(z, obs_ind);
  Z_test = row_matrix(z, !obs_ind);

  CharacterVector subject_id_obs = subject_id[obs_ind];
  IntegerVector row_id_obs = seqC(1, Y.length())[obs_ind];
  bmtrees model = bmtrees(clone(Y_obs), clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, binary, CDP_residual, CDP_re, ntrees, k, pi_CDP, true);

  NumericVector Y_test = Y[!obs_ind];
  NumericMatrix X_test = row_matrix(X, !obs_ind);

  CharacterVector subject_id_test = subject_id[!obs_ind];
  IntegerVector row_id_test = seqC(1, Y.length())[!obs_ind];

  int d = as<NumericMatrix>(Z).ncol();
  long N = Y_obs.length();
  long N_test = Y_test.length();
  int n_subject = unique(subject_id_obs).length();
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
  NumericMatrix post_y_expectation(npost, N);
  NumericMatrix post_y_sample(npost, N);
  const int H_res_ = (int)cdp_H(N), H_re_ = (int)cdp_H(n_subject);   // truncation levels of the two CDP blocks, as in bm
  NumericMatrix post_tau_position(npost, H_res_);
  NumericMatrix post_tau_pi(npost, H_res_);
  NumericMatrix post_B_tau_pi(npost, H_re_);
  NumericMatrix post_B_tau_position(npost, H_re_ * d);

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

      post_sigma(i - nburn, 0) = post_sample["sigma"];
      post_x_hat(i - nburn, _) = as<NumericVector>(post_sample["tree_pre"]);
      post_Sigma(i - nburn, _) = as<NumericVector>(post_sample["Sigma"]);

      post_B(i - nburn, _) = as<NumericVector>(post_sample["B"]);
      post_random_effect(i - nburn, _) = as<NumericVector>(post_sample["re"]);

      post_y_expectation(i - nburn, _) = model.predict_expectation(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs);
      post_y_sample(i - nburn, _) = model.predict_sample(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs);


      post_y_expectation_test(i - nburn, _) = model.predict_expectation(clone(X_test), clone(Z_test), subject_id_test, row_id_test);
      post_y_sample_test(i - nburn, _) = model.predict_sample(clone(X_test), clone(Z_test), subject_id_test, row_id_test);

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
List BMLMM_mcmc(NumericMatrix X, NumericVector Y, NumericMatrix Z, CharacterVector subject_id, LogicalVector obs_ind, bool binary = false, long nburn = 0, long npost = 3, bool verbose = true, bool CDP_residual = false, bool CDP_re = false){
  NumericMatrix Z_obs;
  NumericMatrix Z_test;
  NumericVector Y_obs = Y[obs_ind];
  NumericMatrix X_obs = row_matrix(X, obs_ind);
  NumericMatrix z = as<NumericMatrix>(Z);
  Z_obs = row_matrix(z, obs_ind);
  Z_test = row_matrix(z, !obs_ind);

  CharacterVector subject_id_obs = subject_id[obs_ind];
  IntegerVector row_id_obs = seqC(1, Y.length())[obs_ind];
  bmlmm model = bmlmm(clone(Y_obs), clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs, binary, CDP_residual, CDP_re, 0.9, true);
  NumericVector Y_test = Y[!obs_ind];
  NumericMatrix X_test = row_matrix(X, !obs_ind);

  CharacterVector subject_id_test = subject_id[!obs_ind];
  IntegerVector row_id_test = seqC(1, Y.length())[!obs_ind];

  int d = as<NumericMatrix>(Z).ncol();
  long N = Y_obs.length();
  long N_test = Y_test.length();
  int n_subject = unique(subject_id_obs).length();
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
  NumericMatrix post_y_expectation(npost, N);
  NumericMatrix post_y_sample(npost, N);
  const int H_res_ = (int)cdp_H(N), H_re_ = (int)cdp_H(n_subject);   // truncation levels of the two CDP blocks, as in bm
  NumericMatrix post_tau_position(npost, H_res_);
  NumericMatrix post_tau_pi(npost, H_res_);
  NumericMatrix post_B_tau_pi(npost, H_re_);
  NumericMatrix post_B_tau_position(npost, H_re_ * d);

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

      post_beta(i - nburn, _) = as<NumericVector>(post_sample["beta"]);
      post_sigma(i - nburn, 0) = post_sample["sigma"];
      post_x_hat(i - nburn, _) = as<NumericVector>(post_sample["lm_pre"]);
      post_Sigma(i - nburn, _) = as<NumericVector>(post_sample["Sigma"]);

      post_B(i - nburn, _) = as<NumericVector>(post_sample["B"]);
      post_random_effect(i - nburn, _) = as<NumericVector>(post_sample["re"]);

      post_y_expectation(i - nburn, _) = model.predict_expectation(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs);
      post_y_sample(i - nburn, _) = model.predict_sample(clone(X_obs), clone(Z_obs), subject_id_obs, row_id_obs);


      post_y_expectation_test(i - nburn, _) = model.predict_expectation(clone(X_test), clone(Z_test), subject_id_test, row_id_test);
      post_y_sample_test(i - nburn, _) = model.predict_sample(clone(X_test), clone(Z_test), subject_id_test, row_id_test);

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

