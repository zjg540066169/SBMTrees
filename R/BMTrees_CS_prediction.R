#' @title Cross-sectional BART with Centered-DP Residuals for Prediction
#'
#' @description Prediction for cross-sectional (non-longitudinal) outcomes using BART with a
#' centered Dirichlet Process (CDP) normal mixture on the residuals:
#' \eqn{y_i = BART(x_i) + \eta_i + \epsilon_i}. There are no random effects and no
#' imputation; use \code{\link{BMTrees_prediction}} for longitudinal data. With
#' \code{model = "BART"} the DP component is dropped and the function reduces to plain BART,
#' which serves as a benchmark.
#'
#' @param X_train A matrix of covariates in the training set.
#' @param Y_train A numeric or logical vector of outcomes in the training set.
#' @param X_test A matrix of covariates in the testing set.
#' @param model A character string: \code{"BMTrees_R"} (BART + CDP residuals, default) or
#' \code{"BART"} (normal residuals).
#' @param binary Logical. Indicates whether the outcome is binary (probit link, latent scale
#' with \eqn{\sigma = 1}) or continuous. Default: \code{FALSE}.
#' @param nburn An integer specifying the number of burn-in iterations. Default: \code{3000L}.
#' @param npost An integer specifying the number of posterior samples. Default: \code{4000L}.
#' @param verbose Logical. If \code{TRUE}, prints progress. Default: \code{TRUE}.
#' @param seed An optional integer for setting the random seed. Default: \code{NULL}.
#' @param ntrees An integer specifying the number of trees in BART. Default: \code{200}.
#' @param pi_DP A value between 0 and 1 for the empirical prior in the DP prior. Default: \code{0.9}.
#' @param cdp_control Settings of the centred-DP samplers, a list made by \code{\link{cdp_control}}. The default \code{NULL} keeps the plain Gibbs update.
#' @param k A numeric value for the BART shrinkage parameter. Default: \code{2.0}.
#'
#' @return A list containing posterior samples and predictions:
#' \describe{
#'    \item{post_tree_train}{Posterior samples of the BART fit on training data.}
#'    \item{post_sigma}{Posterior samples of the error standard deviation.}
#'    \item{post_lambda_G}{Posterior samples of the DP scale parameter lambda.}
#'    \item{post_M}{Posterior samples of the DP mass parameter.}
#'    \item{post_eta}{Posterior samples of the per-observation residual locations.}
#'    \item{post_eta_atoms}{Posterior samples of the (centered) DP atoms.}
#'    \item{post_eta_pi}{Posterior samples of the stick-breaking weights.}
#'    \item{post_expectation_y_train}{Posterior expectations for training outcomes.}
#'    \item{post_expectation_y_test}{Posterior expectations for testing outcomes.}
#'    \item{post_predictive_y_train}{Posterior predictive draws for training outcomes.}
#'    \item{post_predictive_y_test}{Posterior predictive draws for testing outcomes.}
#' }
#'
#' @examples
#' n <- 100
#' X <- matrix(rnorm(n * 3), n, 3)
#' Y <- X[, 1] + sin(X[, 2]) + rnorm(n, 0, 1)
#' fit <- BMTrees_CS_prediction(X[1:70, ], Y[1:70], X[71:100, ],
#'   nburn = 0L, npost = 2L, verbose = FALSE, seed = 1)
#' @rdname BMTrees_CS_prediction
#' @note
#' This function utilizes modified C++ code originally derived from the
#' BART3 package (Bayesian Additive Regression Trees), developed by Rodney
#' Sparapani, licensed under GPL-2. Modifications by Jungang Zou.
#' @export
#' @useDynLib SBMTrees, .registration = TRUE
#' @importFrom Rcpp sourceCpp
BMTrees_CS_prediction = function(X_train, Y_train, X_test, model = c("BMTrees_R", "BART"), binary = FALSE, nburn = 3000L, npost = 4000L, verbose = TRUE, seed = NULL, ntrees = 200, pi_DP = 0.9, k = 2.0, cdp_control = NULL){
  model = match.arg(model)
  if(!is.null(seed))
    set.seed(seed)
  n_train = dim(X_train)[1]
  n_test = dim(X_test)[1]

  X = rbind(X_train, X_test)
  Y = c(Y_train, rep(0, n_test))
  obs_ind = c(rep(TRUE, n_train), rep(FALSE, n_test))

  fit = BCART_mcmc(as.matrix(X), as.numeric(Y), obs_ind, binary, nburn, npost, verbose,
                   CDP_residual = (model == "BMTrees_R"), seed = seed, ntrees = ntrees,
                   pi_CDP = pi_DP, k = k, cdp_control = cdp_control)

  return(list(
    post_tree_train = fit$post_x_hat,
    post_sigma = fit$post_sigma,
    post_lambda_G = fit$post_lambda,
    post_M = fit$post_M,
    post_eta = fit$post_tau_samples,
    post_eta_atoms = fit$post_tau_position,
    post_eta_pi = fit$post_tau_pi,
    post_expectation_y_train = fit$post_y_expectation,
    post_expectation_y_test = fit$post_y_expectation_test,
    post_predictive_y_train = fit$post_y_sample,
    post_predictive_y_test = fit$post_y_sample_test
  ))
}
