#' @title Convergence Diagnostics for Posterior Draws
#'
#' @description Computes the rank-normalised split-\eqn{\hat{R}}, the bulk effective sample size and the tail
#' effective sample size (Vehtari et al., 2021, through the \pkg{posterior} package) of every column of every
#' block of posterior draws returned by \code{\link{BMTrees_prediction}}, \code{\link{BMLMM_prediction}} or
#' \code{\link{BMTrees_CS_prediction}}. With a single fit, the chain is split into two halves; with a list of
#' fits of the same model to the same data (independent chains), the chains are combined.
#'
#' @param fit The list returned by one of the prediction functions, or a list of such lists, one per chain.
#' @param params Names of the blocks to diagnose. Default: every numeric matrix or vector of draws in \code{fit}
#' except the posterior predictive draws \code{post_predictive_y_train} and \code{post_predictive_y_test} and the running times \code{timing}.
#'
#' @return A list with
#' \describe{
#'   \item{summary}{A data frame with one row per block: number of columns, number of constant columns,
#'   median, 95\% quantile and maximum of \eqn{\hat{R}}, share of columns with \eqn{\hat{R} > 1.01}, and
#'   minimum and median of the bulk and tail effective sample sizes.}
#'   \item{detail}{A list with one data frame per block, with columns \code{name}, \code{rhat},
#'   \code{ess_bulk} and \code{ess_tail}; constant columns get \code{NA}.}
#'   \item{n_chains, n_draws}{Number of chains and of draws per chain.}
#' }
#'
#' @references Vehtari, A., Gelman, A., Simpson, D., Carpenter, B. and Buerkner, P.-C. (2021). Rank-normalization,
#' folding, and localization: an improved \eqn{\hat{R}} for assessing convergence of MCMC. Bayesian Analysis 16, 667-718.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("posterior", quietly = TRUE)) {
#'   data <- simulation_prediction_conti(n_subject = 30, seed = 1, nonlinear = TRUE,
#'                                       residual = "normal", randeff = "MVN")
#'   fit <- BMTrees_prediction(data$X_train, data$Y_train, data$Z_train, data$subject_id_train,
#'                             data$X_test, data$Z_test, data$subject_id_test, model = "BMTrees",
#'                             nburn = 20L, npost = 40L, verbose = FALSE, seed = 1)
#'   posterior_diagnostics(fit)$summary
#' }
#' }
#' @export
posterior_diagnostics <- function(fit, params = NULL) {
  if (!requireNamespace("posterior", quietly = TRUE))
    stop("posterior_diagnostics() needs the 'posterior' package: install.packages(\"posterior\")")
  is_fit <- function(x) is.list(x) && !is.null(names(x)) && any(startsWith(names(x), "post_") | is.na(names(x)))
  chains <- if (!is_fit(fit) && is.list(fit) && length(fit) && all(vapply(fit, is_fit, TRUE))) fit else list(fit)
  f1 <- chains[[1]]
  is_draws <- function(x) is.numeric(x) && (is.matrix(x) || is.null(dim(x))) && NROW(x) > 3
  if (is.null(params))
    params <- setdiff(names(f1)[vapply(f1, is_draws, TRUE)], c("post_predictive_y_train", "post_predictive_y_test", "timing"))

  detail <- list()
  for (p in params) {
    mats <- lapply(chains, function(ch) as.matrix(ch[[p]]))
    n_it <- nrow(mats[[1]]); nc <- ncol(mats[[1]])
    nm <- colnames(mats[[1]]); if (is.null(nm)) nm <- as.character(seq_len(nc))
    one <- function(j) {
      x <- vapply(mats, function(m) m[, j], numeric(n_it))          # iterations x chains
      if (!all(is.finite(x)) || stats::sd(as.vector(x)) == 0) return(c(NA_real_, NA_real_, NA_real_))
      suppressWarnings(c(posterior::rhat(x), posterior::ess_bulk(x), posterior::ess_tail(x)))
    }
    r <- vapply(seq_len(nc), one, numeric(3))
    detail[[p]] <- data.frame(name = nm, rhat = r[1, ], ess_bulk = r[2, ], ess_tail = r[3, ], row.names = NULL)
  }

  q <- function(x, f) if (any(is.finite(x))) f(x[is.finite(x)]) else NA_real_
  summary <- do.call(rbind, lapply(names(detail), function(p) {
    d <- detail[[p]]
    data.frame(param = p, n = nrow(d), n_constant = sum(!is.finite(d$rhat)),
               rhat_median = q(d$rhat, stats::median), rhat_q95 = q(d$rhat, function(x) unname(stats::quantile(x, 0.95))),
               rhat_max = q(d$rhat, max), share_rhat_gt_1.01 = q(d$rhat, function(x) mean(x > 1.01)),
               ess_bulk_min = q(d$ess_bulk, min), ess_bulk_median = q(d$ess_bulk, stats::median),
               ess_tail_min = q(d$ess_tail, min), ess_tail_median = q(d$ess_tail, stats::median))
  }))
  list(summary = summary, detail = detail, n_chains = length(chains), n_draws = nrow(as.matrix(f1[[params[1]]])))
}
