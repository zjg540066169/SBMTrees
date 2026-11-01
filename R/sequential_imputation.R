#' @title Initialize Missing Values using LOCF and NOCB
#'
#' @description Imputes missing values in longitudinal data using a hierarchical three-step strategy
#' to ensure complete data for model initialization. The process prioritizes within-subject information
#' using Last Observation Carried Forward (LOCF) and Next Observation Carried Backward (NOCB),
#' falling back to cross-sectional summary statistics (mean or mode) only when a subject has absolutely
#' no observed data for a specific variable.
#'
#' @param X A data.frame or matrix containing the variables to be imputed. Columns correspond to variables.
#' @param subject_id A vector of subject identifiers with length equal to \code{nrow(X)}.
#' @param is_binary A vector of length \code{ncol(X)} indicating the type of each variable.
#' Values can be \code{TRUE}/\code{1} (for binary variables) or \code{FALSE}/\code{0} (for continuous variables).
#'
#' @return A data.frame with the same dimensions as \code{X} but with all missing values imputed.
#'
#' @details
#' **Pre-requisite:** The rows of \code{X} must be ordered by time within each subject prior to calling this function.
#'
#' The imputation proceeds in three specific stages:
#' \enumerate{
#'   \item **Subject-wise LOCF**: For each subject, missing values are filled using the immediately preceding observed value (forward fill). This handles gaps in the middle or end of a subject's timeline.
#'   \item **Subject-wise NOCB**: For each subject, any remaining missing values (typically at the start of the timeline, before the first observation) are filled using the next available observed value (backward fill).
#'   \item **Global Fallback**: If a subject has \emph{no} observed data for a specific variable (i.e., the entire column is \code{NA} for that \code{subject_id}), the function imputes these values using the global statistics calculated from the rest of the population:
#'   \itemize{
#'      \item **Continuous variables**: Imputed with the global mean.
#'      \item **Binary variables**: Imputed with the global mode (ties default to 0).
#'   }
#' }
#'
#' @examples
#' # Create a toy dataset with missing values
#' X <- data.frame(
#'   cont = c(NA, 5, NA,   NA, NA, NA),  # Subj 1: Gap/Lead/Trail, Subj 2: All NA
#'   bin  = c(0, NA, 1,    1, 1, 0)      # Subj 1: Gap,            Subj 2: Complete
#' )
#' subject_id <- c(1, 1, 1, 2, 2, 2)
#' is_binary <- c(FALSE, TRUE)
#'
#' # Run imputation
#' X_imputed <- apply_locf_nocb(X, subject_id, is_binary)
#'
#' @export
apply_locf_nocb <- function(X, subject_id, is_binary) {
  # X: data.frame or matrix (columns = variables to impute)
  # subject_id: vector same length as nrow(X)
  # is_binary: 0/1 (or TRUE/FALSE) vector of length ncol(X); 1= binary, 0 = continuous
  # NOTE: rows must already be ordered by time within subject

  # --- helpers ---
  locf <- function(x) {
    if (length(x) <= 1) return(x)
    for (i in 2:length(x)) if (is.na(x[i])) x[i] <- x[i - 1]
    x
  }
  nocb <- function(x) {
    if (length(x) <= 1) return(x)
    for (i in (length(x) - 1):1) if (is.na(x[i])) x[i] <- x[i + 1]
    x
  }
  mode01 <- function(v) {
    v <- as.numeric(v)
    v <- v[!is.na(v)]
    if (!length(v)) return(0)           # fallback if all NA
    n1 <- sum(v == 1); n0 <- sum(v == 0)
    ifelse(n1 > n0, 1, 0)               # ties -> 0
  }

  # --- checks ---
  X <- as.data.frame(X)
  if (ncol(X) == 0) return(X)
  if (length(is_binary) != ncol(X))
    stop("`is_binary` must have length equal to ncol(X).")
  is_binary <- as.logical(is_binary)

  # --- LOCF/NOCB per subject ---
  uniq_ids <- unique(subject_id)
  for (id in uniq_ids) {
    rows <- which(subject_id == id)
    if (length(rows) < 2) next
    # LOCF across all columns for this subject
    X[rows, ] <- lapply(X[rows, ], locf)
  }
  for (id in uniq_ids) {
    rows <- which(subject_id == id)
    if (length(rows) < 2) next
    # NOCB across all columns for this subject
    X[rows, ] <- lapply(X[rows, ], nocb)
  }

  # --- final columnwise fill (mean for continuous, mode for binary) ---
  for (j in seq_len(ncol(X))) {
    col <- X[[j]]
    if (!anyNA(col)) next

    if (is_binary[j]) {
      fill_val <- mode01(col)
      col[is.na(col)] <- fill_val
    } else {
      col_num <- suppressWarnings(as.numeric(col))
      # mean; if all NA, fallback to 0 (change if you prefer another default)
      m <- mean(col_num, na.rm = TRUE)
      if (is.nan(m)) m <- 0
      col[is.na(col)] <- m
    }
    X[[j]] <- col
  }

  X
}




#' @title Longitudinal Sequential Imputation for Longitudinal Missing Data
#'
#' @description Implements sequential imputation for missing covariates and outcomes in longitudinal data.
#' The function uses a Bayesian non-parametric framework with mixed-effects models to handle both
#' normal and non-normal random effects and errors. It sequentially imputes missing values by constructing
#' univariate models in a fixed order, initializing with LOCF/NOCB, and ensuring consistency with a valid joint distribution.
#'
#' @param X A matrix of missing covariates.
#' @param Y A vector of missing outcomes (numeric or logical).
#' @param Z A matrix of complete random predictors. Default: \code{NULL}.
#' @param subject_id A vector of subject IDs corresponding to the rows of \code{X} and \code{Y}. Can be integer, factor, or character.
#' @param type A vector indicating whether each covariate in \code{X} is binary (1) or continuous (0).
#' @param time_invariant The covariates with one value per subject (e.g. baseline smoking status), given as a logical vector
#' of length \code{ncol(X)}, as column positions (\code{c(1, 2, 4)}) or as column names (\code{c("X_1", "age")}).
#' Observed values must agree within subject; a subject's observed value fills its other
#' rows. A time-invariant covariate with missing values is imputed ONCE per subject: its conditional model is fitted on one
#' row per subject without random effects, the likelihood of all later variables is summed over the subject's observations,
#' and the draw is shared by all of the subject's rows. When at least one time-invariant covariate has missing values, the
#' time-invariant covariates are ordered before the time-varying ones (fully observed first).
#' Default: \code{NULL} (all \code{FALSE}, the original algorithm).
#' @param binary_outcome A logical value indicating whether the outcome \code{Y} is binary. Default: \code{FALSE}.
#' @param model A character vector specifying the imputation model for the covariates. Options are \code{"BMTrees"} (default),
#' \code{"BMTrees_R"} (residual DP), \code{"BMTrees_RE"} (random effect DP), and \code{"mixedBART"}.
#' @param outcome_model A character vector specifying the model used for the outcome. Options are \code{"BMTrees"} (default) or
#' \code{"BMLM"} (Bayesian Mixed Linear Model). If \code{"BMLM"} is selected, posterior estimates for beta and sigma are returned.
#' @param nburn An integer specifying the number of burn-in iterations. Default: \code{0}.
#' @param npost An integer specifying the number of sampling iterations. Default: \code{3}.
#' @param skip An integer specifying the interval for keeping samples in the sampling phase. Default: \code{1}.
#' @param verbose A logical value indicating whether to display progress and MCMC information. Default: \code{TRUE}.
#' @param seed A random seed for reproducibility. Default: \code{NULL}.
#' @param tol A small numerical tolerance to prevent numerical overflow or underflow in the model. Default: \code{1e-20}.
#' @param k A numeric value for the BART prior parameter controlling the standard deviation of the terminal node values. Default: \code{2.0}.
#' @param ntrees An integer specifying the number of trees in BART. Default: \code{200}.
#' @param reordering A logical value indicating whether to apply a reordering strategy for sorting covariates based on missingness. Default: \code{TRUE}.
#' @param ordering The order of the conditional models when \code{reordering = TRUE}. Fully observed covariates always come first.
#' \code{"binary_asc"} (default): binary covariates from fewer to more missing values, then continuous covariates from fewer to more.
#' \code{"continuous_asc"}: continuous covariates then binary covariates, each from fewer to more missing values.
#' \code{"binary_desc"}: binary covariates then continuous covariates, each from more to fewer missing values.
#' \code{"continuous_desc"}: continuous covariates then binary covariates, each from more to fewer missing values.
#' @param pi_DP A value between 0 and 1 for calculating the empirical prior in the DP prior. Default: \code{0.9}.
#' @param cdp_control Settings of the centred-DP samplers, a list made by \code{\link{cdp_control}}. The default \code{NULL} keeps the plain Gibbs update.
#' @param ncores Number of threads. With \code{ncores > 1} the BART updates of the conditional models run in parallel, and so do the prediction batches and the Table 1 density loops of the imputation step. Every random draw stays on the main thread in its original order, so the threads change the running time only, not the sampler (the same seed gives the same results as \code{ncores = 1}). Default: \code{1}.
#'
#' @return A list containing:
#' \item{imputed_data}{A three-dimensional array of imputed data with dimensions \code{(npost / skip, N, p + 1)}, where \code{N} is the number of observations and \code{p} is the number of covariates. The last column represents the outcome \code{Y}.}
#' \item{posterior_sigma}{A vector of posterior samples for the error standard deviation of the outcome model.}
#' \item{posterior_beta}{(Only if \code{outcome_model = "BMLM"}) A matrix of posterior samples for the regression coefficients.}
#' \item{posterior_cdp}{A matrix with one row per posterior sample and the state of the outcome model's Dirichlet process components:
#' for the residual DP (models \code{"BMTrees"} and \code{"BMTrees_R"}) the concentration \code{M}, the scale \code{lambda} and the number of occupied clusters \code{K_residual};
#' for the random-effects DP (models \code{"BMTrees"} and \code{"BMTrees_RE"}) \code{M_re}, \code{B_lambda} and \code{K_re};
#' and always the upper triangle of the random-effects covariance matrix, \code{Sigma_1_1}, \code{Sigma_1_2}, ...}
#' \item{timing}{A named vector of seconds: \code{update_sec} in the model updates, \code{impute_sec} in the imputation step, of which \code{predict_sec} in the prediction batches, \code{density_sec} in the density loops and \code{proposal_sec} in the proposals, and \code{ncores}.}
#'
#' @details The function builds on the Bayesian Trees Mixed-Effects Model (BMTrees), which extends Mixed-Effects
#' BART by using centralized Dirichlet Process Normal Mixture priors. This framework handles non-normal
#' random effects and errors, addresses model misspecification, and captures complex relationships.
#'
#' The algorithm initializes missing values using Last Observation Carried Forward (LOCF) and Next Observation Carried Backward (NOCB)
#' before starting the MCMC sequential imputation process.
#'
#' @examples
#' data <- simulation_imputation(NNY = TRUE, NNX = TRUE, n_subject = 10, seed = 123)
#' BMTrees <- sequential_imputation(X = data$data_M[,3:5], Y = data$data_M$Y, Z = data$Z,
#'   subject_id = data$data_M$subject_id, type = c(0, 0, 0),
#'   outcome_model = "BMLM", binary_outcome = FALSE, model = "BMTrees", nburn = 0,
#'   npost = 1, skip = 1, verbose = FALSE, seed = 123)
#'
#' # Access imputed data
#' dim(BMTrees$imputed_data)
#' @rdname sequential_imputation
#' @note
#' This function utilizes modified C++ code originally derived from the
#' BART3 package (Bayesian Additive Regression Trees). The original package
#' was developed by Rodney Sparapani and is licensed
#' under GPL-2. Modifications were made by Jungang Zou, 2024.
#' @references
#' For more information about the original BART3 package, see:
#' https://github.com/rsparapa/bnptools/tree/master/BART3
#' @export
#' @useDynLib SBMTrees, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats var
sequential_imputation <- function(X, Y,  Z = NULL, subject_id, type, binary_outcome = FALSE, model = c("BMTrees", "BMTrees_R", "BMTrees_RE", "mixedBART"), outcome_model = c("BMTrees", "BMLM"), nburn = 0L, npost = 3L, skip = 1L, verbose = TRUE, seed = NULL, tol = 1e-20, k = 2.0, ntrees = 200, reordering = TRUE, ordering = c("binary_asc", "continuous_asc", "binary_desc", "continuous_desc"), pi_DP = 0.9, ncores = 1, cdp_control = NULL, time_invariant = NULL) {
  model = match.arg(model)
  if(is.null(dim(X))){
    stop("More than one covariate is needed!")
  }
  if(!is.null(seed)){
    set.seed(seed)
  }

  outcome_BMTrees = ifelse(outcome_model == "BMTrees", TRUE, FALSE)
  constant = any(apply(X, 2, function(x) stats::var(x, na.rm = TRUE)) == 0)
  trajectory = c(sapply(table(subject_id), function(i) 1:i))
  subject_id = as.factor(subject_id)
  p = dim(X)[2]
  # time-invariant covariates (2026-11-01): one value per subject; given as a logical vector (one entry per column of X), as
  # column positions (e.g. c(1, 2, 4)) or as column names (e.g. c("X_1", "age")), normalised to a logical vector here
  if(is.null(time_invariant)){
    time_invariant = rep(FALSE, p)
  }else if(is.character(time_invariant)){
    if(is.null(colnames(X))) stop("time_invariant gives column names but X has no column names")
    unknown = setdiff(time_invariant, colnames(X))
    if(length(unknown)) stop("time_invariant: unknown column(s) ", paste(unknown, collapse = ", "))
    time_invariant = colnames(X) %in% time_invariant
  }else if(is.numeric(time_invariant)){
    if(anyNA(time_invariant) || length(time_invariant) > p || !all(time_invariant == round(time_invariant)) ||
       !all(time_invariant >= 1 & time_invariant <= p) || anyDuplicated(time_invariant))
      stop("time_invariant: column positions must be distinct integers between 1 and ", p)
    time_invariant = seq_len(p) %in% as.integer(time_invariant)
  }else{
    time_invariant = as.logical(time_invariant)
  }
  if(length(time_invariant) != p || anyNA(time_invariant)) stop("time_invariant must be a logical vector with one entry per column of X, column positions or column names")
  getcol = function(j) if(is.data.frame(X)) X[[j]] else X[, j]
  for(j in which(time_invariant)){
    v = getcol(j)
    nu = tapply(v, subject_id, function(z) length(unique(z[!is.na(z)])))   # NA for an unused factor level
    if(base::any(nu > 1, na.rm = TRUE)) stop("time-invariant covariate '", colnames(X)[j], "' has conflicting observed values within subject(s): ",
                                       paste(utils::head(names(nu)[which(nu > 1)], 5), collapse = ", "))
    v = stats::ave(v, subject_id, FUN = function(z) { o = z[!is.na(z)]; if(length(o)) rep(o[1], length(z)) else z })   # the observed value fills the subject's rows
    if(is.data.frame(X)) X[[j]] = v else X[, j] = v
  }
  if(!constant){
    #if(sum(mis_num == -Inf) == 0 | correct_prob > 0){
    X = cbind("intercept" = 1, X)
    type = c(0, type)
    time_invariant = c(TRUE, time_invariant)
  }else if(any(time_invariant)){   # a constant column of X plays the intercept's role: it is time-invariant and leads the order
    time_invariant[apply(X, 2, function(x) stats::var(x, na.rm = TRUE)) == 0] = TRUE
  }


  mis_num = colSums(is.na(X))
  n_ti_missing = sum(time_invariant & mis_num > 0)
  if(reordering == TRUE){
    ordering = match.arg(ordering)
    first_type = ifelse(ordering %in% c("binary_asc", "binary_desc"), 1, 0)
    if(n_ti_missing == 0){
      group = ifelse(mis_num == 0, 0, ifelse(type == first_type, 1, 2))   # fully observed covariates, then the first type, then the other
    }else{
      # time-invariant covariates first: fully observed (incl. the intercept), then with missing values (the first type, then the
      # other); then the time-varying ones in the same three groups, the fully observed ones in their original order
      group = ifelse(time_invariant, ifelse(mis_num == 0, 0, ifelse(type == first_type, 1, 2)), ifelse(mis_num == 0, 3, ifelse(type == first_type, 4, 5)))
    }
    within = if(ordering %in% c("binary_desc", "continuous_desc")) -mis_num else mis_num
    mis_order = order(group, within)
    re_order = seq(ncol(is.na(X)))
    type = type[mis_order]
    time_invariant = time_invariant[mis_order]
    X[,re_order] = X[,mis_order]
    colnames(X) = colnames(X)[mis_order]
    message("reordering (", ordering, "): new covariates order is ", paste(colnames(X), collapse = " "), "\n")
  }else if(n_ti_missing > 0){   # the user's order must have the layout the C++ expects: time-invariant first, the fully observed ones before those with missing values
    if(any(!time_invariant) && max(which(time_invariant)) > min(which(!time_invariant)))
      stop("with reordering = FALSE every time-invariant covariate must precede every time-varying one")
    if(max(which(time_invariant & mis_num == 0)) > min(which(time_invariant & mis_num > 0)))
      stop("with reordering = FALSE every fully observed time-invariant covariate must precede the time-invariant ones with missing values")
  }


  R = is.na(X)
  R = cbind(R, "Y" = is.na(Y))
  message("Start to initialize imputed missing data by LOCF and NOCB. ")
  X_locf_nocb <- apply_locf_nocb(cbind(X, Y), subject_id, c(type, as.numeric(binary_outcome)))   # a binary outcome is initialised by the mode, not the mean (fix of 2026-11-01)
  #return(X_locf_nocb)
  Y = X_locf_nocb[,dim(X_locf_nocb)[2]]
  X = X_locf_nocb[,1:(dim(X_locf_nocb)[2] - 1)]
  #print(apply(X[,type == 1], 2, unique))


  message("Completed.\n")


  message("Start to impute using Longitudinal Sequential Imputation with: ")

  if(model == "BMTrees_R"){
    message("BMTrees_R\n")
    imputation_X_DP = sequential_imputation_cpp(as.matrix(X), as.numeric(Y), as.logical(type), as.matrix(Z), as.character(subject_id), as.matrix(R), time_invariant = time_invariant, outcome_BMTrees = outcome_BMTrees, binary_outcome = binary_outcome, nburn = nburn, npost = npost, skip = skip, verbose = verbose, CDP_residual = TRUE, CDP_re = FALSE, seed = seed, ncores = ncores, ntrees = ntrees, k = k, pi_CDP = pi_DP, correct_prob = 0, cdp_control = cdp_control)
  }
  else if(model == "BMTrees_RE"){
    message("BMTrees_RE\n")
    imputation_X_DP = sequential_imputation_cpp(as.matrix(X), as.numeric(Y), as.logical(type), as.matrix(Z), as.character(subject_id), as.matrix(R), time_invariant = time_invariant, outcome_BMTrees = outcome_BMTrees, binary_outcome = binary_outcome, nburn = nburn, npost = npost, skip = skip, verbose = verbose, CDP_residual = FALSE, CDP_re = TRUE, seed = seed, ncores = ncores, ntrees = ntrees, k = k, pi_CDP = pi_DP, correct_prob = 0, cdp_control = cdp_control)
  }
  else if(model == "BMTrees"){
    message("BMTrees\n")
    imputation_X_DP = sequential_imputation_cpp(as.matrix(X), as.numeric(Y), as.logical(type), as.matrix(Z), as.character(subject_id), as.matrix(R), time_invariant = time_invariant, outcome_BMTrees = outcome_BMTrees, binary_outcome = binary_outcome, nburn = nburn, npost = npost, skip = skip, verbose = verbose, CDP_residual = TRUE, CDP_re = TRUE, seed = seed, ncores = ncores, ntrees = ntrees, k = k, pi_CDP = pi_DP, correct_prob = 0, cdp_control = cdp_control)
  }
  else if(model == "mixedBART"){
    message("mixedBART\n")
    imputation_X_DP = sequential_imputation_cpp(as.matrix(X), as.numeric(Y), as.logical(type), as.matrix(Z), as.character(subject_id), as.matrix(R), time_invariant = time_invariant, outcome_BMTrees = outcome_BMTrees, binary_outcome = binary_outcome, nburn = nburn, npost = npost, skip = skip, verbose = verbose, CDP_residual = FALSE, CDP_re = FALSE, seed = seed, ncores = ncores,  ntrees = ntrees, k = k, pi_CDP = pi_DP, correct_prob = 0, cdp_control = cdp_control)
  }
  else{
    message("BMTrees\n")
    imputation_X_DP = sequential_imputation_cpp(as.matrix(X), as.numeric(Y), as.logical(type), as.matrix(Z), as.character(subject_id), as.matrix(R), time_invariant = time_invariant, outcome_BMTrees = outcome_BMTrees, binary_outcome = binary_outcome, nburn = nburn, npost = npost, skip = skip, verbose = verbose, CDP_residual = TRUE, CDP_re = TRUE, seed = seed, ncores = ncores, ntrees = ntrees, k = k, pi_CDP = pi_DP, correct_prob = 0, cdp_control = cdp_control)
  }
  #return(imputation_X_DP)
  posterior_sigma = imputation_X_DP$posterior_sigma
  posterior_beta = imputation_X_DP$posterior_beta
  posterior_cdp = imputation_X_DP$posterior_cdp
  timing = imputation_X_DP$timing   # seconds in the model updates and in the imputation step (2026-11-01)
  #return(imputation_X_DP)
  imputation_Y = t(do.call(cbind, imputation_X_DP$imputation_Y_DP))
  if(reordering == TRUE){
    imputation_X_DP = lapply(imputation_X_DP$imputation_X_DP, function(x){
      #if(sum(mis_num == -Inf) == 0){
      x[,mis_order] = x[,re_order]
      colnames(x)[mis_order] = colnames(x)[re_order]
      if(!constant){
        x = x[,-1]
      }
      x
    })

    posterior_beta[, mis_order] = posterior_beta[, re_order]
    colnames(posterior_beta)[mis_order] = colnames(posterior_beta)[re_order]
  }else{
    imputation_X_DP = lapply(imputation_X_DP$imputation_X_DP, function(x){
      #if(sum(mis_num == -Inf) == 0){
      if(!constant){
        x = x[,-1]
      }
      x
    })
  }

  imputation_X = array(NA, dim = c(length(imputation_X_DP), dim(imputation_X_DP[[1]])[1], dim(imputation_X_DP[[1]])[2] + 1))
  for (i in 1:length(imputation_X_DP)) {
    imputation_X[i,,] = cbind(imputation_X_DP[[i]], imputation_Y[i,])
  }
  message("\n")
  message("Finish imputation with ", length(imputation_X_DP), " imputed sets\n")
  if(outcome_BMTrees){
    return(list(imputed_data = imputation_X, posterior_sigma = posterior_sigma, posterior_cdp = posterior_cdp, timing = timing))
  }else{
    return(list(imputed_data = imputation_X, posterior_sigma = posterior_sigma, posterior_beta = posterior_beta, posterior_cdp = posterior_cdp, timing = timing))
  }

}
