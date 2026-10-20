#' Settings of the centred-DP samplers
#'
#' Builds the list of settings that \code{\link{BMTrees_prediction}}, \code{\link{BMLMM_prediction}},
#' \code{\link{BMTrees_CS_prediction}} and \code{\link{sequential_imputation}} take through their
#' \code{cdp_control} argument. Every setting switches an additional exact MCMC move of the centred Dirichlet
#' process (CDP) blocks (residual distribution and random-effects distribution); a count of 0 switches the move off.
#' With all counts 0 (the default) the CDP update is the plain blocked Gibbs sampler.
#'
#' @param sams Number of sequentially-allocated split-merge (SAMS) attempts per sweep (Dahl, 2003). Suggested: 80.
#' @param mmix Number of random-walk proposals per sweep on \eqn{\log M} with the sticks in their non-centred
#'   parametrisation and the allocations summed out. Suggested: 10.
#' @param smix Number of variance-preserving scale proposals per sweep (the scale \eqn{\sigma^2} or \eqn{\Sigma},
#'   the hidden atoms and \eqn{\lambda} moved together, allocations summed out). Suggested: 1 to 4. Not used when
#'   the residual scale is fixed (binary outcome).
#' @param fast If 1, the stick update is evaluated by the O(H) route (same conditional, faster). Suggested: 1.
#' @param perm_adj,perm_rnd Numbers of adjacent and random label transpositions per sweep. Default 0.
#' @param Mnc Number of joint \eqn{(M, V)} proposals per sweep with the allocations fixed. Default 0.
#' @param lam If 1, \eqn{\lambda} is updated by a slice sampler with the atoms integrated out. Default 0.
#' @param sig If 1, the scale is drawn given the allocations with the atoms integrated out. Default 0. Not used when
#'   the residual scale is fixed (binary outcome).
#' @param smix_sd Standard deviation of \eqn{\log s} in the scale proposals. Default 0.15.
#' @param mmix_sd Standard deviation of the \eqn{\log M} random walk. Default 0.7.
#' @param sams_anchor How the anchor pair of a SAMS attempt is chosen: 0 a uniform pair of observations, 1 cluster based,
#'   2 a 50/50 mixture. Default 2.
#'
#' @return A named list of settings.
#' @examples
#' ctl <- cdp_control(sams = 80, mmix = 10, smix = 4, fast = 1)
#' @export
cdp_control <- function(sams = 0, mmix = 0, smix = 0, fast = 0, perm_adj = 0, perm_rnd = 0, Mnc = 0, lam = 0, sig = 0,
                        smix_sd = 0.15, mmix_sd = 0.7, sams_anchor = 2) {
  ctl <- list(sams = sams, mmix = mmix, smix = smix, fast = fast, perm_adj = perm_adj, perm_rnd = perm_rnd, Mnc = Mnc, lam = lam,
              sig = sig, smix_sd = smix_sd, mmix_sd = mmix_sd, sams_anchor = sams_anchor)
  for (nm in names(ctl)) if (!is.numeric(ctl[[nm]]) || length(ctl[[nm]]) != 1 || is.na(ctl[[nm]]) || ctl[[nm]] < 0) stop("cdp_control: ", nm, " must be a single non-negative number")
  ctl
}
