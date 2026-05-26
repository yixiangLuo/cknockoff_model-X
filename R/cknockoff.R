#' @import stats methods
NULL


#' The cKnockoff procedure
#'
#' This function applies the cKnockoff procedure to the data \eqn{(X, y)}
#' subjecting to the Gaussian linear model, selecting variables/features
#' relevant for predicting the outcome with FDR control.
#'
#' @param X n-by-p matrix or data frame of features.
#' @param y response vector of length n.
#' @param Sigma X covariance matrix.
#' @param X_kn Knockoff matrix (optional).
#' @param statistic the knockoff feature statistics (W-statistics) function used
#' to assess variable importance.
#' Any function in the family "statistics" in the R package \code{knockoff} that
#' are suitable for the fixed-X setting can be supplied to this argument.
#' But please be aware of the efficiency issue as this function will be called
#' repeatedly in cknockoff. We suggest use the statistic functions provided by
#' our package.
#' By default, a lasso statistic from our package is used.
#' @param alpha  nominal false discovery rate (default: 0.05).
#' The default is \code{FALSE}.#'
#' @param family Distribution family of X
#' @param n_cores the number of cores to be used in computing cKnockoff in parallel.
#' package \code{doParallel} is required if \code{n_cores} > 1.
#' Otherwise it's computed sequentially.
#'
#' @return An object of class \code{cknockoff.result}. It is a list similar
#' to the \code{knockoff.result} object, containing essentially the same
#' information:
#'  \item{X}{matrix of original variables (scaled and possibly augmented)}
#'  \item{Xk}{matrix of knockoff variables (cooresponding to the returned X)}
#'  \item{y}{response vector (possibly augmented)}
#'  \item{kn.statistic}{the knockoff feature statistics}
#'  \item{selected}{named vector of selected variables}
#'  \item{sign_predict}{the predicted signs of beta}
#'
#' @references
#'
#' @examples
# p <- 100; n <- 300; k <- 15
# X <- matrix(rnorm(n*p), n)
# Sigma <- diag(p)
# nonzero <- sample(p, k)
# beta <- 2.5 * (1:p %in% nonzero)
# y <- X %*% beta + rnorm(n)
# print(which(1:p %in% nonzero))
#
# # Basic usage
# result <- cknockoff.MX(X, y, Sigma, alpha = 0.05)
# print(result$selected)
#'
#' @export
cknockoff.MX <- function(X, y, Sigma, X_kn = NA,
                         statistic = stat.glmnet_coefdiff_tiebreak,
                         alpha = 0.05,
                         family = "gaussian",
                         n_cores = 1){

  # 5 rounds of Monte-Carlo sampling in computing E_j, each round 100 samples
  mc_rounds <- 5
  mc_size <- 100

  forall <- iterate_seq
  `%exec%` <- `%do_seq%`

  n <- NROW(X)
  p <- NCOL(X)

  Sigma.inv <- solve(Sigma)
  s <- knockoff:::create.solve_sdp(Sigma)
  s[s <= 1e-5] <- 0

  Xk_mumat <- diag(p) - Sigma.inv %*% diag(s)
  mu_kn <- X %*% Xk_mumat
  cov_kn <- 2 * diag(s) - diag(s) %*% Sigma.inv %*% diag(s)
  cov_kn_half <- chol(cov_kn)

  if(is.na(X_kn)){
    X_kn <- rnorm_mult(mu_kn, cov_kn_half)
  }

  # knockoff rejection
  if("sigma_tilde" %in% names(formals(statistic))){
    kn_stats_obs <- statistic(X, X_kn, y,
                              sigma_tilde = 1)
  } else{
    kn_stats_obs <- statistic(X, X_kn, y)
  }

  kn_selected <- kn.select(kn_stats_obs, alpha,
                           selective = T, early_stop = F)$selected

  init_selected <- kn_selected

  selected <- init_selected

  y_adjust <- matrix(NA, nrow = n, ncol = p)
  cond_mu_covs <- list()
  cali_stats_obs <- rep(NA, p)
  for(j in 1:p){
    fit_on_rest <- cv_coeffs_glmnet(X[, -j], y, family = family)
    y_adjust[, j] <- predict(fit_on_rest, newx = X[, -j], type = "response")
    cond_mu_covs[[j]] <- cond_mu_cov(X, j, Sigma)
    cali_stats_obs[j] <- T_stats(X[, j], y - y_adjust[, j], cond_mu_covs[[j]]$mu)
  }

  candidates <- cKn_candidates(kn_stats_obs, cali_stats_obs, alpha, selected)

  # the confidence sequence alpha for controlling Monte-Carlo error
  rej_alpha <- min(0.05, alpha * max(1, length(init_selected)) / length(candidates))

  # check each hypothesis in sequence/parallel
  cali_selected <- forall(j = candidates, .options.multicore = list(preschedule = F)) %exec% {

    # prepare repeatedly used variables
    Ej_mc <- NULL  # raw record for the Ej samples
    mc_used <- 0  # number of MC samples used up to now
    Ej_samples <- NULL  # adjusted record for the Ej samples based on sample_coupling
    n_Ej_samples <- 0  # number of recorded Ej_samples up to now

    select_j <- F  # do we select j, initially set as F

    # prepare the sets where knockoff or the calibration stat would reject j
    # conditional on Sj. This will be used in generating Monte-Carlo samples of y
    # conditional on Sj.
    kn_rej_set <- where_kn_rej(cali_stats_obs)

    cali_rej_set <- where_cali_rej(X, y, y_adjust, j, cond_mu_covs)

    sample.pack <- cond_mu_covs[[j]]

    # divide the whole MC samples set into "mc_rounds" batches of size "mc_size"
    # and work on each batch sequentially for efficiency reason.
    for(mc_round in 1:mc_rounds){
      # expand the storage
      Ej_mc <- c(Ej_mc, rep(NA, mc_size))
      Ej_samples <- c(Ej_samples, rep(NA, mc_size))

      # generate Monte-Carlo samples of Xj conditional Sj for this batch
      samples.res <- X_sampler_cond_Sj(mc_size, cali_rej_set, kn_rej_set, j,
                                       X, y - y_adjust[, j], sample.pack)
      # skip this j if the sampling region has measure too small
      if(is.numeric(samples.res) && samples.res == 0) break

      # retrive the samples
      samples.Xj <- samples.res$samples.Xj
      samples.weight <- samples.res$samples.weight

      # the upper and lower bound of Ej for constructing confidence sequence.
      Ej_bounds <- get_Ej_bound(alpha, p, samples.res$weights, sample_coupling = F)

      # for each y MC sample in conditional calibration
      for(mc_i in 1:mc_size){

        X.mc <- X
        X.mc[, j] <- samples.Xj[, mc_i]

        mu_kn.mc <- X.mc %*% Xk_mumat
        X_kn.mc <- X_kn - mu_kn + mu_kn.mc
        # X_kn.mc <- rnorm_mult(mu_kn.mc, cov_kn_half)

        # compute knockoff stat
        if("sigma_tilde" %in% names(formals(statistic))){
          kn_stat_mc <- statistic(X.mc, X_kn.mc, y,
                                  sigma_tilde = 1)
        } else{
          kn_stat_mc <- statistic(X.mc, X_kn.mc, y)
        }

        # compute calibration stat
        cali_stat_mc <- T_stats(X.mc[, j], y - y_adjust[, j], cond_mu_covs[[j]]$mu)

        # compute fj from the current MC sample
        fj_result <- calc_fj(j,
                             alpha, kn_stat_mc,
                             cali_stats_obs[j], cali_stat_mc)

        # record the raw result
        mc_used <- mc_used + 1
        Ej_mc[mc_used] <- fj_result$fj * samples.weight[mc_i]


        n_Ej_samples <- mc_used
        Ej_samples[n_Ej_samples] <- Ej_mc[mc_used]
        try_decide <- T

        # calculate the confidence interval and make decision
        if(try_decide){
          decision <- make_decision(Ej_samples[1:n_Ej_samples], Ej_bounds, threshold = 0,
                                    rej_alpha = rej_alpha, accept_alpha = 0.05)

          if(decision$confident){ break }
        }

      }

      # decide rejecting or not
      if(decision$confident){ # with confidence, do as suggested
        if(decision$reject){
          select_j <- T
        }
        break
      } else{
        # if suggest accepting without confidence, follow it (conservative)
        if(!decision$reject){
          # break
        } else{ # if suggest rejecting without confidence, continue running more rounds
          if(mc_round == mc_rounds){ # if used up our budget, reject even without confidence
            select_j <- T
          }
        }
      }

    }
    # print(sum(Ej_samples[1:n_Ej_samples] > 0)/n_Ej_samples*samples.weight[1])

    if(select_j){
      return(j)
    } else{
      return(NULL)
    }
  }

  # resemble the selection set
  selected <- sort(union(selected, unlist(cali_selected)))

  # prepare the result
  result <- structure(list(call = match.call(),
                           X = X,
                           Xk = X_kn,
                           y = y,
                           kn.statistic = kn_stats_obs,
                           selected = selected,
                           sign_predict = NA),
                      class = 'cknockoff.result')

  return(result)
}




# compute f_j
calc_fj <- function(j,
                    alpha, kn_stat_mc,
                    cali_stat_obs, cali_stat_mc){

  ## compute b_j term
  # make rejection and fdp estimation based on knockoff statistics
  eskn_result <- kn.select(kn_stat_mc, alpha,
                           selective = T, early_stop = T)
  eskn_selected_mc <- eskn_result$selected

  # compute b_j
  kn_null_num <- max(1, (eskn_result$fdp_est * length(eskn_selected_mc)))
  b_j <- alpha * (j %in% eskn_selected_mc) / kn_null_num

  ## compute DP_j term
  # knockoff rejections
  kn_result <- kn.select(kn_stat_mc, alpha,
                         selective = T, early_stop = F)
  kn_selected_mc <- kn_result$selected

  # calibration rejections
  cali_selected_mc <- ifelse(cali_stat_mc >= cali_stat_obs, j, 0)

  # R hat
  selected_mc <- kn_selected_mc

  # compute DP_j
  DP_j <- (j %in% union(kn_selected_mc, cali_selected_mc)) / length(union(selected_mc, j))

  # compute fj
  fj <- DP_j - b_j

  return(list(fj = fj, DP_j = DP_j, b_j = b_j))
}

# The following function is modified from the knockoff package

#' Print results of cknockoff
#'
#' Prints the list of variables selected by cknockoff and the corresponding function call.
#'
#' @param x the output of a call to cknockoff
#' @param ... unused
#'
#' @method print cknockoff.result
#' @export
print.cknockoff.result <- function(x, ...) {
  cat('Call:\n')
  print(x$call)
  cat('\nSelected variables:\n')
  print(x$selected)
}

