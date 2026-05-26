
cond_mu_cov <- function(X, j, Sigma){
  Sigma_no_inv <- solve(Sigma[-j, -j])
  mu <- X[, -j] %*% Sigma_no_inv %*% Sigma[-j, j]
  cov <- Sigma[j, j] - Sigma[j, -j] %*% Sigma_no_inv %*% Sigma[-j, j]
  return(list(mu = c(mu), cov = c(cov)))
}

rnorm_mult <- function(mu, cov_half){
  n <- NROW(mu)
  p <- NCOL(cov_half)
  basis <- matrix(rnorm(n*p), n)
  X <- mu + basis %*% cov_half
  return(X)
}

# sampling from the p-value (calibration) rejection set union the knockoff rejection set
X_sampler_cond_Sj <- function(sample_size, cali_rej_reg, kn_rej_reg, j,
                              X, y_adjusted, sample.pack){

  n <- length(y_adjusted)

  samples.Xj <- matrix(NA, n, sample_size)
  in_reg <- 0
  total <- 0

  sample_reg <- interval_union(cali_rej_reg, kn_rej_reg)

  while(in_reg < sample_size){
    Xj <- sample.pack$mu + rnorm(n, mean = 0, sd = sqrt(sample.pack$cov))
    Xjy <- sum((Xj - sample.pack$mu) * y_adjusted)
    if(x_in_intervals(Xjy, sample_reg)){
      in_reg <- in_reg + 1
      samples.Xj[, in_reg] <- Xj
    }
    total <- total + 1
    # stop sampling and skip this j
    if(total > 100*sample_size){
      # print("skipped")
      return(0)
    }
  }
  total_mass <- in_reg / total

  return(list(samples.Xj = samples.Xj,
              samples.weight = rep(total_mass, sample_size),
              weights = list(rej_weight = total_mass, rest_weight = total_mass)))
}



# find the set of tval[j] where Hj rejected by calibration conditional on Sj
where_cali_rej <- function(X, y, y_adjust, j, cond_mu_covs){
  bound <- T_stats(X[, j], y - y_adjust[, j], cond_mu_covs[[j]]$mu)

  rej_set <- list(left = c(-Inf, bound), right = c(-bound, Inf))

  return(rej_set)
}

# approximately find the the set of tval[j] (and vj*y) where knockoff reject j conditional on Sj
where_kn_rej <- function(cali_stats_obs){
  p <- length(cali_stats_obs)
  bound <- quantile(cali_stats_obs, probs = max(0, 1-15/p))

  rej_set <- list(left = c(-Inf, bound), right = c(-bound, Inf))
}



