# pick the promising features from the unchecked ones
cKn_candidates <- function(kn.stats, cali_stats, alpha, selected){
  # pick those with largest 20% |Xjy|
  candidates <- which(abs(cali_stats) >= quantile(abs(cali_stats), probs = max(0, 1-20/length(cali_stats))))
  # pick those having large knockoff W-statistics (in absolute value)
  kn_cand_num <- max(1, length(candidates), sum(abs(kn.stats) >=  kn.select(kn.stats, 1.5*alpha)$W_k_hat))
  candidates <- union(candidates, order(abs(kn.stats), decreasing = T)[1:kn_cand_num])
  candidates <- setdiff(candidates, selected)

  return(candidates)
}

