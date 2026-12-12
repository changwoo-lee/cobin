# Model matrices need not contain an intercept, nor place it first.
.sampler_beta_scales <- function(X, intercept_scale, slope_scale) {
  scales <- rep(slope_scale, ncol(X))
  scales[which(colnames(X) == "(Intercept)")] <- intercept_scale
  scales
}

.sampler_log_beta_prior <- function(beta, scales, df) {
  if (is.infinite(df)) {
    sum(stats::dnorm(beta, 0, scales, log = TRUE))
  } else {
    sum(stats::dt(beta / scales, df = df, log = TRUE) - log(scales))
  }
}

# Conditional lambda weights omit the common psi^2 factor. This avoids
# cancelling infinities when psi rounds to either endpoint. At psi=1 only
# lambda=1 has mass; at psi=0 these are the limiting relative weights.
.sampler_micobin_logweights <- function(y, linpred, psi, logh_grid) {
  orders <- seq_len(ncol(logh_grid))
  logweights <- log(orders)
  if (length(orders) > 1L) {
    logweights[-1L] <- logweights[-1L] +
      (orders[-1L] - 1) * log1p(-psi)
  }
  component <- logh_grid +
    dcobin(y, as.numeric(linpred), 1L, log = TRUE) %*% t(orders)
  sweep(component, 2L, logweights, "+")
}

# Samplers retain the original unnormalized finite-mixture convention.
# Recompute this at the same current state as each saved parameter draw.
.sampler_micobin_loglik <- function(y, linpred, psi, logh_grid) {
  matrixStats::rowLogSumExps(
    .sampler_micobin_logweights(y, linpred, psi, logh_grid)) + 2 * log(psi)
}
