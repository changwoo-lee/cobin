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

# The sampler uses unnormalized weights. With estimated psi, average the
# omitted probability over saved draws, rather than plugging in a point estimate.
.micobin_finish <- function(fit, h_method, psi_fixed = NULL) {
  fit$h_method <- h_method
  limit <- fit$priors$lambda_max
  if (limit == 1L && is.null(psi_fixed)) {
    warning("With lambda_max = 1 the likelihood favors psi = 1 regardless of the data. ",
            "Increase priors$lambda_max before estimating psi.", call. = FALSE)
    return(fit)
  }

  # The final column is always dispersion, even for a predictor named psi.
  psi <- as.numeric(fit$post_save[, ncol(fit$post_save)])
  omitted <- rep(1, length(psi))
  positive <- psi > 0
  omitted[positive] <- stats::pnbinom(limit - 1, 2, psi[positive], lower.tail = FALSE)
  mean_omitted <- mean(omitted)
  if (mean_omitted > 1e-4) {
    detail <- if (is.null(psi_fixed)) {
      sprintf("posterior mean omitted probability = %.5g (mean psi = %.5g)", mean_omitted, mean(psi))
    } else {
      sprintf("omitted probability = %.5g (fixed psi = %.5g)", mean_omitted, psi_fixed)
    }
    warning(sprintf("With lambda_max = %d, %s. Consider increasing priors$lambda_max.",
                    limit, detail), call. = FALSE)
  }
  fit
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
