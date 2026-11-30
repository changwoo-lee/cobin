library(cobin)

update_adaptation <- getFromNamespace(".spatial_adaptation_update", "cobin")

# Compare the online estimate with an independent batch covariance after
# every state, including repeated states from rejected Metropolis proposals.
check_history <- function(history, tolerance = 1e-10) {
  history <- as.matrix(history)
  dimension <- ncol(history)
  scale <- 2.38^2 / dimension
  epsilon <- 0.001
  state <- NULL
  for (i in seq_len(nrow(history))) {
    state <- update_adaptation(state, history[i, ], scale, epsilon)
    observed <- history[seq_len(i), , drop = FALSE]
    expected_covariance <- if (i == 1L) {
      matrix(0, dimension, dimension)
    } else {
      stats::cov(observed)
    }
    expected <- scale * (expected_covariance + epsilon * diag(dimension))
    stopifnot(
      state$n == i,
      isTRUE(all.equal(unname(state$mean), unname(colMeans(observed)),
                       tolerance = tolerance)),
      isTRUE(all.equal(unname(state$covariance), unname(expected),
                       tolerance = tolerance)),
      all(is.finite(state$covariance)),
      isTRUE(all.equal(state$covariance, t(state$covariance))),
      min(eigen(state$covariance, symmetric = TRUE, only.values = TRUE)$values) > 0
    )
  }
  state$covariance
}

scalar <- matrix(c(1, 2, 2, 2, -3, 8, 8, 0), ncol = 1)
vector <- cbind(c(1, 2, 2, -3, 8, 8, 0), c(3, -2, -2, 4, 0, 0, 1))
check_history(scalar)
check_history(vector)
check_history(matrix(rep(3, 8), ncol = 1))
check_history(matrix(rep(c(3, -2), each = 8), ncol = 2))
check_history(cbind(scalar[, 1], 2 * scalar[, 1] + 3))

# Translating the state history must not change its covariance. The old
# subtraction of incorrectly weighted means violated this property.
stopifnot(
  isTRUE(all.equal(check_history(scalar),
                   check_history(scalar + 1e6, tolerance = 1e-8),
                   tolerance = 1e-8)),
  isTRUE(all.equal(check_history(vector),
                   check_history(sweep(vector, 2, c(1e6, -1e6), "+"),
                                 tolerance = 1e-8),
                   tolerance = 1e-8))
)

# Two states suffice to expose the old error: its proposal variance was
# negative here, while var(c(1, 2)) is 0.5.
two_states <- check_history(matrix(c(1, 2), ncol = 1))
stopifnot(isTRUE(all.equal(as.numeric(two_states), 2.38^2 * (0.5 + 0.001))))

# Exercise both public interfaces, both spatial approximations, and both
# covariance-parameter dimensions beyond the first adaptive proposal (100).
# These short chains check execution, not posterior convergence.
data <- data.frame(y = seq(0.05, 0.95, length.out = 10),
                   x = seq(-1, 1, length.out = 10))
coords <- cbind(seq_len(10) * 25, sin(seq_len(10)) * 15)
cases <- expand.grid(micobin = c(FALSE, TRUE),
                     nngp = c(FALSE, TRUE),
                     fixed_phi = c(FALSE, TRUE))
for (i in seq_len(nrow(cases))) {
  case <- cases[i, ]
  priors <- list(phi_lb = if (case$fixed_phi) 0.02 else 0.01,
                 phi_ub = if (case$fixed_phi) 0.02 else 0.04)
  if (case$micobin) {
    fitter <- spmicobinreg
    priors$lambda_max <- 10
  } else {
    fitter <- spcobinreg
    priors$lambda_grid <- 1:10
  }
  set.seed(4100 + i)
  invisible(capture.output(fit <- suppressMessages(fitter(
    y ~ x, data = data, coords = coords, NNGP = case$nngp,
    nngp.control = list(n.neighbors = 3, ord = order(coords[, 1])),
    priors = priors, nburn = 100, nsave = 5, nthin = 1
  ))))
  draws <- as.matrix(fit$post_save)
  stopifnot(
    nrow(draws) == 5L,
    identical(dim(fit$post_u_save), c(5L, 10L)),
    identical(dim(fit$loglik_save), c(5L, 10L)),
    all(is.finite(draws)),
    all(is.finite(fit$post_u_save)),
    all(is.finite(fit$loglik_save)),
    all(draws[, "sigma.sq"] > 0)
  )
  if (case$fixed_phi) {
    stopifnot(all(draws[, "phi"] == 0.02))
  } else {
    stopifnot(all(draws[, "phi"] > 0.01 & draws[, "phi"] < 0.04))
  }
  if (case$micobin) {
    stopifnot(all(draws[, "psi"] > 0 & draws[, "psi"] < 1))
  } else {
    stopifnot(all(draws[, "lambda"] %in% 1:10))
  }
}

# Direct regression for the published v1 implementation: with this valid
# lognormal variance prior and seed, its proposal variance became negative
# before the first adaptive proposal and the fit failed at iteration 100.
set.seed(11)
invisible(capture.output(fit <- suppressMessages(spmicobinreg(
  y ~ x, data = data, coords = coords, NNGP = TRUE,
  nngp.control = list(n.neighbors = 3, ord = order(coords[, 1])),
  priors = list(phi_lb = 0.02, phi_ub = 0.02, lambda_max = 10,
                logprior_sigma.sq = function(v) {
                  dnorm(log(v), 3, 0.01, log = TRUE) - log(v)
                }),
  nburn = 100, nsave = 5, nthin = 1
))))
stopifnot(nrow(fit$post_save) == 5L,
          all(is.finite(fit$post_save)),
          all(is.finite(fit$post_u_save)),
          all(is.finite(fit$loglik_save)))
