# Compare each online update with an independent batch covariance, including
# repeated states resulting from rejected Metropolis proposals.
expect_spatial_history_covariance <- function(history, tolerance = 1e-10) {
  update_adaptation <- getFromNamespace(".spatial_adaptation_update", "cobin")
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
    expect_true(state$n == i)
    expect_equal(unname(state$mean), unname(colMeans(observed)),
                 tolerance = tolerance)
    expect_equal(unname(state$covariance), unname(expected),
                 tolerance = tolerance)
    expect_true(all(is.finite(state$covariance)))
    expect_equal(state$covariance, t(state$covariance),
                 tolerance = sqrt(.Machine$double.eps))
    expect_gt(min(eigen(state$covariance, symmetric = TRUE,
                         only.values = TRUE)$values), 0)
  }
  state$covariance
}

spatial_adaptation_fixture <- function() {
  list(
    data = data.frame(y = seq(0.05, 0.95, length.out = 10),
                       x = seq(-1, 1, length.out = 10)),
    coords = cbind(seq_len(10) * 25, sin(seq_len(10)) * 15)
  )
}
