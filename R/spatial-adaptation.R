# Online sample covariance of the transformed spatial-parameter states.
# Include every iteration, including repeats after a rejected proposal.
.spatial_adaptation_update <- function(state, x, scale, epsilon) {
  x <- as.numeric(x)
  identity <- diag(length(x))
  if (is.null(state)) {
    return(list(n = 1L, mean = x,
                m2 = matrix(0, length(x), length(x)),
                covariance = scale * epsilon * identity))
  }

  n <- state$n + 1L
  delta <- x - state$mean
  mean <- state$mean + delta / n
  # Welford's centered scatter update avoids subtracting large outer products.
  m2 <- state$m2 + (n - 1) / n * tcrossprod(delta)
  list(n = n, mean = mean, m2 = m2,
       covariance = scale * (m2 / (n - 1) + epsilon * identity))
}
