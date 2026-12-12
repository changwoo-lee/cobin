# Prepare the order-independent terms of the corrected saddlepoint density
# once per response. Symmetry puts the saddlepoint on the negative half-line.
.micobin_log_component <- function(x, theta, l_max, h_method,
                                   kernel = dcobin(x, theta, 1L, log = TRUE)) {
  exact <- function(k) dcobin(x, theta, k, log = TRUE)
  if (h_method == "exact" || l_max <= 70L) return(exact)

  u <- pmin(x, 1 - x)
  knot <- 1 + 1e-12  # allow for rounding at the first reflected knot
  i <- which(l_max * u > knot)
  rate <- offset <- correction <- numeric(length(x))
  if (length(i)) {
    a <- -bftprimeinv(u[i])
    # Second through fourth cumulants at a. Use series near the uniform
    # mean to avoid cancellation. Only the square of the third enters.
    small <- a < 0.1
    v <- third <- fourth <- numeric(length(a))
    z <- a[small]
    v[small] <- 1/12 - z^2/240 + z^4/6048 - z^6/172800
    third[small] <- -z/120 + z^3/1512 - z^5/28800 + z^7/665280
    fourth[small] <- -1/120 + z^2/504 - z^4/5760 + z^6/95040
    z <- a[!small]
    e <- exp(-z)
    b <- -expm1(-z)
    v[!small] <- 1/z^2 - e/b^2
    third[!small] <- -2/z^3 + e * (1 + e)/b^3
    fourth[!small] <- 6/z^4 - e * (1 + 4*e + e^2)/b^4
    rate[i] <- dcobin(u[i], -a, 1L, log = TRUE)
    offset[i] <- -0.5 * log(2 * pi * v)
    correction[i] <- fourth/(8 * v^2) - 5 * third^2/(24 * v^3)
  }

  function(k) {
    if (k <= 70L) return(exact(k))
    h <- 0.5 * log(k) + offset - k * rate + log1p(correction/k)
    # The first spline interval at either edge has a closed form.
    edge <- which(u > 0 & k * u <= knot)
    h[edge] <- log(k) + (k - 1) * log(k * u[edge]) - lgamma(k)
    h[which(u <= 0)] <- -Inf
    h + k * kernel
  }
}

.micobin_logh_grid <- function(y, lambda_max, h_method) {
  lambda_max <- density_order(lambda_max, 1L, "lambda_max")
  component <- .micobin_log_component(y, 0, lambda_max, h_method)
  grid <- matrix(0, length(y), lambda_max)
  for (k in seq_len(lambda_max)) grid[, k] <- component(k)
  grid
}
