test_that("full-neighbor NNGP covariance agrees with the dense GP", {
  build_precision <- getFromNamespace("build_Q_exponential", "cobin")
  coords <- cbind(c(0, 1, 2, 3, .5), c(0, 1, 0, 2, 3))
  distmat <- as.matrix(dist(coords))
  n <- nrow(coords)
  orders <- list(seq_len(n), c(4L, 1L, 5L, 2L, 3L))
  full_neighbors <- lapply(seq_len(n), function(i) seq_len(i - 1L))

  # Conditioning on all preceding sites supplies an independent dense-GP
  # reference, including nonunit spatial variances and different orderings.
  for (ord in orders) {
    for (phi in c(.2, 1.1)) {
      for (sigma.sq in c(.25, 1, 4)) {
        precision <- build_precision(distmat, sigma.sq, phi,
                                     Nlist = full_neighbors, ord = ord)
        expected_covariance <- sigma.sq * exp(-phi * distmat)
        expect_nngp_matrix_close(solve(as.matrix(precision)),
                                 expected_covariance)
        expect_nngp_matrix_close(precision, solve(expected_covariance))
      }
    }
  }
})

test_that("sparse NNGP covariance scales with the parent variance", {
  build_precision <- getFromNamespace("build_Q_exponential", "cobin")
  coords <- cbind(c(0, 1, 2, 3, .5), c(0, 1, 0, 2, 3))
  distmat <- as.matrix(dist(coords))
  orders <- list(seq_len(nrow(coords)), c(4L, 1L, 5L, 2L, 3L))
  sparse_neighbors <- list(integer(), 1L, 1L, c(1L, 3L), c(2L, 4L))

  # The first ordered site has no parents, so its marginal variance must
  # equal sigma.sq even when the neighbor graph is restricted.
  for (ord in orders) {
    phi <- .6
    unit_precision <- build_precision(distmat, 1, phi,
                                      Nlist = sparse_neighbors, ord = ord)
    unit_covariance <- solve(as.matrix(unit_precision))
    for (sigma.sq in c(.25, 1, 4)) {
      precision <- build_precision(distmat, sigma.sq, phi,
                                   Nlist = sparse_neighbors, ord = ord)
      covariance <- solve(as.matrix(precision))
      expect_nngp_matrix_close(precision, unit_precision / sigma.sq)
      expect_nngp_matrix_close(covariance, sigma.sq * unit_covariance)
      expect_lt(abs(covariance[ord[1L], ord[1L]] - sigma.sq), 1e-10)
    }
  }
})
