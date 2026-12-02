expect_nngp_matrix_close <- function(actual, expected, tolerance = 1e-10) {
  actual <- as.matrix(actual)
  expected <- as.matrix(expected)
  expect_identical(dim(actual), dim(expected))
  expect_true(all(is.finite(actual)))
  expect_lte(max(abs(actual - expected)),
             tolerance * max(1, abs(expected)))
}
