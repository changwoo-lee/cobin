expect_cdf_close <- function(actual, expected, tolerance = 2e-11) {
  expect_length(actual, length(expected))
  expect_true(all(is.finite(actual)))
  if (length(actual) == length(expected)) {
    expect_lte(max(abs(actual - expected), 0), tolerance)
  }
  invisible(actual)
}

expect_cdf_relative <- function(actual, expected, tolerance = 5e-10) {
  expect_length(actual, length(expected))
  expect_true(all(is.finite(actual)))
  expect_true(all(actual > 0))
  expect_true(all(expected > 0))
  if (length(actual) == length(expected)) {
    expect_lte(max(abs(actual / expected - 1), 0), tolerance)
  }
  invisible(actual)
}
