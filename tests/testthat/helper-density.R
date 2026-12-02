expect_density_close_absolute <- function(actual, expected, tolerance = 2e-11) {
  expect_length(actual, length(expected))
  expect_true(all(is.finite(actual)))
  expect_true(all(is.finite(expected)))
  if (length(actual) != length(expected) ||
      !all(is.finite(actual)) || !all(is.finite(expected))) {
    return(invisible(NULL))
  }
  expect_lte(max(abs(actual - expected), 0), tolerance)
}

expect_density_close_relative <- function(actual, expected, tolerance = 5e-11) {
  expect_length(actual, length(expected))
  expect_true(all(is.finite(actual)))
  expect_true(all(is.finite(expected)))
  if (length(actual) != length(expected) ||
      !all(is.finite(actual)) || !all(is.finite(expected))) {
    return(invisible(NULL))
  }
  expect_true(all(actual > 0))
  expect_true(all(expected > 0))
  if (any(actual <= 0) || any(expected <= 0)) return(invisible(NULL))
  expect_lte(max(abs(actual / expected - 1), 0), tolerance)
}

# Keep the two sampler regressions reproducible without changing the RNG
# state seen by other test files, including when no seed existed beforehand.
with_density_seed <- function(seed, code) {
  had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  if (had_seed) previous_seed <- get(".Random.seed", envir = .GlobalEnv)
  on.exit({
    if (had_seed) {
      assign(".Random.seed", previous_seed, envir = .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  })
  set.seed(seed)
  force(code)
}
