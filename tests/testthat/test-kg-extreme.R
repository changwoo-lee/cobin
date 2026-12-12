test_that("KG sampling retains the correct scale at extreme finite tilts", {
  # The old inverse-Gaussian calculation overflowed and returned draws near
  # .04 at theta=1e110, instead of the correct scale near 5e-111.
  tilts <- c(1e110, -1e110, 1e155, -1e155, 1e308, -.Machine$double.xmax)
  for (shape in c(1L, 70L, 1000L)) {
    set.seed(351 + shape)
    draws <- rkgcpp(length(tilts), shape, tilts)
    expect_true(all(is.finite(draws)))
    expect_true(all(draws > 0))
    # Relative stochastic variation is below double precision here. Scaling
    # the draws avoids forming either theta^2 or 2*theta in the reference.
    expect_equal(draws * abs(tilts), rep(shape / 2, length(tilts)),
                 tolerance = 2e-12)
  }
})

test_that("KG sampling preserves integer additivity and tilt symmetry", {
  set.seed(473)
  summed <- rkgcpp(12, 70, 20)
  set.seed(473)
  components <- matrix(rkgcpp(12 * 70, 1, 20), nrow = 70)
  expect_equal(summed, colSums(components), tolerance = 1e-12)
  set.seed(473)
  expect_identical(rkgcpp(12, 70, -20), summed)
})

test_that("KG moments remain correct at ordinary and large integer shapes", {
  cases <- data.frame(shape = c(1, 70, 1000), tilt = c(0, 20, 100),
                      n = c(10000, 2000, 1000))
  for (i in seq_len(nrow(cases))) {
    b <- cases$shape[i]
    z <- cases$tilt[i]
    n <- cases$n[i]
    if (z == 0) {
      expected_mean <- b / 12
      expected_variance <- b / 360
    } else {
      expected_mean <- b * (1 / (2*z*tanh(z/2)) - 1/z^2)
      expected_variance <- b * (1 / (4*z^2*sinh(z/2)^2) +
                                 1 / (2*z^3*tanh(z/2)) - 2/z^4)
    }
    set.seed(2881 + i)
    draws <- rkgcpp(n, b, z)
    expect_true(all(is.finite(draws) & draws > 0))
    expect_lt(abs(mean(draws) - expected_mean),
               6 * sqrt(expected_variance / n))
    # From the independent Gamma(b,1) series, excess kurtosis is at most 6/b.
    # This bounds the Monte Carlo standard error of the sample variance.
    variance_mcse_bound <- expected_variance *
      sqrt((2 + 6/b + 2/(n - 1)) / n)
    expect_lt(abs(var(draws) - expected_variance), 6 * variance_mcse_bound)
  }
})

test_that("the inverse-Gaussian small root survives an overflowing ratio", {
  sampler <- getFromNamespace("rinvgauss_mulambda_export", "cobin")
  set.seed(19)
  draws <- sampler(100, 1e308, 1e-308)
  expect_true(all(is.finite(draws)))
  expect_true(all(draws > 0))
})
