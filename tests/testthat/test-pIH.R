test_that("pIH recovers uniform and triangular CDFs", {
  q <- c(-Inf, -1, 0, .1, .5, .9, 1, 2, Inf)
  expect_cdf_close(pIH(q, 1), pmin(1, pmax(0, q)), tolerance = 1e-15)
  q <- seq(0, 2, length.out = 101)
  triangular <- ifelse(q <= 1, q^2 / 2, 1 - (2 - q)^2 / 2)
  expect_cdf_close(pIH(q, 2), triangular, tolerance = 2e-14)
})

test_that("pIH matches exact rational and tiny-tail references", {
  # Independently evaluated exact rational values of the signed CDF formula:
  # sum_{k=0}^q (-1)^k choose(m,k) (q-k)^m / m! at integer q.
  expect_cdf_close(pIH(c(25, 40, 90), c(61, 100, 200)),
    c(0.007233717392047542, 0.00025065623009830237,
      0.00711632244194233))
  tiny <- pIH(1, 100)
  expect_gt(tiny, 0)
  expect_lt(abs(tiny / 1.071510288125467e-158 - 1), 5e-10)
})

test_that("pIH groups unsorted repeated orders and handles support boundaries", {
  expect_cdf_close(pIH(c(1, .25, 1.5, .75, 2), c(2, 1, 2, 1, 2)),
    c(.5, .25, .875, .75, 1))
  expect_cdf_close(pIH(c(-Inf, -1, 0, 100, 101, Inf), 100),
    c(0, 0, 0, 1, 1, 1), tolerance = 0)
})

test_that("pIH remains bounded, monotone and symmetric at high orders", {
  for (m in c(61, 100, 200)) {
    q <- seq(0, m, length.out = 51)
    p <- pIH(q, m)
    expect_true(all(is.finite(p)))
    expect_true(all(p >= 0))
    expect_true(all(p <= 1))
    expect_true(all(diff(p) >= -1e-12))
    expect_cdf_close(p + pIH(m - q, m), rep(1, length(q)))
  }
})

test_that("pIH preserves empty input and distinguishes NA from NaN", {
  expect_identical(pIH(numeric(), 2), numeric())
  expect_identical(pIH(numeric(), integer()), numeric())
  p <- pIH(c(NA_real_, 0, NaN, 1, 2), 2)
  expect_true(is.na(p[1]))
  expect_false(is.nan(p[1]))
  expect_true(is.nan(p[3]))
  expect_cdf_close(p[c(2, 4, 5)], c(0, .5, 1))
})

test_that("pIH rejects invalid orders and nonnumeric evaluation points", {
  for (m in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(1, 2), "2")) {
    expect_error(pIH(.5, m))
  }
  expect_error(pIH("0.5", 2))
})
