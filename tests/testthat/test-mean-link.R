test_that("the cobit inverse link is accurate near zero", {
  x <- c(-0.1, -0.099, -0.001, -1e-8, -1e-15, 0,
         1e-15, 1e-8, 0.001, 0.099, 0.1)
  # Independent 90-digit evaluation of 1/(1-exp(-x))-1/x.
  expected <- c(0.4916680552249503759539, 0.4917513473230961999933,
                0.4999166666680555555225, 0.4999999991666666666667,
                0.4999999999999999166667, 0.5,
                0.5000000000000000833333, 0.5000000008333333333333,
                0.5000833333319444444775, 0.5082486526769038000067,
                0.5083319447750496240461)
  expect_lt(max(abs(bftprime(x) - expected)), 3e-15)
  expect_equal(cobitlinkinv(x), bftprime(x), tolerance = 0)
  expect_equal(bftprime(c(-1e-20, 0, 1e-20)), rep(0.5, 3), tolerance = 0)
  expect_true(all(diff(bftprime(x)) >= 0))
  expect_equal(bftprime(x) + bftprime(-x), rep(1, length(x)),
               tolerance = 3e-15)
})

test_that("cobit link inversion works across the middle of the support", {
  mu <- c(.01, .1, .3, .5 - 1e-12, .5, .5 + 1e-12, .7, .9, .99)
  expect_equal(bftprime(bftprimeinv(mu)), mu, tolerance = 1e-12)
  values <- bftprime(c(-Inf, Inf, NA_real_, NaN))
  expect_identical(values[1:2], c(0, 1))
  expect_true(is.na(values[3]))
  expect_true(is.nan(values[4]))
})

test_that("a symmetric canonical GLM fits at mean one half", {
  data <- data.frame(y = c(.12, .22, .32, .42, .58, .68, .78, .88))
  fit <- stats::glm(y ~ 1, data = data, family = cobinfamily(2))
  expect_true(fit$converged)
  expect_equal(unname(stats::coef(fit)), 0, tolerance = 1e-10)
  expect_equal(unname(stats::fitted(fit)), rep(.5, nrow(data)),
               tolerance = 1e-12)
})
