test_that("center densities match independent exact rational references", {
  # These expose the old alternating-sum cancellation, including a false
  # zero at order 90. References are independent of the spline evaluator.
  orders <- c(20, 60, 70, 80, 90, 100, 1000)
  center <- c(6.133862034759649, 10.677948750179768,
              11.537642002801503, 12.337575802688430,
              13.088711565719041, 13.799020407550005,
              43.695381426214290)
  expect_warning(actual <- dcobin(rep(.5, length(orders)), 0, orders), NA)
  expect_density_close_relative(actual, center)
  expect_density_close_relative(dIH(orders / 2, orders), center / orders)
  expect_density_close_absolute(
    dcobin(rep(.5, length(orders)), 0, orders, log = TRUE), log(center))
})

test_that("low-order densities agree with elementary closed forms", {
  q <- c(0, .125, .25, .5, .75, .875, 1)
  expect_density_close_absolute(dIH(q, 1), rep(1, length(q)), tolerance = 0)
  expect_density_close_absolute(dcobin(q, 0, 1), rep(1, length(q)), tolerance = 0)
  expect_density_close_absolute(dIH(2 * q, 2), 2 * pmin(q, 1 - q),
                                tolerance = 2e-15)
  expect_density_close_absolute(dcobin(q, 0, 2), 4 * pmin(q, 1 - q),
                                tolerance = 4e-15)
  for (theta in c(-20, -2, -1e-8, 1e-8, 2, 20)) {
    cb <- theta * exp(theta * q) / expm1(theta)
    expect_density_close_relative(dcobin(q, theta, 1), cb)
    expect_density_close_absolute(dcobin(q, theta, 1, log = TRUE), log(cb))
  }
})

test_that("tilted densities agree with high-precision references", {
  # Independent 500-digit references use these exact binary inputs. The
  # last density is below ordinary double range but has a finite logarithm.
  reference <- data.frame(
    q = c(0x1.ccccccccccccdp-1, 0x1.999999999999ap-4,
          0x1.ccccccccccccdp-1, 0x1.4f8b588e368f1p-17),
    theta = c(20, -20, 20, -1000),
    lambda = c(80, 100, 1000, 1000),
    log_density = c(-20.976706567414038, -27.002837781708884,
                    -302.0590771989829, -3601.122404750165)
  )
  expect_density_close_absolute(
    dcobin(reference$q, reference$theta, reference$lambda, log = TRUE),
    reference$log_density, tolerance = 2e-9)
  expect_identical(
    dcobin(reference$q[4], reference$theta[4], reference$lambda[4]), 0)
})

test_that("log densities retain first-interval tails below underflow", {
  # The first-interval polynomial is an independent exact reference.
  tiny <- 1e-300
  expected <- 99 * log(tiny) - lgamma(100)
  expect_density_close_absolute(dIH(tiny, 100, log = TRUE), expected,
                                tolerance = 2e-10)
  expect_identical(dIH(tiny, 100), 0)
})

test_that("right-endpoint reflection preserves interior distances", {
  # Multiplying the large-side coordinate first can erase the distance from
  # this interior point to the right endpoint.
  near_one <- 1 - .Machine$double.eps / 2
  expected <- log(1000) + 999 * (log(1000) + log1p(-near_one)) - lgamma(1000)
  expect_density_close_absolute(dcobin(near_one, 0, 1000, log = TRUE), expected,
                                tolerance = 2e-8)
  expect_true(is.finite(dcobin(near_one, -1000, 1000, log = TRUE)))
})

test_that("extreme tilts retain finite logs and legitimate density overflow", {
  # For n*z<=1 this gamma identity is exact. It also tests overflow-safe
  # products without assuming a global untruncated-tail approximation.
  for (n in c(1, 2, 20, 1000)) {
    a <- 1e308
    z <- 1e-308
    expected <- log(n) + log(a) + dgamma(n * (a * z), n, log = TRUE)
    expect_density_close_absolute(dcobin(z, -a, n, log = TRUE), expected,
                                  tolerance = 2e-9)
  }
  expect_density_close_absolute(
    dcobin(c(0, 1), c(-1e308, 1e308), 1, log = TRUE),
    rep(log(1e308), 2), tolerance = 2e-12)
  expect_identical(dcobin(1e-308, -1e308, 1000), Inf)
  expect_true(is.finite(dcobin(1e-308, -1e308, 1000, log = TRUE)))
  for (theta in c(-1e-308, 1e-308)) {
    expect_density_close_relative(dcobin(c(.125, .5, .875), theta, 20),
                                   dcobin(c(.125, .5, .875), 0, 20))
  }
})

test_that("density scaling and reflection hold across knots and orders", {
  q <- c(.125, .25, .5, .75, .875)
  for (n in c(2, 7, 70, 100)) {
    expect_density_close_relative(dcobin(q, 0, n), n * dIH(n * q, n))
    for (theta in c(-1000, -4, 0, 4, 1000)) {
      expect_density_close_absolute(dcobin(q, theta, n, log = TRUE),
        dcobin(1 - q, -theta, n, log = TRUE), tolerance = 5e-10)
    }
  }
})

test_that("density parameters vectorize without reordering results", {
  mixed_n <- c(80, 1, 2, 80, 7)
  mixed_theta <- c(2, -3, 0, -2, .01)
  mixed_q <- c(.5, .75, .25, .5, .375)
  expect_density_close_relative(dcobin(mixed_q, mixed_theta, mixed_n),
    vapply(seq_along(mixed_q), function(i)
      dcobin(mixed_q[i], mixed_theta[i], mixed_n[i]), numeric(1)))
  expect_density_close_relative(dIH(mixed_n * mixed_q, mixed_n),
    vapply(seq_along(mixed_q), function(i)
      dIH(mixed_n[i] * mixed_q[i], mixed_n[i]), numeric(1)))
})

test_that("central and tilted densities integrate to one", {
  # Quadrature is only a test oracle, not part of density evaluation.
  for (n in c(2, 70, 100)) {
    for (theta in c(-4, 0, 4)) {
      integral <- integrate(function(x) dcobin(x, theta, n), 0, 1,
                            rel.tol = 2e-9, abs.tol = 2e-9)
      expect_density_close_absolute(integral$value, 1, tolerance = 1e-8)
    }
  }
})

test_that("densities agree with CDF derivatives away from cusps", {
  # Avoid saturated tails and the triangular density's cusp. Exact triangular
  # values are checked separately; this tolerance includes differentiation error.
  for (n in c(2, 7, 20, 80)) {
    for (theta in c(-2, 0, 2)) {
      q <- if (n == 2) c(.3, .4, .6, .7) else c(.3, .4, .5, .6, .7)
      h <- 1e-6
      derivative <- (pcobin(q + h, theta, n) - pcobin(q - h, theta, n)) / (2 * h)
      expect_density_close_absolute(dcobin(q, theta, n), derivative,
                                    tolerance = 8e-7)
    }
  }
})

test_that("finite mixture densities normalize their retained weights", {
  # At theta=0 and l_max=2 the independent components are uniform/triangular.
  q <- c(.125, .5, .875)
  psi <- c(.2, .5, 1)
  triangular <- 4 * pmin(q, 1 - q)
  for (r in c(.3, 2, 4)) {
    expected <- (1 + r * (1 - psi) * triangular) / (1 + r * (1 - psi))
    expect_warning(actual <- dmicobin(q, 0, psi, r = r, l_max = 2),
                   "deviation from truncated and untruncated may be large", fixed = TRUE)
    expect_density_close_absolute(actual, expected, tolerance = 2e-13)
  }
  expect_density_close_relative(dmicobin(q, c(-2, 0, 2), 1),
                                 dcobin(q, c(-2, 0, 2), 1))
})

test_that("conditional mixture weights remain stable at extreme parameters", {
  q <- c(.125, .5, .875)
  expect_warning(single <- dmicobin(q, 2, 1e-300, l_max = 1, log = TRUE),
                 "deviation from truncated and untruncated may be large", fixed = TRUE)
  expect_density_close_absolute(single, dcobin(q, 2, 1, log = TRUE))

  expect_warning(two <- dmicobin(.125, 0, .5, r = 1e308, l_max = 2),
                 "deviation from truncated and untruncated may be large", fixed = TRUE)
  expect_density_close_relative(two, .5)

  # With huge size and psi just below one, conditional weights overwhelmingly
  # favor the final component. Direct pnbinom can return NaN for these valid inputs.
  expect_warning(extreme <- dmicobin(.5, 0, 1 - 1e-15, r = 1e308, l_max = 10),
                 "deviation from truncated and untruncated may be large", fixed = TRUE)
  expect_density_close_relative(extreme, dcobin(.5, 0, 10))
})

test_that("mixture density and CDF agree after accounting for retained mass", {
  # The CDF is intentionally unnormalized. Avoid the second component's cusp
  # at .5 when using a finite difference as the independent derivative check.
  q <- c(.3, .45, .7)
  h <- 1e-6
  retained <- pnbinom(9, 2, .5)
  expect_warning(upper <- pmicobin(q + h, -2, .5, l_max = 10),
                 "l_max may be too small", fixed = TRUE)
  expect_warning(lower <- pmicobin(q - h, -2, .5, l_max = 10),
                 "l_max may be too small", fixed = TRUE)
  derivative <- (upper - lower) / (2 * h * retained)
  expect_warning(actual <- dmicobin(q, -2, .5, l_max = 10),
                 "deviation from truncated and untruncated may be large", fixed = TRUE)
  expect_density_close_absolute(actual, derivative, tolerance = 2e-8)
})

test_that("density support boundaries have explicit values", {
  outside <- c(-Inf, -1, 2, Inf)
  expect_identical(dcobin(outside, 0, 2), rep(0, 4))
  expect_identical(dcobin(outside, 0, 2, log = TRUE), rep(-Inf, 4))
  expect_identical(dIH(c(-Inf, -1, 3, Inf), 2), rep(0, 4))
  expect_identical(dmicobin(outside, 0, .5), rep(0, 4))
  expect_identical(dcobin(c(0, 1), 0, 2), c(0, 0))
  expect_identical(dIH(c(0, 2), 2, log = TRUE), c(-Inf, -Inf))
})

test_that("density functions preserve missing values and empty inputs", {
  for (fun in list(function(x) dIH(x, 2),
                   function(x) dcobin(x, 0, 2),
                   function(x) dmicobin(x, 0, .5))) {
    z <- fun(c(NA_real_, NaN, .5))
    expect_true(is.na(z[1]))
    expect_false(is.nan(z[1]))
    expect_true(is.nan(z[2]))
    expect_true(is.finite(z[3]))
    expect_identical(fun(numeric()), numeric())
  }
  expect_identical(dIH(numeric(), integer()), numeric())
  expect_identical(dcobin(numeric(), numeric(), integer()), numeric())
  expect_identical(dmicobin(numeric(), numeric(), numeric()), numeric())
})

test_that("density orders must be positive integers of compatible length", {
  for (n in list(0, -1, 1.5, NA_real_, NaN, Inf, -Inf, numeric(), c(1, 2), "2")) {
    expect_error(dIH(.5, n), "m must contain positive integers", fixed = TRUE)
    expect_error(dcobin(.5, 0, n), "lambda must contain positive integers", fixed = TRUE)
  }
})

test_that("density tilts must be finite and have compatible length", {
  for (theta in list(NA_real_, NaN, Inf, -Inf, numeric(), c(0, 1), "0")) {
    expect_error(dcobin(.5, theta, 2), "theta must", fixed = TRUE)
    expect_error(dmicobin(.5, theta, .5), "theta must", fixed = TRUE)
  }
})

test_that("mixture densities reject invalid mixture parameters", {
  for (psi in list(0, -1, 1.1, NA_real_, NaN, Inf, numeric(), c(.2, .5), "0.5")) {
    expect_error(dmicobin(.5, 0, psi), "psi must", fixed = TRUE)
  }
  for (r in list(0, -1, NA_real_, Inf, numeric(), c(1, 2), "2")) {
    expect_error(dmicobin(.5, 0, .5, r = r), "r must", fixed = TRUE)
  }
  for (l_max in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(1, 2), "2")) {
    expect_error(dmicobin(.5, 0, .5, l_max = l_max), "l_max must", fixed = TRUE)
  }
})

test_that("density flags and evaluation inputs are validated", {
  for (flag in list(0, 1, NA, NULL, c(TRUE, FALSE), "TRUE")) {
    expect_error(dIH(.5, 2, log = flag), "log must", fixed = TRUE)
    expect_error(dcobin(.5, 0, 2, log = flag), "log must", fixed = TRUE)
    expect_error(dmicobin(.5, 0, .5, log = flag), "log must", fixed = TRUE)
  }
  expect_error(dIH("0.5", 2), "x must be numeric", fixed = TRUE)
  expect_error(dcobin("0.5", 0, 2), "x must be numeric", fixed = TRUE)
  expect_error(dmicobin("0.5", 0, .5), "x must be numeric", fixed = TRUE)
})

test_that("fixed-order fits save accurate likelihoods above the old cutoff", {
  # The old lambda=90 center density was zero, corrupting every saved
  # likelihood here. Use its exact density and an elementary tilt as reference.
  fit_data <- data.frame(y = rep(.5, 4))
  fit <- with_density_seed(901, {
    invisible(capture.output(result <- cobinreg(y ~ 1, data = fit_data,
      priors = list(lambda_grid = 90), lambda_fixed = 90,
      nburn = 2, nsave = 3, nthin = 1)))
    result
  })
  beta <- as.numeric(fit$post_save[, 1])
  partition <- ifelse(beta == 0, 0, log(expm1(beta) / beta))
  expected <- log(13.088711565719041) + 90 * (beta / 2 - partition)
  expect_true(all(is.finite(fit$loglik_save)))
  expect_true(all(fit$post_save[, "lambda"] == 90))
  expect_density_close_absolute(as.vector(fit$loglik_save),
                                 rep(expected, nrow(fit_data)), tolerance = 2e-9)
})

test_that("mixed fits accept sparse linear predictors in the density path", {
  # The sparse Matrix linear predictor must reach the density as numeric
  # values rather than being rejected when the sampler updates lambda.
  fit_data <- data.frame(group = factor(rep(seq_len(6), each = 4)),
                         x = rep(c(-1, -.3, .3, 1), 6))
  fit_data$y <- .5 + .12 * rep(seq(-1, 1, length.out = 6), each = 4) +
    .03 * fit_data$x + .01 * rep(c(.2, -.4, .5, -.3), 6)
  fit <- with_density_seed(902, {
    invisible(capture.output(result <- withCallingHandlers(
      suppressMessages(cobinreg(y ~ x + (1 | group), data = fit_data,
        priors = list(lambda_grid = c(70, 90)), nburn = 2, nsave = 3, nthin = 1)),
      warning = function(w) {
        # lme4 emits this compatibility warning once per session; it can be
        # absent after another mixed-model test. Leave every other warning alone.
        if (grepl("findbars.*function has moved to the reformulas package",
                  conditionMessage(w))) invokeRestart("muffleWarning")
      }
    )))
    result
  })
  expect_s4_class(fit$Z, "sparseMatrix")
  expect_equal(nrow(fit$post_save), 3L)
  expect_identical(dim(fit$post_u_save), c(3L, 6L))
  expect_identical(dim(fit$loglik_save), c(3L, 24L))
  expect_true(all(is.finite(fit$post_save)))
  expect_true(all(is.finite(fit$post_u_save)))
  expect_true(all(is.finite(fit$loglik_save)))
  expect_true(all(fit$post_save[, "lambda"] %in% c(70, 90)))
})
