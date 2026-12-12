test_that("all built-in links reject separation at either endpoint", {
  z <- data.frame(y = c(0, 0, .3, .4, .5), x = c(0, 0, 1, 1, 1))
  for (k in c("cobit", "logit", "probit", "cloglog", "cauchit")) {
    for (y in list(z$y, 1 - z$y)) {
      d <- data.frame(x = z$x, y = y)
      expect_error(glm.cobin(y ~ x, d, link = k), "separation")
      expect_error(glm.cobin(y ~ x, d, weights = c(1e-10, 1e-10, 1, 1, 1),
                             link = k), "separation")
      expect_error(glm.cobin(y ~ 0 + factor(x), d, link = k), "separation")
    }
    both <- data.frame(x = 1:4, y = c(0, 0, 1, 1))
    expect_error(glm.cobin(y ~ x, both, link = k), "separation")
  }
  # Only the contrast x - z separates the zero from the interior rows.
  d <- data.frame(y = c(0, .2, .3, .4, .5), x = 1:5, z = c(1.5, 2:5))
  expect_error(glm.cobin(y ~ x + z, d, link = "probit"), "separation")
  expect_error(glm.cobin(y ~ x + z + offset(x), d, link = "probit"), "separation")
})

test_that("probit retains finite endpoint fits, including overlap and offsets", {
  d <- data.frame(y = c(0, 1e-12, .3, .4, .5), x = c(0, 0, 1, 1, 1))
  # v1 issues its usual endpoint warning and reports a finite reference deviance.
  expect_warning(fit <- glm.cobin(y ~ x, d, link = "probit", verbose = FALSE),
                 "quasi-MLE")
  expect_true(is.finite(deviance(fit)))
  expect_lt(abs(fitted(fit)[1] / 5e-13 - 1), 1e-5)
  expect_equal(fit$lambda, 1)
  d$y[2] <- 0
  expect_warning(fit <- glm.cobin(y ~ x, d, weights = c(0, 0, 1, 1, 1),
                                 link = "probit", verbose = FALSE), "quasi-MLE")
  expect_equal(unname(fitted(fit)[3:5]), rep(.4, 3), tolerance = 1e-7)
  overlap <- data.frame(x = 1:4, y = c(0, 1, 1, 0))
  expect_warning(fit <- glm.cobin(y ~ x, overlap, link = "probit", verbose = FALSE),
                 "quasi-MLE")
  expect_equal(unname(fitted(fit)), rep(.5, 4), tolerance = 1e-7)
  d$y[2] <- .4
  d$o <- c(-3, -3, 0, 0, 0)
  expect_warning(fit <- glm.cobin(y ~ x + offset(o), d, link = "probit",
                                 verbose = FALSE), "quasi-MLE")
  expect_equal(unname(fitted(fit)), c(.2, .2, .4, .4, .4), tolerance = 1e-7)
})

test_that("interior probit fits recover or signal numerical saturation", {
  d <- data.frame(x = 1:3, y = c(.01, .6, .01))
  fit <- glm.cobin(y ~ x, d, link = "probit", verbose = FALSE)
  expect_equal(unname(coef(fit)), c(qnorm(mean(d$y)), 0), tolerance = 1e-6)
  expect_equal(as.numeric(logLik(fit)), 1.756490224, tolerance = 1e-7)

  # The first IRLS attempt fails. A successful retry should be quiet.
  d$y <- c(.01, .05, .001)
  expect_silent(fit <- glm.cobin(y ~ x, d, link = "probit", lambda_list = 1,
                                 verbose = FALSE))
  expect_true(fit$converged)
  expect_lt(max(abs(fit$linear.predictors)), -qnorm(.Machine$double.eps))

  d <- data.frame(y = c(1e-16, 1e-16, .3, .4, .5), x = c(0, 0, 1, 1, 1))
  expect_error(glm.cobin(y ~ x, d, link = "probit", lambda_list = 1,
                         start = c(-9, 9), verbose = FALSE), "numerical boundary")
})

test_that("the probit offset-only fit agrees with direct maximization", {
  d <- data.frame(y = c(.2, .2, .3, .4, .5), x = c(0, 0, 1, 1, 1),
                  o = c(-3, -3, 0, 0, 0))
  ll <- function(b) sum(dcobin(d$y, bftprimeinv(pnorm(d$o + b)), 1, log = TRUE))
  b <- optimize(ll, c(-1, 3), maximum = TRUE, tol = 1e-10)$maximum
  null <- glm.cobin(y ~ offset(o), d, link = "probit", lambda_list = 1,
                    verbose = FALSE)
  fit <- glm.cobin(y ~ x + offset(o), d, link = "probit", lambda_list = 1,
                   verbose = FALSE)
  expect_equal(unname(coef(null)), b, tolerance = 1e-6)
  expect_equal(fit$null.deviance, deviance(null), tolerance = 1e-7)
})
