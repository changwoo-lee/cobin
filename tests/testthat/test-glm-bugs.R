test_that("glm.cobin uses observation weights when selecting lambda", {
  data <- data.frame(y = c(.05, .15, .45, .48, .5, .52, .55, .85, .95),
                     weight = c(1, 1, 50, 50, 50, 50, 50, 1, 1))
  fit <- glm.cobin(y ~ 1, data = data, weights = weight, link = "logit",
                   lambda_list = 1:30, verbose = FALSE)
  # Symmetry fixes the fitted mean at 1/2, independently of the lambda search.
  expected <- vapply(1:30, function(lambda) {
    sum(data$weight * dcobin(data$y, 0, lambda, log = TRUE))
  }, numeric(1))
  expect_identical(fit$lambda, 17L)
  expect_equal(unname(fit$ll_save), expected, tolerance = 1e-10)

  # A zero-weight endpoint must not introduce 0 * (-Inf) into the likelihood.
  with_zero <- rbind(data, data.frame(y = 0, weight = 0))
  zero_fit <- suppressWarnings(glm.cobin(
    y ~ 1, data = with_zero, weights = weight, link = "logit",
    lambda_list = 1:30, verbose = FALSE
  ))
  expect_identical(zero_fit$lambda, fit$lambda)
  expect_equal(zero_fit$ll_save, fit$ll_save, tolerance = 1e-10)
  expect_true(is.finite(zero_fit$aic))
})

test_that("glm.cobin includes formula offsets in its lambda likelihood", {
  data <- data.frame(off = rep(c(-2, 2), each = 5))
  data$y <- stats::plogis(data$off) + rep(c(-.04, -.02, 0, .02, .04), 2)
  fit <- glm.cobin(y ~ 1 + offset(off), data = data, link = "logit",
                   lambda_list = 1:30, verbose = FALSE)
  # Each group's response mean equals its offset-only fitted mean.
  natural <- bftprimeinv(stats::plogis(data$off))
  expected <- vapply(1:30, function(lambda) {
    sum(dcobin(data$y, natural, lambda, log = TRUE))
  }, numeric(1))
  expect_identical(fit$lambda, 17L)
  expect_equal(unname(fit$ll_save), expected, tolerance = 1e-8)
})

test_that("GLM initialization preserves observed responses", {
  lower <- c(1e-8, 2e-8, 3e-8, 5e-8)
  for (response in list(lower, 1 - lower)) {
    data <- data.frame(y = response)
    fit <- stats::glm(y ~ 1, data = data, family = cobinfamily(1, "logit"),
                      control = stats::glm.control(maxit = 100))
    expect_identical(as.numeric(fit$y), response)
    expect_true(fit$converged)
    small_mean <- min(mean(response), 1 - mean(response))
    expect_lt(max(abs(stats::fitted(fit) - mean(response))) / small_mean, 2e-7)
  }

  data <- data.frame(y = c(0, .2, .4, .6, .8, 1))
  fit <- stats::glm(y ~ 1, data = data, family = cobinfamily(1, "logit"))
  expect_identical(as.numeric(fit$y), data$y)
  expect_true(fit$converged)
  expect_equal(unname(stats::fitted(fit)), rep(.5, nrow(data)), tolerance = 1e-10)
})

test_that("endpoint quasi-deviances remain nonnegative without altering observations", {
  family <- cobinfamily(1, "logit")
  # At this scale the continuous Bernoulli mean is -1/theta to double
  # precision. The finite-reference deviance is 2 * (r - 1 - log(r)).
  expected <- 2 * (100 - 1 - log(100))
  expect_equal(family$dev.resids(0, 1e-6, 1), expected, tolerance = 1e-10)
  expect_equal(family$dev.resids(1, 1 - 1e-6, 1), expected, tolerance = 1e-8)

  lower <- c(0, 1e-8, 2e-8, 3e-8)
  for (response in list(lower, 1 - lower)) {
    data <- data.frame(y = response)
    fit <- stats::glm(y ~ 1, data = data, family = family,
                     control = stats::glm.control(maxit = 100))
    expect_identical(as.numeric(fit$y), response)
    expect_true(fit$converged)
    small_mean <- min(mean(response), 1 - mean(response))
    expect_lt(max(abs(stats::fitted(fit) - mean(response))) / small_mean, 2e-7)
    contributions <- family$dev.resids(response, stats::fitted(fit),
                                      rep(1, length(response)))
    expect_true(all(is.finite(contributions) & contributions >= 0))
    expect_true(is.finite(fit$deviance) && fit$deviance > 0)
    # residuals.glm silently clamped the old negative endpoint term to zero.
    residual <- stats::residuals(fit, type = "deviance")[1]
    expect_true(is.finite(residual) && abs(residual) > 0)
    expect_equal(unname(residual^2), contributions[1], tolerance = 1e-10)
  }
})

test_that("family helpers use their namespace from an isolated caller", {
  # Masking global helpers exposes the old .GlobalEnv fallback even when the
  # test harness has attached cobin. Restore any pre-existing user bindings.
  with_shadowed_helpers <- function(code) {
    names <- c("bftprimeinv", "bft", "Vft", "dcobin")
    present <- vapply(names, exists, logical(1), envir = .GlobalEnv, inherits = FALSE)
    previous <- mget(names[present], envir = .GlobalEnv, inherits = FALSE)
    on.exit({
      for (name in names) {
        if (present[[name]]) assign(name, previous[[name]], envir = .GlobalEnv)
        else rm(list = name, envir = .GlobalEnv)
      }
    })
    for (name in names)
      assign(name, function(...) stop("unexpected global helper lookup"), envir = .GlobalEnv)
    force(code)
  }
  with_shadowed_helpers({
    caller <- new.env(parent = baseenv())
    fit <- evalq({
      data <- data.frame(y = c(.1, .2, .3, .6, .7, .9), x = c(-2, -1, 0, .5, 1, 2))
      stats::glm(y ~ x, data = data, family = cobin::cobinfamily(2))
    }, envir = caller)
    expect_true(fit$converged)
    expect_true(all(is.finite(stats::coef(fit))))
  })
})

test_that("link names can be supplied through caller-local variables", {
  for (chosen_link in c("cobit", "logit", "probit", "cloglog", "cauchit"))
    expect_identical(cobinfamily(2, link = chosen_link)$link, chosen_link)
  expect_identical(cobinfamily(2, link = logit)$link, "logit")
  expect_identical(cobinfamily(2, link = stats::make.link("logit"))$link, "logit")
  data <- data.frame(y = c(.1, .2, .3, .6, .7, .9), x = c(-2, -1, 0, .5, 1, 2))
  fit_with_choice <- function(choice) {
    chosen_link <- choice
    glm.cobin(y ~ x, data = data, link = chosen_link, lambda_list = 1:5,
               verbose = FALSE)
  }
  fit <- fit_with_choice("logit")
  reference <- glm.cobin(y ~ x, data = data, link = "logit", lambda_list = 1:5,
                         verbose = FALSE)
  expect_equal(stats::coef(fit), stats::coef(reference), tolerance = 0)
  expect_identical(fit$lambda, reference$lambda)
})

test_that("fitted cobin GLMs simulate complete response vectors", {
  data <- data.frame(y = c(.1, .2, .3, .6, .7, .9), x = c(-2, -1, 0, .5, 1, 2))
  fit <- stats::glm(y ~ x, data = data, family = cobinfamily(2))
  for (nsim in c(1L, 3L)) {
    draws <- stats::simulate(fit, nsim = nsim, seed = 123)
    expect_identical(dim(draws), c(nrow(data), nsim))
    expect_true(all(is.finite(as.matrix(draws))))
    expect_true(all(draws >= 0 & draws <= 1))
  }
})
