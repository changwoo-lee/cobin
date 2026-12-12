test_that("Bayesian fitters reject unsupported formula offsets", {
  fixture <- spatial_adaptation_fixture()
  data <- fixture$data
  data$off <- seq(-1, 1, length.out = nrow(data))
  data$group <- factor(rep(1:5, each = 2))
  message <- "formula offsets are not supported by Bayesian regression models"

  for (fitter in list(cobinreg, micobinreg)) {
    for (formula in list(y ~ x + offset(off), y ~ . + offset(off),
                         y ~ x + offset(off) + (1 | group))) {
      expect_error(fitter(formula, data = data, nburn = 0, nsave = 1),
                   message, fixed = TRUE)
    }
  }
  for (fitter in list(spcobinreg, spmicobinreg)) {
    for (nngp in c(FALSE, TRUE)) {
      expect_error(fitter(y ~ x + offset(off), data = data,
        coords = fixture$coords, NNGP = nngp,
        nngp.control = list(n.neighbors = 3, ord = order(fixture$coords[, 1])),
        nburn = 0, nsave = 1),
        message, fixed = TRUE)
    }
  }
})

test_that("cobin accepts endpoint responses when lambda is fixed at one", {
  fixture <- spatial_adaptation_fixture()
  data <- fixture$data
  data$y[c(1, nrow(data))] <- c(0, 1)

  for (fixed in c(FALSE, TRUE)) {
    set.seed(4401)
    invisible(capture.output(fit <- cobinreg(y ~ x, data = data,
      priors = if (fixed) list() else list(lambda_grid = 1),
      lambda_fixed = if (fixed) 1 else NULL, nburn = 1, nsave = 3)))
    expect_true(all(is.finite(fit$post_save)))
    expect_true(all(is.finite(fit$loglik_save)))
    expect_identical(as.numeric(fit$post_save[, "lambda"]), rep(1, 3))
  }

  for (nngp in c(FALSE, TRUE)) {
    set.seed(4402)
    invisible(capture.output(fit <- suppressMessages(spcobinreg(
      y ~ x, data = data, coords = fixture$coords, NNGP = nngp,
      nngp.control = list(n.neighbors = 3, ord = order(fixture$coords[, 1])),
      priors = list(lambda_grid = 1, phi_lb = 0.02, phi_ub = 0.02),
      nburn = 1, nsave = 3))))
    expect_true(all(is.finite(fit$post_save)))
    expect_true(all(is.finite(fit$loglik_save)))
    expect_identical(as.numeric(fit$post_save[, "lambda"]), rep(1, 3))
  }
})

test_that("cobin rejects endpoint responses outside the lambda-one model", {
  fixture <- spatial_adaptation_fixture()
  data <- fixture$data
  data$y[c(1, nrow(data))] <- c(0, 1)
  message <- "y must be strictly between 0 and 1, unless lambda is fixed as 1"
  expect_error(cobinreg(y ~ x, data = data, lambda_fixed = 2,
    nburn = 0, nsave = 1), message, fixed = TRUE)
  for (grid in list(2, 1:3)) {
    expect_error(cobinreg(y ~ x, data = data, priors = list(lambda_grid = grid),
      nburn = 0, nsave = 1), message, fixed = TRUE)
    expect_error(spcobinreg(y ~ x, data = data, coords = fixture$coords,
      priors = list(lambda_grid = grid), nburn = 0, nsave = 1),
      message, fixed = TRUE)
  }
})
