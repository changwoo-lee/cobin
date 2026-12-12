test_that("online spatial covariance matches batch estimates", {
  scalar <- matrix(c(1, 2, 2, 2, -3, 8, 8, 0), ncol = 1)
  vector <- cbind(c(1, 2, 2, -3, 8, 8, 0), c(3, -2, -2, 4, 0, 0, 1))
  expect_spatial_history_covariance(scalar)
  expect_spatial_history_covariance(vector)
  expect_spatial_history_covariance(matrix(rep(3, 8), ncol = 1))
  expect_spatial_history_covariance(matrix(rep(c(3, -2), each = 8), ncol = 2))
  expect_spatial_history_covariance(cbind(scalar[, 1], 2 * scalar[, 1] + 3))
})

test_that("spatial covariance is invariant to translating the history", {
  scalar <- matrix(c(1, 2, 2, 2, -3, 8, 8, 0), ncol = 1)
  vector <- cbind(c(1, 2, 2, -3, 8, 8, 0), c(3, -2, -2, 4, 0, 0, 1))
  # Incorrectly weighted mean subtraction violated translation invariance.
  expect_equal(
    expect_spatial_history_covariance(scalar),
    expect_spatial_history_covariance(scalar + 1e6, tolerance = 1e-8),
    tolerance = 1e-8
  )
  expect_equal(
    expect_spatial_history_covariance(vector),
    expect_spatial_history_covariance(
      sweep(vector, 2, c(1e6, -1e6), "+"), tolerance = 1e-8),
    tolerance = 1e-8
  )
})

test_that("two states produce the correct positive proposal variance", {
  # The old implementation produced a negative variance for these states.
  two_states <- expect_spatial_history_covariance(matrix(c(1, 2), ncol = 1))
  expect_equal(as.numeric(two_states), 2.38^2 * (0.5 + 0.001),
               tolerance = sqrt(.Machine$double.eps))
})

test_that("all spatial sampler variants pass the first adaptive proposal", {
  fixture <- spatial_adaptation_fixture()
  data <- fixture$data
  coords <- fixture$coords
  cases <- expand.grid(micobin = c(FALSE, TRUE),
                       nngp = c(FALSE, TRUE),
                       fixed_phi = c(FALSE, TRUE))

  # Both public interfaces, both spatial approximations, and both covariance
  # parameter dimensions run beyond iteration 100. These short chains check
  # execution rather than posterior convergence.
  for (i in seq_len(nrow(cases))) {
    case <- cases[i, ]
    priors <- list(phi_lb = if (case$fixed_phi) 0.02 else 0.01,
                   phi_ub = if (case$fixed_phi) 0.02 else 0.04)
    if (case$micobin) {
      fitter <- spmicobinreg
      priors$lambda_max <- 10
    } else {
      fitter <- spcobinreg
      priors$lambda_grid <- 1:10
    }
    set.seed(4100 + i)
    cutoff_warning <- if (case$micobin) "lambda_max = 10, posterior mean omitted probability" else NA
    invisible(capture.output(expect_warning(fit <- suppressMessages(fitter(
      y ~ x, data = data, coords = coords, NNGP = case$nngp,
      nngp.control = list(n.neighbors = 3, ord = order(coords[, 1])),
      priors = priors, nburn = 100, nsave = 5, nthin = 1
    )), cutoff_warning)))
    draws <- as.matrix(fit$post_save)
    expect_identical(nrow(draws), 5L)
    expect_identical(dim(fit$post_u_save), c(5L, 10L))
    expect_identical(dim(fit$loglik_save), c(5L, 10L))
    expect_true(all(is.finite(draws)))
    expect_true(all(is.finite(fit$post_u_save)))
    expect_true(all(is.finite(fit$loglik_save)))
    expect_true(all(draws[, "sigma.sq"] > 0))
    if (case$fixed_phi) {
      expect_true(all(draws[, "phi"] == 0.02))
    } else {
      expect_true(all(draws[, "phi"] > 0.01 & draws[, "phi"] < 0.04))
    }
    if (case$micobin) {
      expect_true(all(draws[, "psi"] > 0 & draws[, "psi"] < 1))
    } else {
      expect_true(all(draws[, "lambda"] %in% 1:10))
    }
  }
})

test_that("NNGP micobin adapts with the regression lognormal variance prior", {
  fixture <- spatial_adaptation_fixture()
  # This valid prior and seed caused negative proposal variance in published
  # v1 and a failure at the first adaptive proposal, iteration 100.
  set.seed(11)
  invisible(capture.output(expect_warning(fit <- suppressMessages(spmicobinreg(
    y ~ x, data = fixture$data, coords = fixture$coords, NNGP = TRUE,
    nngp.control = list(n.neighbors = 3, ord = order(fixture$coords[, 1])),
    priors = list(phi_lb = 0.02, phi_ub = 0.02, lambda_max = 10,
                  logprior_sigma.sq = function(v) {
                    dnorm(log(v), 3, 0.01, log = TRUE) - log(v)
                  }),
    nburn = 100, nsave = 5, nthin = 1
  )), "lambda_max = 10, posterior mean omitted probability")))
  expect_identical(nrow(fit$post_save), 5L)
  expect_true(all(is.finite(fit$post_save)))
  expect_true(all(is.finite(fit$post_u_save)))
  expect_true(all(is.finite(fit$loglik_save)))
})
