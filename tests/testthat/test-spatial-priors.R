test_that("spatial cobin preserves and uses a supplied lambda log prior", {
  fixture <- spatial_adaptation_fixture()
  logprior <- c(0, -Inf, -Inf)

  # A point-mass prior makes this check exact despite the random sampler:
  # lambda must always be 1 for both dense GP and NNGP fits.
  for (nngp in c(FALSE, TRUE)) {
    set.seed(4200 + as.integer(nngp))
    invisible(capture.output(fit <- suppressMessages(spcobinreg(
      y ~ x, data = fixture$data, coords = fixture$coords, NNGP = nngp,
      nngp.control = list(n.neighbors = 3, ord = order(fixture$coords[, 1])),
      priors = list(phi_lb = 0.02, phi_ub = 0.02,
                    lambda_grid = 1:3, lambda_logprior = logprior),
      nburn = 1, nsave = 5, nthin = 1
    ))))

    expect_identical(fit$priors$lambda_logprior, logprior)
    expect_identical(as.numeric(fit$post_save[, "lambda"]), rep(1, 5))
  }
})

test_that("dense spatial micobin honors a single-component lambda limit", {
  fixture <- spatial_adaptation_fixture()
  nsave <- 200L
  set.seed(4301)
  invisible(capture.output(expect_warning(fit <- suppressMessages(spmicobinreg(
    y ~ x, data = fixture$data, coords = fixture$coords,
    priors = list(phi_lb = 0.02, phi_ub = 0.02,
                  lambda_max = 1, psi_ab = c(2, 2)),
    nburn = 0, nsave = nsave, nthin = 1
  )), "lambda_max = 1 the likelihood favors psi = 1")))

  # With lambda_max=1, every latent lambda is 1 and the psi draws are
  # independent Beta(2 + 2*n, 2), regardless of the other model parameters.
  # This checks the actual sampler, not just its returned prior metadata.
  a <- 2 + 2 * nrow(fixture$data)
  b <- 2
  expected_mean <- a / (a + b)
  mcse <- sqrt(a * b / ((a + b)^2 * (a + b + 1)) / nsave)
  expect_identical(fit$priors$lambda_max, 1)
  expect_lt(abs(mean(fit$post_save[, "psi"]) - expected_mean), 6 * mcse)
})

test_that("dense spatial micobin retains the default lambda limit of 70", {
  fixture <- spatial_adaptation_fixture()
  fit_with_limit <- function(limit) {
    set.seed(4302)
    invisible(capture.output(fit <- suppressMessages(spmicobinreg(
      y ~ x, data = fixture$data, coords = fixture$coords,
      priors = list(phi_lb = 0.02, phi_ub = 0.02, lambda_max = limit),
      nburn = 1, nsave = 5, nthin = 1
    ))))
    fit
  }

  default <- fit_with_limit(NULL)
  explicit <- fit_with_limit(70)
  expect_identical(default$priors$lambda_max, 70)
  expect_identical(default$h_method, "exact")
  expect_identical(default$post_save, explicit$post_save)
  expect_identical(default$post_u_save, explicit$post_u_save)
  expect_identical(default$loglik_save, explicit$loglik_save)
})

test_that("dense spatial micobin honors lambda limits above 70", {
  fixture <- spatial_adaptation_fixture()
  fixture$data$y <- 0.5 + 0.001 * fixture$data$x
  fit_with_limit <- function(limit) {
    set.seed(4303)
    invisible(capture.output(fit <- suppressMessages(spmicobinreg(
      y ~ x, data = fixture$data, coords = fixture$coords,
      priors = list(phi_lb = 0.02, phi_ub = 0.02,
                    lambda_max = limit, psi_ab = c(2, 1000)),
      nburn = 1, nsave = 5, nthin = 1
    ))))
    fit
  }

  # Small psi makes components above 70 relevant. The old override produced
  # identical draws for these two limits when the random seed was reset.
  expect_warning(lower <- fit_with_limit(70), "lambda_max = 70, posterior mean omitted probability")
  expect_warning(higher <- fit_with_limit(100), "lambda_max = 100, posterior mean omitted probability")
  expect_true(all(is.finite(higher$post_save)))
  expect_false(identical(lower$post_save, higher$post_save))
})
