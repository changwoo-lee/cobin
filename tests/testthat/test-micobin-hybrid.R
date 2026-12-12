test_that("hybrid dmicobin first approximates order 71 and keeps exact edges", {
  x <- c(1/128, .5, 1 - 1/128)
  theta <- c(-128, 0, 128)
  expect_warning(d70 <- dmicobin(x, theta, .02), "l_max = 70, omitted probability")
  expect_warning(h70 <- dmicobin(x, theta, .02, h_method = "hybrid"), "l_max = 70")
  expect_identical(h70, d70)

  # Undo conditioning on the retained mass to isolate the order-71 density.
  expect_warning(h71 <- dmicobin(x, theta, .02, l_max = 71, h_method = "hybrid"),
                 "l_max = 71")
  component <- (h71 * pnbinom(70, 2, .02) - d70 * pnbinom(69, 2, .02)) /
    dnbinom(70, 2, .02)
  log_edge <- log(71) + 70 * log(71/128) - lgamma(71) +
    71 * (log(128) - 1 - log(-expm1(-128)))
  center <- sqrt(6 * 71 / pi) * (1 - .15/71)
  expect_equal(component, c(exp(log_edge), center, exp(log_edge)), tolerance = 1e-10)
})

test_that("exact remains the default and hybrid follows the spline at high orders", {
  theta <- c(-20, -5, -2, 0, 2, 5, 20)
  x <- bftprime(theta)
  psi <- c(.02, .03, .04, .05, .04, .03, .02)
  density <- function(...) suppressWarnings(dmicobin(x, theta, psi, l_max = 140, ...))
  exact <- density(log = TRUE)
  expect_identical(exact, density(log = TRUE, h_method = "exact"))
  hybrid <- density(log = TRUE, h_method = "hybrid")
  expect_gt(max(abs(hybrid - exact)), 1e-7)
  expect_lt(max(abs(expm1(hybrid - exact))), 2e-5)
  expect_equal(exp(hybrid), density(h_method = "hybrid"))
})

test_that("hybrid dmicobin preserves normalized weights and input handling", {
  hybrid <- function(x, psi, ...) dmicobin(x, 0, psi, l_max = 140, h_method = "hybrid", ...)
  expect_warning(z <- hybrid(c(0, 1), .01, r = 3, log = TRUE), "l_max = 140")
  expect_equal(z, rep(3 * log(.01) - pnbinom(139, 3, .01, log.p = TRUE), 2))
  x <- c(0, .25, .5, 1)
  expect_identical(hybrid(x, 1), dcobin(x, 0, 1))
  expect_identical(hybrid(c(NA_real_, NaN, -1, 2), .5), c(NA_real_, NaN, 0, 0))
  expect_length(hybrid(numeric(), .5), 0)
  expect_error(dmicobin(.5, 0, .2, h_method = "normal"), "arg")
})

test_that("all micobin samplers use the selected method for saved likelihoods", {
  fixture <- spatial_adaptation_fixture()
  data <- transform(fixture$data, y = .5 + .05*x, g = factor(rep(1:5, each = 2)))
  limit <- 100L
  for (model in c("fixed", "fixed_psi", "mixed", "GP", "NNGP")) {
    args <- list(formula = y ~ x, data = data, nburn = 2, nsave = 3,
                 priors = list(lambda_max = limit, psi_ab = c(2, 1000)),
                 h_method = "hybrid")
    fitter <- micobinreg
    if (model == "fixed_psi") args$psi_fixed <- .02
    if (model == "mixed") args$formula <- y ~ x + (1 | g)
    if (model %in% c("GP", "NNGP")) {
      fitter <- spmicobinreg
      args$coords <- fixture$coords
      args$NNGP <- model == "NNGP"
      args$nngp.control <- list(n.neighbors = 3, ord = order(args$coords[, 1]))
      args$priors$phi_lb <- args$priors$phi_ub <- .02
    }
    set.seed(4304)
    warning_text <- if (model == "fixed_psi") "fixed psi = 0.02" else "posterior mean omitted"
    invisible(capture.output(expect_warning(
      fit <- suppressMessages(do.call(fitter, args)), warning_text
    )))
    expect_identical(fit$h_method, "hybrid")
    draws <- as.matrix(fit$post_save)
    eta <- draws[, 1:2] %*% t(fit$X)
    if (model == "mixed") eta <- eta + as.matrix(fit$post_u_save)[, data$g]
    if (model %in% c("GP", "NNGP")) eta <- eta + as.matrix(fit$post_u_save)

    # Undo dmicobin's conditioning to recover the sampler's raw mixture.
    psi <- rep(draws[, "psi"], ncol(eta))
    expect_warning(d <- dmicobin(rep(data$y, each = nrow(eta)), as.numeric(eta), psi,
                                 log = TRUE, l_max = limit, h_method = "hybrid"),
                   "l_max = 100")
    expected <- d + pnbinom(limit - 1, 2, psi, log.p = TRUE)
    expect_equal(as.numeric(fit$loglik_save), expected, tolerance = 1e-10)
  }
})

test_that("cutoff diagnostics average the tail at each saved psi", {
  psi <- c(0, .2, 1)
  fit <- list(priors = list(lambda_max = 10L), post_save = cbind(psi = -1, psi = psi))
  expected <- mean((1 - psi)^10 * (1 + 10 * psi))
  expect_warning(.micobin_finish(fit, "exact"), sprintf("%.5g", expected), fixed = TRUE)
  expect_error(micobinreg(h_method = "normal"), "arg")
  expect_error(spmicobinreg(h_method = "normal"), "arg")
})
