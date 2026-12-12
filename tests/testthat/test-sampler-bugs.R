sampler_bug_fixture <- function(no_intercept = FALSE) {
  n <- 8L
  X <- if (no_intercept) matrix(0, n, 1L, dimnames = list(NULL, "x")) else
    cbind("(Intercept)" = 1, x = seq(-1, 1, length.out = n))
  coords <- cbind(seq_len(n), rep(c(0, .7), length.out = n))
  Z <- Matrix::sparseMatrix(i = seq_len(n), j = rep(1:2, each = n / 2), x = 1,
    dimnames = list(NULL, c("group1", "group2")))
  list(y = c(.12, .22, .34, .45, .55, .67, .78, .88), X = X, Z = Z,
    coords = coords, distmat = as.matrix(dist(coords)), ord = seq_len(n),
    Nlist = lapply(seq_len(n), function(i) {
      if (i == 1L) integer() else seq.int(max(1L, i - 2L), i - 1L)
    }), lambda_fixed = 3, psi_fixed = .4,
    priors = list(beta_intercept_scale = 2, beta_scale = .7, beta_df = Inf,
      lambda_grid = 1:4, lambda_logprior = rep(-log(4), 4), lambda_max = 4L,
      psi_ab = c(2, 2), a_u = 2, b_u = 2, phi_lb = .4, phi_ub = .4,
      phi_fixed = TRUE, logprior_sigma.sq = function(s) -.5 * log(s) - log1p(s)))
}

sampler_bug_fit <- function(kind, fixture, nburn = 0L, nsave = 3L, nthin = 1L) {
  f <- getFromNamespace(paste0("fit_", kind), "cobin")
  args <- list(y = fixture$y, X = fixture$X, priors = fixture$priors,
    nburn = nburn, nsave = nsave, nthin = nthin, verbose = FALSE)
  if (grepl("spatial", kind, fixed = TRUE)) {
    args$coords <- fixture$coords
    args$distmat <- fixture$distmat
    if (grepl("NNGP", kind, fixed = TRUE)) {
      args$ord <- fixture$ord
      args$Nlist <- fixture$Nlist
    }
  } else {
    args$Z <- fixture$Z
  }
  if (kind == "cobin_fixedeffect_lambdafixed") args$lambda_fixed <- fixture$lambda_fixed
  if (kind == "micobin_fixedeffect_psifixed") args$psi_fixed <- fixture$psi_fixed
  suppressMessages(do.call(f, args))
}

sampler_bug_linpred <- function(fit, draw) {
  parameters <- as.matrix(fit$post_save)
  eta <- as.numeric(fit$X %*% parameters[draw, colnames(fit$X)])
  if (!is.null(fit$post_u_save)) {
    u <- as.numeric(fit$post_u_save[draw, ])
    eta <- eta + if (is.null(fit$Z)) u else as.numeric(fit$Z %*% u)
  }
  eta
}

test_that("all samplers apply intercept scales only to actual intercept columns", {
  scales <- getFromNamespace(".sampler_beta_scales", "cobin")
  expect_equal(scales(cbind(x = 1:3, "(Intercept)" = 1, z = 3:1), 4, .2),
    c(.2, 4, .2))
  expect_equal(scales(cbind(x = 1:3), 4, .2), .2)

  kinds <- c("cobin_fixedeffect", "cobin_fixedeffect_lambdafixed",
    "cobin_fixedeffect_mh", "cobin_mixedeffect", "cobin_spatial", "cobin_spatial_NNGP",
    "micobin_fixedeffect", "micobin_fixedeffect_psifixed", "micobin_mixedeffect",
    "micobin_spatial", "micobin_spatial_NNGP")
  # With no intercept, changing its unused prior must not alter any draw.
  for (kind in kinds) {
    fixture <- sampler_bug_fixture(no_intercept = TRUE)
    fixture$priors$beta_intercept_scale <- .001
    set.seed(483)
    narrow_intercept <- sampler_bug_fit(kind, fixture)
    fixture$priors$beta_intercept_scale <- 100
    set.seed(483)
    wide_intercept <- sampler_bug_fit(kind, fixture)
    expect_identical(narrow_intercept$post_save, wide_intercept$post_save,
      info = kind)
    expect_identical(narrow_intercept$loglik_save, wide_intercept$loglik_save,
      info = kind)
  }
  fixture <- sampler_bug_fixture(no_intercept = TRUE)
  fixture$priors$beta_scale <- .001
  set.seed(483)
  narrow <- sampler_bug_fit("cobin_fixedeffect_lambdafixed", fixture)
  fixture$priors$beta_scale <- 100
  set.seed(483)
  wide <- sampler_bug_fit("cobin_fixedeffect_lambdafixed", fixture)
  expect_gt(max(abs(as.numeric(wide$post_save[, "x"]) -
    as.numeric(narrow$post_save[, "x"]))), .01)
})

test_that("cobin mixed-model likelihoods include the saved random effects", {
  for (thin in c(1L, 3L)) {
    set.seed(941)
    fit <- sampler_bug_fit("cobin_mixedeffect", sampler_bug_fixture(),
      nburn = 1L, nsave = 4L, nthin = thin)
    for (j in seq_len(nrow(fit$post_save))) {
      expected <- dcobin(fit$y, sampler_bug_linpred(fit, j),
        fit$post_save[j, "lambda"], log = TRUE)
      expect_equal(as.numeric(fit$loglik_save[j, ]), expected, tolerance = 1e-11)
    }
  }
})

test_that("all micobin likelihood rows match their saved current state", {
  kinds <- c("micobin_fixedeffect", "micobin_fixedeffect_psifixed",
    "micobin_mixedeffect", "micobin_spatial", "micobin_spatial_NNGP")
  for (kind in kinds) {
    for (thin in c(1L, 3L)) {
      set.seed(517)
      fit <- sampler_bug_fit(kind, sampler_bug_fixture(),
        nburn = 0L, nsave = 4L, nthin = thin)
      for (j in seq_len(nrow(fit$post_save))) {
        eta <- sampler_bug_linpred(fit, j)
        psi <- fit$post_save[j, "psi"]
        # Independent direct mixture with raw NB weights, preserving the
        # sampler's unnormalized truncation convention.
        terms <- vapply(seq_len(fit$priors$lambda_max), function(l) {
          dcobin(fit$y, eta, l, log = TRUE) + dnbinom(l - 1, 2, psi, log = TRUE)
        }, numeric(length(fit$y)))
        expected <- matrixStats::rowLogSumExps(terms)
        expect_equal(as.numeric(fit$loglik_save[j, ]), expected,
          tolerance = 1e-11, info = paste(kind, "thin", thin, "draw", j))
      }
    }
  }
})

test_that("micobin lambda updates handle both psi endpoints without NaNs", {
  weights <- getFromNamespace(".sampler_micobin_logweights", "cobin")
  likelihood <- getFromNamespace(".sampler_micobin_loglik", "cobin")
  y <- c(0, .4, 1)
  eta <- c(-2, .1, 3)
  base <- vapply(1:4, function(l) dcobin(y, 0, l, log = TRUE), numeric(3))
  logweights <- weights(y, eta, 1, base)
  probabilities <- exp(logweights - matrixStats::rowLogSumExps(logweights))
  expect_equal(probabilities[, 1], rep(1, 3), tolerance = 0)
  expect_equal(probabilities[, -1], matrix(0, 3, 3), tolerance = 0)
  expect_equal(likelihood(y, eta, 1, base), dcobin(y, eta, 1, log = TRUE),
    tolerance = 1e-14)
  limiting <- weights(y, eta, 0, base)
  expect_false(anyNA(limiting))
  expect_true(all(is.finite(matrixStats::rowLogSumExps(limiting))))
  expect_identical(likelihood(y, eta, 0, base), rep(-Inf, 3))

  fixture <- sampler_bug_fixture()
  fixture$psi_fixed <- 1
  set.seed(12)
  fit <- sampler_bug_fit("micobin_fixedeffect_psifixed", fixture, nthin = 2L)
  expect_true(all(is.finite(fit$loglik_save)))
  for (j in seq_len(nrow(fit$post_save))) {
    expect_equal(as.numeric(fit$loglik_save[j, ]),
      dcobin(fit$y, sampler_bug_linpred(fit, j), 1, log = TRUE), tolerance = 1e-11)
  }

  # This prior/data combination produced psi=1 and crashed on iteration two.
  fixture$y <- rep(c(1e-8, 1 - 1e-8), 4)
  fixture$priors$psi_ab <- c(2, 1e-12)
  for (kind in c("micobin_fixedeffect", "micobin_mixedeffect",
                 "micobin_spatial", "micobin_spatial_NNGP")) {
    set.seed(12)
    fit <- sampler_bug_fit(kind, fixture, nsave = 3L)
    expect_true(any(fit$post_save[, "psi"] == 1), info = kind)
    expect_true(all(is.finite(fit$post_save)), info = kind)
    expect_true(all(is.finite(fit$loglik_save)), info = kind)
  }
})

test_that("singleton lambda grids work in every grid-sampling implementation", {
  fixture <- sampler_bug_fixture()
  fixture$priors$lambda_grid <- 3
  fixture$priors$lambda_logprior <- 0
  for (kind in c("cobin_fixedeffect", "cobin_fixedeffect_mh", "cobin_mixedeffect",
                 "cobin_spatial", "cobin_spatial_NNGP")) {
    set.seed(716)
    fit <- sampler_bug_fit(kind, fixture)
    expect_true(all(fit$post_save[, "lambda"] == 3), info = kind)
    expect_true(all(is.finite(fit$loglik_save)), info = kind)
  }
})

test_that("a fixed lambda need not be present in the unused prior grid", {
  fixture <- sampler_bug_fixture()
  for (lambda in c(1, 100)) {
    fixture$lambda_fixed <- lambda
    fixture$priors$lambda_grid <- 2
    fixture$priors$lambda_logprior <- 0
    set.seed(439)
    fit <- sampler_bug_fit("cobin_fixedeffect_lambdafixed", fixture)
    expect_true(all(fit$post_save[, "lambda"] == lambda))
    for (j in seq_len(nrow(fit$post_save))) {
      expect_equal(as.numeric(fit$loglik_save[j, ]),
        dcobin(fit$y, sampler_bug_linpred(fit, j), lambda, log = TRUE),
        tolerance = 1e-11)
    }
  }
})

test_that("MH acceptance includes the requested normal or Student-t prior", {
  logprior <- getFromNamespace(".sampler_log_beta_prior", "cobin")
  before <- c(.2, -.4)
  after <- c(.7, -1.1)
  scales <- c(.3, 2)
  normal_ratio <- -sum((after^2 - before^2) / (2 * scales^2))
  expect_equal(logprior(after, scales, Inf) - logprior(before, scales, Inf),
    normal_ratio, tolerance = 1e-13)
  for (df in c(1, 3)) {
    t_ratio <- -(df + 1) / 2 * sum(log1p((after / scales)^2 / df) -
      log1p((before / scales)^2 / df))
    expect_equal(logprior(after, scales, df) - logprior(before, scales, df),
      t_ratio, tolerance = 1e-13)
  }

  # X=0 makes the likelihood independent of beta: tight and diffuse priors
  # must give different acceptance decisions for the same proposed move.
  for (df in c(Inf, 1, 3)) {
    fixture <- sampler_bug_fixture(no_intercept = TRUE)
    fixture$priors$beta_df <- df
    fixture$priors$lambda_grid <- 1
    fixture$priors$lambda_logprior <- 0
    fixture$priors$beta_scale <- .001
    set.seed(73)
    narrow <- sampler_bug_fit("cobin_fixedeffect_mh", fixture, nsave = 1L)
    fixture$priors$beta_scale <- 100
    set.seed(73)
    wide <- sampler_bug_fit("cobin_fixedeffect_mh", fixture, nsave = 1L)
    expect_equal(as.numeric(narrow$post_save[, "x"]), 0, tolerance = 0)
    expect_gt(abs(as.numeric(wide$post_save[, "x"])), .01)
  }
})

test_that("MH adaptation equals the covariance of all sampled coefficient states", {
  fixture <- sampler_bug_fixture()
  fixture$priors$lambda_grid <- 1
  fixture$priors$lambda_logprior <- 0
  set.seed(388)
  fit <- sampler_bug_fit("cobin_fixedeffect_mh", fixture, nsave = 105L)
  beta <- as.matrix(fit$post_save)[, colnames(fixture$X), drop = FALSE]
  expected <- 2.38^2 / ncol(beta) * (cov(beta) + .001 * diag(ncol(beta)))
  expect_equal(unname(fit$Ct), unname(expected), tolerance = 1e-12)
  expect_gt(min(eigen(fit$Ct, symmetric = TRUE, only.values = TRUE)$values), 0)
})
