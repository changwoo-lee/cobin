test_that("continuous Bernoulli quantiles cover both small-tilt boundaries", {
  qcb <- getFromNamespace("qcb", "cobin")
  probabilities <- c(0, .01, .25, .5, .75, .99, 1)
  for (theta in c(-1e-12, 0, 1e-12)) {
    expect_identical(qcb(probabilities, theta), probabilities)
  }
  expect_identical(qcb(probabilities, rep(c(-1e-12, 1e-12), length.out = 7)),
                   probabilities)
})

test_that("cobin generation inherits the small-tilt boundary correction", {
  n <- 24L
  for (lambda in c(1L, 5L)) {
    set.seed(615)
    expected <- rcobin(n, 0, lambda)
    for (theta in c(-1e-12, 1e-12)) {
      set.seed(615)
      actual <- rcobin(n, theta, lambda)
      expect_identical(actual, expected)
      expect_true(all(actual > 0 & actual < 1))
    }
  }
  set.seed(728)
  expected <- rcobin(n, rep(0, n), seq_len(n))
  set.seed(728)
  actual <- rcobin(n, rep(c(-1e-12, 1e-12), length.out = n), seq_len(n))
  expect_identical(actual, expected)
})

test_that("micobin generation inherits the small-tilt boundary correction", {
  for (psi in c(.4, 1)) {
    set.seed(942)
    expected <- rmicobin(30, 0, psi)
    for (theta in c(-1e-12, 1e-12)) {
      set.seed(942)
      actual <- rmicobin(30, theta, psi)
      expect_identical(actual, expected)
      expect_true(all(actual > 0 & actual < 1))
    }
  }
})
