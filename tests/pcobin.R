library(cobin)

close_absolute <- function(actual, expected, tolerance = 2e-11) {
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
            max(abs(actual - expected), 0) <= tolerance)
}

close_relative <- function(actual, expected, tolerance = 5e-10) {
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
            all(actual > 0), all(expected > 0),
            max(abs(actual / expected - 1), 0) <= tolerance)
}

# Independent constants from 2048-bit evaluation of the integer-shape gamma
# identity in the published CDF formula. An absolute tolerance alone would
# incorrectly accept zero for these small, representable probabilities.
tail_cases <- data.frame(
  q = c(.009, .002, 1e-8, .001),
  theta = c(.01, 1e-12, 1e-8, 1e-6),
  expected = c(4.74902386581899611158e-34,
               4.51934202063931673333e-47,
               4.30997998118416476065e-153,
               4.30993739468400627769e-53)
)
for (i in seq_len(nrow(tail_cases))) {
  z <- tail_cases[i, ]
  close_relative(pcobin(z$q, z$theta, 20), z$expected)
}

# Ordinary central probabilities, independently evaluated with at least
# 90 decimal digits, test both within-piece evaluation and accumulated mass.
central_cases <- data.frame(
  lambda = c(rep(20, 3), rep(30, 3), rep(40, 3), 20),
  theta = c(rep(-.01, 3), rep(-.1, 3), rep(-4, 3), -100),
  q = c(.4, .5, .6, .45, .5, .55, .2, .25, .3, .01),
  expected = c(.06252311902910718471, .50516317979921701455,
               .94057995259775920994, .21557079053820740894,
               .56291837270849814778, .86509700400130197781,
               .17206566113273753049, .72140448480474507640,
               .97652572633697531294, .52974273316076001269)
)
for (i in seq_len(nrow(central_cases))) {
  z <- central_cases[i, ]
  close_absolute(pcobin(z$q, z$theta, z$lambda), z$expected)
}

# Independent 220-750 digit references above the former normal cutoff.
# Hexadecimal q preserves the precise binary input used by the reference.
close_absolute(vapply(c(100, 200, 500, 1000), function(lambda)
  pcobin(0x1.d9ca2b7b43631p-3, -4, lambda), numeric(1)),
  c(0.50847189624400883627, 0.50598471393470417470,
    0.50378286491320253569, 0.50267437176534994646))

# These inputs exposed cancellation, non-monotonicity, and incorrect endpoints
# in the old implementation. The true upper-tail probabilities round to zero
# when subtracted from one in double precision.
stopifnot(
  identical(pcobin(c(.990, .991), -.01, 20), c(1, 1)),
  identical(pcobin(c(.94, .95), -.01, 30), c(1, 1)),
  pcobin(1, -.01, 35) == 1,
  pcobin(1, -1e-8, 20) == 1,
  pcobin(0, 1e-8, 20) == 0
)

# Exact special cases provide references unrelated to the spline evaluator.
q <- seq(0, 1, length.out = 101)
close_absolute(pcobin(q, 0, 1), q, tolerance = 1e-15)
triangular <- ifelse(q <= .5, 2 * q^2, 1 - 2 * (1 - q)^2)
close_absolute(pcobin(q, 0, 2), triangular, tolerance = 2e-14)
# Forming theta*lambda*q in a gamma shortcut would round away significant
# digits at subnormal theta, although the CDF is indistinguishable from theta=0.
close_relative(pcobin(c(1e-8, .01, .5), -1e-308, 20),
               pcobin(c(1e-8, .01, .5), 0, 20), tolerance = 1e-12)
for (theta in c(-10, -.01, 1e-12, .01, 10)) {
  close_absolute(pcobin(q, theta, 1),
                 expm1(theta * q) / expm1(theta), tolerance = 2e-14)
}

# The CDF must remain increasing and symmetric across the old cutoffs at 40
# and 60. Include spline knots and nearby points, not just a regular grid.
for (lambda in c(1, 2, 5, 10, 20, 30, 40, 41, 60, 61, 100, 200)) {
  knots <- c(1, floor(lambda / 2), lambda - 1) / lambda
  points <- sort(unique(c(0, 1, seq(.01, .99, length.out = 41),
                          pmax(0, pmin(1, knots - 1e-10)),
                          pmax(0, pmin(1, knots)),
                          pmax(0, pmin(1, knots + 1e-10)))))
  for (theta in c(-100, -4, -.01, -1e-12, 0, 1e-12, .01, 4, 100)) {
    p <- pcobin(points, theta, lambda)
    stopifnot(all(is.finite(p)), all(p >= 0), all(p <= 1),
              all(diff(p) >= -1e-12), p[1] == 0, tail(p, 1) == 1)
    close_absolute(p + pcobin(1 - points, -theta, lambda),
                   rep(1, length(points)), tolerance = 5e-11)
  }
}

# At theta=-a, cobin is an average of exponentials of rate a conditioned to
# lie below 1. At a=1000 or larger, its CDF differs from the untruncated gamma
# reference by at most lambda*exp(-a)/(1-exp(-a))^lambda, below double precision.
# This checks concentrated distributions without numerical quadrature.
for (lambda in c(2, 20, 100)) {
  for (a in c(1000, 1e6)) {
    q <- c(.1, .5, 1, 2, 5) / a
    close_absolute(pcobin(q, -a, lambda),
                   pgamma(lambda * a * q, shape = lambda), tolerance = 5e-11)
    qp <- 1 - q
    close_absolute(pcobin(qp, a, lambda),
                   pgamma(lambda * a * (1 - qp), shape = lambda,
                          lower.tail = FALSE), tolerance = 5e-11)
  }
}

# Check both sides of the positive-series/backward-recurrence boundary.
# At these tilts, the gamma reference differs from the exact CDF by less
# than 6e-25, although the implementation still takes the spline path.
for (lambda in c(61, 200)) {
  for (a in (lambda - 1) * c(1 - 1e-14, 1, 1 + 1e-14)) {
    q <- c(.8, 1, 1.2) / a
    close_absolute(pcobin(q, -a, lambda),
                   pgamma(lambda * a * q, lambda), tolerance = 5e-11)
    qp <- 1 - q
    close_absolute(pcobin(qp, a, lambda),
                   pgamma(lambda * a * (1 - qp), lambda, lower.tail = FALSE),
                   tolerance = 5e-11)
  }
}

# A reflected extreme-tilt calculation must not leave a spurious tiny CDF.
# The gamma upper tail at this point underflows to zero in double precision.
stopifnot(pcobin(.1, 1000, 20) == 0)

# Use the actual binary evaluation point in the reference: at this scale,
# replacing 1-q by its intended decimal value would change the probability.
extreme_q <- 1 - 1e-6
close_absolute(pcobin(extreme_q, 1e6, 1000),
               pgamma(1000 * 1e6 * (1 - extreme_q), shape = 1000,
                      lower.tail = FALSE), tolerance = 1e-12)

# The finite micobin mixture retains its original, unnormalized truncation
# convention. Its CDF at one is the retained negative-binomial probability.
retained <- pnbinom(69, size = 2, prob = .2)
for (theta in c(-.01, 0, .01)) {
  close_absolute(pmicobin(c(0, 1), theta, .2, l_max = 70), c(0, retained))
  p <- pmicobin(seq(0, 1, length.out = 31), theta, .2, l_max = 70)
  stopifnot(all(diff(p) >= -1e-12), all(p >= 0), all(p <= retained + 2e-14))
}
mixture_points <- seq(.01, .99, length.out = 11)
close_absolute(pmicobin(mixture_points, .01, 1, l_max = 20),
               pcobin(mixture_points, .01, 1))

# A two-component mixture at theta=0 has independent uniform/triangular CDFs.
q <- c(0, .1, .4, .5, .7, 1)
triangular <- ifelse(q <= .5, 2 * q^2, 1 - 2 * (1 - q)^2)
weights <- dnbinom(0:1, size = 2, prob = .9)
warned <- FALSE
mixture <- withCallingHandlers(pmicobin(q, 0, .9, l_max = 2),
  warning = function(w) {
    warned <<- grepl("l_max may be too small", conditionMessage(w), fixed = TRUE)
    invokeRestart("muffleWarning")
  })
stopifnot(warned)
close_absolute(mixture, weights[1] * q + weights[2] * triangular)
stopifnot(identical(pmicobin(numeric(), 0, .5), numeric()))
mixture_missing <- pmicobin(c(NA_real_, NaN, .5), 0, .5)
stopifnot(is.na(mixture_missing[1]), is.nan(mixture_missing[2]))
close_absolute(mixture_missing[3], .5 * pnbinom(69, 2, .5))

# Missing values and empty input must not interfere with valid evaluations.
stopifnot(identical(pcobin(numeric(), 0, 20), numeric()))
p <- pcobin(c(NA_real_, 0, NaN, .5, 1), 0, 20)
stopifnot(is.na(p[1]), is.na(p[3]), p[2] == 0, p[5] == 1)
close_absolute(p[4], .5)

expect_error <- function(expr) {
  stopifnot(inherits(tryCatch({ force(expr); NULL }, error = identity), "error"))
}
for (lambda in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(1, 2)))
  expect_error(pcobin(.5, 0, lambda))
for (theta in list(NA_real_, NaN, Inf, -Inf, numeric(), c(0, 1)))
  expect_error(pcobin(.5, theta, 2))
for (q in list(-.1, 1.1, Inf, -Inf, "0.5"))
  expect_error(pcobin(q, 0, 2))
for (psi in list(0, -1, 1.1, NA_real_, Inf, numeric(), c(.2, .5)))
  expect_error(pmicobin(.5, 0, psi))
for (r in list(0, -1, NA_real_, Inf, numeric(), c(1, 2)))
  expect_error(pmicobin(.5, 0, .5, r = r))
for (l_max in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(1, 2)))
  expect_error(pmicobin(.5, 0, .5, l_max = l_max))
