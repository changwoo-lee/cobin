library(cobin)

close_absolute <- function(actual, expected, tolerance = 2e-11) {
  stopifnot(length(actual) == length(expected), all(is.finite(actual)),
            max(abs(actual - expected), 0) <= tolerance)
}

# Uniform and triangular laws give independent exact special cases.
q <- c(-Inf, -1, 0, .1, .5, .9, 1, 2, Inf)
close_absolute(pIH(q, 1), pmin(1, pmax(0, q)), tolerance = 1e-15)
q <- seq(0, 2, length.out = 101)
triangular <- ifelse(q <= 1, q^2 / 2, 1 - (2 - q)^2 / 2)
close_absolute(pIH(q, 2), triangular, tolerance = 2e-14)

# Independently evaluated exact rational values of
# sum_{k=0}^q (-1)^k choose(m,k) (q-k)^m / m! at integer q.
close_absolute(pIH(c(25, 40, 90), c(61, 100, 200)),
               c(0.007233717392047542, 0.00025065623009830237,
                 0.00711632244194233))
tiny <- pIH(1, 100)
stopifnot(tiny > 0,
          abs(tiny / 1.071510288125467e-158 - 1) < 5e-10)

# Check grouping of unsorted, repeated orders and both support boundaries.
close_absolute(pIH(c(1, .25, 1.5, .75, 2), c(2, 1, 2, 1, 2)),
               c(.5, .25, .875, .75, 1))
close_absolute(pIH(c(-Inf, -1, 0, 100, 101, Inf), 100),
               c(0, 0, 0, 1, 1, 1), tolerance = 0)
for (m in c(61, 100, 200)) {
  q <- seq(0, m, length.out = 51)
  p <- pIH(q, m)
  stopifnot(all(is.finite(p)), all(p >= 0), all(p <= 1),
            all(diff(p) >= -1e-12))
  close_absolute(p + pIH(m - q, m), rep(1, length(q)))
}

stopifnot(identical(pIH(numeric(), 2), numeric()),
          identical(pIH(numeric(), integer()), numeric()))
p <- pIH(c(NA_real_, 0, NaN, 1, 2), 2)
stopifnot(is.na(p[1]), !is.nan(p[1]), is.nan(p[3]))
close_absolute(p[c(2, 4, 5)], c(0, .5, 1))

expect_error <- function(expr) {
  stopifnot(inherits(tryCatch({ force(expr); NULL }, error = identity), "error"))
}
for (m in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(1, 2), "2"))
  expect_error(pIH(.5, m))
expect_error(pIH("0.5", 2))
