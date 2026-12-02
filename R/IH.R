#' Density of Irwin-Hall distribution
#'
#' Irwin-Hall distribution is defined as a sum of m uniform (0,1) distribution. 
#' Its density is given as 
#' \deqn{
#'   f(x;m) = \frac{1}{(m-1)!}\sum_{k=0}^{m} (-1)^k {m \choose k} \max(0,x-k)^{m-1}, 0 < x < m
#' }
#' The density of Bates distribution, defined as an average of m uniform (0,1) distribution, can be obtained from change-of-variable (y = x/m),
#' \deqn{
#'   h(y;m) = \frac{m}{(m-1)!}\sum_{k=0}^{m} (-1)^k {m \choose k} \max(0,my-k)^{m-1}, 0 < y < 1
#' }
#' 
#' @details The density is evaluated directly from nonnegative Bernstein
#' coefficients of the exact Irwin--Hall spline, sharing the coefficient cache
#' used by [pIH()]. Logarithmic arithmetic preserves small tail densities.
#' No numerical integration or normal approximation is used.
#'
#' @param x Numeric vector of evaluation points. Missing values are preserved;
#'   values outside \eqn{[0,m]} have density zero.
#' @param m Positive integer scalar or vector of the same length as x.
#' @param log Logical scalar; return log density if TRUE.
#'
#' @returns (log) density evaluated at x
#' @importFrom matrixStats colLogSumExps
#' @export
#'
#' @examples
#' m = 8
#' xgrid= seq(0, m, length = 500)
#' hist(colSums(matrix(runif(m*1000), nrow = m, ncol = 1000)), freq = FALSE) 
#' lines(xgrid, dIH(xgrid, m, log = FALSE))
#' # Bates distribution
#' xgrid= seq(0, 1, length = 500)
#' hist(colMeans(matrix(runif(m*1000), nrow = m, ncol = 1000)), freq = FALSE) 
#' lines(xgrid, m*dIH(xgrid*m, m, log = FALSE))
#' 
dIH <- function(x, m, log = FALSE) {
  check_density_input(x, log)
  m <- density_order(m, length(x), "m")
  dIH_spline_cpp(x, m, log)
}

# Shared validation for the density entry points. Keep the scalar parameters
# compact: the compiled evaluator broadcasts them without allocating copies.
check_density_input <- function(x, log) {
  if (!is.numeric(x)) stop("x must be numeric")
  if (!is.logical(log) || length(log) != 1L || is.na(log))
    stop("log must be a nonmissing logical scalar")
  invisible(NULL)
}

density_order <- function(order, n, name) {
  if (!is.numeric(order) || !(length(order) %in% c(1L, n)) ||
      any(!is.finite(order) | order < 1 | order != floor(order) |
          order > .Machine$integer.max))
    stop(name, " must contain positive integers, with length 1 or length(x)")
  as.integer(order)
}

#' Cumulative distribution function of the Irwin--Hall distribution
#'
#' The Irwin--Hall distribution is the sum of \eqn{m} independent uniform
#' random variables on \eqn{[0, 1]}. Its support is \eqn{[0, m]}.
#'
#' @param q Numeric vector of evaluation points. Missing values are preserved.
#' @param m Positive integer scalar or vector of the same length as q.
#'
#' @details The CDF integrates a nonnegative Bernstein representation of the
#' piecewise polynomial density, using the same spline engine as [pcobin()]
#' with theta = 0. No normal approximation or numerical quadrature is used.
#' Values at or below 0 are 0, and values at or above m are 1.
#'
#' @returns A numeric vector of cumulative probabilities.
#' @seealso [dIH()], [pcobin()]
#' @export
#'
#' @examples
#' pIH(c(0, 1, 2), m = 2)
#' pIH(c(25, 50, 75), m = 100)
pIH <- function(q, m) {
  if (!is.numeric(q))
    stop("q must be a numeric vector")
  if (!is.numeric(m) || !(length(m) %in% c(1L, length(q))) ||
      any(!is.finite(m) | m < 1 | m != floor(m) | m > .Machine$integer.max))
    stop("m must contain positive integers, with length 1 or length(q)")
  if (!length(q)) return(numeric())
  if (length(m) == 1L) m <- rep(m, length(q))
  out <- rep(NA_real_, length(q))
  missing <- is.na(q)
  out[missing] <- q[missing]
  out[which(q <= 0)] <- 0
  out[which(q >= m)] <- 1
  interior <- which(!missing & q > 0 & q < m)
  for (indices in split(interior, m[interior])) {
    order <- m[indices[1L]]
    out[indices] <- pcobin_spline_cpp(q[indices] / order, 0, as.integer(order))
  }
  out
}


