#' Random variate generation for micobin (mixture of continuous binomial) distribution
#'
#' Micobin distribution with natural parameter \eqn{\theta} and dispersion \eqn{psi}, denoted as \eqn{micobin(\theta, \psi)}, is defined as a dispersion mixture of cobin:
#' \deqn{
#'   Y \sim micobin(\theta, \psi) \iff Y | \lambda \sim cobin(\theta, \lambda^{-1}), (\lambda-1) \sim negbin(2, \psi) 
#' }
#'
#' @param n integer, number of samples
#' @param theta scalar or length n vector, natural parameter
#' @param psi scalar or length n vector, between 0 and 1, dispersion parameter
#' @param r (Default 2) This should be always 2 to maintain interpretaton of psi. It is kept for future experiment purposes. 
#'
#' @returns random samples from \eqn{micobin(\theta,\psi)}.
#' @export
#'
#' @examples
#' 
#' hist(rmicobin(1000, 2, 1/3), freq = FALSE)
#' xgrid = seq(0, 1, length = 500)
#' lines(xgrid, dmicobin(xgrid, 2, 1/3))
#' 
rmicobin <- function(n, theta, psi, r = 2){
  # ensure length of r is either 1 or n
  if(length(r) != 1){
    stop("length of r must be 1")
  }
  if(length(psi) != 1 & length(psi) != n){
    stop("length of psi must be either 1 or n")
  }
  # ensure psi is between 0 and 1
  if(any(psi < 0) || any(psi > 1)){
    stop("psi must be between 0 and 1")
  }
  # ensure length of theta is either 1 or n
  if(length(theta) != 1 & length(theta) != n){
    stop("length of theta must be either 1 or n")
  }

  if(length(theta)==1){
    lambda = rnbinom(n, r, psi) + 1
    return(rcobin(n, rep(theta, n), lambda))
  }else{
    lambda = rnbinom(n, r, psi) + 1
    return(rcobin(n, theta, lambda))
  }
}

#' Density function of micobin (mixture of continuous binomial) distribution
#' 
#' Micobin distribution with natural parameter \eqn{\theta} and dispersion \eqn{psi}, denoted as \eqn{micobin(\theta, \psi)}, is defined as a dispersion mixture of cobin:
#' \deqn{
#'   Y \sim micobin(\theta, \psi) \iff Y | \lambda \sim cobin(\theta, \lambda^{-1}), (\lambda-1) \sim negbin(2, \psi) 
#' }
#' so that micobin density is a weighted sum of cobin density with negative binomial weights.
#'
#' @param x Numeric vector of evaluation points. Missing values are preserved;
#'   values outside \eqn{[0,1]} have density zero.
#' @param theta Finite numeric scalar or vector of the same length as x.
#' @param psi Numeric scalar or vector of the same length as x, in (0, 1].
#' @param r Positive finite numeric scalar (default 2). Use 2 to maintain the
#'   interpretation of psi.
#' @param log Logical scalar; return log density if TRUE.
#' @param l_max Positive integer scalar (default 70), upper bound of lambda.
#' @param h_method Use exact spline densities (default) or `"hybrid"` for
#'   faster evaluation at large cutoffs. Hybrid is exact through order 70
#'   and on the first spline interval at either endpoint. For higher orders
#'   in the interior it uses a corrected saddlepoint approximation.
#'
#' @details The method does not change `l_max`. The retained
#' negative-binomial weights for lambda = 1 through l_max are normalized to
#' sum to one, so this density represents the mixture conditional on
#' \eqn{\lambda \le l_{max}}. The weights and component densities are combined
#' on the log scale. A warning is issued if the omitted unconditioned mixture
#' probability exceeds 0.0001. [pmicobin()] always uses exact splines
#' and unnormalized weights. Divide its result by `pnbinom(l_max - 1, r, psi)`
#' to obtain the CDF of the exact truncated mixture.
#'
#' @returns density of \eqn{micobin(\theta, \psi)}
#' @export
#'
#' @examples
#' dmicobin(c(0.25, 0.5, 0.75), theta = 2, psi = 0.1,
#'          l_max = 140, h_method = "hybrid")
#' 
dmicobin <- function(x, theta, psi, r = 2, log = FALSE, l_max = 70,
                     h_method = c("exact", "hybrid")) {
  h_method <- match.arg(h_method)
  check_density_input(x, log)
  n <- length(x)
  if (!is.numeric(psi) || !(length(psi) %in% c(1L, n)) ||
      any(!is.finite(psi) | psi <= 0 | psi > 1))
    stop("psi must be in (0, 1], with length 1 or length(x)")
  if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || r <= 0)
    stop("r must be a positive finite numeric scalar")
  l_max <- density_order(l_max, 1L, "l_max")
  # The first component also validates theta, including for empty x.
  first <- dcobin(x, theta, 1L, log = TRUE)
  if (!n) return(first)
  if (l_max == 1L || all(psi == 1)) {
    .micobin_warn_tail(psi, l_max, -expm1(r * log(psi)))
    return(if (log) first else exp(first))
  }

  # The common psi^r factor cancels when conditioning on lambda <= l_max.
  # Relative weights avoid subtracting enormous log probabilities at tiny psi.
  terms <- matrix(0, l_max, n)
  log_failure <- log1p(-psi)
  for (l in 2:l_max)
    terms[l, ] <- terms[l - 1L, ] + log(r + (l - 2)) - log(l - 1) + log_failure
  normalizer <- matrixStats::colLogSumExps(terms)
  # This also works when pnbinom cannot evaluate extreme finite parameters.
  log_retained <- pmin(0, r * log(psi) + normalizer)
  .micobin_warn_tail(psi, l_max, -expm1(log_retained))
  component <- .micobin_log_component(x, theta, l_max, h_method, first)
  terms[1L, ] <- first - normalizer
  for (l in 2:l_max)
    terms[l, ] <- terms[l, ] - normalizer + component(l)
  value <- matrixStats::colLogSumExps(terms)
  value[is.na(x)] <- x[is.na(x)]
  if (log) value else exp(value)
}

.micobin_warn_tail <- function(psi, l_max, omitted) {
  if (max(omitted) > 1e-4)
    warning(sprintf("With l_max = %d, omitted probability = %.5g at psi = %.5g. Consider increasing l_max.",
                    l_max, max(omitted), min(psi)), call. = FALSE)
}

#' Cumulative distribution function of micobin (mixture of continuous binomial) distribution
#' 
#' Micobin distribution with natural parameter \eqn{\theta} and dispersion \eqn{psi}, denoted as \eqn{micobin(\theta, \psi)}, is defined as a dispersion mixture of cobin:
#' \deqn{
#'   Y \sim micobin(\theta, \psi) \iff Y | \lambda \sim cobin(\theta, \lambda^{-1}), (\lambda-1) \sim negbin(2, \psi) 
#' }
#' so that micobin cdf is a weighted sum of cobin cdf with negative binomial weights.
#'
#' @param q Numeric vector of evaluation points in \eqn{[0, 1]}. Missing values are preserved.
#' @param theta Finite numeric scalar, the natural parameter.
#' @param psi Numeric scalar in (0, 1], the dispersion parameter.
#' @param r Positive finite numeric scalar (default 2). Use 2 to maintain the interpretation of psi.
#' @param l_max Positive integer scalar (default 70), upper bound of lambda.
#'
#' @details Each component CDF uses the nonnegative spline calculation in
#' [pcobin()], with no normal approximation at large lambda.
#' The mixture sum includes lambda = 1 through l_max without renormalizing
#' the retained negative-binomial weights. The omitted probability is at most
#' `pnbinom(l_max - 1, r, psi, lower.tail = FALSE)`; a warning is issued when
#' this exceeds 0.0001. In particular, the value at q = 1 is
#' `pnbinom(l_max - 1, r, psi)`. Increase l_max to reduce this truncation error.
#'
#' @returns c.d.f. of \eqn{micobin(\theta, \psi)}
#' @export
#'
#' @examples
#' 
#' \donttest{
#' xgrid = seq(0, 1, length = 500)
#' out = pmicobin(xgrid, 1, 1/2)
#' plot(ecdf(rmicobin(10000, 1, 1/2)))
#' lines(xgrid, out, col = 2)
#'}
pmicobin <- function(q, theta, psi, r = 2, l_max = 70) {
  if (!is.numeric(psi) || length(psi) != 1L || !is.finite(psi) ||
      psi <= 0 || psi > 1)
    stop("psi must be a numeric scalar in (0, 1]")
  if (!is.numeric(r) || length(r) != 1L || !is.finite(r) || r <= 0)
    stop("r must be a positive finite numeric scalar")
  if (!is.numeric(l_max) || length(l_max) != 1L || !is.finite(l_max) ||
      l_max < 1 || l_max != floor(l_max) || l_max > .Machine$integer.max)
    stop("l_max must be a positive integer scalar")
  # The first component also validates q and theta, including empty input.
  first <- pcobin(q, theta, 1L)
  if (!length(first)) return(first)
  omitted <- pnbinom(l_max - 1, r, psi, lower.tail = FALSE)
  if (omitted > 0.0001) warning("l_max may be too small")
  if (psi == 1) return(first)
  weights <- dnbinom(seq_len(l_max) - 1L, r, psi)
  out <- weights[1L] * first
  # Accumulate positive component probabilities without a l_max by length(q)
  # matrix. Zero-weight components need no spline construction.
  for (l in which(weights > 0 & seq_along(weights) > 1L))
    out <- out + weights[l] * pcobin(q, theta, l)
  out
}

emicobin <- function(eta){
  bftprime(eta)
}

vmicobin <- function(eta, psi){
  bftprimeprime(eta)*psi
}

