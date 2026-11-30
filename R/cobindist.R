#' Random variate generation for cobin (continuous binomial) distribution
#'
#' Continuous binomial distribution with natural parameter \eqn{\theta} and dispersion parameter \eqn{1/\lambda}, in short \eqn{Y \sim cobin(\theta, \lambda^{-1})}, has density 
#' \deqn{
#'  p(y; \theta, \lambda^{-1}) = h(y;\lambda) \exp(\lambda \theta y - \lambda B(\theta)), \quad 0 \le y \le 1
#' }
#' where \eqn{B(\theta) = \log\{(e^\theta - 1)/\theta\}} and \eqn{h(y;\lambda) = \frac{\lambda}{(\lambda-1)!}\sum_{k=0}^{\lambda} (-1)^k {\lambda \choose k} \max(0,\lambda y-k)^{\lambda-1}}. 
#' When \eqn{\lambda = 1}, it becomes continuous Bernoulli distribution. 
#' 
#' The random variate generation is based on the fact that \eqn{cobin(\theta, \lambda^{-1})} is equal in distribution to the sum of \eqn{\lambda} \eqn{cobin(\theta, 1)} random variables, scaled by \eqn{\lambda^{-1}}.
#' Random variate generation for continuous Bernoulli is done by inverse cdf transform method. 
#'
#' @param n integer, number of samples
#' @param theta scalar or length n vector, natural parameter.
#' @param lambda scalar or length n vector, inverse of dispersion parameter. Must be integer, length should be same as theta
#'
#' @returns random samples from \eqn{cobin(\theta,\lambda^{-1})}.
#' @export
#'
#' @examples
#' hist(rcobin(1000, 2, 3), freq = FALSE)
#' xgrid = seq(0, 1, length = 500)
#' lines(xgrid, dcobin(xgrid, 2, 3))
#' 
rcobin <- function(n, theta, lambda){
  # check lambda is integer
  if(any(lambda %% 1 != 0)){
    stop("lambda must be integer")
  }
  if(length(theta)==1 & length(lambda)==1){
    return(colMeans(matrix(rcb(n*lambda, theta), lambda, n)))
  }else if(length(theta) == n & length(lambda) == n){
    rep_idx = rep.int(seq_len(n), lambda) # if m = c(3,1,2), this creates c(1,1,1,2,3,3)
    draws = rcb(sum(lambda), theta[rep_idx])
    #return(Rfast::group(draws, rep_idx, method = "mean"))
    #return(as.numeric(rowsum(as.matrix(draws), group = rep_idx)/tabulate(rep_idx)))
    return(as.numeric(rowsum(as.matrix(draws), group = rep_idx)/lambda))
  }else{
    stop("length of theta and lambda must be both 1 or n")
  }
}










#' Density function of cobin (continuous binomial) distribution
#' 
#' Continuous binomial distribution with natural parameter \eqn{\theta} and dispersion parameter \eqn{1/\lambda}, in short \eqn{Y \sim cobin(\theta, \lambda^{-1})}, has density 
#' \deqn{
#'  p(y; \theta, \lambda^{-1}) = h(y;\lambda) \exp(\lambda \theta y - \lambda B(\theta)), \quad 0 \le y \le 1
#' }
#' where \eqn{B(\theta) = \log\{(e^\theta - 1)/\theta\}} and \eqn{h(y;\lambda) = \frac{\lambda}{(\lambda-1)!}\sum_{k=0}^{\lambda} (-1)^k {\lambda \choose k} \max(0,\lambda y-k)^{\lambda-1}}. 
#' When \eqn{\lambda = 1}, it becomes continuous Bernoulli distribution. 
#' 
#' For the evaluation of \eqn{h(y;\lambda)}, see `?cobin::dIH`. 
#' 
#' @param x num (length n), between 0 and 1, evaluation point
#' @param theta scalar or length n vector, num (length 1 or n), natural parameter
#' @param lambda scalar or length n vector, integer, inverse of dispersion parameter
#' @param log logical (Default FALSE), if TRUE, return log density
#'
#' @returns density of \eqn{cobin(\theta,\lambda^{-1})}
#' @export
#'
#'
#' @examples
#' 
#' xgrid = seq(0, 1, length = 500)
#' plot(xgrid, dcobin(xgrid, 0, 1), type="l", ylim = c(0,3)) # uniform 
#' lines(xgrid, dcobin(xgrid, 0, 3))
#' plot(xgrid, dcobin(xgrid, 2, 3), type="l")
#' lines(xgrid, dcobin(xgrid, -2, 3))
#' 
dcobin <- function(x, theta, lambda, log = FALSE){
  n = length(x)
  if(length(theta) == 1) theta = rep(theta, n)
  if(length(lambda) == 1) lambda = rep(lambda, n)
  if(any(lambda > 80)){
    warning("density calculation with lambda > 80 is unstable")
  }
  stopifnot("length of theta should be either 1 or length(x)" = (length(theta) == length(x)))
  stopifnot("length of lambda should be either 1 or length(x)" = (length(lambda) == length(x)))
  # # length of lambda must be 1
  # if(length(theta) != n | length(lambda) != 1){
  #   stop("length of theta should be either 1 or length of x, and leegnth of lambda must be 1")
  # }
  logdensity = log(lambda) + dIH(lambda*x, lambda, log = TRUE) + lambda*theta*x - lambda*bft(theta)
  if(log){
    return(logdensity)
  }else{
    return(exp(logdensity))
  }
}



#' Cumulative distribution function of cobin (continuous binomial) distribution
#' 
#' Continuous binomial distribution with natural parameter \eqn{\theta} and dispersion parameter \eqn{1/\lambda}, in short \eqn{Y \sim cobin(\theta, \lambda^{-1})}, has density 
#' \deqn{
#'  p(y; \theta, \lambda^{-1}) = h(y;\lambda) \exp(\lambda \theta y - \lambda B(\theta)), \quad 0 \le y \le 1
#' }
#' where \eqn{B(\theta) = \log\{(e^\theta - 1)/\theta\}} and \eqn{h(y;\lambda) = \frac{\lambda}{(\lambda-1)!}\sum_{k=0}^{\lambda} (-1)^k {\lambda \choose k} \max(0,\lambda y-k)^{\lambda-1}}. 
#' When \eqn{\lambda = 1}, it becomes continuous Bernoulli distribution. 
#' 
#' @param q Numeric vector of evaluation points in \eqn{[0, 1]}. Missing values are preserved.
#' @param theta Finite numeric scalar, the natural parameter.
#' @param lambda Positive integer scalar, the inverse dispersion parameter.
#'
#' @details The CDF uses nonnegative Bernstein coefficients of the piecewise
#' polynomial Irwin--Hall density. Exponential interval integrals are evaluated
#' analytically using positive-term series and recurrences, without numerical
#' quadrature or a normal approximation. Values at 0 and 1 are exact.
#' At extreme tilts, a gamma calculation is used only when the omitted
#' truncation probability is below the smallest representable positive double.
#'
#' @returns c.d.f. of \eqn{cobin(\theta,\lambda^{-1})}
#' @export
#'
#' @examples
#' 
#' xgrid = seq(0, 1, length = 500)
#' out = pcobin(xgrid, 1, 2)
#' plot(ecdf(rcobin(10000, 1, 2)))
#' lines(xgrid, out, col = 2)
#' 
pcobin <- function(q, theta, lambda) {
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta))
    stop("theta must be a finite numeric scalar")
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) ||
      lambda < 1 || lambda != floor(lambda) || lambda > .Machine$integer.max)
    stop("lambda must be a positive integer scalar")
  if (!is.numeric(q) || any(!is.na(q) & (!is.finite(q) | q < 0 | q > 1)))
    stop("q must be a numeric vector with values between 0 and 1")
  pcobin_spline_cpp(q, theta, as.integer(lambda))
}

ecobin <- function(theta){
  bftprime(theta)
}

vcobin <- function(theta, lambda){
  bftprimeprime(theta)/lambda
}

