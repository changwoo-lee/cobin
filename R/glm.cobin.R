#' Find the MLE of cobin GLM
#' 
#' Find the maximum likelihood estimate of a cobin generalized linear model with unknown dispersion. 
#' This is a modification of `stats::glm` to include estimation of the additional parameter, 
#' lambda, for a cobin generalized linear model, in a similar manner to the `MASS::glm.nb`.
#' Note that MLE of regression coefficient does not depends on lambda.  
#' 
#' Since dispersion parameter lambda is discrete, it does not provide standard error of lambda. With cobit link, we strongly encourage Bayesian approaches, using `cobin::cobinreg()` function. 
#'
#' With the default fitter and a built-in link, a separating direction
#' that improves endpoint densities without changing the interior means
#' causes an error because the likelihood has no finite maximum. Only
#' positive-weight rows enter this check. For interior probit fits, the
#' fitter retries a failed or numerically clipped fit with a likelihood-based
#' start unless coefficient or linear predictor starts were supplied.
#' A probit fit that remains at the numerical boundary raises an error.
#'
#' @param formula,data,weights,subset,na.action,start,etastart,mustart,control,method,model,x,y,contrasts,... arguments for the `stats::glm` without family and offset.
#' @param lambda_list (Default 1:70) an integer vector of candidate lambda values. Note that MLE of coefficient does not depends on lambda 
#' @param link character, link function. Default cobit. Must be one of "cobit", "logit", "probit", "cloglog", "cauchit".
#' @param verbose logical, if TRUE, print the MLE of lambda.
#'
#' @returns The object is like the output of glm but contains additional components, the ML estimate of lambda and the log-likelihood values for each lambda in the lambda_list. 
#' @export
#'
#' @examples
#'  
#' \donttest{
#' requireNamespace("betareg", quietly = TRUE)
#' library(betareg)# for dataset example
#' data(GasolineYield, package = "betareg")
#' # cobin regression, frequentist
#' out_freq = glm.cobin(yield ~ temp, data = GasolineYield, link = "cobit")
#' summary(out_freq) 
#' # cobin regression, Bayesian
#' out = cobinreg(yield ~ temp, data = GasolineYield, 
#'                nsave = 10000, link = "cobit")
#' summary(out$post_save)
#' plot(out$post_save)
#' }
#' 
glm.cobin <- function (formula, data, weights, subset, na.action, start = NULL,
                       etastart, mustart, control = glm.control(...), method = "glm.fit",
                       model = TRUE, x = FALSE, y = TRUE, contrasts = NULL, ...,
                       lambda_list = 1:70, link = "cobit", verbose = TRUE)
{

  link_expression <- substitute(link)
  if (is.symbol(link_expression) && as.character(link_expression) %in%
      c("cobit", "logit", "probit", "cloglog", "cauchit"))
    link <- as.character(link_expression)
  fam0 <- cobinfamily(lambda = 1, link = link) # initial lambda

  mf <- Call <- match.call()
  m <- match(c("formula", "data", "subset", "weights", "na.action",
               "etastart", "mustart", "offset"), names(mf), 0)
  mf <- mf[c(1, m)]
  mf$drop.unused.levels <- TRUE
  mf[[1L]] <- quote(stats::model.frame)
  mf <- eval.parent(mf)
  Terms <- attr(mf, "terms")
  if (identical(method, "model.frame"))
    return(mf)
  mt <- attr(mf, "terms")
  Y <- model.response(mf, "numeric")
  X <- if (!is.empty.model(Terms))
    model.matrix(Terms, mf, contrasts)
  else matrix(, NROW(Y), 0)
  w <- model.weights(mf)
  if (!length(w))
    w <- rep(1, nrow(mf))
  else if (any(w < 0))
    stop("negative weights not allowed")
  offset <- model.offset(mf)
  mustart <- model.extract(mf, "mustart")
  etastart <- model.extract(mf, "etastart")
  native <- identical(method, "glm.fit") || identical(method, stats::glm.fit)
  if (native) {
    glm.fitter <- .cobin_glm_fit
  } else {
    if (!exists(method, mode = "function"))
      stop(gettextf("unimplemented method: %s", sQuote(method)),
           domain = NA)
    glm.fitter <- get(method)
  }
  fit_control <- list(maxit = control$maxit, epsilon = control$epsilon,
                      trace = control$trace > 1)
  intercept <- attr(Terms, "intercept") > 0
  fit_family <- function(family) {
    fit <- glm.fitter(x = X, y = Y, weights = w, start = start,
                      etastart = etastart, mustart = mustart, offset = offset,
                      family = family, control = fit_control, intercept = intercept)
    if (!isTRUE(fit$converged)) stop("algorithm (stats::glm.fit) not converged")
    if (native) .cobin_glm_check(fit)
    fit
  }
  fit <- fit_family(fam0)
  # Fitted means include the formula offset and the selected link function.
  # Zero-weight observations contribute no likelihood, including at endpoints.
  keep <- w > 0
  theta_hat <- bftprimeinv(fit$fitted.values[keep])
  # Find lambda that maximizes the weighted log likelihood.
  ll_save = numeric(length(lambda_list))
  for (l in 1:length(lambda_list)) { # can be parallelized
    ll_save[l] <- sum(w[keep] * dcobin(Y[keep], theta_hat, lambda_list[l], log = TRUE))
  }
  # find lambda
  lambdahat <- lambda_list[which.max(ll_save)]
  if(verbose) print(paste0("Among lambda_list (default 1,...,70), MLE of lambda (inverse dispersion parameter) = ",lambdahat))
  if (any(Y == 0 | Y == 1))
    warning("Response has boundary values (0 or 1), results should be interpreted as quasi-MLE unless lambda = 1")

  if (!native || lambdahat != 1)
    fit <- fit_family(cobinfamily(lambda = lambdahat, link = link))

  # glm.fit alone evaluates the null deviance at a constant mean even
  # with offsets. Fit the offset-only probit model with the same safeguards.
  if (native && intercept && length(offset) &&
      identical(fit$family$linkinv, stats::make.link("probit")$linkinv)) {
    null_fit <- .cobin_glm_fit(X[, "(Intercept)", drop = FALSE], Y, weights = w,
                               offset = offset, family = fit$family, control = fit_control)
    if (isTRUE(null_fit$converged) && !.cobin_glm_clipped(null_fit, keep)) {
      fit$null.deviance <- null_fit$deviance
    } else {
      warning("Could not verify convergence of the probit null model", call. = FALSE)
      fit$null.deviance <- NA_real_
    }
  }
  Call$lambda <- lambdahat
  Call$link <- link
  #fit$call <- Call

  if (model)
    fit$model <- mf
  fit$na.action <- attr(mf, "na.action")
  if (x)
    fit$x <- X
  if (!y)
    fit$y <- NULL
  out = structure(c(fit, list(call = Call, formula = formula, terms = mt,
                              data = data, offset = offset, control = control, method = method,
                              contrasts = attr(X, "contrasts"), xlevels = .getXlevels(mt,
                                                                                      mf))), class = c(fit$class, c("glm", "lm")))

  out$lambda = lambdahat
  out$lambda_list = lambda_list
  out$ll_save = ll_save
  names(out$ll_save) = paste("lambda =",out$lambda_list)
  return(out)
}

# In the active design, look for a change of predictor that leaves every
# interior row fixed and points outwards on at least one endpoint, with
# no change in the wrong direction. Finite offsets cancel in the change.
.cobin_glm_separated <- function(x, y) {
  end <- y == 0 | y == 1
  if (!any(end) || !ncol(x)) return(FALSE)
  design <- qr(x)
  p <- design$rank
  if (!p) return(FALSE)
  basis <- qr.Q(design)[, seq_len(p), drop = FALSE]
  tol <- 64 * .Machine$double.eps * max(dim(x))
  if (any(!end)) {
    inside <- svd(basis[!end, , drop = FALSE], nu = 0L, nv = p)
    r <- sum(inside$d > tol)
    if (r == p) return(FALSE)
    basis <- basis %*% inside$v[, seq.int(r + 1L, p), drop = FALSE]
  }
  a <- (2 * y[end] - 1) * basis[end, , drop = FALSE]
  norms <- sqrt(rowSums(a^2))
  keep <- norms > tol
  if (!any(keep)) return(FALSE)
  a <- a[keep, , drop = FALSE] / norms[keep]
  if (ncol(a) == 1L) return(all(a > 0) || all(a < 0))

  # The dual minimizes ||A' w||^2 over w >= 1. At the minimum either
  # A' w is zero (overlap) or A A' w is a nonzero nonnegative vector.
  dual <- stats::optim(rep(1, nrow(a)),
    function(w) sum(crossprod(a, w)^2) / 2,
    function(w) drop(a %*% crossprod(a, w)),
    method = "L-BFGS-B", lower = 1,
    control = list(factr = 1, pgtol = 1e-12, maxit = 1000))
  # Recompute the projection on the selected face by QR. Small residual
  # errors from the optimizer matter for rows that must stay unchanged.
  free <- dual$par > 1 + sqrt(.Machine$double.eps)
  direction <- colSums(a)
  if (any(free)) {
    face <- qr(t(a[free, , drop = FALSE]), tol = 1e-11)
    if (face$rank == ncol(a)) return(FALSE)
    direction <- qr.resid(face, direction)
  }
  if (sqrt(sum(direction^2)) < 1e-10) return(FALSE)
  margin <- drop(a %*% direction)
  max(margin) > 0 && min(margin) >= -1e-10 * max(margin)
}

# make.link("probit") clamps the predictor before evaluating pnorm().
# Checking mu against epsilon misses rounding on the lower side.
.cobin_glm_clipped <- function(fit, active) {
  any(abs(fit$linear.predictors[active]) >= -stats::qnorm(.Machine$double.eps))
}

# Check the primary model before profiling or returning inference.
.cobin_glm_check <- function(fit) {
  active <- fit$prior.weights > 0
  if (identical(fit$family$linkinv, stats::make.link("probit")$linkinv) &&
      .cobin_glm_clipped(fit, active))
    stop("probit predictor reached a numerical boundary. Cannot verify convergence",
         call. = FALSE)
  if (any(fit$y[active] %in% c(0, 1))) {
    mu <- fit$fitted.values[active]
    if (any(pmin(mu, 1 - mu) <= .Machine$double.eps))
      stop("endpoint fit reached a numerical boundary; check for separation or a non-finite maximum")
  }
}

# Apply the checks after subsetting, missing-value handling and weighting.
.cobin_glm_fit <- function(x, y, weights = NULL, start = NULL, etastart = NULL,
                           mustart = NULL, offset = NULL, family, intercept = TRUE, ...) {
  active <- if (is.null(weights)) rep(TRUE, length(y)) else weights > 0
  endpoint <- is.numeric(y) && !is.matrix(y) &&
    any(active & (y == 0 | y == 1), na.rm = TRUE)
  working <- family
  if (endpoint) {
    if (any(!is.finite(weights)) || any(weights < 0)) stop("invalid weights")
    if (any(!is.finite(y)) || any(y < 0 | y > 1))
      stop("cobin regression requires finite responses in [0, 1]")
    if (intercept && (all(y[active] == 0) || all(y[active] == 1)))
      stop("no finite intercept estimate when all positive-weight responses are the same endpoint")

    standard <- if (family$link == "cobit") {
      identical(family$linkinv, bftprime)
    } else {
      family$link %in% c("logit", "probit", "cloglog", "cauchit") &&
        identical(family$linkinv, stats::make.link(family$link)$linkinv)
    }
    if (standard && .cobin_glm_separated(x[active, , drop = FALSE], y[active]))
      stop("separation at the response boundary prevents a finite maximum likelihood estimate",
           call. = FALSE)

    # Saturated log densities diverge at 0 and 1. Use the exact negative
    # twice log likelihood for the IRLS convergence test only.
    working$initialize <- expression({
      n <- rep.int(1, nobs)
      mustart <- (y + 0.5) / 2
    })
    working$dev.resids <- .cobin_glm_criterion
    if (family$link != "cobit" && ncol(x) > 0L && is.null(start) &&
        is.null(etastart) && is.null(mustart)) {
      start <- .cobin_glm_start(x, y, weights, offset, family)
    }
  }
  run <- function(start, etastart = NULL, mustart = NULL) {
    stats::glm.fit(x, y, weights = weights, offset = offset, family = working,
                   start = start, etastart = etastart, mustart = mustart,
                   intercept = intercept, ...)
  }
  # With an offset, glm() also supplies mustart to an auxiliary null fit.
  # Retry either fit if needed, while respecting explicit coefficient or
  # predictor starts. The final attempt owns the convergence warning.
  retry <- !endpoint && is.null(start) && is.null(etastart) && ncol(x) > 0L &&
    identical(family$linkinv, stats::make.link("probit")$linkinv)
  if (retry) {
    fit <- withCallingHandlers(run(start, etastart, mustart), warning = function(w) {
      if (identical(conditionMessage(w),
                    gettext("glm.fit: algorithm did not converge", domain = "R-stats")))
        invokeRestart("muffleWarning")
    })
    if (!isTRUE(fit$converged) || .cobin_glm_clipped(fit, active))
      fit <- run(.cobin_glm_start(x, y, weights, offset, family))
  } else {
    fit <- run(start, etastart, mustart)
  }
  if (endpoint) {
    fit$family <- family
    # v1 reports finite reference deviances. Only the iteration criterion
    # above uses the endpoint log likelihood.
    mu0 <- if (intercept) sum(weights * y) / sum(weights) else
      family$linkinv(if (is.null(offset)) rep.int(0, length(y)) else offset)
    fit$deviance <- sum(family$dev.resids(y, fit$fitted.values, weights))
    fit$null.deviance <- sum(family$dev.resids(y, mu0, weights))
  }
  fit
}

# The coefficient optimum is independent of the common precision. Use
# lambda = 1 in both the objective and its gradient, then let glm.fit
# compute its usual QR decomposition, covariance, weights and residuals.
.cobin_glm_start <- function(x, y, weights, offset, family) {
  if (is.null(weights)) weights <- rep.int(1, length(y))
  if (is.null(offset)) offset <- 0
  objective <- function(b) {
    mu <- family$linkinv(drop(x %*% b) + offset)
    sum(.cobin_glm_criterion(y, mu, weights)) / 2
  }
  gradient <- function(b) {
    eta <- drop(x %*% b) + offset
    mu <- family$linkinv(eta)
    drop(crossprod(x, weights * (mu - y) * family$mu.eta(eta) / Vft(mu)))
  }
  scale <- sqrt(colMeans(x[weights > 0, , drop = FALSE]^2))
  scale[scale == 0] <- 1
  start <- stats::optim(numeric(ncol(x)), objective, gradient, method = "BFGS",
                        control = list(parscale = 1 / scale, reltol = 1e-13))
  start$par
}

.cobin_glm_criterion <- function(y, mu, wt) {
  if (any(!is.finite(mu)) || any(mu <= 0 | mu >= 1)) return(Inf)
  -2 * wt * dcobin(y, bftprimeinv(mu), lambda = 1L, log = TRUE)
}
