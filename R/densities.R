.comp_betas <- function(mu, kappa, tol = 1e-12, max_y = 100000L) {
  n <- max(length(mu), length(kappa))
  r <- comp_betas2(rep_len(mu, n), rep_len(kappa, n), tol = tol, max_y = max_y)
  b <- r$beta
  attr(b, "ok") <- all(r$ok == 1L)
  b
}

#' Gamma-Count (GC) probability mass function
#'
#' Mean-parametrised GC PMF with dispersion \eqn{\alpha}, where the gamma
#' shape is \eqn{\kappa = \exp(-\alpha)}.
#'
#' @param y vector of counts.
#' @param mu mean parameter \eqn{> 0}.
#' @param alpha dispersion parameter (only the first element is used).
#' @param log.p logical; if \code{TRUE} the log-probability is returned.
#' @param max_y maximum number of summation terms.
#' @param tol tolerance of the root-finder for the GC rate.
#' @return Numeric vector of (log-)probabilities.
#' @export
dGC <- function(y, mu, alpha, log.p = FALSE, max_y = 500, tol = 1e-10) {
  n     <- max(length(y), length(mu))
  y     <- as.integer(rep_len(y, n)); mu <- rep_len(mu, n)
  kappa <- exp(-alpha[1])
  um    <- unique(mu)
  bu    <- .comp_betas(um, rep(kappa, length(um)), tol = tol, max_y = max_y)
  beta  <- bu[match(mu, um)]
  p <- pmax(pgamma(1, shape =  y      * kappa, rate = beta) -
              pgamma(1, shape = (y + 1) * kappa, rate = beta), 0)
  if (log.p) log(p) else p
}

#' Contaminated Gamma-Count (cGC) probability mass function
#'
#' \eqn{(1-\varepsilon) f_{GC}(x;\mu,\alpha) + \varepsilon f_{GC}(x;\mu,\alpha+\delta)}.
#'
#' @param x vector of counts.
#' @param mu mean parameter \eqn{> 0}.
#' @param alpha dispersion parameter.
#' @param epsilon contamination proportion.
#' @param delta contaminant delta dispersion.
#' @param log logical; if \code{TRUE} the log-probability is returned.
#' @param tol tolerance of the root-finder for the GC rate.
#' @param max_y maximum number of summation terms.
#' @return Numeric vector of (log-)probabilities.
#' @export
dcGC <- function(x, mu, alpha, epsilon, delta, log = FALSE, tol = 1e-10, max_y = 500) {
  l1 <- log1p(-epsilon) + dGC(x, mu, alpha,         log.p = TRUE, tol = tol, max_y = max_y)
  l2 <- log(epsilon)    + dGC(x, mu, alpha + delta, log.p = TRUE, tol = tol, max_y = max_y)
  m  <- pmax(l1, l2)
  out <- m + log(exp(l1 - m) + exp(l2 - m))
  if (log) out else exp(out)
}

#' Conway-Maxwell-Poisson (CMP) probability mass function
#'
#' Mean-parametrised CMP PMF with dispersion \eqn{\alpha}, where
#' \eqn{\nu = \exp(-\alpha)}.
#'
#' @param y vector of counts.
#' @param mu mean parameter \eqn{> 0}.
#' @param alpha dispersion parameter (only the first element is used).
#' @param log.p logical; if \code{TRUE} the log-probability is returned.
#' @param tol tolerance of the root-finder for the CMP rate.
#' @param max_y maximum number of summation terms.
#' @return Numeric vector of (log-)probabilities.
#' @export
dCMP <- function(y, mu, alpha, log.p = FALSE, tol = 1e-12, max_y = 1000000L) {
  n  <- max(length(y), length(mu))
  y  <- as.integer(rep_len(y, n)); mu <- rep_len(mu, n)
  nu <- exp(-alpha[1])

  um <- unique(mu)
  r  <- comp_lambda2(um, rep(nu, length(um)), tol = tol, max_y = max_y)

  lp <- numeric(n)
  for (j in seq_along(um)) {
    ix <- which(mu == um[j])
    lp[ix] <- dCMP_log(y[ix], r$loglambda[j], nu, r$logZ[j])
  }
  if (log.p) lp else exp(lp)
}

#' Contaminated Conway-Maxwell-Poisson (cCMP) probability mass function
#'
#' \eqn{(1-\varepsilon) f_{CMP}(x;\mu,\alpha) + \varepsilon f_{CMP}(x;\mu,\alpha+\delta)}.
#'
#' @param x vector of counts.
#' @param mu mean parameter \eqn{> 0}.
#' @param alpha dispersion parameter.
#' @param epsilon contamination proportion.
#' @param delta contaminant delta dispersion.
#' @param log logical; if \code{TRUE} the log-probability is returned.
#' @param tol tolerance of the root-finder for the CMP rate.
#' @param max_y maximum number of summation terms.
#' @return Numeric vector of (log-)probabilities.
#' @export
dcCMP <- function(x, mu, alpha, epsilon, delta, log = FALSE,
                   tol = 1e-12, max_y = 1000000L) {
  l1 <- dCMP(x, mu, alpha,         log.p = TRUE, tol = tol, max_y = max_y)
  l2 <- dCMP(x, mu, alpha + delta, log.p = TRUE, tol = tol, max_y = max_y)
  l1 <- log1p(-epsilon) + l1
  l2 <- log(epsilon)    + l2
  m  <- pmax(l1, l2)
  out <- m + log(exp(l1 - m) + exp(l2 - m))
  if (log) out else exp(out)
}
