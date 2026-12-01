#' Contaminated Gamma-Count (cGC) regression via the EM algorithm
#'
#' Maximum likelihood estimation of the cGC regression model of
#' Section 3 using the expectation--maximisation (EM) algorithm, with a log
#' link for the mean. The mixing proportion \code{epsilon} has a closed-form
#' M-step; the remaining parameters are updated by numerical maximisation of
#' the conditional expectation of the complete-data log-likelihood.
#'
#' The two components share the mean \code{mu} and differ only in dispersion:
#' the reference component has dispersion \code{alpha} and the contaminant
#' \code{alpha + delta}. The sign of \code{delta} is unrestricted, so the
#' contaminant may be either more (\code{delta > 0}, outliers) or less
#' (\code{delta < 0}, inliers) dispersed than the reference. Internally the
#' algorithm works with \code{epsilon = plogis(.)} and \code{delta = exp(.)};
#' label switching is resolved after convergence by swapping the two
#' components whenever \code{epsilon > 1/2}, which flips the sign of
#' \code{delta} and leaves the log-likelihood unchanged.
#'
#' @param formula a formula for the mean.
#' @param data a data frame.
#' @param start optional starting values on the working scale, ordered as
#'   \code{c(beta, alpha, qlogis(epsilon), log(delta))}. If \code{NULL},
#'   \code{beta} is initialised at the Poisson regression estimates,
#'   \code{alpha} at \code{0}, \code{epsilon} at \code{0.05} and \code{delta}
#'   at \code{0.1}, so that the fitted model starts close to its reference
#'   distribution.
#' @param method optimisation method passed to \code{optim} for the numerical
#'   part of the M-step.
#' @param reltol convergence threshold on the change in the observed-data
#'   log-likelihood between successive EM iterations.
#' @param maxit maximum number of EM iterations.
#' @param hessian logical; if \code{TRUE} standard errors are computed by
#'   inverting the negative Hessian on the natural parameter scale.
#' @param max_y maximum number of summation terms.
#' @param betatol tolerance of the root-finder for the GC rate.
#' @param dtrunc small constant keeping \code{epsilon} inside
#'   \code{(dtrunc, 1 - dtrunc)} in the M-step.
#' @param verbose logical; if \code{TRUE} the iteration number,
#'   log-likelihood, mean posterior probability, \code{epsilon} and
#'   \code{delta} are printed at every EM iteration.
#' @param EM logical; if \code{TRUE} (the default) the EM algorithm is used.
#'   If \code{FALSE}, the observed-data log-likelihood is maximised directly.
#' @return A list with the estimates, fit statistics and the a posteriori
#'   probabilities of belonging to the contaminant component.
#' @export
mlecGCregEM <- function(formula, data, start = NULL, method = "Nelder-Mead",
                        reltol = 1e-10, maxit = 1000, hessian = TRUE,
                        max_y = 1000, betatol = 1e-6, dtrunc = 1e-6,
                        verbose = TRUE, EM = TRUE) {

  mf <- model.frame(formula, data)
  y  <- model.response(mf, "numeric")
  X  <- model.matrix(formula, data = data)
  n  <- length(y)
  p1 <- ncol(X)

  # ---- Q2: beta, alpha, log(delta) ----
  lc2 <- function(par, X, y, w) {
    beta_hat  <- par[1:p1]
    alpha_hat <- par[p1 + 1]
    delta_hat <- exp(par[p1 + 2])
    mu_hat    <- as.vector(exp(X %*% beta_hat))
    val <- (1 - w) * dGC(y, mu = mu_hat, alpha = alpha_hat,
                         log.p = TRUE, tol = betatol, max_y = max_y) +
      w            * dGC(y, mu = mu_hat, alpha = alpha_hat + delta_hat,
                         log.p = TRUE, tol = betatol, max_y = max_y)
    if (!is.finite(sum(val))) return(-1e10)
    sum(val)
  }

  # ---- observed-data log-likelihood, working scale ----
  cGCregML <- function(par, X, y) {
    beta_hat    <- par[1:p1]
    alpha_hat   <- par[p1 + 1]
    epsilon_hat <- plogis(par[p1 + 2])
    delta_hat   <- exp(par[p1 + 3])
    mu_hat      <- as.vector(exp(X %*% beta_hat))
    sum(dcGC(y, mu = mu_hat, alpha = alpha_hat, epsilon = epsilon_hat,
             delta = delta_hat, log = TRUE, tol = betatol, max_y = max_y))
  }

  # ---- observed-data log-likelihood, natural scale ----
  cGCregMLnat <- function(par, X, y) {
    beta_hat    <- par[1:p1]
    alpha_hat   <- par[p1 + 1]
    epsilon_hat <- par[p1 + 2]
    delta_hat   <- par[p1 + 3]
    if (epsilon_hat <= 0 || epsilon_hat >= 1) return(-1e10)
    mu_hat <- as.vector(exp(X %*% beta_hat))
    sum(dcGC(y, mu = mu_hat, alpha = alpha_hat, epsilon = epsilon_hat,
             delta = delta_hat, log = TRUE, tol = betatol, max_y = max_y))
  }

  # ---- starting values ----
  if (is.null(start)) {
    beta_hat  <- coef(glm(formula, family = poisson(), data = data))
    alpha_hat <- 0
    eps_w     <- qlogis(0.05)   # epsilon = 0.05
    logdelta  <- log(0.1)       # delta   = 0.1
    start <- c(beta_hat, alpha_hat, eps_w, logdelta)
  }

  if (EM == TRUE) {
    loglik    <- -1e13
    converged <- FALSE
    iter      <- 0
    pars      <- start
    wbar      <- NA

    while (!converged && iter < maxit) {
      iter <- iter + 1
      old.loglik <- loglik

      beta     <- pars[1:p1]
      alpha    <- pars[p1 + 1]
      eps_w    <- pars[p1 + 2]
      logdelta <- pars[p1 + 3]

      mu      <- as.vector(exp(X %*% beta))
      epsilon <- plogis(eps_w)
      delta   <- exp(logdelta)

      # ---- E-step ----
      wi <- epsilon * dGC(y, mu = mu, alpha = alpha + delta,
                          tol = betatol, max_y = max_y) /
        dcGC(y, mu = mu, alpha = alpha, epsilon = epsilon,
             delta = delta, tol = betatol, max_y = max_y)

      # ---- M-step 1: mixing proportion, closed form ----
      wbar        <- mean(wi)
      epsilon_hat <- min(max(wbar, dtrunc), 1 - dtrunc)
      eps_w_hat   <- qlogis(epsilon_hat)

      # ---- M-step 2: beta, alpha, log(delta) ----
      Q2start <- c(beta, alpha, logdelta)
      Q2 <- optim(par = Q2start, fn = lc2, X = X, y = y, w = wi, method = method,
                  control = list(fnscale = -1, maxit = maxit, reltol = 1e-5))

      beta_hat     <- Q2$par[1:p1]
      alpha_hat    <- Q2$par[p1 + 1]
      logdelta_hat <- Q2$par[p1 + 2]
      delta_hat    <- exp(logdelta_hat)

      mu_hat <- as.vector(exp(X %*% beta_hat))

      loglik <- sum(dcGC(y, mu = mu_hat, alpha = alpha_hat,
                         epsilon = epsilon_hat, delta = delta_hat,
                         log = TRUE, tol = betatol, max_y = max_y))

      if (abs(loglik - old.loglik) < reltol) converged <- TRUE
      if (verbose) print(c(iter = iter, loglik = loglik, wbar = wbar,
                           epsilon = epsilon_hat, delta = delta_hat))
      pars <- c(beta_hat, alpha_hat, eps_w_hat, logdelta_hat)
    }

  } else {
    fit <- optim(par = start, fn = cGCregML, X = X, y = y, method = method,
                 control = list(fnscale = -1, maxit = maxit, reltol = reltol))
    pars        <- fit$par
    beta_hat    <- pars[1:p1]
    alpha_hat   <- pars[p1 + 1]
    eps_w_hat   <- pars[p1 + 2]
    epsilon_hat <- plogis(eps_w_hat)
    delta_hat   <- exp(pars[p1 + 3])
    mu_hat      <- as.vector(exp(X %*% beta_hat))
    loglik      <- fit$value
    converged   <- (fit$convergence == 0L)
    iter        <- NA
    wbar        <- NA
  }

  # ---- relabel into epsilon < 1/2 (the log-likelihood is unchanged) ----
  if (epsilon_hat > 0.5) {
    alpha_hat   <- alpha_hat + delta_hat
    delta_hat   <- -delta_hat
    epsilon_hat <- 1 - epsilon_hat
  }

  # ---- a posteriori probabilities at the final estimates ----
  wi <- epsilon_hat * dGC(y, mu = mu_hat, alpha = alpha_hat + delta_hat,
                          tol = betatol, max_y = max_y) /
    dcGC(y, mu = mu_hat, alpha = alpha_hat, epsilon = epsilon_hat,
         delta = delta_hat, tol = betatol, max_y = max_y)

  # ---- standard errors ----
  if (hessian == TRUE) {
    pars.nat <- c(beta_hat, alpha_hat, epsilon_hat, delta_hat)
    hess <- optimHess(pars.nat, fn = cGCregMLnat, X = X, y = y)
    cov.mat <- try(base::solve(-hess), silent = TRUE)
    if (inherits(cov.mat, "try-error")) {
      results <- data.frame(Estimate = pars.nat)
      cov.mat <- NULL
    } else {
      std.errors <- suppressWarnings(sqrt(diag(cov.mat)))
      tvalue     <- pars.nat / std.errors
      pval       <- 2 * pt(abs(tvalue), df = n - length(pars.nat), lower.tail = FALSE)
      results    <- data.frame(Estimate = pars.nat, Std.Error = std.errors,
                               t.value = tvalue, P.t = round(pval, 5))
    }
  } else {
    results <- data.frame(Estimate = c(beta_hat, alpha_hat, epsilon_hat, delta_hat))
    cov.mat <- NULL
  }
  rownames(results) <- c(paste0("beta_", colnames(X)), "alpha", "epsilon", "delta")

  names(beta_hat) <- colnames(X)

  k    <- nrow(results)
  AIC  <- -2 * loglik + 2 * k
  BIC  <- -2 * loglik + log(n) * k
  HQIC <- -2 * loglik + 2 * k * log(log(n))

  list(
    results   = results,
    beta      = beta_hat,
    alpha     = alpha_hat,
    epsilon   = epsilon_hat,
    delta     = delta_hat,
    mu        = mu_hat,
    vcov      = cov.mat,
    posterior = wi,
    class     = ifelse(wi > 0.5, "atypical", "regular"),
    type      = if (delta_hat > 0) "outlier" else "inlier",
    loglik    = loglik,
    AIC       = AIC,
    BIC       = BIC,
    HQIC      = HQIC,
    wbar      = wbar,
    X         = X,
    y         = y,
    converged = converged,
    iter      = iter,
    EM        = EM
  )
}

#' Contaminated Conway-Maxwell-Poisson (cCMP) regression via the EM algorithm
#'
#' Maximum likelihood estimation of the cCMP regression model of
#' Section 3 using the expectation--maximisation (EM) algorithm, with a log
#' link for the mean. The mixing proportion \code{epsilon} has a closed-form
#' M-step; the remaining parameters are updated by numerical maximisation of
#' the conditional expectation of the complete-data log-likelihood.
#'
#' The two components share the mean \code{mu} and differ only in dispersion:
#' the reference component has dispersion \code{alpha} and the contaminant
#' \code{alpha + delta}. The sign of \code{delta} is unrestricted, so the
#' contaminant may be either more (\code{delta > 0}, outliers) or less
#' (\code{delta < 0}, inliers) dispersed than the reference. Internally the
#' algorithm works with \code{epsilon = plogis(.)} and \code{delta = exp(.)};
#' label switching is resolved after convergence by swapping the two
#' components whenever \code{epsilon > 1/2}, which flips the sign of
#' \code{delta} and leaves the log-likelihood unchanged.
#'
#' @inheritParams mlecGCregEM
#' @param betatol tolerance of the root-finder for the CMP rate.
#' @return A list with the estimates, fit statistics and the a posteriori
#'   probabilities of belonging to the contaminant component.
#' @export
mlecCMPregEM <- function(formula, data, start = NULL, method = "Nelder-Mead",
                         reltol = 1e-10, maxit = 1000, hessian = TRUE,
                         max_y = 1000000L, betatol = 1e-12, dtrunc = 1e-6,
                         verbose = TRUE, EM = TRUE) {

  mf <- model.frame(formula, data)
  y  <- model.response(mf, "numeric")
  X  <- model.matrix(formula, data = data)
  n  <- length(y)
  p1 <- ncol(X)

  # ---- Q2: beta, alpha, log(delta) ----
  lc2 <- function(par, X, y, w) {
    beta_hat  <- par[1:p1]
    alpha_hat <- par[p1 + 1]
    delta_hat <- exp(par[p1 + 2])
    mu_hat    <- as.vector(exp(X %*% beta_hat))
    val <- (1 - w) * dCMP(y, mu = mu_hat, alpha = alpha_hat,
                          log.p = TRUE, tol = betatol, max_y = max_y) +
      w            * dCMP(y, mu = mu_hat, alpha = alpha_hat + delta_hat,
                          log.p = TRUE, tol = betatol, max_y = max_y)
    if (!is.finite(sum(val))) return(-1e10)
    sum(val)
  }

  # ---- observed-data log-likelihood, working scale ----
  cCMPregML <- function(par, X, y) {
    beta_hat    <- par[1:p1]
    alpha_hat   <- par[p1 + 1]
    epsilon_hat <- plogis(par[p1 + 2])
    delta_hat   <- exp(par[p1 + 3])
    mu_hat      <- as.vector(exp(X %*% beta_hat))
    sum(dcCMP(y, mu = mu_hat, alpha = alpha_hat, epsilon = epsilon_hat,
              delta = delta_hat, log = TRUE, tol = betatol, max_y = max_y))
  }

  # ---- observed-data log-likelihood, natural scale ----
  cCMPregMLnat <- function(par, X, y) {
    beta_hat    <- par[1:p1]
    alpha_hat   <- par[p1 + 1]
    epsilon_hat <- par[p1 + 2]
    delta_hat   <- par[p1 + 3]
    if (epsilon_hat <= 0 || epsilon_hat >= 1) return(-1e10)
    mu_hat <- as.vector(exp(X %*% beta_hat))
    sum(dcCMP(y, mu = mu_hat, alpha = alpha_hat, epsilon = epsilon_hat,
              delta = delta_hat, log = TRUE, tol = betatol, max_y = max_y))
  }

  # ---- starting values ----
  if (is.null(start)) {
    beta_hat  <- coef(glm(formula, family = poisson(), data = data))
    alpha_hat <- 0
    eps_w     <- qlogis(0.05)   # epsilon = 0.05
    logdelta  <- log(0.1)       # delta   = 0.1
    start <- c(beta_hat, alpha_hat, eps_w, logdelta)
  }

  if (EM == TRUE) {
    loglik    <- -1e13
    converged <- FALSE
    iter      <- 0
    pars      <- start
    wbar      <- NA

    while (!converged && iter < maxit) {
      iter <- iter + 1
      old.loglik <- loglik

      beta     <- pars[1:p1]
      alpha    <- pars[p1 + 1]
      eps_w    <- pars[p1 + 2]
      logdelta <- pars[p1 + 3]

      mu      <- as.vector(exp(X %*% beta))
      epsilon <- plogis(eps_w)
      delta   <- exp(logdelta)

      # ---- E-step ----
      wi <- epsilon * dCMP(y, mu = mu, alpha = alpha + delta,
                           tol = betatol, max_y = max_y) /
        dcCMP(y, mu = mu, alpha = alpha, epsilon = epsilon,
              delta = delta, tol = betatol, max_y = max_y)

      # ---- M-step 1: mixing proportion, closed form ----
      wbar        <- mean(wi)
      epsilon_hat <- min(max(wbar, dtrunc), 1 - dtrunc)
      eps_w_hat   <- qlogis(epsilon_hat)

      # ---- M-step 2: beta, alpha, log(delta) ----
      Q2start <- c(beta, alpha, logdelta)
      Q2 <- optim(par = Q2start, fn = lc2, X = X, y = y, w = wi, method = method,
                  control = list(fnscale = -1, maxit = maxit, reltol = 1e-5))

      beta_hat     <- Q2$par[1:p1]
      alpha_hat    <- Q2$par[p1 + 1]
      logdelta_hat <- Q2$par[p1 + 2]
      delta_hat    <- exp(logdelta_hat)

      mu_hat <- as.vector(exp(X %*% beta_hat))

      loglik <- sum(dcCMP(y, mu = mu_hat, alpha = alpha_hat,
                          epsilon = epsilon_hat, delta = delta_hat,
                          log = TRUE, tol = betatol, max_y = max_y))

      if (abs(loglik - old.loglik) < reltol) converged <- TRUE
      if (verbose) print(c(iter = iter, loglik = loglik, wbar = wbar,
                           epsilon = epsilon_hat, delta = delta_hat))
      pars <- c(beta_hat, alpha_hat, eps_w_hat, logdelta_hat)
    }

  } else {
    fit <- optim(par = start, fn = cCMPregML, X = X, y = y, method = method,
                 control = list(fnscale = -1, maxit = maxit, reltol = reltol))
    pars        <- fit$par
    beta_hat    <- pars[1:p1]
    alpha_hat   <- pars[p1 + 1]
    eps_w_hat   <- pars[p1 + 2]
    epsilon_hat <- plogis(eps_w_hat)
    delta_hat   <- exp(pars[p1 + 3])
    mu_hat      <- as.vector(exp(X %*% beta_hat))
    loglik      <- fit$value
    converged   <- (fit$convergence == 0L)
    iter        <- NA
    wbar        <- NA
  }

  # ---- solver diagnostics at the final estimates (before relabelling) ----
  um <- unique(mu_hat)
  c1 <- comp_lambda2(um, rep(exp(-alpha_hat),               length(um)),
                     tol = betatol, max_y = max_y)
  c2 <- comp_lambda2(um, rep(exp(-(alpha_hat + delta_hat)), length(um)),
                     tol = betatol, max_y = max_y)

  # ---- relabel into epsilon < 1/2 (the log-likelihood is unchanged) ----
  if (epsilon_hat > 0.5) {
    alpha_hat   <- alpha_hat + delta_hat
    delta_hat   <- -delta_hat
    epsilon_hat <- 1 - epsilon_hat
  }

  # ---- a posteriori probabilities at the final estimates ----
  wi <- epsilon_hat * dCMP(y, mu = mu_hat, alpha = alpha_hat + delta_hat,
                           tol = betatol, max_y = max_y) /
    dcCMP(y, mu = mu_hat, alpha = alpha_hat, epsilon = epsilon_hat,
          delta = delta_hat, tol = betatol, max_y = max_y)

  # ---- standard errors ----
  if (hessian == TRUE) {
    pars.nat <- c(beta_hat, alpha_hat, epsilon_hat, delta_hat)
    hess <- optimHess(pars.nat, fn = cCMPregMLnat, X = X, y = y)
    cov.mat <- try(base::solve(-hess), silent = TRUE)
    if (inherits(cov.mat, "try-error")) {
      results <- data.frame(Estimate = pars.nat)
      cov.mat <- NULL
    } else {
      std.errors <- suppressWarnings(sqrt(diag(cov.mat)))
      tvalue     <- pars.nat / std.errors
      pval       <- 2 * pt(abs(tvalue), df = n - length(pars.nat), lower.tail = FALSE)
      results    <- data.frame(Estimate = pars.nat, Std.Error = std.errors,
                               t.value = tvalue, P.t = round(pval, 5))
    }
  } else {
    results <- data.frame(Estimate = c(beta_hat, alpha_hat, epsilon_hat, delta_hat))
    cov.mat <- NULL
  }
  rownames(results) <- c(paste0("beta_", colnames(X)), "alpha", "epsilon", "delta")

  names(beta_hat) <- colnames(X)

  k    <- nrow(results)
  AIC  <- -2 * loglik + 2 * k
  BIC  <- -2 * loglik + log(n) * k
  HQIC <- -2 * loglik + 2 * k * log(log(n))

  list(
    results   = results,
    beta      = beta_hat,
    alpha     = alpha_hat,
    nu        = exp(-alpha_hat),
    epsilon   = epsilon_hat,
    delta     = delta_hat,
    mu        = mu_hat,
    vcov      = cov.mat,
    posterior = wi,
    class     = ifelse(wi > 0.5, "atypical", "regular"),
    type      = if (delta_hat > 0) "outlier" else "inlier",
    loglik    = loglik,
    AIC       = AIC,
    BIC       = BIC,
    HQIC      = HQIC,
    wbar      = wbar,
    # solver_ok = all(c1$ok == 1L) && all(c2$ok == 1L),
    # truncated = any(c1$truncated == 1L) || any(c2$truncated == 1L),
    # maxresid  = max(abs(c(c1$resid, c2$resid))),
    X         = X,
    y         = y,
    converged = converged,
    iter      = iter,
    EM        = EM
  )
}
