#' Gamma-Count (GC) regression
#'
#' Maximum likelihood estimation of the GC regression model with a log link
#' for the mean.
#'
#' @param formula a formula for the mean.
#' @param data a data frame.
#' @param start optional starting values.
#' @param method optimisation method passed to \code{optim}.
#' @param tol relative tolerance passed to \code{optim}.
#' @param max_y maximum number of summation terms.
#' @param maxit maximum number of iterations passed to \code{optim}.
#' @param betatol tolerance of the root-finder for the GC rate.
#' @param hessian logical; if \code{TRUE} standard errors are computed.
#' @return A list with the estimates and fit statistics.
#' @export
mleGCreg <- function(formula, data, start = NULL, method = "Nelder-Mead",
                     tol = 1e-12, max_y = 1000, maxit = 1000, betatol = 1e-12,
                     hessian = TRUE) {
  y  <- model.response(model.frame(formula, data))
  X  <- model.matrix(formula, data)
  n  <- length(y)
  p1 <- ncol(X)

  dGCLreg <- function(par, y) {
    beta  <- par[1:p1]
    alpha <- par[p1 + 1]
    mu    <- as.vector(exp(X %*% beta))
    return(sum(dGC(y, mu, alpha, log.p = TRUE, tol = betatol, max_y = max_y)))
  }

  if (is.null(start)) {
    beta0  <- coef(glm(formula, family = poisson(), data = data))
    alpha0 <- 0
    start  <- c(beta0, alpha0)
  }

  est <- optim(
    par     = start,
    fn      = dGCLreg,
    y       = y,
    method  = method,
    control = list(fnscale = -1, reltol = tol, maxit = maxit)
  )

  beta_hat  <- est$par[1:p1]
  alpha_hat <- est$par[p1 + 1]
  mu_hat    <- as.vector(exp(X %*% beta_hat))
  loglik    <- est$value
  k         <- p1 + 1

  # ---- standard errors ----
  if (hessian == TRUE) {
    pars <- c(beta_hat, alpha_hat)
    hess <- optimHess(pars, fn = dGCLreg, y = y)
    cov.mat <- try(base::solve(-hess), silent = TRUE)
    if (inherits(cov.mat, "try-error")) {
      results <- data.frame(Estimate = pars)
      cov.mat <- NULL
    } else {
      std.errors <- suppressWarnings(sqrt(diag(cov.mat)))
      tvalue     <- pars / std.errors
      pval       <- 2 * pt(abs(tvalue), df = n - k, lower.tail = FALSE)
      results    <- data.frame(Estimate = pars, Std.Error = std.errors,
                               t.value = tvalue, P.t = round(pval, 5))
    }
  } else {
    results <- data.frame(Estimate = c(beta_hat, alpha_hat))
    cov.mat <- NULL
  }
  rownames(results) <- c(paste0("beta_", colnames(X)), "alpha")

  names(beta_hat) <- colnames(X)

  list(
    results   = results,
    beta      = beta_hat,
    alpha     = alpha_hat,
    mu        = mu_hat,
    vcov      = cov.mat,
    loglik    = loglik,
    AIC       = -2 * loglik + 2 * k,
    BIC       = -2 * loglik + log(n) * k,
    HQIC      = -2 * loglik + 2 * k * log(log(n)),
    converged = (est$convergence == 0)
  )
}

#' Conway-Maxwell-Poisson (CMP) regression
#'
#' Maximum likelihood estimation of the CMP regression model with a log link
#' for the mean.
#'
#' @inheritParams mleGCreg
#' @param lamtol tolerance of the root-finder for the CMP rate.
#' @return A list with the estimates and fit statistics.
#' @export
mleCMPreg <- function(formula, data, start = NULL, method = "Nelder-Mead",
                      tol = 1e-10, maxit = 5000, lamtol = 1e-12,
                      max_y = 1000000L, hessian = TRUE) {

  y  <- model.response(model.frame(formula, data))
  X  <- model.matrix(formula, data)
  n  <- length(y)
  p1 <- ncol(X)

  dCMPLreg <- function(par, y) {
    beta  <- par[1:p1]
    alpha <- par[p1 + 1]
    mu <- as.vector(exp(X %*% beta))
    ll <- sum(dCMP(y, mu, alpha, log.p = TRUE, tol = lamtol, max_y = max_y))
    return(ll)
  }

  if (is.null(start)) {
    beta0  <- coef(glm(formula, family = poisson(), data = data))
    alpha0 <- 0
    start  <- c(beta0, alpha0)
  }

  est <- optim(
    par     = start,
    fn      = dCMPLreg,
    y       = y,
    method  = method,
    control = list(fnscale = -1, reltol = tol, maxit = maxit)
  )

  beta_hat  <- est$par[1:p1]
  alpha_hat <- est$par[p1 + 1]
  mu_hat    <- as.vector(exp(X %*% beta_hat))
  names(beta_hat) <- colnames(X)

  loglik <- est$value
  k      <- p1 + 1

  # ---- standard errors ----
  if (hessian == TRUE) {
    pars <- c(beta_hat, alpha_hat)
    hess <- optimHess(pars, fn = dCMPLreg, y = y)
    cov.mat <- try(base::solve(-hess), silent = TRUE)
    if (inherits(cov.mat, "try-error")) {
      results <- data.frame(Estimate = pars)
      cov.mat <- NULL
    } else {
      std.errors <- suppressWarnings(sqrt(diag(cov.mat)))
      tvalue     <- pars / std.errors
      pval       <- 2 * pt(abs(tvalue), df = n - k, lower.tail = FALSE)
      results    <- data.frame(Estimate = pars, Std.Error = std.errors,
                               t.value = tvalue, P.t = round(pval, 5))
    }
  } else {
    results <- data.frame(Estimate = c(beta_hat, alpha_hat))
    cov.mat <- NULL
  }
  rownames(results) <- c(paste0("beta_", colnames(X)), "alpha")

  um  <- unique(mu_hat)
  chk <- comp_lambda2(um, rep(exp(-alpha_hat), length(um)), tol = lamtol, max_y = max_y)

  list(
    results   = results,
    beta      = beta_hat,
    alpha     = alpha_hat,
    nu        = exp(-alpha_hat),
    mu        = mu_hat,
    vcov      = cov.mat,
    loglik    = loglik,
    AIC       = -2 * loglik + 2 * k,
    BIC       = -2 * loglik + log(n) * k,
    HQIC      = -2 * loglik + 2 * k * log(log(n)),
    solver_ok = all(chk$ok == 1L),
    truncated = any(chk$truncated == 1L),
    converged = (est$convergence == 0)
  )
}


