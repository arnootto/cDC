#' cDC: Contaminated Dispersed Count Regression Models
#'
#' Probability mass functions and maximum likelihood regression for the
#' Conway-Maxwell-Poisson (CMP) and Gamma-Count (GC) distributions and their
#' contaminated versions (cCMP, cGC), with dispersion \eqn{\alpha},
#' contamination proportion \eqn{\varepsilon} and contaminant delta
#' dispersion \eqn{\delta}.
#'
#' @docType package
#' @name cDC-package
#' @aliases cDC
#' @useDynLib cDC, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats model.response model.frame model.matrix coef glm poisson optim optimHess pt pgamma plogis qlogis
"_PACKAGE"
