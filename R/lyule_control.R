# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 17/08/2026

#### Function to create the control list of optimization parameters ####

lyule_control <- function(control) {

  # Auxiliary function for lyule.R.

  if(is.null(control$subfix)) {
    control$subfix <- ""
  }

  if(is.null(control$opt)) {
    control$opt <- "lbfgs"
  }

  if(is.null(control$step_maxit)) {
    control$step_maxit <- 30L
  } else if(control$step_maxit < 1L) {
    stop("step_maxit must be an integer greater than 0")
  }

  if(is.null(control$c1)) {
    control$c1 <- 0.5
  } else if(control$c1 < 0) {
    stop("c1 must be a positive number")
  }

  if(is.null(control$c2)) {
    control$c2 <- 0.5
  } else if(control$c2 < 0) {
    stop("c2 must be a positive number")
  }

  if(is.null(control$step_eps)) {
    control$step_eps <- 1e-09
  } else if(control$step_eps < 0) {
    stop("step_eps must be a positive number")
  }

  if(is.null(control$df_eps)) {
    control$df_eps <- 1e-09
  } else if(control$df_eps < 0) {
    stop("df_eps must be a positive number")
  }

  if(is.null(control$M)) {
    control$M <- 100L
  } else if(control$M < 1L) {
    stop("M must be a positive integer")
  }

  if(is.null(control$eps)) {
    control$eps <- 1e-04
  } else if(control$eps < 0) {
    stop("eps must be a positive number")
  }

  if(is.null(control$ss_fac)) {
    control$ss_fac <- 2
  } else if(control$ss_fac <= 1) {
    stop("ss_fac must be larger than 1")
  }

  if(is.null(control$maxit)) {
    control$maxit <- 1000L
  } else if(control$maxit < 1L) {
    stop("maxit must be a positive integer")
  }

  if(is.null(control$tcg_maxit)) {
    control$tcg_maxit <- 10L
  } else if(control$tcg_maxit < 1L) {
    stop("tcg_maxit must be a positive integer")
  }

  if(is.null(control$ss)) {
    control$ss <- 0.001
  } else if(control$ss <= 0) {
    stop("ss must be a positive number")
  }

  if(is.null(control$ipfp_maxit)) {
    control$ipfp_maxit <- 2000L
  } else if(control$ipfp_maxit < 1L) {
    stop("ipfp_maxit must be a positive integer")
  }

  if(is.null(control$ipfp_tol)) {
    control$ipfp_tol <- 1e-12
  } else if(control$ipfp_tol <= 0) {
    stop("ipfp_tol must be a positive number")
  }

  if(is.null(control$pinv_tol)) {
    control$pinv_tol <- 1e-12
  } else if(control$pinv_tol <= 0) {
    stop("pinv_tol must be a positive number")
  }

  # lyule uses direct estimation and therefore a single start and core.
  control$rstarts <- 1L
  control$cores <- 1L

  #### Result ####

  return(control)

}
