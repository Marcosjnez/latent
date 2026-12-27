# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 06/09/2026

#### Function to create the control list of optimization parameters ####

lpoly_control <- function(control) {

  # Auxiliary function for lpoly.R.

  penalty_defaults <- list(
    logdet = list(w = 1e-03)
  )

  if(isFALSE(control$penalties)) {

    control$reg <- FALSE

  } else if(isTRUE(control$penalties)) {

    control$reg <- TRUE
    control$penalties <- penalty_defaults

  } else if(is.list(control$penalties)) {

    unknown <- setdiff(names(control$penalties), names(penalty_defaults))

    if(length(unknown) > 0L) {
      stop("Unknown penalty name(s): ", paste(unknown, collapse = ", "))
    }

    control$penalties <- utils::modifyList(penalty_defaults,
                                           control$penalties)

    if(!is.numeric(control$penalties$logdet$w) ||
       length(control$penalties$logdet$w) != 1L ||
       !is.finite(control$penalties$logdet$w) ||
       control$penalties$logdet$w <= 0) {
      stop("The logdet penalty weight must be a positive number")
    }

    control$reg <- TRUE

  } else {

    stop("penalties should be TRUE, FALSE, or a named list")

  }

  if(is.null(control$start)) {
    control$start <- NULL
  }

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
    # Step sizes should be small so thresholds remain close to sensible bounds.
    control$ss <- 0.001
  } else if(control$ss <= 0) {
    stop("ss must be a positive number")
  }

  # Keep the single-start optimizer; retain cores for polyfast preprocessing.
  control$rstarts <- 1L
  if(is.null(control$cores)) {
    control$cores <- 1L
  } else if(!is.numeric(control$cores) || length(control$cores) != 1L ||
            !is.finite(control$cores) || control$cores < 1 ||
            control$cores > .Machine$integer.max ||
            control$cores != floor(control$cores)) {
    stop("cores must be a positive integer")
  }
  control$cores <- as.integer(control$cores)

  #### Result ####

  return(control)

}
