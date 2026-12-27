# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

#### Function to create the control list of optimization parameters ####

lca_control <- function(control, temporal = FALSE) {

  # Auxiliary function for lca.R

  # Control input

  penalty_defaults <- list(
    # beta  = list(alpha = 0, lambda = 0, power = 0),
    beta  = list(alpha = 0),
    class = list(alpha = 1),
    prob  = list(alpha = 1),
    var   = list(alpha = 1),
    Sigma = list(alpha = 1)
  )

  if(isFALSE(control$penalties)) {

    control$reg <- FALSE

  } else if(isTRUE(control$penalties)) {

    control$reg <- TRUE
    control$penalties <- penalty_defaults

  } else if(is.list(control$penalties)) {

    control$reg <- TRUE

    # Check that all supplied penalty names are valid
    unknown_penalties <- setdiff(names(control$penalties), names(penalty_defaults))

    if(length(unknown_penalties) > 0L) {
      stop(
        "Unknown penalty name(s): ",
        paste(unknown_penalties, collapse = ", ")
      )
    }

    # Fill missing penalty objects, while keeping user-specified values
    control$penalties <- utils::modifyList(
      penalty_defaults,
      control$penalties
    )

  } else {

    stop("penalties should be TRUE, FALSE, or a named list")

  }

  if(is.null(control$free_beta)) {
    control$free_beta <- TRUE
  }

  if(is.null(control$step_maxit)) {
    control$step_maxit <- 30L
  } else if(control$step_maxit < 1L) {
    stop("step_maxit must be an integer greater than 0")
  }

  if(is.null(control$c1)) {
    control$c1 <- 0.5
  } else if(control$c1 < 0L) {
    stop("c1 must be a positive number, preferable lower than c2")
  }

  if(is.null(control$c2)) {
    control$c2 <- 0.5
  } else if(control$c2 < 0L) {
    stop("c2 must be a positive number, preferable larger than c1")
  }

  if(is.null(control$step_eps)) {
    control$step_eps <- 1e-09
  } else if(control$step_eps < 0) {
    stop("step_eps must be a positive number, preferable close to 0")
  }

  if(is.null(control$df_eps)) {
    control$df_eps <- 1e-09
  } else if(control$df_eps < 0) {
    stop("df_eps must be a positive number, preferable close to 0")
  }

  if(is.null(control$eps)) {
    control$eps <- 1e-05
  } else if(control$eps < 0) {
    stop("eps must be a positive number, preferable close to 0")
  }

  if(is.null(control$M)) {
    control$M <- 100L
  } else if(control$M < 0L) {
    stop("M must be a positive integer")
  }

  if(is.null(control$ss_fac)) {
    control$ss_fac <- 2
  } else if(control$ss_fac <= 1) {
    stop("ss_fac must be a positive integer larger than 1")
  }

  if(is.null(control$maxit)) {
    control$maxit <- 1000L
  } else if(control$maxit < 0L) {
    stop("maxit must be a positive integer")
  }

  if(is.null(control$cores)) {
    control$cores <- max(1L, parallel::detectCores()-1L)
  } else if(control$cores < 1L) {
    stop("cores must be a positive integer")
  }

  if(is.null(control$opt)) {
    control$opt <- "lbfgs"
  } else if(control$opt == "newton") {
    if(is.null(control$tcg_maxit)) {
      control$tcg_maxit <- 100L
    } else if(control$tcg_maxit < 0L) {
      stop("tcg_maxit must be a positive integer")
    }
  }

  if(is.null(control$rstarts)) {
    control$rstarts <- 16L
  } else if(control$rstarts < 1L ||
            !all(control$rstarts == as.integer(control$rstarts))) {
    stop("rstarts must be a positive integer")
  }

  if(control$opt == "em") {

    control$estimator <- if(temporal) "lhmmEM" else "lcaEM"

    if(is.null(control$mstep_maxit)) {
      control$mstep_maxit <- 30L
    } else if(control$mstep_maxit < 1L) {
      stop("mstep_maxit must be an integer greater than 0")
    }

    if(is.null(control$mstep_eps)) {
      control$mstep_eps <- 1e-05
    } else if(control$mstep_eps < 0) {
      stop("mstep_eps must be a positive number, preferable close to 0")
    }

    if(is.null(control$mopt)) {
      control$mopt <- "grad"
    }

  } else {
    control$estimator <- if(temporal) "lhmm" else "lca"
  }

  return(control)

}
