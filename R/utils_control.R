# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

#### Function to create the control list of optimization parameters ####

lcfa_control <- function(control) {

  #### Penalties ####

  penalty_defaults <- list(
    logdet = list(w = 1e-03)
  )

  if(!control$positive) {
    control$penalties <- FALSE
  }

  if(isFALSE(control$penalties)) {

    control$reg <- FALSE

  } else if(isTRUE(control$penalties)) {

    control$reg <- TRUE
    control$penalties <- penalty_defaults

  } else if(is.list(control$penalties)) {

    unknown_penalties <- setdiff(names(control$penalties),
                                 names(penalty_defaults))

    if(length(unknown_penalties) > 0L) {
      stop("Unknown penalty name(s): ",
           paste(unknown_penalties, collapse = ", "))
    }

    control$penalties <- utils::modifyList(penalty_defaults,
                                           control$penalties)

    if(!is.numeric(control$penalties$logdet$w) ||
       length(control$penalties$logdet$w) != 1L ||
       !is.finite(control$penalties$logdet$w) ||
       control$penalties$logdet$w <= 0) {
      stop("The logdet penalty w must be a positive number")
    }

    control$reg <- TRUE

  } else {

    stop("penalties should be TRUE, FALSE, or a named list")

  }

  #### Model controls ####

  if(is.null(control$free_S)) control$free_S <- FALSE
  if(is.null(control$free_taus)) control$free_taus <- FALSE
  if(is.null(control$free_M)) control$free_M <- FALSE
  if(is.null(control$deltaparam)) control$deltaparam <- FALSE
  if(is.null(control$orth.lambda)) control$orth.lambda <- FALSE

  if(length(control$orth.lambda) != 1L ||
     !is.logical(control$orth.lambda) ||
     is.na(control$orth.lambda)) {
    stop("orth.lambda must be TRUE or FALSE")
  }

  if(control$orth.lambda && !isTRUE(control$std.lv)) {
    stop("orth.lambda = TRUE requires std.lv = TRUE")
  }

  if(control$deltaparam && control$positive) {
    stop("With positive = TRUE, theta is estimated by LLt. ",
         "Use deltaparam = FALSE to estimate its residual variances.")
  }

  #### Optimizer ####

  if(is.null(control$opt)) {
    control$opt <- "lbfgs"
  }

  if(is.null(control$rstarts)) {

    if(control$positive) {
      control$rstarts <- 10L
    } else {
      control$rstarts <- 1L
    }

  } else if(control$rstarts < 1L ||
            !all(control$rstarts == as.integer(control$rstarts))) {
    stop("rstarts must be a positive integer")
  }

  if(is.null(control$step_maxit)) {
    control$step_maxit <- 30L
  } else if(control$step_maxit < 1L) {
    stop("step_maxit must be a positive integer")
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
  } else if(control$M < 0L) {
    stop("M must be a positive integer")
  }

  if(is.null(control$eps)) {
    control$eps <- 1e-06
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
  } else if(control$maxit < 0L) {
    stop("maxit must be a positive integer")
  }

  if(is.null(control$cores)) {
    control$cores <- 1L
  } else if(control$cores < 1L) {
    stop("cores must be a positive integer")
  }

  if(is.null(control$tcg_maxit)) {
    control$tcg_maxit <- 10L
  } else if(control$tcg_maxit < 1L) {
    stop("tcg_maxit must be a positive integer")
  }

  #### Result ####

  return(control)

}
