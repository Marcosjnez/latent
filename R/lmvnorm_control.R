# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026

#### Function to create the control list ####

lmvnorm_control <- function(control) {

  if(is.null(control$opt)) control$opt <- "lbfgs"
  if(is.null(control$step_maxit)) control$step_maxit <- 30L
  if(is.null(control$c1)) control$c1 <- 0.5
  if(is.null(control$c2)) control$c2 <- 0.5
  if(is.null(control$step_eps)) control$step_eps <- 1e-09
  if(is.null(control$df_eps)) control$df_eps <- 1e-09
  if(is.null(control$M)) control$M <- 100L
  if(is.null(control$eps)) control$eps <- 1e-06
  if(is.null(control$ss_fac)) control$ss_fac <- 2
  if(is.null(control$maxit)) control$maxit <- 1000L
  if(is.null(control$rstarts)) control$rstarts <- 1L
  if(is.null(control$cores)) control$cores <- 1L
  if(is.null(control$tcg_maxit)) control$tcg_maxit <- 10L
  if(is.null(control$ss)) control$ss <- 0.001
  if(is.null(control$start)) control$start <- NULL

  if(control$step_maxit < 1L) stop("step_maxit must be positive")
  if(control$c1 < 0) stop("c1 must be non-negative")
  if(control$c2 < 0) stop("c2 must be non-negative")
  if(control$step_eps < 0) stop("step_eps must be non-negative")
  if(control$df_eps < 0) stop("df_eps must be non-negative")
  if(control$M < 1L) stop("M must be positive")
  if(control$eps < 0) stop("eps must be non-negative")
  if(control$ss_fac <= 1) stop("ss_fac must be larger than 1")
  if(control$maxit < 1L) stop("maxit must be positive")
  if(control$rstarts < 1L) stop("rstarts must be positive")
  if(control$cores < 1L) stop("cores must be positive")
  if(control$tcg_maxit < 1L) stop("tcg_maxit must be positive")
  if(control$ss <= 0) stop("ss must be positive")

  control$rstarts <- as.integer(control$rstarts)
  control$cores <- as.integer(control$cores)

  #### Result ####

  return(control)

}
