# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026
#'
#' Standard Errors for Latent Objects
#'
#' @param fit A fitted object inheriting from class \code{"latent"}.
#' @param type Character string selecting \code{"information"} or
#'   \code{"robust"} covariance estimation.
#' @param parameters Optional parameter specification.
#' @param digits Non-negative integer used to format parameter tables, or
#'   \code{NULL} to avoid rounding.
#' @param ... Additional arguments.
#'
#' @return A list containing parameter tables, standard errors, covariance
#'   matrices, and derivative information.
#'
#' @details
#' If \eqn{V} is the covariance of the requested estimates, the standard error
#' of estimate \eqn{j} is \eqn{\sqrt{V_{jj}}}{sqrt(V[j,j])}. For transformed
#' estimates the covariance is first propagated through their Jacobian. Rounding
#' with \code{digits} affects the tables. The numeric covariance retains its
#' precision. Model-specific methods handle uncertainty carried from earlier
#' fits and return the associated cross-stage matrices.
#'
#' @examples
#' fit <- pois_reg(c(1, 2, 3, 2))
#' uncertainty <- se(fit)
#' uncertainty$se
#' sqrt(diag(uncertainty$vcov))
#'
#' @aliases se
#' @param x Fitted model or collection of fitted models passed to the method.
#' @method se latent
#' @export
se.latent <- function(x, type = "information", parameters = NULL,
                      digits = 4L, ..., fit = x) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))

  #### Check inputs ####

  if(!inherits(fit, "latent")) {
    stop("fit must inherit from class 'latent'.")
  }

  if(length(fit@Optim$transparameters) == 0L) {
    stop("The latent object has not been fitted.")
  }

  if(is.null(parameters)) {

    # parameters <- fit@modelInfo$parameters_labels
    parameters <- fit@modelInfo$trans[names(fit@modelInfo$param)]

  } else {

    selected_parameters <- unique(unlist(parameters))

    if(!all(selected_parameters %in%
            fit@modelInfo$transparameters_labels)) {
      stop("Unknown parameters.")
    }

  }

  requested_type <- match.arg(tolower(type),
                              c("information", "robust"))

  if(!is.null(digits) &&
     (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
      digits < 0L || digits != as.integer(digits))) {
    stop("digits must be NULL or a non-negative integer.")
  }

  #### Covariance of the freely estimated parameters ####

  if(requested_type == "information") {
    base_VCOV <- information(fit)
  } else {
    base_VCOV <- robust(fit)
  }

  if(is.null(base_VCOV$VCOV)) {
    stop("The selected standard-error method did not return a VCOV matrix.")
  }

  #### Covariance of selected transformed parameters ####

  SE <- vcov(fit,
             parameters = parameters,
             v = base_VCOV$VCOV)

  actual_type <- base_VCOV$type
  if(is.null(actual_type)) {
    actual_type <- requested_type
  }

  #### Result ####

  result <- list(se = c(SE$se),
                 vcov = SE$vcov,
                 H = base_VCOV$H, B = base_VCOV$B, C = base_VCOV$C,
                 requested_type = requested_type,
                 type = actual_type)
  if(isTRUE(list(...)$.compact)) {
    result$free_VCOV <- base_VCOV$VCOV
    return(result)
  }
  result$VCOV <- result$vcov
  result$table_se <- fill_in(parameters, SE$se)
  result$table <- combine_est_se(fill_in(parameters, fit@Optim$transparameters),
                                 result$table_se, digits = digits)

  return(result)

}
