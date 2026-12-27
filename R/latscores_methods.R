#' @rdname latscores
#' @param type Only "prediction" is supported for score uncertainty.
#' @param digits Optional rounding of the displayed SE matrices, not the
#'   stored SE vector or covariance blocks. NULL returns full precision.
#' @param ... Reserved; unsupported arguments produce an error.
#' @param x Fitted model or collection of fitted models passed to the method.
#' @method se latscores
#' @export
se.latscores <- function(x, type = "prediction", digits = NULL, ..., fit = x) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))
  if (length(list(...))) stop("Unsupported arguments to se.latscores().")
  if (!identical(type, "prediction")) stop("Use type = 'prediction'; model-parameter uncertainty is not included.")
  out <- .latscores_uncertainty(fit)
  out$table_se <- .latscores_se_tables(fit, out$se)
  out$VCOV <- out$vcov
  out$case_pattern <- fit@Optim$case_pattern
  out$type <- "prediction"
  out$parameter_uncertainty <- FALSE
  if (!is.null(digits)) {
    if (!is.numeric(digits) || length(digits) != 1L || !is.finite(digits) ||
        digits < 0 || digits != as.integer(digits)) stop("digits must be NULL or a non-negative integer.")
    out$table_se <- lapply(out$table_se, round, digits = digits)
  }
  out
}

#' @rdname latscores
#' @param object A latscores object.
#' @param person Optional row number within group; return its q by q
#'   prediction-error covariance. Without person, return the compact nested
#'   list of covariance blocks; case-to-pattern indices are in Optim$case_pattern.
#' @param group Fitted group label or index; required for person in multigroup fits.
#' @method vcov latscores
#' @export
vcov.latscores <- function(object, person = NULL, group = NULL, ...) {
  if (length(list(...))) stop("Unsupported arguments to vcov.latscores().")
  covariance <- .latscores_uncertainty(object)$vcov
  if (is.null(person) && is.null(group)) return(covariance)
  if (is.null(group)) {
    if (object@dataList$ngroups > 1L) stop("Specify group for a multigroup score object.")
    group <- 1L
  }
  if (is.character(group)) group <- match(group, object@dataList$group_label)
  if (length(group) != 1L || !is.numeric(group) || !is.finite(group) ||
      group != as.integer(group) || group < 1L || group > object@dataList$ngroups) stop("Unknown group.")
  if (is.null(person)) return(covariance[[group]])
  if (!is.numeric(person) || length(person) != 1L || !is.finite(person) ||
      person != as.integer(person) || person < 1L || person > object@dataList$nobs[[group]]) stop("Invalid person row number.")
  block <- object@Optim$case_pattern[[group]][person]
  if (is.na(block)) stop("Prediction errors are unavailable when exogenous predictors are missing.")
  E <- covariance[[group]][[block]]
  if (is.null(E)) stop("This person has no scores under missing = 'complete'.")
  E
}

#' @rdname latscores
#' @param what One of "est", "scores", "se", "table_se", "table", "parameter_table", "vcov", "weights",
#'   "case.pattern", "structures", "param", "trans", or "model".
#' @param sort Apply the input model's display ordering and signs.
#' @method latInspect latscores
#' @export
latInspect.latscores <- function(x, what = "est", sort = TRUE, ..., fit = x, digits = 4L) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))
  if (!is.logical(sort) || length(sort) != 1L || is.na(sort)) stop("sort must be TRUE or FALSE.")
  if (!is.character(what) || length(what) != 1L || is.na(what)) stop("what must be one character string.")
  what <- tolower(what)
  if (what == "parameter_table") what <- "table"
  order_columns <- function(x, signed = TRUE) {
    if (sort) {
      for (g in seq_along(x)) {
        view <- fit@dataList$display[[g]]
        x[[g]] <- x[[g]][, view$index, drop = FALSE]
        if (signed) x[[g]] <- sweep(x[[g]], 2L, view$sign, "*")
      }
    }
    x
  }
  if (what == "model") return(fit@extra$model)
  if (what %in% c("jacob", "jacobian")) return(.latscores_no_derivatives(fit))
  if (what %in% c("case.pattern", "case_pattern")) return(fit@Optim$case_pattern)
  if (what == "structures") return(list(parameters = order_columns(fit@parameters),
    transformed_pars = order_columns(fit@transformed_pars),
    param = order_columns(fit@modelInfo$param, FALSE),
    trans = order_columns(fit@modelInfo$trans, FALSE)))
  if (what %in% c("param", "trans", "labels")) return(order_columns(fit@modelInfo$trans, FALSE))
  if (!length(fit@parameters)) stop("The score object has not been fitted.")
  kind <- switch(what, est =, estimates =, parameters =, scores =, fscores = "scores",
                  se =, table_se =, table = "se", vcov =, covariance = "vcov", weights = "weights",
                  stop("Unknown score inspection request: ", what))
  out <- switch(kind, scores = fit@parameters,
                 se = .latscores_se_tables(fit, .latscores_uncertainty(fit)$se),
                 vcov = vcov.latscores(fit), weights = fit@Optim$weights)
  if (kind %in% c("scores", "se")) {
    out <- order_columns(out, signed = kind == "scores")
  } else if (sort) {
    for (g in seq_along(out)) {
      index <- fit@dataList$display[[g]]$index
      sign <- fit@dataList$display[[g]]$sign
      out[[g]] <- lapply(out[[g]], function(x) {
        if (is.null(x)) return(NULL)
        if (kind == "vcov") return(x[index, index, drop = FALSE] * outer(sign, sign))
        sweep(x[, index, drop = FALSE], 2L, sign, "*")
      })
    }
  }
  if (what == "table") {
    return(utils::getFromNamespace("combine_est_se", "latent")(order_columns(fit@parameters), out, digits))
  }
  if (what %in% c("scores", "fscores", "se") && length(out) == 1L) return(out[[1L]])
  out
}
