# Author: Mauricio Garnier-Villarreal
# Modified by: Marcos Jimenez
# Modification date: 13/09/2026

#' Inspect Latent Model Results
#'
#' @param x A fitted latent model or collection of latent class models.
#' @param ... Arguments passed to the inspection method, including \code{what}.
#' @param sort Logical. Apply factor ordering/sign orientation or class ordering
#'   to the requested output. Defaults to TRUE. FALSE returns native outputs.
#' @param polish Logical. If TRUE, print HMM transition probabilities with
#'   descriptive headings. For posterior transitions the headings identify the
#'   trajectory and the two observation times. Defaults to FALSE.
#'
#' @details
#' Sorting never modifies the supplied object, its optimizer coordinates, or
#' its model information. All uncertainty calculations use the native fit.
#' \code{what = "structures"} returns the estimate and template structures;
#' \code{"param"} and \code{"trans"} return the corresponding label templates.
#' \code{"labels"} has the layout of \code{"est"} with original labels.
#' The actual transformed-estimate slot is named \code{transformed_pars}.
#' See \code{sort_latent()} for the ordering and sign conventions.
#' Unrotated requests keep native source coordinates. Standard errors are
#' never negated; inspected covariance matrices receive both axis signs.
#' A shared label with opposite display signs can occur twice in an inspected
#' covariance matrix, without inventing new labels. Previously saved objects
#' using constructor-side sorting should be refitted.
#' \code{"vcov"} and \code{"se"} return uncertainty for the reported parameters.
#' \code{"parameter_table"} combines estimates and standard errors and
#' \code{"table_se"} arranges standard errors in the parameter blocks.
#' \code{"table"} is also accepted except for latent class models, where it
#' denotes the response-pattern table. \code{"jacobian"} (or \code{"jacob"})
#' computes the dependency Jacobian in native transformation coordinates.
#'
#' @seealso \code{\link{latInspect.llca}}, \code{\link{latInspect.lcfa}},
#'   \code{\link{latInspect.lefa}}, \code{\link{sort_latent}}
#' @examples
#' fit <- lcfa(data = HolzingerSwineford1939,
#'             model = "visual =~ x1 + x2 + x3 + x4")
#' latInspect(fit, "lambda")
#' latInspect(fit, "theta")
#' latInspect(fit, "table_se")
#'
#' @return The requested model component, without altering \code{x}.
#' @export
latInspect <- function(x, ..., sort = TRUE, polish = FALSE) {

  if(!is.logical(polish) || length(polish) != 1L || is.na(polish)) {
    stop("polish must be TRUE or FALSE.")
  }

  # Previously saved temporal fits have the same slots as an llca fit.
  if(!missing(x) && inherits(x, "llhmm")) {
    class(x) <- methods::getClass("llca")@className
    return(latInspect.llca(x, ..., sort = sort, polish = polish))
  }
  if(!missing(x) && inherits(x, "llhmmlist")) {
    class(x) <- "llcalist"
    return(latInspect.llcalist(x, ..., sort = sort, polish = polish))
  }
  UseMethod("latInspect")

}

#' @rdname latInspect
#' @param fit A fitted latent model. This method also handles lrotate results,
#'   which inherit from \code{"latent"} or \code{"multistep"}.
#' @param what Character string identifying the requested component.
#' @param parameters Optional native parameter labels or list of label templates
#'   for inspecting uncertainty, tables, or a Jacobian.
#' @param digits Number of decimal places for the combined parameter table.
#'   Use \code{NULL} for full precision.
#' @method latInspect latent
#' @export
latInspect.latent <- function(x, what = "est", sort = TRUE, ..., fit = x,
                              parameters = NULL, digits = 4L) {
  if(!missing(fit) && !missing(x)) return(.match_legacy_model("fit"))

  if(!inherits(fit, "latent")) stop("fit must inherit from class 'latent'.")
  if(!is.character(what) || length(what) != 1L || is.na(what)) {
    stop("what must be a single character string.")
  }
  if(!is.logical(sort) || length(sort) != 1L || is.na(sort)) {
    stop("sort must be TRUE or FALSE.")
  }
  what <- tolower(what)
  if(what %in% c("jacob", "jacobian")) return(jacobian(fit, parameters = parameters))
  output <- if(sort) sort_latent(fit) else {
    list(parameters = fit@parameters, transformed_pars = fit@transformed_pars,
         param = fit@modelInfo$param, trans = fit@modelInfo$trans)
  }
  data_param <- fit@modelInfo$data_param
  rotation <- !is.null(data_param$X_group)
  source <- if(inherits(fit, "lefa")) lefa_source_lcfa(fit) else {
    if(rotation) fit@extra$efa else NULL
  }
  source_blocks <- character(0L)

  if(rotation) {

    latent_cov_group <- if(is.null(data_param$latent_cov_group)) {
      data_param$psi_group
    } else {
      data_param$latent_cov_group
    }
    latent_means_group <- if(is.null(data_param$latent_means_group)) {
      data_param$alpha_group
    } else {
      data_param$latent_means_group
    }

    blocks <- unique(c(data_param$lambda_group,
                       data_param$psi_group,
                       latent_cov_group,
                       data_param$alpha_group,
                       latent_means_group))

    if(inherits(source, "lcfa")) {
      source_data <- source@dataList$data_param
      source_excluded <- unique(c(source_data$lambda_group,
                                  source_data$psi_group,
                                  source_data$latent_cov_group,
                                  source_data$alpha_group,
                                  source_data$latent_means_group))
      source_blocks <- setdiff(names(latInspect(source, what = "est", sort = FALSE)),
                               source_excluded)
    }
    blocks <- c(blocks, source_blocks)
  } else if(inherits(fit, "lcfa")) {
    data_param <- fit@dataList$data_param
    blocks <- unique(c(data_param$lambda_group, data_param$alpha_group,
                       data_param$theta_group, data_param$psi_group,
                       data_param$nu_group, data_param$kappa_group,
                       data_param$delta_group))
  } else {
    blocks <- names(output$parameters)
  }

  if(what == "structures") {
    result <- output
  } else if(what == "param") {
    result <- output$param
  } else if(what == "trans") {
    result <- output$trans
  } else if(what %in% c("transparameters", "transformed_pars")) {
    result <- output$transformed_pars
  } else if(what == "labels") {
    result <- output$trans[intersect(blocks, names(output$trans))]
  } else if(what %in% c("est", "estimates", "parameters", "fixed")) {
    result <- output$transformed_pars[intersect(blocks, names(output$transformed_pars))]
  } else if(what %in% c("table", "parameter_table", "table_se")) {
    if(is.null(parameters)) {
      if(rotation && inherits(fit, "multistep")) {
        blocks <- names(.multistep_table_parameters(fit, lefa_rotated_parameters(fit)))
      } else if(inherits(fit, "lcfa")) {
        blocks <- unique(c(blocks, data_param$B_group, data_param$Gamma_group))
      }
      blocks <- intersect(blocks, names(output$trans))
      templates <- output$trans[blocks]
      estimates <- output$transformed_pars[blocks]
    } else {
      templates <- parameters
      estimates <- fill_in(templates, fit@Optim$transparameters)
    }
    errors <- fill_in(templates, .reported_uncertainty(fit, templates)$se)
    result <- if(what == "table_se") errors else combine_est_se(estimates, errors, digits = digits)
  } else if(what %in% c("se", "standard.errors", "standard_errors", "vcov", "covariance")) {

    # Obtain uncertainty from the original object before changing presentation.
    SE <- .reported_uncertainty(fit, parameters)
    covariance <- what %in% c("vcov", "covariance")
    result <- if(covariance) SE$vcov else SE$se
    if(is.null(result)) stop("No requested standard errors/covariance matrix is available.")

    if(sort && is.null(parameters) && !is.null(attr(output, "order", exact = TRUE))) {
      labels <- if(covariance) rownames(result) else names(result)
      if(is.null(labels)) stop("Standard-error outputs must have parameter labels.")
      templates <- output$trans[unique(c(intersect(blocks, names(output$trans)),
                                        names(output$trans)))]
      signs <- attr(output, "signs", exact = TRUE)
      mapping <- vector("list", length(templates))
      for(i in seq_along(templates)) {
        nm <- names(templates)[i]
        direction <- signs[[nm]]
        if(is.null(direction)) direction <- rep(1, length(templates[[i]]))
        mapping[[i]] <- data.frame(label = c(templates[[i]]), sign = c(direction),
                                   stringsAsFactors = FALSE)
      }
      mapping <- unique(do.call(rbind, mapping))
      mapping <- mapping[mapping$label %in% labels, , drop = FALSE]
      remaining <- setdiff(labels, mapping$label)
      mapping <- rbind(mapping, data.frame(label = remaining, sign = rep(1, length(remaining))))
      if(covariance) {
        result <- result[mapping$label, mapping$label, drop = FALSE]*
          outer(mapping$sign, mapping$sign)
      } else {
        result <- result[mapping$label]
      }
    }

  } else if(rotation && what %in% c("lambda", "loadings",
                                     "psi", "latent.cov", "latent_cov", "cov.lv", "cov_lv",
                                     "alpha", "latent.means", "latent_means", "mean.lv", "mean_lv",
                                     "x", "rotation", "rotation.matrix",
                                     "rotation_matrix", "xinv")) {

    selected <- switch(
      what,
      lambda =, loadings = data_param$lambda_group,
      psi = data_param$psi_group,
      latent.cov =, latent_cov =, cov.lv =, cov_lv = latent_cov_group,
      alpha = data_param$alpha_group,
      latent.means =, latent_means =, mean.lv =, mean_lv = latent_means_group,
      xinv = data_param$Xinv_group,
      data_param$X_group
    )
    result <- output$transformed_pars[intersect(selected, names(output$transformed_pars))]
  } else if(rotation && what %in% c("efa", "unrotated.fit", "unrotated_fit")) {
    if(is.null(source)) stop("No fitted source model was supplied to lrotate().")
    result <- source
  } else if(rotation && what %in% c("unrotated", "unrotated.est", "unrotated_est")) {
    result <- if(inherits(source, "lcfa")) latInspect(source, what = "est", sort = FALSE) else {
      fit@transformed_pars[c(data_param$ulambda_group, data_param$upsi_group,
                             data_param$ualpha_group)]
    }
  } else if(rotation && what %in% c("unrotated.lambda", "unrotated_lambda", "unrotated.psi",
                                     "unrotated_psi", "unrotated.alpha", "unrotated_alpha")) {
    selected <- if(grepl("lambda$", what)) data_param$ulambda_group else {
      if(grepl("psi$", what)) data_param$upsi_group else data_param$ualpha_group
    }
    result <- fit@transformed_pars[selected]
  } else if(rotation && what %in% c("rotation.loss", "rotation_loss")) {
    result <- fit@Optim$f
  } else if(rotation && inherits(source, "lcfa")) {
    result <- latInspect(source, what = what, sort = FALSE)
  } else {
    stop("Unknown request: ", what)
  }

  #### Result ####

  return(result)

}
