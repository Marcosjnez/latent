# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026
#'
#' @title
#' Rotate factor loading and covariance matrices
#'
#' @description
#' \code{lrotate} rotates the factor loading and factor covariance matrices
#' supplied directly or extracted from a fitted \code{lcfa} object using an
#' orthogonal, oblique, or orthoblique projection and one or more rotation criteria.
#'
#' @usage
#' lrotate(fit = NULL, lambda = NULL, psi = NULL,
#'         projection = "oblq", rotation = "oblimin",
#'         se = TRUE, do.fit = TRUE, control = NULL, ..., start = NULL)
#'
#' @param fit Optional fitted object inheriting from class \code{"lcfa"}.
#' @param lambda Optional loading matrix or list of loading matrices. This is an
#'   alternative to supplying \code{fit}.
#' @param psi Optional factor covariance matrix or list of factor covariance
#'   matrices corresponding to \code{lambda}. If omitted, identity matrices are
#'   used. This argument cannot be used together with \code{fit}.
#' @param projection Character string. Available projections are
#'   \code{"orth"}, \code{"oblq"}, and \code{"poblq"}. With \code{"oblq"}
#'   (the default), supplying a non-NULL \code{oblique} block specification
#'   through \code{...} selects \code{"poblq"} internally. If \code{oblique}
#'   is omitted or NULL, the fully oblique projection is retained.
#' @param rotation A criterion name, a character vector of criterion names, or
#'   a named list of parameter lists. Vector entries apply to the full rotated
#'   loading matrix by default and their losses are summed. For a named list,
#'   names identify the criteria (duplicate names are allowed), and each list
#'   contains that component's arguments, optionally including \code{items}
#'   and \code{factors} to select rows and columns. Missing selectors use all
#'   rows or columns. See Details for defaults and target subsetting.
#' @param se Logical. If \code{TRUE} and \code{fit} is supplied, propagate
#'   standard errors from the fitted \code{lcfa} model to the rotated
#'   parameters. Standard errors are not available when matrices are supplied
#'   directly.
#' @param do.fit Logical. If \code{TRUE}, fit the rotation. If \code{FALSE},
#'   return the model specification. With a fitted \code{lcfa} input, the
#'   unrestricted specification used for derivative calculations is returned.
#' @param control List of optimization-control arguments.
#' @param start Optional named list of starting rotation matrices. Use
#'   \code{start = list(X = diag(2L))} to start a two-factor rotation at
#'   the identity. For multiple groups, use the corresponding block names,
#'   for example \code{X.Pasteur}. Supplied entries apply to every start.
#'   \code{NA} entries retain their randomly generated values.
#' @param ... Additional projection or rotation arguments shared by the
#'   components to which they apply. Component-specific arguments take
#'   precedence. Missing (or NULL) loading weights default to \code{1-target},
#'   and covariance weights to \code{1-psitarget}. Explicit weights, including
#'   zero matrices, are preserved. Group-specific lists are supported.
#'   The optional \code{oblique} argument specifies consecutive block sizes
#'   or lists of factor positions; see Details for its forms and validation.
#'
#' @details
#' A rotation chooses axes that make the loadings easier to interpret.
#' For example, varimax favors variation in squared loadings within each
#' factor. Target rotation fits a user-specified pattern by minimizing
#' \deqn{Q=\tfrac12\sum_{ij}[w_{ij}(\lambda_{ij}-t_{ij})]^2.}{
#' Q = sum((weight * (loadings - target))^2) / 2.}
#' Here each target and weight refer to a rotated loading. A zero weight
#' leaves the corresponding loading unrestricted by that criterion. The
#' fitted response covariance stays the same as the axes change because
#' the loadings and the factor covariance transform together.
#'
#' Parameter labels are generated from their block names, just as in the CFA
#' parameter constructor. Single-group labels have no group suffix, for example
#' \code{X[1,1]} and \code{lambda_rotated[1,1]}. Multiple groups use the
#' corresponding group names to keep parameter labels distinct.
#'
#' Fitted objects retain the estimated factor order and signs. For a sorted
#' display, use \code{latInspect()} with \code{sort = TRUE}. Standard errors
#' are computed in the original coordinates.
#'
#' All components are optimized simultaneously over the same rotation matrix.
#'   With row sets \eqn{I_s} and factor sets \eqn{J_s}, the total criterion is
#'   \deqn{Q(\Lambda,\Psi)=\sum_s Q_s(\Lambda_{I_s,J_s},\Psi_{J_s,J_s}).}
#'   Only \code{xtarget} uses the selected factor covariance matrix; other
#'   criteria use the loading submatrix only. Overlapping selections are
#'   allowed and their objective, gradient, and Hessian contributions are added.
#'   There is no automatic rescaling or averaging of the component criteria.
#'
#' \code{items} and \code{factors} accept positive integer positions, matrix
#'   row/column names, or logical vectors of the full corresponding length.
#'   Duplicated or empty selections are rejected. Selector order is retained.
#'   A target or weight matrix may have full loading-matrix dimensions, in which
#'   case it is subset automatically, or the selected submatrix's dimensions,
#'   in which case it is used in the supplied selector order. When both sizes
#'   coincide, it is treated as a full matrix. For \code{xtarget}, the same rule
#'   applies to the principal factor submatrices of \code{psitarget} and
#'   \code{psiweight}; \code{items} affects only the loading part.
#'
#' Defaults are resolved independently for each component and group.
#'   \code{geomin} defaults to \code{epsilon = 0.01}; \code{oblimin}
#'   defaults to \code{gamma = 0}. \code{alpha} is an alias for oblimin's
#'   \code{gamma}, not a component weight. Conflicting values supplied at the
#'   same level are rejected. The existing required arguments of other
#'   criteria remain required, including \code{k} for \code{cf},
#'   \code{epsilon} for \code{lclf}, and \code{w} for \code{xtarget}.
#'   A local NULL requests the criterion default rather than inheriting a
#'   shared value. Group-specific selectors or parameters may be supplied as
#'   lists with one entry per group, in the input group order.
#'
#' For target criteria the loss uses squared weighted residuals. To multiply a
#'   target loss by \eqn{c}, multiply its weight matrix by \eqn{\sqrt{c}}.
#'   For \code{xtarget}, scale both weight matrices to scale the entire term;
#'   its \code{w} remains the relative covariance-target weight. Sparse
#'   selections must jointly provide a sufficiently identified rotation for
#'   standard errors; selecting a submatrix alone does not guarantee this.
#'
#' \code{dataList$rotation} is a printable criterion label, while
#'   \code{dataList$rotation_spec} retains the vector or named-list
#'   specification. \code{modelInfo$rotation_components} records the resolved
#'   row/factor positions and parameters for each component in each group.
#'
#' Exactly one of \code{fit} and \code{lambda} must be supplied. Let \eqn{X}
#' be the rotation matrix and let \eqn{\Lambda_0}, \eqn{\Psi_0}, and
#' \eqn{\alpha_0} denote the unrotated factor loadings, factor covariance
#' matrix, and factor means. The rotated quantities are
#' \deqn{\Lambda_r=\Lambda_0X^{-T},}
#' \deqn{\Psi_r=X^T\Psi_0X,}
#' and
#' \deqn{\alpha_r=X^T\alpha_0.}
#' The derived quantities \code{latent_cov_rotated} and
#' \code{latent_means_rotated} equal \eqn{\Psi_r} and \eqn{\alpha_r},
#' respectively, in the rotation model.
#' For an orthogonal projection, \eqn{X^{-T}=X}. If \eqn{\Psi_0} is a fixed
#' identity matrix, \eqn{\Psi_r} is computed as \eqn{X^TX}.
#'
#' \strong{The oblique argument.} Supply \code{oblique} through \code{...}.
#' With \code{projection = "oblq"} (the default), omitting \code{oblique} or
#' setting it to NULL allows all factors to be oblique. A non-NULL block
#' specification changes the effective projection to \code{"poblq"} before
#' model construction, using the same validation and manifold as an explicit
#' \code{projection = "poblq"} call. Invalid block specifications are rejected
#' when the rotation model is constructed, not ignored.
#'
#' A numeric \code{oblique} vector gives the sizes of consecutive oblique
#' blocks. Each size must be a positive integer and their sum cannot exceed
#' the number of factors. For example, \code{oblique = c(2, 2)} specifies
#' blocks 1--2 and 3--4. Alternatively, a list gives explicit one-based factor
#' positions, for example \code{oblique = list(c(1, 3), c(2, 4))}.
#' Blocks must be non-empty and disjoint, and positions must lie within the
#' factor range; singleton blocks are allowed. Unlisted factors are mutually
#' orthogonal and orthogonal to all listed blocks. The factor order, parameter
#' labels, and target/weight indexing are unchanged. These constraints apply
#' to \eqn{X^TX}; the formula for \eqn{\Psi_r} above remains unchanged when
#' the input factor covariance is not the identity.
#'
#' Explicit \code{projection = "poblq"} still requires either \code{oblique}
#' or a \code{constraints} matrix supplied through \code{...}. To use a
#' \code{constraints} matrix, select \code{"poblq"} explicitly. The arguments
#' \code{constraints} and \code{oblique} cannot be used together, and a
#' non-NULL \code{oblique} is not allowed with \code{projection = "orth"}.
#'
#' A flat list of \code{oblique} position vectors specifies blocks shared by
#' all groups, even when its length equals the number of groups. Group-specific
#' blocks require an outer list with one block list per group, in input group
#' order: for example \code{list(list(c(1, 3), c(2, 4)), list(1:2, 3:4))}.
#' Previously used flat lists of group-specific block-size vectors must instead
#' be expressed as nested lists of explicit positions. A numeric size vector
#' shared by all groups retains its existing meaning.
#'
#' When \code{fit} is supplied, the returned object inherits from
#' \code{"multistep"} and the fitted \code{lcfa} object is stored in
#' \code{extra}. When matrices are supplied directly, the returned object
#' inherits only from \code{"latent"}; sampling uncertainty is not propagated
#' because no fitted source model is available.
#'
#' @return With \code{fit}, a \code{"multistep"} object retaining the
#'   source model in its \code{extra} slot. With \code{lambda}, a
#'   \code{"latent"} object containing the matrix-based rotation. Use
#'   \code{latInspect(result, "lambda")} and \code{latInspect(result, "psi")}
#'   to retrieve the rotated loadings and factor covariance.
#'
#' @examples
#' set.seed(1)
#' loadings <- cbind(c(.8, .7, .6, .2, .1, .2),
#'                   c(.2, .1, .2, .8, .7, .6))
#' fit <- lrotate(lambda = loadings, projection = "oblq",
#'                rotation = "oblimin", se = FALSE,
#'                control = list(rstarts = 1L))
#' L <- latInspect(fit, "lambda", sort = FALSE)[[1]]
#' Phi <- latInspect(fit, "psi", sort = FALSE)[[1]]
#' # The original factors have identity covariance by default
#' max(abs(L %*% Phi %*% t(L) - tcrossprod(loadings)))
#'
#' # Target the cross-loadings at zero, leaving the main loadings free
#' pattern <- cbind(c(1, 1, 1, 0, 0, 0), c(0, 0, 0, 1, 1, 1))
#' target_fit <- lrotate(lambda = loadings, rotation = "target",
#'                       target = pattern, weight = 1 - pattern, se = FALSE,
#'                       control = list(rstarts = 1L))
#' latInspect(target_fit, "lambda")
#'
#' @export
lrotate <- function(fit = NULL, lambda = NULL, psi = NULL,
                    projection = "oblq", rotation = "oblimin",
                    se = TRUE, do.fit = TRUE, control = NULL, ..., start = NULL) {

  #### Check input arguments ####

  fit_input <- !is.null(fit)
  matrix_input <- !is.null(lambda)

  if(fit_input == matrix_input) {
    stop("Supply exactly one of fit or lambda")
  }

  if(fit_input) {

    check_fit_lrotate(fit)

    if(!is.null(psi)) {
      stop("psi cannot be supplied together with fit")
    }

  } else {

    lambda <- check_lambda_lrotate(lambda)
    psi <- check_psi_lrotate(psi = psi,
                             lambda = lambda)

  }

  projection <- tolower(projection)
  rotation <- check_rotation_lrotate(rotation)
  rotation_names <- rotation_names_lrotate(rotation)
  rotation_label <- paste(rotation_names, collapse = " + ")

  supported_projection <- c("orth", "oblq", "poblq")

  if(!(projection %in% supported_projection)) {
    stop("Unknown projection: ", projection)
  }

  if(length(se) != 1L || !is.logical(se) || is.na(se)) {
    stop("se must be TRUE or FALSE")
  }

  if(length(do.fit) != 1L || !is.logical(do.fit) || is.na(do.fit)) {
    stop("do.fit must be TRUE or FALSE")
  }

  if(!is.null(control) && !is.list(control)) {
    stop("control must be NULL or a list")
  }

  if(is.null(control)) {
    control <- list()
  }

  start <- .start_from_control(start, control)
  control$start <- NULL

  #### Store original call ####

  mc <- match.call()

  #### Rotation-specific arguments ####

  dots <- list(...)

  if("sort" %in% names(dots)) {
    stop("sort is only available in latInspect().")
  }
  check_rotation_dots_lrotate(dots)

  # Defaults are applied separately after resolving each component and group.
  # In particular, a component's target must not inherit weights calculated
  # from a different target supplied through ... .

  projection <- resolve_projection_lrotate(projection = projection,
                                            dots = dots)

  #### Check control parameters ####

  control$penalties <- FALSE
  control$positive <- FALSE
  control$estimator <- rotation_label
  control$projection <- projection
  control <- lrotate_control(control)
  control$free_previous <- fit_input && !do.fit

  #### Create the dataList ####

  dataList <- create_lrotate_dataList(fit = fit,
                                      lambda = lambda,
                                      psi = psi,
                                      projection = projection,
                                      rotation = rotation_label)
  dataList$rotation_spec <- rotation

  input_args <- if(fit_input) {
    list(fit = fit)
  } else {
    list(lambda = lambda,
         psi = psi)
  }

  dataList$args <- c(input_args,
                     list(projection = projection,
                          rotation = rotation,
                          se = se,
                          do.fit = do.fit,
                          start = start,
                          control = control),
                     dots)

  #### Create the model ####

  full_model <- create_lrotate_model(dataList = dataList,
                                     control = control, start = start)

  #### Create the manifold, transformation, and estimator structures ####

  modelInfo <- create_lrotate_modelInfo(dataList = dataList,
                                        full_model = full_model,
                                        control = control,
                                        dots = dots)

  modelInfo$propagate_uncertainty <- fit_input
  modelInfo$step_labels <- modelInfo$parameters_labels

  object_class <- if(fit_input) "multistep" else "latent"
  extra <- if(fit_input) list(efa = fit) else list()

  #### Fit the model ####

  if(!do.fit) {

    result <- new(object_class,
                  version          = as.character(packageVersion("latent")),
                  call             = mc,
                  timing           = numeric(),
                  dataList         = dataList,
                  modelInfo        = modelInfo,
                  Optim            = list(),
                  parameters       = list(),
                  transformed_pars = list(),
                  extra            = extra)

    #### Result ####

    return(result)

  }

  Optim <- fit_lrotate(modelInfo = modelInfo)

  #### Process the outputs ####

  transformed_pars <- fill_in(modelInfo$trans,
                              Optim$transparameters)

  parameters <- transformed_pars[names(modelInfo$param)]

  #### latent object ####

  result <- new(object_class,
                version          = as.character(packageVersion("latent")),
                call             = mc,
                timing           = Optim$elapsed,
                dataList         = dataList,
                modelInfo        = modelInfo,
                Optim            = Optim,
                parameters       = parameters,
                transformed_pars = transformed_pars,
                extra            = extra)

  #### Standard errors ####

  if(fit_input && se) {

    data_param <- modelInfo$data_param
    rotated_parameters <- modelInfo$trans[
      unique(c(data_param$lambda_group,
               data_param$psi_group,
               data_param$alpha_group))
    ]

    result <- .fit_with_uncertainty(result, parameters = rotated_parameters)

  }

  #### Result ####

  return(result)

}
