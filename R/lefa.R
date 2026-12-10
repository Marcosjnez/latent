# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026
#'
#' Exploratory Factor Analysis
#'
#' Fit an exploratory factor analysis model by first estimating an orthogonal
#' factor model with \code{lcfa()} and subsequently rotating the fitted model
#' with \code{lrotate()}.
#'
#' @usage
#' lefa(data = NULL, nfactors = 1L, estimator = "ml",
#'      projection = "oblq", rotation = "oblimin",
#'      model = NULL, ordered = FALSE, group = NULL,
#'      sample.cov = NULL, sample.mean = NULL, sample.nobs = NULL,
#'      positive = FALSE, penalties = TRUE,
#'      missing = "pairwise.complete.obs",
#'      std.lv = TRUE, std.ov = TRUE,
#'      meanstructure = FALSE,
#'      parameterization = NULL,
#'      likelihood = NULL, se = TRUE,
#'      message = FALSE, do.fit = TRUE,
#'      mimic = "latent", control.efa = NULL,
#'      control.rotation = NULL, control.moments = NULL, ..., start = NULL)
#'
#' @param data Optional data frame or matrix containing the observed variables.
#'   Alternatively, sample.cov can be supplied.
#' @param nfactors Integer. Number of factors used when \code{model = NULL}.
#' @param estimator Estimation method passed to \code{lcfa()}.
#' @param projection Rotation projection passed to \code{lrotate()}. Available
#'   options are \code{"orth"}, \code{"oblq"}, and \code{"poblq"}. With
#'   \code{"oblq"} (the default), a non-NULL \code{oblique} argument supplied
#'   through \code{...} selects \code{"poblq"} internally. If \code{oblique}
#'   is omitted or NULL, all factors are allowed to be oblique.
#' @param rotation A criterion name, character vector, or named list of
#'   component parameter lists passed to \code{lrotate()}. Multiple components
#'   are summed. Each list component can select \code{items} and \code{factors};
#'   repeated criterion names are supported. See \code{lrotate()} for details.
#' @param model Optional lavaan model syntax. If \code{NULL}, an exploratory
#'   loading model is generated automatically. By default, the loading matrix is
#'   dense, its columns are mutually orthogonal, and their norms are unrestricted
#'   (\code{control.efa$orth.lambda = TRUE}). Set this control to FALSE to use
#'   a lower-triangular loading matrix.
#'   Orthogonal loading columns require \code{std.lv = TRUE}.
#' @param ordered Logical value indicating whether indicators are ordinal. The
#'   character value \code{"yule"} requests Yule correlations.
#' @param group Optional character string identifying the grouping variable.
#' @param sample.cov Optional sample covariance matrix or list of covariance
#'   matrices passed to \code{lcfa()}.
#' @param sample.mean Optional sample mean vector or list of vectors passed to
#'   \code{lcfa()}.
#' @param sample.nobs Optional number of observations passed to \code{lcfa()}.
#' @param positive Logical. If \code{TRUE}, use the sparse Cholesky
#'   parameterization for the residual covariance matrix of the unrotated model.
#' @param penalties Logical value or list controlling regularization in
#'   \code{lcfa()}.
#' @param missing Missing-data method passed to \code{lcfa()}.
#' @param std.lv Logical. Standardize latent variables in the unrotated model.
#'   It must be \code{TRUE} when \code{control.efa$orth.lambda = TRUE}, so the
#'   factor covariance matrix is fixed to the identity and factor scale is
#'   represented by the unrestricted column norms of the loading matrix.
#' @param std.ov Logical. Standardize observed variables in the unrotated model.
#' @param meanstructure Logical. Estimate the observed-variable mean structure.
#' @param parameterization Optional parameterization passed to \code{lcfa()}.
#' @param likelihood Character string controlling the likelihood convention in
#'   \code{lcfa()}.
#' @param se Logical or character controlling standard errors in \code{lcfa()}.
#' @param message Logical. Print progress messages during CFA estimation.
#' @param do.fit Logical. If \code{FALSE}, return the unrotated \code{lcfa}
#'   model specification without fitting or rotation.
#' @param mimic Retained for backward compatibility. Only \code{"latent"} is
#'   currently supported.
#' @param control.efa Optional list of controls passed to \code{lcfa()}. The
#'   defaults are \code{rstarts = 3L}, \code{se_method = "KKT"}, and
#'   \code{orth.lambda = TRUE}.
#' @param control.rotation Optional list of controls passed to \code{lrotate()}.
#'   The defaults are \code{rstarts = 10L} and
#'   \code{se_method = "KKT"}.
#' @param control.moments Optional named list passed to \code{lcfa()}'s
#'   sample-moment estimators, independently of \code{control.efa} and
#'   \code{control.rotation}. For example, \code{list(cores = 4L)} controls
#'   \code{polyfast()} polychoric estimation. The two-step ACOV does not use
#'   \code{cores} or explicit OpenMP. NULL uses the moment estimators' defaults.
#'   See \code{lcfa()} for details.
#' @param start Optional named list of starting values for the unrotated
#'   model and the rotation. For example, \code{start = list(lambda = L,
#'   X = diag(2))} supplies initial loadings and a two-factor rotation
#'   matrix. In a multigroup model, append the group label to the block name,
#'   for example \code{lambda.Pasteur} or \code{X.Pasteur}. Rotation starts
#'   are used when \code{do.fit = TRUE}.
#' @param ... Additional arguments. CFA/lavaan arguments are passed to
#'   \code{lcfa()}; arguments required by the selected rotation criterion or
#'   projection are passed only to \code{lrotate()}. This includes the optional
#'   \code{oblique} block specification described in Details, which is never
#'   passed to \code{lcfa()}.
#'
#' @details
#' A common factor model represents the indicator covariance as
#' \deqn{\Sigma=\Lambda\Phi\Lambda^\top+\Theta.}{
#' Sigma = Lambda Phi Lambda' + Theta.}
#' The first term is the covariance explained by the factors. The diagonal
#' of \eqn{\Theta} contains the item-specific variances. For correlated
#' factors, an item's common variance is the corresponding diagonal of
#' \eqn{\Lambda\Phi\Lambda^\top}{Lambda Phi Lambda'}, including cross-products
#' between loadings. In particular, summing squared loadings gives that
#' common variance when the factors are orthonormal.
#'
#' Extraction estimates the common covariance under an identifying set of
#' constraints. Rotation then chooses axes according to the supplied
#' criterion. For an invertible rotation \eqn{X}, the rotated loadings
#' \eqn{\Lambda X^{-\top}}{Lambda X^(-T)} and covariance
#' \eqn{X^\top\Phi X}{X' Phi X} reproduce the same common covariance.
#' Consequently the extraction determines overall fit, and the rotation
#' determines how to interpret the columns. See \code{\link{lrotate}}.
#'
#' Fitted objects retain the estimated factor order and signs. For a sorted
#' display, use \code{latInspect()} with \code{sort = TRUE}. Standard errors
#' are computed in the original coordinates.
#'
#' Two equivalent identification schemes are available for the unrotated EFA
#' model. With \code{control.efa$orth.lambda = FALSE}, the model uses a
#' lower-triangular loading matrix and an identity factor covariance matrix.
#' The default, \code{control.efa$orth.lambda = TRUE}, makes every
#' loading free. The factor covariance matrix remains the identity, and only
#' the off-diagonal elements of \eqn{\Lambda^\top\Lambda} are constrained to
#' zero. The column norms of \eqn{\Lambda} remain free. The \eqn{q(q-1)/2}
#' orthogonality constraints replace the same number of lower-triangular zeros,
#' so both schemes have the same effective number of parameters.
#'
#' \strong{The oblique argument.} Supply \code{oblique} through \code{...}.
#' With \code{projection = "oblq"} (the default), an omitted or NULL
#' \code{oblique} retains the fully oblique projection. A non-NULL block
#' specification selects \code{"poblq"} internally before CFA and rotation
#' arguments are separated. The resulting rotation is the same as explicitly
#' requesting \code{projection = "poblq"} with that block specification.
#'
#' A numeric vector specifies the sizes of consecutive oblique blocks; each
#' size must be a positive integer and their sum cannot exceed the number of
#' factors. For example, \code{oblique = c(2, 2)} defines blocks 1--2 and 3--4.
#' A list instead gives explicit one-based factor positions, such as
#' \code{oblique = list(c(1, 3), c(2, 4))}. Blocks must be non-empty and
#' disjoint, and positions must lie within the factor range; singleton blocks
#' are allowed. Any unlisted factors are mutually orthogonal and orthogonal
#' to every listed block. Factor order and target/weight indexing are unchanged.
#' Invalid block specifications are rejected when the rotation model is
#' constructed, rather than reverting to a fully oblique rotation.
#'
#' Numeric block-size vectors and flat lists of factor-position vectors are
#' shared by all groups. For group-specific blocks, use an outer list with one
#' block list per group, in input group order; for example,
#' \code{list(list(c(1, 3), c(2, 4)), list(1:2, 3:4))} for two groups.
#' See \code{lrotate()} for further details about group-specific arguments.
#'
#' Explicit \code{projection = "poblq"} still requires either \code{oblique}
#' or a \code{constraints} matrix supplied through \code{...}. To use a
#' \code{constraints} matrix for rotation, select \code{"poblq"} explicitly.
#' These two arguments cannot be used together. A non-NULL \code{oblique}
#' is not allowed with \code{projection = "orth"}. As before,
#' \code{do.fit = FALSE} returns only the unrotated CFA specification; no
#' rotation model is constructed in that case.
#'
#' @return A fitted object of class \code{"lefa"}. The unrotated
#'   \code{lcfa} object is stored in its \code{extra} slot. If
#'   \code{do.fit = FALSE}, the unfitted \code{lcfa} specification is returned.
#'
#' @examples
#' set.seed(1)
#' items <- HolzingerSwineford1939[paste0("x", 1:6)]
#' fit <- lefa(data = items, nfactors = 2L, rotation = "oblimin",
#'             se = FALSE, control.rotation = list(rstarts = 1L))
#' latInspect(fit, "lambda")         # Rotated loadings
#' latInspect(fit, "psi")            # Correlation between rotated factors
#' getfit(fit)[c("chisq", "dof")]    # Fit of the extracted model
#'
#' @export
lefa <- function(data = NULL, nfactors = 1L, estimator = "ml",
                 projection = "oblq", rotation = "oblimin",
                 model = NULL, ordered = FALSE, group = NULL,
                 sample.cov = NULL, sample.mean = NULL, sample.nobs = NULL,
                 positive = FALSE, penalties = TRUE,
                 missing = "pairwise.complete.obs",
                 std.lv = TRUE, std.ov = TRUE,
                 meanstructure = FALSE,
                 parameterization = NULL,
                 likelihood = NULL, se = TRUE,
                 message = FALSE, do.fit = TRUE,
                 mimic = "latent", control.efa = NULL,
                 control.rotation = NULL, control.moments = NULL,
                 ..., start = NULL) {

  #### Check input arguments ####

  if(is.null(data) && is.null(sample.cov)) {
    stop("Either data or sample.cov must be provided")
  }

  if(!is.null(data) && !is.data.frame(data) && !is.matrix(data)) {
    stop("data must be NULL, a data.frame, or a matrix")
  }

  if(!is.null(control.efa) && !is.list(control.efa)) {
    stop("control.efa must be NULL or a list")
  }

  if(!is.null(control.rotation) && !is.list(control.rotation)) {
    stop("control.rotation must be NULL or a list")
  }

  control.moments <- normalize_control_moments(control.moments)

  if(!is.null(model) &&
     (!is.character(model) || length(model) < 1L)) {
    stop("model must be NULL or lavaan model syntax")
  }

  if(!is.null(group) &&
     (!is.character(group) || length(group) != 1L || is.na(group))) {
    stop("group must be NULL or the name of one grouping variable")
  }

  if(length(positive) != 1L ||
     !is.logical(positive) ||
     is.na(positive)) {
    stop("positive must be TRUE or FALSE")
  }

  if(length(std.lv) != 1L ||
     !is.logical(std.lv) ||
     is.na(std.lv)) {
    stop("std.lv must be TRUE or FALSE")
  }

  if(length(std.ov) != 1L ||
     !is.logical(std.ov) ||
     is.na(std.ov)) {
    stop("std.ov must be TRUE or FALSE")
  }

  if(length(meanstructure) != 1L ||
     !is.logical(meanstructure) ||
     is.na(meanstructure)) {
    stop("meanstructure must be TRUE or FALSE")
  }

  if(length(message) != 1L ||
     !is.logical(message) ||
     is.na(message)) {
    stop("message must be TRUE or FALSE")
  }

  if(length(do.fit) != 1L ||
     !is.logical(do.fit) ||
     is.na(do.fit)) {
    stop("do.fit must be TRUE or FALSE")
  }

  estimator <- tolower(estimator)
  projection <- tolower(projection)
  rotation <- check_rotation_lrotate(rotation)
  missing <- tolower(missing)

  supported_projection <- c("orth", "oblq", "poblq")

  if(!(projection %in% supported_projection)) {
    stop("Unknown projection: ", projection)
  }

  if(length(mimic) != 1L ||
     !is.character(mimic) ||
     is.na(mimic) ||
     tolower(mimic) != "latent") {
    stop("Only mimic = 'latent' is currently supported")
  }

  if(is.null(model)) {

    if(length(nfactors) != 1L ||
       !is.numeric(nfactors) ||
       is.na(nfactors) ||
       nfactors < 1 ||
       nfactors != as.integer(nfactors)) {
      stop("nfactors must be a positive integer")
    }

    nfactors <- as.integer(nfactors)

  }

  if(is.null(control.efa)) {
    control.efa <- list()
  }

  if(is.null(control.rotation)) {
    control.rotation <- list()
  }

  if(is.null(control.efa$orth.lambda)) {
    control.efa$orth.lambda <- TRUE
  }

  if(length(control.efa$orth.lambda) != 1L ||
     !is.logical(control.efa$orth.lambda) ||
     is.na(control.efa$orth.lambda)) {
    stop("control.efa$orth.lambda must be TRUE or FALSE")
  }

  if(is.null(control.efa$rstarts)) {
    control.efa$rstarts <- 3L
  }

  if(is.null(control.efa$se_method)) {
    control.efa$se_method <- "KKT"
  }

  if(is.null(control.rotation$rstarts)) {
    control.rotation$rstarts <- 10L
  }

  if(is.null(control.rotation$se_method)) {
    control.rotation$se_method <- "KKT"
  }

  orth.lambda <- control.efa$orth.lambda

  if(orth.lambda && !std.lv) {
    stop("control.efa$orth.lambda = TRUE requires std.lv = TRUE")
  }

  #### Store original call ####

  mc <- match.call()

  #### Additional arguments ####

  dots <- list(...)

  if("sort" %in% names(dots)) {
    stop("sort is only available in latInspect().")
  }

  if(length(dots) > 0L) {

    dot_names <- names(dots)

    if(is.null(dot_names) ||
       any(is.na(dot_names)) ||
       any(dot_names == "")) {
      stop("All arguments supplied through ... must be named")
    }

    if(anyDuplicated(dot_names)) {
      stop("Arguments supplied through ... must have unique names")
    }

    obsolete_controls <- intersect(dot_names,
                                   c("control", "rotation.control"))

    if(length(obsolete_controls) > 0L) {
      stop("Use control.efa and control.rotation instead of ",
           paste(obsolete_controls, collapse = " and "))
    }

  }

  projection <- resolve_projection_lrotate(projection = projection,
                                            dots = dots)

  dots_split <- split_dots_lefa(dots = dots,
                                projection = projection,
                                rotation = rotation)

  if(!is.null(start)) {
    .check_start(start)
    rotation_block <- names(start) == "X" | startsWith(names(start), "X.")
    if(any(rotation_block)) dots_split$rotation$start <- start[rotation_block]
    if(any(!rotation_block)) dots_split$cfa$start <- start[!rotation_block]
  }

  #### Create the EFA model ####

  efa_model <- create_lefa_model(data = data,
                                 sample.cov = sample.cov,
                                 nfactors = nfactors,
                                 model = model,
                                 group = group,
                                 orth.lambda = orth.lambda)

  #### Fit the orthogonal factor model ####

  efa_fit <- fit_lefa_cfa(data = data,
                          model = efa_model,
                          estimator = estimator,
                          ordered = ordered,
                          group = group,
                          sample.cov = sample.cov,
                          sample.mean = sample.mean,
                          sample.nobs = sample.nobs,
                          positive = positive,
                          penalties = penalties,
                          missing = missing,
                          std.lv = std.lv,
                          std.ov = std.ov,
                          meanstructure = meanstructure,
                          parameterization = parameterization,
                          likelihood = likelihood,
                          se = se,
                          message = message,
                          do.fit = do.fit,
                          control.efa = control.efa,
                          dots = dots_split$cfa,
                          control.moments = control.moments)

  #### Return the unfitted model ####

  if(!do.fit) {

    #### Result ####

    return(efa_fit)

  }

  #### Rotate the factor solution ####

  rotation_fit <- fit_lefa_rotation(fit = efa_fit,
                                    projection = projection,
                                    rotation = rotation,
                                    control.rotation = control.rotation,
                                    se = !isFALSE(se),
                                    dots = dots_split$rotation)

  result <- as_lefa(rotation_fit, call = mc)

  #### Result ####

  return(result)

}

#### Function to create an lefa object ####

as_lefa <- function(fit, call) {

  fit@dataList$lefa_call <- call

  result <- new("lefa",
                version          = fit@version,
                call             = fit@call,
                timing           = fit@timing,
                dataList         = fit@dataList,
                modelInfo        = fit@modelInfo,
                Optim            = fit@Optim,
                parameters       = fit@parameters,
                transformed_pars = fit@transformed_pars,
                uncertainty      = .fit_uncertainty(fit),
                extra            = fit@extra)

  #### Result ####

  return(result)

}

#### Function to split CFA and rotation arguments ####

split_dots_lefa <- function(dots, projection, rotation) {

  rotation_names <- unique(unlist(lapply(rotation_names_lrotate(rotation),
                                         rotation_parameters_lrotate),
                                  use.names = FALSE))

  if(projection == "poblq") {
    rotation_names <- c(rotation_names, "constraints", "oblique")
  }

  # oblique is always a rotation argument, including an explicit NULL.
  # Never pass it to lcfa() when the fully oblique projection is retained.
  rotation_names <- unique(c(rotation_names, "oblique"))

  if(projection != "poblq" &&
     is.matrix(dots[["constraints"]])) {
    dots$constraints <- NULL
  }

  rotation_dots <- dots[intersect(names(dots), rotation_names)]

  cfa_names <- setdiff(names(dots),
                       c(rotation_names, "orthogonal"))

  cfa_dots <- dots[cfa_names]

  result <- list(
    cfa = cfa_dots,
    rotation = rotation_dots
  )

  #### Result ####

  return(result)

}

#### Function to create the exploratory factor model ####

create_lefa_model <- function(data, sample.cov, nfactors, model, group,
                              orth.lambda) {

  if(!is.null(model)) {

    #### Result ####

    return(model)

  }

  if(is.null(data)) {

    if(is.list(sample.cov)) {
      model_data <- sample.cov[[1L]]
    } else {
      model_data <- sample.cov
    }

  } else {

    model_data <- data

  }

  if(!is.null(group) && !is.null(data)) {

    if(is.null(colnames(model_data)) ||
       !(group %in% colnames(model_data))) {
      stop("The grouping variable is not present in data")
    }

    model_columns <- setdiff(colnames(model_data), group)

    if(length(model_columns) == 0L) {
      stop("No observed variables remain after removing the grouping variable")
    }

    model_data <- model_data[, model_columns, drop = FALSE]

  }

  if(orth.lambda) {

    model <- make_dense_lavaan(data = model_data,
                               nfactors = nfactors)

  } else {

    model <- make_lowerdiag_lavaan(data = model_data,
                                   nfactors = nfactors)

  }

  #### Result ####

  return(model)

}

#### Function to fit the orthogonal CFA representation ####

fit_lefa_cfa <- function(data, model, estimator,
                         ordered, group,
                         sample.cov, sample.mean, sample.nobs,
                         positive, penalties,
                         missing, std.lv, std.ov,
                         meanstructure, parameterization,
                         likelihood, se, message,
                         do.fit, control.efa,
                         dots, control.moments = NULL) {

  args <- list(
    data = data,
    model = model,
    estimator = estimator,
    ordered = ordered,
    group = group,
    sample.cov = sample.cov,
    sample.mean = sample.mean,
    sample.nobs = sample.nobs,
    positive = positive,
    penalties = penalties,
    missing = missing,
    std.lv = std.lv,
    std.ov = std.ov,
    meanstructure = meanstructure,
    parameterization = parameterization,
    likelihood = likelihood,
    se = se,
    message = message,
    do.fit = do.fit,
    control = control.efa,
    control.moments = control.moments,
    orthogonal = TRUE
  )

  args <- c(args, dots)

  result <- do.call("lcfa", args)

  #### Result ####

  return(result)

}

#### Function to determine whether rotation is required ####

rotate_lefa <- function(fit) {

  nfactors <- unlist(fit@dataList$nfactors,
                     use.names = FALSE)

  result <- any(nfactors > 1L)

  #### Result ####

  return(result)

}

#### Function to fit the rotation ####

fit_lefa_rotation <- function(fit, projection, rotation,
                              control.rotation, se, dots) {

  args <- list(
    fit = fit,
    projection = projection,
    rotation = rotation,
    se = se,
    do.fit = TRUE,
    control = control.rotation
  )

  args <- c(args, dots)

  result <- do.call("lrotate", args)

  #### Result ####

  return(result)

}
