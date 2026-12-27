# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026
#'
#' Convert a Fitted lcfa Object to lavaan
#'
#' @param object A fitted object inheriting from class \code{"lcfa"}.
#' @param ... Additional arguments used only when rebuilding the lavaan
#'   scaffold.
#'
#' @return A \code{"lavaan"} object populated with estimates and covariance
#'   information from the fitted \code{"lcfa"} object.
#'
#' @details
#' This converter uses a lavaan scaffold to preserve lavaan's parameter-table
#' and model-matrix conventions. It depends on non-exported lavaan constructors,
#' so compatibility is checked at run time and a descriptive error is returned
#' when the installed lavaan version is incompatible.
#' For a conditional fit with \code{meanstructure = FALSE}, the converter
#' recovers the response intercepts at zero predictor values. This requires
#' joint sample means when the fit was obtained from a covariance matrix.
#' Conditional fits with \code{ordered = "yule"} can be inspected with
#' \code{latInspect()}. The lavaan ordinal model uses polychoric associations.
#' The conversion represents the already fitted model in lavaan coordinates.
#' For continuous data the implied covariance is therefore preserved,
#' including the contribution of the residual covariance matrix.
#'
#' @examples
#' fit <- lcfa(data = HolzingerSwineford1939,
#'             model = "visual =~ x1 + x2 + x3 + x4")
#' converted <- lcfa_to_lavaan(fit)
#' original <- latInspect(fit, "implied")[[1]]
#' max(abs(lavaan::lavInspect(converted, "implied")$cov - original))
#'
#' @export
lcfa_to_lavaan <- function(object, ...) {

  #### Check inputs ####

  if(!inherits(object, "lcfa")) {
    stop("object must inherit from class 'lcfa'.")
  }

  if(!requireNamespace("lavaan", quietly = TRUE)) {
    stop("The lavaan package is required.")
  }

  if(length(object@Optim$transparameters) == 0L) {
    stop("The lcfa object has not been fitted.")
  }

  if(isTRUE(object@dataList$conditional_x) && identical(object@dataList$cor, "yule")) {
    stop("lavaan uses polychoric associations for ordinal responses with predictors. ",
         "Use latInspect() to inspect the conditional Yule fit.")
  }

  if(!is.null(object@dataList$likelihood) &&
     !identical(tolower(object@dataList$likelihood), "normal")) {
    stop("lcfa_to_lavaan() currently supports likelihood = 'normal' only.")
  }

  #### Lavaan scaffold ####

  if(isTRUE(object@dataList$direct_fiml) && !isTRUE(object@dataList$conditional_x)) {

    args <- object@dataList$args

    scaffold_args <- list(
      model = args$model,
      data = object@dataList$data,
      estimator = "ML",
      missing = "ml",
      std.lv = isTRUE(args$std.lv),
      # The working data have already been standardized by lcfa when std.ov
      # was requested.
      std.ov = FALSE,
      meanstructure = TRUE,
      do.fit = FALSE,
      warn = FALSE
    )

    if(object@dataList$ngroups > 1L) {
      scaffold_args$group <- object@dataList$group
    }

    if(!is.null(object@dataList$likelihood)) {
      scaffold_args$likelihood <- object@dataList$likelihood
    }

    scaffold_args <- utils::modifyList(
      scaffold_args,
      list(...)
    )

    scaffold <- do.call(
      lavaan::cfa,
      scaffold_args
    )

  } else {

    scaffold <- object@dataList$LAV

    if(!inherits(scaffold, "lavaan")) {
      stop("The lavaan scaffold is missing from the lcfa object.")
    }

  }

  lavpartable <- scaffold@ParTable
  lavmodel <- scaffold@Model
  lavsamplestats <- scaffold@SampleStats
  lavdata <- scaffold@Data
  lavoptions <- scaffold@Options
  lavcache <- scaffold@Cache
  ngroups <- object@dataList$ngroups
  dwls_x <- length(object@dataList$dwls_x) > 0L
  profiled <- isTRUE(object@dataList$conditional_x) && !object@dataList$meanstructure &&
    object@dataList$cor == "pearson"
  if(profiled && object@dataList$sample_stats_only && is.null(object@dataList$args$sample.mean)) {
    stop("Supply joint sample means when fitting to recover intercepts on the original predictor scale.")
  }

  #### Parameter estimates ####

  transparameters <- object@Optim$transparameters

  if(is.null(names(transparameters))) {
    names(transparameters) <-
      object@modelInfo$transparameters_labels
  }

  est <- lavpartable$start
  fixed <- lavpartable$free == 0L
  model_labels <- lavpartable$plabel
  use_label <- !(model_labels %in% names(transparameters)) &
    lavpartable$label %in% names(transparameters)
  model_labels[use_label] <- lavpartable$label[use_label]
  # Standardized DWLS fixes intercepts whose sample means have zero variance.
  # Match their constant transformed coordinates when lavaan lists them as free.
  missing_intercepts <- which(lavpartable$op == "~1" & !fixed &
                              !(model_labels %in% names(transparameters)))
  for(row in missing_intercepts) {
    i <- lavpartable$group[row]
    variable <- lavpartable$lhs[row]
    blocks <- object@dataList$data_param
    nm <- if(variable %in% object@dataList$item_label[[i]]) {
      blocks$nu_group[i]
    } else {
      blocks$alpha_group[i]
    }
    model_labels[row] <- object@modelInfo$trans[[nm]][variable, 1L]
  }

  for(i in seq_along(est)) {

    plabel <- model_labels[i]

    if(!is.na(plabel) &&
       nzchar(plabel) &&
       plabel %in% names(transparameters)) {
      est[i] <- transparameters[[plabel]]
    }

  }

  est[fixed] <- lavpartable$start[fixed]
  if(profiled) {
    for(i in seq_len(ngroups)) {
      slopes <- object@transformed_pars[[object@dataList$data_param$slopes_group[i]]]
      rows <- which(lavpartable$group == i & lavpartable$op == "~1" &
                    lavpartable$lhs %in% rownames(slopes))
      items <- lavpartable$lhs[rows]
      xbar <- object@dataList$x_mean[[i]][colnames(slopes)]
      est[rows] <- if(dwls_x) {
        object@dataList$dwls_x[[i]]$means[items]
      } else {
        object@dataList$sample.mean[[i]][items] - slopes[items, , drop = FALSE] %*% xbar
      }
    }
  }

  #### Standard errors and free-parameter covariance ####

  se_vector <- rep(0, length(est))
  all_free_rows <- which(lavpartable$free > 0L)
  free_ids <- sort(unique(
    lavpartable$free[all_free_rows]
  ))
  free_rows <- match(
    free_ids,
    lavpartable$free
  )
  free_plabels <- lavpartable$plabel[free_rows]
  free_labels <- model_labels[free_rows]

  uncertainty <- .fit_uncertainty(object)
  stored_se <- uncertainty$se
  stored_vcov <- uncertainty$vcov

  if(profiled && dwls_x && !is.null(stored_vcov)) {
    blocks <- object@dataList$data_param
    names_mu <- unlist(object@modelInfo$trans[blocks$nu_group], use.names = FALSE)
    labels <- object@modelInfo$parameters_labels
    jac <- jacobian.latent(object, parameters = unique(c(labels, free_labels)))
    J <- matrix(0, length(free_labels), length(labels)+length(names_mu),
                dimnames = list(free_labels, c(labels, names_mu)))
    J[, labels] <- as.matrix(jac[free_labels, labels, drop = FALSE])
    rows <- which(free_labels %in% names_mu)
    J[cbind(rows, match(free_labels[rows], colnames(J)))] <- 1
    joint_vcov <- .lcfa_dwls_information(object, include_intercepts = TRUE)$VCOV
    stored_vcov <- J %*% joint_vcov %*% t(J)
    stored_se <- standard_errors_from_vcov(stored_vcov)
  } else if(profiled && !is.null(stored_vcov)) {
    # On the centered predictor scale, the unrestricted intercept is ybar,
    # with covariance Sigma/n and zero covariance with the fitted parameters.
    # Transform it back to ybar - slopes %*% xbar for lavaan.
    blocks <- object@dataList$data_param
    slope_labels <- object@modelInfo$trans[blocks$slopes_group]
    base_labels <- object@modelInfo$parameters_labels
    labels <- unique(c(base_labels, free_labels, unlist(slope_labels, use.names = FALSE)))
    jac <- jacobian.latent(object, parameters = labels)[, base_labels, drop = FALSE]
    J <- as.matrix(jac[free_labels, , drop = FALSE])
    nuisance <- matrix(0, length(free_labels), length(free_labels))
    for(i in seq_len(ngroups)) {
      rows <- which(lavpartable$group[free_rows] == i & lavpartable$op[free_rows] == "~1" &
                    lavpartable$lhs[free_rows] %in% rownames(slope_labels[[i]]))
      items <- lavpartable$lhs[free_rows[rows]]
      xbar <- object@dataList$x_mean[[i]][colnames(slope_labels[[i]])]
      J[rows, ] <- 0
      for(j in seq_along(xbar)) {
        J[rows, ] <- J[rows, , drop = FALSE] -
          xbar[j]*as.matrix(jac[slope_labels[[i]][items, j], , drop = FALSE])
      }
      covariance <- object@transformed_pars[[blocks$model_group[i]]]
      nuisance[rows, rows] <- covariance[items, items, drop = FALSE]/object@dataList$nobs[[i]]
    }
    stored_vcov <- J %*% stored_vcov[base_labels, base_labels, drop = FALSE] %*% t(J) + nuisance
    dimnames(stored_vcov) <- list(free_labels, free_labels)
    stored_se <- standard_errors_from_vcov(stored_vcov)
  } else if(!is.null(stored_vcov) &&
     !all(free_labels %in% rownames(stored_vcov)) &&
     all(object@modelInfo$parameters_labels %in% rownames(stored_vcov)) &&
     all(free_labels %in% names(transparameters))) {
    # Lavaan reports covariances on the model scale, including LLt outputs.
    selected <- vcov.latent(object, v = stored_vcov, parameters = free_labels)
    stored_se <- selected$se
    stored_vcov <- selected$vcov
  }

  if(!is.null(stored_se)) {

    if(is.null(names(stored_se)) &&
       length(stored_se) == length(free_plabels)) {
      names(stored_se) <- object@modelInfo$parameters_labels
    }

    all_free_plabels <- model_labels[all_free_rows]
    matched <- match(
      all_free_plabels,
      names(stored_se)
    )
    available <- !is.na(matched)

    se_vector[all_free_rows[available]] <-
      stored_se[matched[available]]

  }

  lcfa_vcov <- NULL

  if(!is.null(stored_vcov)) {

    stored_vcov <- validate_covariance_matrix(
      stored_vcov,
      object_name = "stored lcfa variance-covariance matrix"
    )

    if(!is.null(rownames(stored_vcov)) &&
       all(free_labels %in% rownames(stored_vcov)) &&
       all(free_labels %in% colnames(stored_vcov))) {

      lcfa_vcov <- stored_vcov[
        free_labels,
        free_labels,
        drop = FALSE
      ]
      dimnames(lcfa_vcov) <- list(free_plabels, free_plabels)

    } else if(is.null(rownames(stored_vcov)) &&
              nrow(stored_vcov) == length(free_plabels)) {

      lcfa_vcov <- stored_vcov
      rownames(lcfa_vcov) <-
        colnames(lcfa_vcov) <- free_plabels

    } else {

      warning("The stored lcfa VCOV could not be aligned with lavaan's ",
              "free-parameter order and was omitted.")

    }

  }

  lavpartable$est <- est
  lavpartable$se <- se_vector
  lavpartable$start <- est

  #### Rebuild the lavaan model ####

  namespace <- asNamespace("lavaan")

  # Older versions of lavaan use the longer name.
  pt_attributes <- if(exists("lav_pt_attributes", envir = namespace, inherits = FALSE)) {
    "lav_pt_attributes"
  } else {
    "lav_partable_attributes"
  }

  required_internal <- c(
    "lav_model",
    "lav_model_x2glist",
    "lav_h1_implied_logl",
    "lav_model_loglik",
    "lav_model_test",
    "lav_model_fit",
    pt_attributes,
    "lav_object_independence"
  )

  unavailable <- required_internal[
    !vapply(
      required_internal,
      exists,
      FUN.VALUE = logical(1L),
      envir = namespace,
      inherits = FALSE
    )
  ]

  if(length(unavailable) > 0L) {
    stop("The installed lavaan version does not provide required internal ",
         "constructor(s): ",
         paste(unavailable, collapse = ", "))
  }

  lav_model <- getFromNamespace(
    "lav_model",
    "lavaan"
  )
  lav_model_x2glist <- getFromNamespace(
    "lav_model_x2glist",
    "lavaan"
  )

  lavmodel <- lav_model(lavpartable, lavoptions, lavmodel@th.idx)

  x <- est[free_rows]

  lavmodel@GLIST <- lav_model_x2glist(
    lavmodel = lavmodel,
    x = x,
    type = "free"
  )

  lavimplied <- lavaan::lav_model_implied(lavmodel)

  lavoptions$se <- if(is.null(lcfa_vcov)) {
    "none"
  } else {
    "standard"
  }
  lavoptions$test <- "standard"
  lavoptions$do.fit <- TRUE

  #### Log-likelihood and test statistics ####

  lav_h1_implied_logl <- getFromNamespace(
    "lav_h1_implied_logl",
    "lavaan"
  )
  lav_model_loglik <- getFromNamespace(
    "lav_model_loglik",
    "lavaan"
  )
  lav_model_test <- getFromNamespace(
    "lav_model_test",
    "lavaan"
  )
  lav_model_fit <- getFromNamespace(
    "lav_model_fit",
    "lavaan"
  )

  lavh1 <- tryCatch(
    lav_h1_implied_logl(
      lavdata = lavdata,
      lavsamplestats = lavsamplestats,
      lavoptions = lavoptions
    ),
    error = function(e) list()
  )

  lavloglik <- tryCatch(
    lav_model_loglik(
      lavdata = lavdata,
      lavsamplestats = lavsamplestats,
      lavimplied = lavimplied,
      lavmodel = lavmodel,
      lavoptions = lavoptions,
      lavh1 = lavh1
    ),
    error = function(e) list()
  )

  fit_matrix <- lcfa_fit_matrix(object)

  groups <- seq_len(ngroups)
  nobs <- unlist(object@dataList$nobs)
  loglik_group <- fit_matrix["loglik", groups]
  if(object@dataList$estimator %in% c("ml", "fml")) {
    # Lavaan reports twice the per-group discrepancy times the group size.
    loss_group <- (fit_matrix["loglik_sat", groups]-loglik_group)/nobs
  } else {
    loss_group <- fit_matrix["loss", groups]*sum(nobs)/nobs
  }
  fx <- sum(loss_group*nobs)/sum(nobs)
  attr(fx, "fx.group") <- as.numeric(loss_group)
  attr(fx, "logl.group") <- as.numeric(loglik_group)
  attr(x, "fx") <- fx
  attr(x, "iterations") <-
    as.integer(object@Optim$iterations)
  attr(x, "converged") <-
    isTRUE(object@Optim$convergence)
  attr(x, "control") <- list()

  lavtest <- tryCatch(
    lav_model_test(
      lavobject = NULL,
      lavmodel = lavmodel,
      lavpartable = lavpartable,
      lavsamplestats = lavsamplestats,
      lavimplied = lavimplied,
      lavh1 = lavh1,
      lavoptions = lavoptions,
      x = x,
      lcfa_vcov,
      lavcache = lavcache,
      lavdata = lavdata,
      lavloglik = if(is.list(lavloglik)) lavloglik else NULL
    ),
    error = function(e) list()
  )

  lavfit <- lav_model_fit(lavpartable, lavmodel, lavimplied, x,
                          lcfa_vcov, lavtest)

  lavoptim <- list(
    x = x,
    npar = length(x),
    iterations = as.integer(object@Optim$iterations),
    converged = isTRUE(object@Optim$convergence),
    fx = as.numeric(fx),
    fx.group = as.numeric(loss_group),
    logl.group = as.numeric(loglik_group),
    logl = sum(loglik_group),
    control = list()
  )

  lavvcov <- list(
    se = if(is.null(lcfa_vcov)) "none" else "standard"
  )

  if(!is.null(lcfa_vcov)) {
    lavvcov$vcov <- lcfa_vcov
  }

  lav_pt_attributes <- getFromNamespace(
    pt_attributes,
    "lavaan"
  )
  lavpta <- lav_pt_attributes(
    lavpartable
  )

  timing <- list(
    total = if(length(object@timing) >= 1L) {
      object@timing[[1L]]
    } else {
      0
    },
    optim = if(length(object@timing) >= 2L) {
      object@timing[[2L]]
    } else {
      0
    }
  )

  result <- new(
    "lavaan",
    version = as.character(
      utils::packageVersion("lavaan")
    ),
    call = object@call,
    timing = timing,
    Options = lavoptions,
    ParTable = lavpartable,
    pta = lavpta,
    Data = lavdata,
    SampleStats = lavsamplestats,
    Model = lavmodel,
    Cache = lavcache,
    Fit = lavfit,
    boot = list(),
    optim = lavoptim,
    implied = lavimplied,
    loglik = if(is.list(lavloglik)) lavloglik else list(),
    vcov = lavvcov,
    test = if(is.list(lavtest)) lavtest else list(),
    h1 = lavh1,
    baseline = list(),
    internal = list(latent.version = object@version),
    external = list()
  )

  lav_object_independence <- getFromNamespace(
    "lav_object_independence",
    "lavaan"
  )

  result@baseline <- tryCatch({

    baseline <- lav_object_independence(
      object = result
    )

    list(
      partable = baseline@ParTable,
      test = baseline@test
    )

  }, error = function(e) list())

  #### Result ####

  return(result)

}
