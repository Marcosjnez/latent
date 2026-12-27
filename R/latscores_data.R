# Data preprocessing is kept separate from the score formulas.
create_latscores_dataList <- function(fit, data, center, scale, control) {
  source <- if (inherits(fit, "lefa")) utils::getFromNamespace("lefa_source_lcfa", "latent")(fit) else fit
  d <- source@dataList
  if (!identical(d$cor, "pearson")) {
    stop("These closed-form scores require a continuous (Pearson) model.")
  }
  factor_map <- if (inherits(fit, "lefa")) fit@modelInfo$data_param else d$data_param
  source_map <- d$data_param
  ng <- d$ngroups
  groups <- if (ng == 1L) "1" else as.character(d$group_label)
  blocks <- if (ng == 1L) "scores" else paste0("scores.", groups)
  std <- isTRUE(source@modelInfo$control_optimizer$std.ov)
  conditional <- isTRUE(d$conditional_x)
  conditional_ls <- length(d$dwls_x) > 0L
  original <- d$args$data
  has_original <- is.data.frame(original) || is.matrix(original)
  stored_std <- std && !has_original &&
    (d$missing %in% c("ml", "fiml") || (conditional && !is.null(d$data)))
  default_data <- is.null(data)
  if (is.null(data)) data <- if (has_original) original else d$data
  if (is.null(data)) stop("No raw data were retained; supply data.")
  if (stored_std && !default_data && (is.null(center) || is.null(scale))) {
    stop("Original standardization constants were not retained; supply center and scale.")
  }

  # Accept one raw table or a list explicitly matched to the fitted groups.
  split_data <- function(x) {
    if (is.list(x) && !is.data.frame(x)) {
      if (length(x) != ng) stop("Supply one data matrix per fitted group.")
      if (ng > 1L) {
        if (is.null(names(x)) || anyDuplicated(names(x)) ||
            !setequal(names(x), groups)) stop("Data-list names must match fitted group labels.")
        x <- x[groups]
      }
      return(x)
    }
    if (!is.data.frame(x) && !is.matrix(x)) stop("data must be a matrix, data frame, or group list.")
    if (ng == 1L) return(list(x))
    if (is.null(d$group) || !d$group %in% colnames(x)) {
      stop("Supply the fitting group column, or a named data list by group.")
    }
    g <- as.character(x[, d$group])
    if (anyNA(g) || any(!g %in% groups)) stop("Unknown or missing group labels in data.")
    lapply(groups, function(a) x[g == a, , drop = FALSE])
  }
  raw <- split_data(data)
  if (conditional && has_original) {
    # lcfa standardizes after dropping rows with missing predictors or responses.
    original <- as.data.frame(original)
    original <- original[match(rownames(d$data), rownames(original)), , drop = FALSE]
  }
  training <- if (has_original) split_data(original) else d$data_per_group
  if (is.null(training)) training <- rep(list(NULL), ng)
  sample_mean <- d$args$sample.mean
  if (conditional && d$sample_stats_only && !is.null(sample_mean)) {
    joint_names <- Map(c, d$item_label, d$x_names)
    sample_mean <- utils::getFromNamespace("normalize_lcfa_sample_mean", "latent")(
      sample_mean, joint_names, ng, d$group_label, d$meanstructure, std.ov = FALSE)
    sample_mean <- Map(`[`, sample_mean, d$item_label)
  }

  block <- function(pars, map, key, g, fallback = NULL) {
    for (field in c(key, fallback)) {
      name <- map[[field]]
      if (length(name) >= g && !is.na(name[g]) && !is.null(pars[[name[g]]])) {
        return(pars[[name[g]]])
      }
    }
    NULL
  }
  option <- function(x, g, items) {
    if (is.null(x)) return(NULL)
    if (is.list(x)) {
      if (length(x) != ng) stop("Centering/scaling lists must have one entry per group.")
      if (!is.null(names(x)) && ng > 1L) {
        if (anyDuplicated(names(x)) || !setequal(names(x), groups)) {
          stop("Centering/scaling list names must match fitted groups.")
        }
        x <- x[groups]
      }
      x <- x[[g]]
    }
    if (!is.null(names(x)) && length(x) != 1L) {
      if (anyDuplicated(names(x)) || !all(items %in% names(x))) {
        stop("Named centering/scaling vectors must include every indicator.")
      }
      x <- x[items]
    }
    if (!is.numeric(x) || !length(x) || any(!is.finite(x)) ||
        !length(x) %in% c(1L, length(items))) stop("Invalid centering/scaling constants.")
    rep_len(as.numeric(x), length(items))
  }
  select <- function(x, items) {
    if (!is.matrix(x) && !is.data.frame(x)) stop("Each data group must be a matrix or data frame.")
    if (is.null(colnames(x))) {
      if (ncol(x) != length(items)) stop("An unnamed matrix must have one column per model variable.")
      colnames(x) <- items
    }
    if (anyNA(colnames(x)) || anyDuplicated(colnames(x)) ||
        !all(items %in% colnames(x))) stop("Data columns must include the model's unique indicator and predictor names.")
    x <- x[, items, drop = FALSE]
    if (is.data.frame(x) && !all(vapply(x, is.numeric, logical(1L)))) {
      stop("All scored variables must be numeric.")
    }
    x <- as.matrix(x)
    if (!length(x)) storage.mode(x) <- "double"
    if (!is.numeric(x) || any(is.infinite(x))) stop("Scored variables must be numeric without infinite values.")
    x
  }

  models <- centered <- centers <- scales <- display <- stats::setNames(vector("list", ng), groups)
  sorted <- latent::sort_latent(fit)
  orderings <- attr(sorted, "order", exact = TRUE)
  signs <- attr(sorted, "signs", exact = TRUE)
  for (g in seq_len(ng)) {
    L <- block(fit@transformed_pars, factor_map, "lambda_group", g)
    # Disturbance moments are a valid fallback only without structural paths.
    P <- block(fit@transformed_pars, factor_map, "latent_cov_group", g,
               if (!isTRUE(d$structural_model)) "psi_group")
    a <- block(fit@transformed_pars, factor_map, "latent_means_group", g,
               if (!isTRUE(d$structural_model)) "alpha_group")
    T <- block(source@transformed_pars, source_map, "theta_group", g)
    mu <- block(source@transformed_pars, source_map, "meanshat_group", g)
    if (!is.matrix(L) || !is.numeric(L) || any(!is.finite(L))) stop("Invalid fitted loadings.")
    p <- nrow(L); q <- ncol(L)
    items <- rownames(L); factors <- colnames(L)
    if (is.null(items) || is.null(factors) || p < 1L || q < 1L) stop("The fitted model lacks indicator/factor names.")
    if (!identical(dim(P), c(q, q)) || !identical(dim(T), c(p, p))) stop("Incompatible fitted covariance dimensions.")
    P <- .latscores_covariance(P, control$tol, "latent covariance")
    T <- .latscores_covariance(T, control$tol, "residual covariance")
    S <- .latscores_covariance(L %*% P %*% t(L) + T, control$tol, "model covariance", positive = TRUE)
    if (is.null(a)) {
      if (isTRUE(d$meanstructure)) stop("The fitted latent means are unavailable; refit the model.")
      a <- rep(0, q)
    }
    if (length(a) != q || any(!is.finite(a))) stop("Invalid fitted latent means.")
    if (is.null(mu)) {
      nu <- block(source@transformed_pars, source_map, "nu_group", g)
      if (is.null(nu)) {
        if (isTRUE(d$meanstructure)) stop("The fitted observed means/intercepts are unavailable.")
        nu <- rep(0, p)
      }
      mu <- c(nu) + c(L %*% a)
    }
    if (length(mu) != p || any(!is.finite(mu))) stop("Invalid fitted observed means.")
    predictors <- d$x_names[[g]]
    X <- select(raw[[g]], c(items, predictors))
    if (conditional) {
      Z <- X[, predictors, drop = FALSE]
      X <- X[, items, drop = FALSE]
    }
    train <- if (is.null(training[[g]])) NULL else select(training[[g]], items)
    c0 <- option(center, g, items)
    s0 <- option(scale, g, items)

    # Obtain the original training moments only when they are actually needed.
    train_mean <- if (!is.null(train) && nrow(train)) colMeans(train, na.rm = TRUE) else NULL
    if (is.null(train_mean)) train_mean <- option(sample_mean, g, items)
    if (is.null(s0)) {
      s0 <- rep(1, p)
      if (std && !stored_std) {
        s0 <- if (!is.null(train) && nrow(train)) {
          apply(train, 2L, stats::sd, na.rm = TRUE)
        } else sqrt(diag(d$sample.cov.input[[g]][items, items, drop = FALSE]))
      }
    }
    if (is.null(c0)) {
      if (stored_std) {
        c0 <- c(mu)
      } else if (std) {
        if (is.null(train_mean)) stop("Original observed means are unavailable; supply center.")
        c0 <- train_mean + s0 * c(mu)
      } else if (isTRUE(d$meanstructure) ||
                 (conditional_ls && (!d$sample_stats_only || !is.null(sample_mean)))) {
        c0 <- c(mu)
      } else {
        if (is.null(train_mean)) stop("No mean structure or training means; supply center (0 for centered data).")
        c0 <- train_mean
      }
    }
    if (length(c0) != p || length(s0) != p || any(!is.finite(c0)) ||
        any(!is.finite(s0)) || any(s0 <= 0)) stop("Invalid training centering/scaling constants.")
    centers[[g]] <- stats::setNames(c0, items)
    scales[[g]] <- stats::setNames(s0, items)
    centered[[g]] <- sweep(sweep(X, 2L, c0, "-"), 2L, s0, "/")
    raw[[g]] <- X
    models[[g]] <- list(lambda = L, latent_cov = P, theta = T,
                         model = S, latent_means = stats::setNames(c(a), factors))
    if (conditional) {
      if (!d$meanstructure && !conditional_ls) Z <- sweep(Z, 2L, d$x_mean[[g]][predictors], "-")
      latent_slopes <- block(fit@transformed_pars, factor_map, "latent_slopes_group", g, "Gamma_group")
      slopes <- block(source@transformed_pars, source_map, "slopes_group", g)
      models[[g]]$latent_offset <- tcrossprod(Z, latent_slopes[, predictors, drop = FALSE])
      centered[[g]] <- centered[[g]] - tcrossprod(Z, slopes[items, predictors, drop = FALSE])
    }
    index <- if (is.null(orderings)) seq_len(q) else orderings[[g]]
    direction <- signs[[factor_map$lambda_group[g]]]
    direction <- if (is.null(direction)) rep(1, q) else direction[1L, ]
    display[[g]] <- list(index = index, sign = direction)
  }
  names(raw) <- groups
  list(data = data, data_per_group = raw, centered = centered, models = models,
       center = centers, scale = scales, display = display, ngroups = ng,
       group_label = groups, scores_group = blocks, method = control$method,
       missing = control$missing, nobs = lapply(raw, nrow),
       nitems = lapply(raw, ncol), nfactors = lapply(models, function(x) ncol(x$lambda)),
       factor_label = lapply(models, function(x) colnames(x$lambda)))
}

create_latscores_modelInfo <- function(dataList, control) {
  specification <- lapply(seq_len(dataList$ngroups), function(g) {
    spec <- list(name = dataList$scores_group[g], type = "matrix",
         dim = c(dataList$nobs[[g]], dataList$nfactors[[g]]),
         rownames = rownames(dataList$data_per_group[[g]]),
         colnames = dataList$factor_label[[g]])
    if (dataList$nobs[[g]] == 0L) {
      spec$labels <- matrix(character(0L), 0L, dataList$nfactors[[g]])
    }
    spec
  })
  param <- utils::getFromNamespace("create_parameters", "latent")(specification)
  labels <- unname(unlist(param))
  manifolds <- lapply(names(param), function(x) list(manifold = "euclidean", parameters = x))
  list(param = param, trans = param, nparam = length(labels), ntrans = length(labels),
       parameters_labels = labels, transparameters_labels = labels,
       data_param = list(scores_group = names(param)), propagate_uncertainty = FALSE,
       dof = NA_integer_,
       control_manifold = utils::getFromNamespace("create_manifolds", "latent")(manifolds, param),
       control_transform = list(), control_estimator = list(), control_optimizer = control)
}
