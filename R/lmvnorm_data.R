# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 05/09/2026

#### Function to create the dataList ####

create_lmvnorm_dataList <- function(data, group, variables, args) {

  #### Groups ####

  if(is.null(group)) {

    group_label <- ""
    group_index <- rep(1L, nrow(data))

  } else {

    if(anyNA(data[[group]])) {
      stop("The grouping variable cannot contain missing values")
    }

    group_label <- unique(as.character(data[[group]]))

    if(any(group_label == "") || anyDuplicated(group_label)) {
      stop("Group labels must be unique and non-empty")
    }

    group_index <- match(as.character(data[[group]]), group_label)

  }

  ngroups <- length(group_label)

  variables <- normalize_lmvnorm_variables(data = data,
                                            group = group,
                                            group_label = group_label,
                                            variables = variables)

  #### Group data and missing-data patterns ####

  data_per_group <- vector("list", length = ngroups)
  patterns <- vector("list", length = ngroups)
  nobs_group <- vector("list", length = ngroups)
  initial_means <- vector("list", length = ngroups)
  initial_covariance <- vector("list", length = ngroups)

  for(i in seq_len(ngroups)) {

    X <- data[group_index == i, variables[[i]], drop = FALSE]
    X <- X[rowSums(!is.na(X)) > 0L, , drop = FALSE]

    if(nrow(X) < 2L) {
      stop("Each group must contain at least two observations with observed data")
    }

    observed_counts <- colSums(!is.na(X))

    if(any(observed_counts < 2L)) {
      variables_i <- names(observed_counts)[observed_counts < 2L]
      stop("Every modeled variable must contain at least two observed values: ",
           paste(variables_i, collapse = ", "))
    }

    observed_variances <- vapply(X,
                                 FUN = \(x) stats::var(x, na.rm = TRUE),
                                 FUN.VALUE = numeric(1L))

    if(any(!is.finite(observed_variances) |
           observed_variances <= 0)) {
      variables_i <- names(observed_variances)[
        !is.finite(observed_variances) | observed_variances <= 0
      ]
      stop("Every modeled variable must have a positive observed variance: ",
           paste(variables_i, collapse = ", "))
    }

    coverage <- crossprod(!is.na(as.matrix(X)))

    if(any(coverage[lower.tri(coverage)] == 0L)) {

      missing_pairs <- which(coverage == 0L & lower.tri(coverage),
                             arr.ind = TRUE)

      pair_names <- apply(missing_pairs, MARGIN = 1L,
                          FUN = \(z) paste(colnames(X)[z], collapse = " / "))

      stop("Every pair of modeled variables must be observed together at ",
           "least once. Zero-coverage pair(s): ",
           paste(pair_names, collapse = ", "))

    }

    data_per_group[[i]] <- X
    patterns[[i]] <- create_lmvnorm_patterns(X)
    nobs_group[[i]] <- nrow(X)
    initial_means[[i]] <- colMeans(X, na.rm = TRUE)
    initial_covariance[[i]] <- initial_lmvnorm_covariance(X)

  }

  #### Result ####

  result <- list(data = data,
                 data_per_group = data_per_group,
                 group = group,
                 group_label = group_label,
                 ngroups = ngroups,
                 variables = variables,
                 item_names = variables,
                 nitems = lapply(variables, length),
                 nobs = sum(unlist(nobs_group)),
                 nobs_group = nobs_group,
                 npatterns = lapply(patterns, length),
                 patterns = patterns,
                 initial_means = initial_means,
                 initial_covariance = initial_covariance,
                 args = args)

  return(result)

}

normalize_lmvnorm_variables <- function(data, group, group_label,
                                        variables) {

  ngroups <- length(group_label)

  if(is.null(variables)) {

    candidates <- setdiff(colnames(data), group)
    candidates <- candidates[vapply(data[candidates], is.numeric,
                                    FUN.VALUE = logical(1L))]

    if(length(candidates) == 0L) {
      stop("No numeric observed variables were found in data")
    }

    variables <- replicate(ngroups, candidates, simplify = FALSE)

  } else if(is.character(variables)) {

    variables <- replicate(ngroups, variables, simplify = FALSE)

  } else if(is.list(variables)) {

    if(!is.null(names(variables)) && ngroups > 1L &&
       all(group_label %in% names(variables))) {
      variables <- variables[group_label]
    }

    if(length(variables) != ngroups) {
      stop("variables must contain one character vector per group")
    }

  } else {

    stop("variables must be NULL, a character vector, or a list")

  }

  for(i in seq_len(ngroups)) {

    vars <- variables[[i]]

    if(!is.character(vars) || length(vars) == 0L ||
       anyNA(vars) || any(vars == "") || anyDuplicated(vars)) {
      stop("Each variables entry must contain unique, non-empty names")
    }

    if(!is.null(group) && group %in% vars) {
      stop("The grouping variable cannot also be a modeled variable")
    }

    unknown <- setdiff(vars, colnames(data))

    if(length(unknown) > 0L) {
      stop("Unknown observed variable(s): ",
           paste(unknown, collapse = ", "))
    }

    nonnumeric <- vars[!vapply(data[vars], is.numeric,
                               FUN.VALUE = logical(1L))]

    if(length(nonnumeric) > 0L) {
      stop("All modeled variables must be numeric: ",
           paste(nonnumeric, collapse = ", "))
    }

    variables[[i]] <- vars

  }

  names(variables) <- if(ngroups > 1L) group_label else NULL

  #### Result ####

  return(variables)

}
