# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

#### Auxiliary functions for create_lcfa_dataList ####

print_lcfa_message <- function(msg) {

  w <- nchar(msg)+4L
  cat("\n", "+", strrep("-", w), "+\n",
      "|  ", msg, "  |\n",
      "+", strrep("-", w), "+\n\n", sep = "")

  #### Result ####

  return(invisible(NULL))

}

.lcfa_yule_x_matrix <- function(x, labels, name) {
  x <- as.matrix(x)
  if(!is.numeric(x) || !all(dim(x) == length(labels)) || any(!is.finite(x))) {
    stop(name, " must be a finite square matrix with one row per conditional statistic.")
  }
  if(!is.null(dimnames(x))) {
    if(!setequal(rownames(x), labels) || !setequal(colnames(x), labels)) {
      stop("The row and column names of ", name, " must match the conditional statistics.")
    }
    x <- x[labels, labels, drop = FALSE]
  }
  if(!isSymmetric(unname(x)) || any(diag(x) <= 0)) {
    stop(name, " must be symmetric with positive diagonal entries.")
  }
  if(name == "NACOV") {
    eigenvalues <- eigen(stats::cov2cor(x), symmetric = TRUE, only.values = TRUE)$values
    if(min(eigenvalues) < -sqrt(.Machine$double.eps)*max(eigenvalues)) {
      stop("NACOV must be positive semidefinite.")
    }
  }
  if(name == "WLS.V" && any(x[lower.tri(x)] != 0)) {
    stop("Conditional least squares requires a diagonal WLS.V.")
  }
  dimnames(x) <- list(labels, labels)
  x
}

normalize_lcfa_group_input <- function(x, ngroups) {

  if(is.null(x)) {
    result <- vector("list", ngroups)
  } else if(ngroups == 1L && !is.list(x)) {
    result <- list(x)
  } else {
    result <- x
  }

  #### Result ####

  return(result)

}

unwrap_lcfa_group_input <- function(x, ngroups) {

  if(length(x) == 0L || all(vapply(x, is.null, logical(1L)))) {
    result <- NULL
  } else if(ngroups == 1L) {
    result <- x[[1L]]
  } else {
    result <- x
  }

  #### Result ####

  return(result)

}

normalize_lcfa_sample_nobs <- function(sample.nobs, ngroups,
                                       group_label = NULL) {

  input_names <- names(sample.nobs)

  if(is.list(sample.nobs)) {
    sample.nobs <- unlist(sample.nobs, use.names = TRUE)
  }

  if(!is.null(input_names) && is.null(names(sample.nobs))) {
    names(sample.nobs) <- input_names
  }

  if(ngroups > 1L &&
     !is.null(group_label) &&
     !is.null(names(sample.nobs))) {

    if(!setequal(names(sample.nobs), group_label)) {
      stop("Names of sample.nobs must match the groups in sample.cov")
    }

    sample.nobs <- sample.nobs[group_label]

  }

  if(!is.numeric(sample.nobs) ||
     length(sample.nobs) != ngroups ||
     any(!is.finite(sample.nobs)) ||
     any(sample.nobs < 2L) ||
     any(sample.nobs != as.integer(sample.nobs))) {
    stop("sample.nobs must contain one integer greater than 1 for each group")
  }

  result <- as.list(as.integer(sample.nobs))

  if(ngroups > 1L && !is.null(group_label)) {
    names(result) <- group_label
  }

  #### Result ####

  return(result)

}

lcfa_group_rows <- function(data, group, group_label,
                            i, ngroups) {

  if(ngroups == 1L || is.null(group)) {
    result <- seq_len(nrow(data))
  } else {
    result <- which(as.character(data[[group]]) ==
                      as.character(group_label[i]))
  }

  if(length(result) == 0L) {
    stop("Group '", group_label[i], "' contains no observations.")
  }

  #### Result ####

  return(result)

}

standardize_lcfa_raw_data <- function(data, group, group_label,
                                      item_names, ngroups) {

  for(i in seq_len(ngroups)) {

    group_i <- lcfa_group_rows(data = data,
                               group = group,
                               group_label = group_label,
                               i = i,
                               ngroups = ngroups)
    items_i <- item_names[[i]]
    X_i <- data[group_i, items_i, drop = FALSE]

    means_i <- colMeans(X_i, na.rm = TRUE)
    sds_i <- vapply(X_i, FUN = stats::sd, FUN.VALUE = numeric(1L),
                    na.rm = TRUE)

    invalid <- !is.finite(means_i) |
      !is.finite(sds_i) |
      sds_i <= 0

    if(any(invalid)) {
      stop("Observed variables cannot be standardized because at least one ",
           "variable has a non-finite mean or a non-positive/non-finite ",
           "standard deviation in group '", group_label[i], "': ",
           paste(items_i[invalid], collapse = ", "))
    }

    X_i <- sweep(X_i, MARGIN = 2L, STATS = means_i, FUN = "-")
    X_i <- sweep(X_i, MARGIN = 2L, STATS = sds_i, FUN = "/")
    data[group_i, items_i] <- X_i

  }

  #### Result ####

  return(data)

}

extract_lcfa_group_data <- function(data, group, group_label,
                                    item_names, i, ngroups) {

  rows <- lcfa_group_rows(data = data,
                          group = group,
                          group_label = group_label,
                          i = i,
                          ngroups = ngroups)

  result <- data[rows, item_names[[i]], drop = FALSE]

  #### Result ####

  return(result)

}
