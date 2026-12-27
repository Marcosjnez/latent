# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 18/10/2026

#### Function to check the fitted CFA object ####

check_fit_lrotate <- function(fit) {

  if(!inherits(fit, "lcfa")) {
    stop("fit must be a fitted object inheriting from class 'lcfa'")
  }

  if(length(fit@Optim$transparameters) == 0L ||
     length(fit@transformed_pars) == 0L) {
    stop("fit must contain a fitted lcfa model")
  }

  data_param <- fit@dataList$data_param
  required <- c("lambda_group", "psi_group", "alpha_group")

  if(is.null(data_param) ||
     !all(required %in% names(data_param))) {
    stop("fit does not contain the CFA parameter-block information required for rotation")
  }

  #### Result ####

  return(invisible(NULL))

}

#### Function to check loading matrices ####

check_lambda_lrotate <- function(lambda) {

  if(is.matrix(lambda)) {
    lambda <- list(lambda)
  }

  if(!is.list(lambda) || length(lambda) == 0L) {
    stop("lambda must be a matrix or a non-empty list of matrices")
  }

  ngroups <- length(lambda)
  group_label <- names(lambda)

  if(is.null(group_label)) {

    if(ngroups == 1L) {
      group_label <- ""
    } else {
      group_label <- paste("group", seq_len(ngroups), sep = "")
    }

  } else {

    if(ngroups == 1L) {

      if(is.na(group_label) || group_label == "") {
        group_label <- ""
      }

    } else {

      empty_names <- is.na(group_label) | group_label == ""

      if(any(empty_names)) {
        group_label[empty_names] <-
          paste("group", which(empty_names), sep = "")
      }

      if(anyDuplicated(group_label)) {
        stop("lambda must have unique group names")
      }

    }

  }

  for(i in seq_len(ngroups)) {

    if(is.data.frame(lambda[[i]])) {
      lambda[[i]] <- as.matrix(lambda[[i]])
    }

    if(!is.matrix(lambda[[i]]) || !is.numeric(lambda[[i]])) {
      stop("Every element of lambda must be a numeric matrix")
    }

    if(nrow(lambda[[i]]) < 1L || ncol(lambda[[i]]) < 1L) {
      stop("Every loading matrix must contain at least one row and one column")
    }

    if(anyNA(lambda[[i]]) || any(!is.finite(lambda[[i]]))) {
      stop("Loading matrices cannot contain missing or non-finite values")
    }

    item_label <- rownames(lambda[[i]])
    factor_label <- colnames(lambda[[i]])

    if(is.null(item_label)) {
      item_label <- paste("item", seq_len(nrow(lambda[[i]])), sep = "")
    }

    if(is.null(factor_label)) {
      factor_label <- paste("factor", seq_len(ncol(lambda[[i]])), sep = "")
    }

    if(any(item_label == "") || anyDuplicated(item_label)) {
      stop("Loading-matrix row names must be unique and non-empty")
    }

    if(any(factor_label == "") || anyDuplicated(factor_label)) {
      stop("Loading-matrix column names must be unique and non-empty")
    }

    rownames(lambda[[i]]) <- item_label
    colnames(lambda[[i]]) <- factor_label

  }

  names(lambda) <- group_label

  #### Result ####

  return(lambda)

}

#### Function to check factor covariance matrices ####

check_psi_lrotate <- function(psi, lambda) {

  ngroups <- length(lambda)
  group_label <- names(lambda)

  if(is.null(psi)) {

    psi <- lapply(lambda, FUN = \(x) {
      factor_label <- colnames(x)
      result <- diag(ncol(x))
      dimnames(result) <- list(factor_label, factor_label)
      return(result)
    })

  } else if(is.matrix(psi)) {

    if(ngroups != 1L) {
      stop("psi must be a list with one matrix per group")
    }

    psi <- list(psi)

  } else if(!is.list(psi) || length(psi) == 0L) {

    stop("psi must be NULL, a matrix, or a non-empty list of matrices")

  }

  if(length(psi) != ngroups) {
    stop("lambda and psi must contain the same number of groups")
  }

  psi_names <- names(psi)

  if(!is.null(psi_names) &&
     length(psi_names) == ngroups &&
     all(!is.na(psi_names)) &&
     all(psi_names != "")) {

    if(anyDuplicated(psi_names)) {
      stop("psi must have unique group names")
    }

    if(ngroups > 1L) {

      if(!setequal(psi_names, group_label)) {
        stop("The group names of psi must match the group names of lambda")
      }

      psi <- psi[group_label]

    }

  }

  names(psi) <- group_label

  for(i in seq_len(ngroups)) {

    if(is.data.frame(psi[[i]])) {
      psi[[i]] <- as.matrix(psi[[i]])
    }

    q <- ncol(lambda[[i]])
    factor_label <- colnames(lambda[[i]])

    if(!is.matrix(psi[[i]]) ||
       !is.numeric(psi[[i]]) ||
       !identical(dim(psi[[i]]), c(q, q))) {
      stop("Every factor covariance matrix must be a numeric q by q matrix")
    }

    if(anyNA(psi[[i]]) || any(!is.finite(psi[[i]]))) {
      stop("Factor covariance matrices cannot contain missing or non-finite values")
    }

    if(!isSymmetric(psi[[i]], tol = sqrt(.Machine$double.eps))) {
      stop("Every factor covariance matrix must be symmetric")
    }

    rn <- rownames(psi[[i]])
    cn <- colnames(psi[[i]])

    if(is.null(rn) && is.null(cn)) {

      dimnames(psi[[i]]) <- list(factor_label, factor_label)

    } else {

      if(is.null(rn) || is.null(cn) ||
         any(rn == "") || any(cn == "") ||
         anyDuplicated(rn) || anyDuplicated(cn) ||
         !setequal(rn, factor_label) ||
         !setequal(cn, factor_label)) {
        stop("Factor covariance matrix names must match the loading-matrix factor names")
      }

      psi[[i]] <- psi[[i]][factor_label, factor_label, drop = FALSE]

    }

  }

  #### Result ####

  return(psi)

}

#### Function to identify an identity matrix ####

identity_matrix_lrotate <- function(psi) {

  if(!is.matrix(psi) || nrow(psi) != ncol(psi)) {

    #### Result ####

    return(FALSE)

  }

  identity <- diag(nrow(psi))
  dimnames(identity) <- dimnames(psi)

  result <- isTRUE(all.equal(psi, identity,
                             tolerance = sqrt(.Machine$double.eps)))

  #### Result ####

  return(result)

}

#### Function to identify a fixed identity factor covariance matrix ####

identity_psi_lrotate <- function(fit, psi_name, psi) {

  if(!is.matrix(psi) || nrow(psi) != ncol(psi)) {

    #### Result ####

    return(FALSE)

  }

  q <- nrow(psi)
  identity <- diag(q)
  dimnames(identity) <- dimnames(psi)

  if(!isTRUE(all.equal(psi, identity,
                       tolerance = sqrt(.Machine$double.eps)))) {

    #### Result ####

    return(FALSE)

  }

  if(!(psi_name %in% names(fit@modelInfo$param))) {

    #### Result ####

    return(FALSE)

  }

  model_psi <- fit@modelInfo$param[[psi_name]]
  numeric_psi <- suppressWarnings(as.numeric(model_psi))

  if(anyNA(numeric_psi)) {

    #### Result ####

    return(FALSE)

  }

  numeric_psi <- matrix(numeric_psi,
                        nrow = q,
                        ncol = q,
                        dimnames = dimnames(psi))

  result <- isTRUE(all.equal(numeric_psi, identity,
                             tolerance = sqrt(.Machine$double.eps)))

  #### Result ####

  return(result)

}

#### Function to check one group's oblique block specification ####

check_oblique_lrotate <- function(oblique, q) {

  if(is.numeric(oblique) && !is.complex(oblique) && is.null(dim(oblique))) {

    if(length(oblique) == 0L || any(!is.finite(oblique)) ||
       any(oblique < 1 | oblique != trunc(oblique)) || sum(oblique) > q) {
      stop("oblique block sizes must be positive integers with sum <= ", q)
    }

  } else if(is.list(oblique) && !is.data.frame(oblique) && is.null(dim(oblique))) {

    valid <- vapply(oblique, FUN = \(block) {
      result <- is.numeric(block) && !is.complex(block) && is.null(dim(block)) &&
        length(block) > 0L && all(is.finite(block)) &&
        all(block >= 1 & block <= q & block == trunc(block))

      #### Result ####

      return(result)
    }, FUN.VALUE = logical(1L))

    if(length(oblique) == 0L || !all(valid)) {
      stop("Each oblique block must contain integer factor positions between 1 and ", q)
    }
    if(anyDuplicated(unlist(oblique, use.names = FALSE))) {
      stop("A factor cannot appear more than once within or across oblique blocks")
    }

  } else {

    stop("oblique must be a numeric vector of block sizes or a list of factor-position vectors")

  }

  #### Result ####

  return(oblique)

}
