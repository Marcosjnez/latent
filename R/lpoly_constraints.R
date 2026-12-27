# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 06/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) S_matrix <- NULL

constraints_lpoly <- function(dataList, data_param, trans, control) {

  list2env(data_param, envir = environment())

  param <- trans

  # A correlation matrix has unit diagonal.
  diag(param[[S_matrix]]) <- "1"

  #### Result ####

  return(param)

}

apply_model_lpoly <- function(model, param, trans, data_param, control) {

  list2env(data_param, envir = environment())

  #### User-specified parameter blocks ####

  if(!is.null(model)) {

    unknown <- setdiff(names(model), names(param))

    if(length(unknown) > 0L) {
      stop("Unknown model parameter block(s): ",
           paste(unknown, collapse = ", "))
    }

    if(control$positive) {

      constrained_matrix <- intersect(names(model), c(X_matrix, S_matrix))
      constrained_matrix <-
        constrained_matrix[!vapply(model[constrained_matrix],
                                   is.null, logical(1L))]

      if(length(constrained_matrix) > 0L) {
        stop("Constraints on X or S are not currently supported when positive = TRUE")
      }

    }

    nm <- intersect(names(model), names(param))
    nm <- nm[!vapply(model[nm], is.null, logical(1L))]

    for(j in nm) {

      if(j == S_matrix) {

        param[[j]] <- insert_symmetric_model_lpoly(param[[j]],
                                                   model[[j]],
                                                   object_name = j)

      } else {

        param[[j]] <- insert_partial_object(param[[j]], model[[j]],
                                            object_name = j)

      }

    }

  }

  #### Identification constraints ####

  # The diagonal of a correlation matrix must remain fixed to one.
  diag(param[[S_matrix]]) <- "1"

  #### Equality constraints ####

  # Match lca(): equality labels must be copied into trans so create_init()
  # sees repeated labels as one free parameter. Numeric values remain only in
  # param and are therefore treated as fixed values.
  for(nm in names(param)) {

    x <- param[[nm]]

    keep <- !is.na(x) & grepl("[A-Za-z]", x)

    if(any(keep)) {
      trans[[nm]][keep] <- x[keep]
    }

  }

  #### Result ####

  result <- list(param = param,
                 trans = trans)

  return(result)

}

insert_symmetric_model_lpoly <- function(X, Y, object_name = NULL) {

  if(is.null(Y)) {

    #### Result ####

    return(X)

  }

  if(is.data.frame(Y)) {
    Y <- as.matrix(Y)
  }

  if(is.null(dim(Y)) || length(dim(Y)) != 2L) {
    stop("Object '", object_name, "' must be supplied as a matrix")
  }

  #### Align the supplied values ####

  supplied <- matrix(NA_character_,
                     nrow = nrow(X),
                     ncol = ncol(X),
                     dimnames = dimnames(X))

  supplied <- insert_partial_object(supplied, Y,
                                    object_name = object_name)

  #### Enforce symmetric constraints ####

  for(j in seq_len(ncol(X))) {

    for(i in seq_len(j-1L)) {

      upper <- supplied[i, j]
      lower <- supplied[j, i]

      upper_set <- !is.na(upper)
      lower_set <- !is.na(lower)

      if(upper_set && lower_set &&
         !identical(as.character(upper), as.character(lower))) {
        stop("Conflicting symmetric constraints in '", object_name,
             "' for [", rownames(X)[i], ", ", colnames(X)[j],
             "] and [", rownames(X)[j], ", ", colnames(X)[i], "]")
      }

      if(upper_set || lower_set) {

        value <- if(lower_set) lower else upper

        X[i, j] <- value
        X[j, i] <- value

      }

    }

  }

  #### Diagonal ####

  diagonal <- diag(supplied)
  replace <- !is.na(diagonal)

  if(any(replace)) {
    idx <- which(replace)
    X[cbind(idx, idx)] <- diagonal[replace]
  }

  #### Result ####

  return(X)

}
