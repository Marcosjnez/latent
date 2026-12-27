# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

#### Functions for conditional likelihood model constraints ####

constraints_beta_lca <- function(dataList, param, trans) {

  # Fix the first column for identification:
  param$beta <- trans$beta
  param$beta[, 1] <- "0"

  return(param)

}

#### Function for fixed parameters and equality constraints ####

apply_model_lca <- function(model, llca_models, param, trans, control) {

  #### User-specified parameter blocks ####

  if(!is.null(model)) {

    nm <- intersect(names(model), names(param))
    nm <- nm[!vapply(model[nm], is.null, logical(1L))]

    for(j in nm) {
      param[[j]] <- insert_partial_object(param[[j]], model[[j]],
                                          object_name = j)
    }

  }

  #### Parameters fixed from previous llca models ####

  if(length(llca_models) > 0L) {

    llca_models <- expand_llca_models(llca_models)

    fixed_values <- numeric(0L)

    for(obj in llca_models) {

      old_blocks <- intersect(names(obj@modelInfo$param),
                              names(obj@parameters))

      old_labels <- unlist(obj@modelInfo$param[old_blocks],
                           use.names = FALSE)

      old_values <- unlist(obj@parameters[old_blocks],
                           use.names = FALSE)

      keep <- !is.na(old_labels) & is.na(suppressWarnings(as.numeric(old_labels)))

      if(isTRUE(control$free_beta)) {
        keep <- keep & !grepl("^beta\\[", old_labels)
      }

      old_labels <- old_labels[keep]
      old_values <- old_values[keep]

      names(old_values) <- old_labels

      # If repeated labels occur across llca objects, the last value is used:
      fixed_values[names(old_values)] <- old_values
      if(!is.null(obj@modelInfo$ml_assignment)) {
        K <- obj@dataList$nclasses
        rows <- K + seq_len(K)[-1L]
        labels <- obj@modelInfo$trans$states[rows, , drop = FALSE]
        fixed_values[labels] <- obj@parameters$states[rows, , drop = FALSE]
      }

    }

    if(length(fixed_values) > 0L) {

      for(nm in names(param)) {

        x <- param[[nm]]

        idx <- match(as.character(x), names(fixed_values))
        replace <- !is.na(idx)

        if(any(replace)) {
          x[replace] <- fixed_values[idx[replace]]
          param[[nm]] <- x
        }

      }

    }

  }

  #### Equality constraints ####

  # Copy parameter labels into the transformed-parameter structure.
  # Numerical values represent fixed parameters and are not copied here.
  for(nm in names(param)) {

    x <- param[[nm]]

    keep <- !is.na(x) & is.na(suppressWarnings(as.numeric(x)))

    if(any(keep)) {
      trans[[nm]][keep] <- x[keep]
    }

  }

  #### Result ####

  result <- list(param = param, trans = trans)

  return(result)

}
