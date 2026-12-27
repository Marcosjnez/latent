# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 13/09/2026

.lcfa_has_thresholds <- function(dataList) {
  dataList$cor == "poly" || (dataList$cor == "yule" && length(dataList$dwls_x) > 0L)
}

#### Threshold helpers ####

lcfa_lavaan_sample_thresholds <- function(threshold_blocks, item_names) {

  if(!is.list(threshold_blocks) || length(threshold_blocks) == 0L) {
    stop("Sample threshold blocks are unavailable for the ordinal CFA model.")
  }

  block_variables <- vapply(seq_along(threshold_blocks), FUN = \(b) {

    block <- threshold_blocks[[b]]
    cn <- colnames(block)

    if(length(cn) == 1L && !is.na(cn) && nzchar(cn)) {
      return(cn)
    }

    block_names <- names(threshold_blocks)
    nm <- if(is.null(block_names) || length(block_names) < b) {
      NA_character_
    } else {
      block_names[b]
    }

    if(is.na(nm) || !nzchar(nm)) {
      stop("Every sample threshold block must identify its observed variable.")
    }

    nm <- sub("^taus", "", nm)
    nm <- sub("\\..*$", "", nm)
    return(nm)

  }, FUN.VALUE = character(1L))

  if(anyDuplicated(block_variables)) {
    stop("More than one sample threshold block was found for an observed variable.")
  }

  values <- vector("list", length(item_names))
  indices <- vector("list", length(item_names))

  for(j in seq_along(item_names)) {

    variable <- item_names[j]
    b <- match(variable, block_variables)

    if(is.na(b)) {
      stop("No sample threshold block was found for variable '", variable, "'.")
    }

    values[[j]] <- as.numeric(c(threshold_blocks[[b]]))

    if(length(values[[j]]) == 0L || any(!is.finite(values[[j]]))) {
      stop("Every ordinal variable must have at least one finite sample threshold.")
    }

    threshold_names <- paste0(variable, "|t", seq_along(values[[j]]))
    indices[[j]] <- setNames(rep.int(j, length(values[[j]])),
                             threshold_names)

  }

  result <- unlist(values, use.names = FALSE)
  threshold_indices <- unlist(indices, use.names = TRUE)
  names(result) <- names(threshold_indices)
  attr(result, "th.idx") <- threshold_indices

  #### Result ####

  return(result)

}

lcfa_threshold_items <- function(model_tau, item_names) {

  if(is.null(model_tau) || length(model_tau) == 0L) {

    #### Result ####

    return(integer(0L))

  }

  threshold_names <- rownames(model_tau)

  if(is.null(threshold_names) ||
     any(is.na(threshold_names)) ||
     any(threshold_names == "")) {
    stop("The lavaan threshold matrix must have non-empty row names.")
  }

  threshold_variables <- sub("\\|.*$", "", threshold_names)
  result <- match(threshold_variables, item_names)

  if(anyNA(result)) {
    stop("At least one model threshold could not be matched to an observed variable.")
  }

  #### Result ####

  return(result)

}

lcfa_order_thresholds <- function(threshold_blocks, model_tau) {

  if(is.null(model_tau) || length(model_tau) == 0L) {

    #### Result ####

    return(numeric(0L))

  }

  if(!is.list(threshold_blocks) || length(threshold_blocks) == 0L) {
    stop("Sample threshold blocks are unavailable for the ordinal CFA model.")
  }

  threshold_variables <- sub("\\|.*$", "", rownames(model_tau))

  block_variables <- vapply(seq_along(threshold_blocks), FUN = \(b) {

    block <- threshold_blocks[[b]]
    cn <- colnames(block)

    if(length(cn) == 1L && !is.na(cn) && nzchar(cn)) {
      return(cn)
    }

    block_names <- names(threshold_blocks)
    nm <- if(is.null(block_names) || length(block_names) < b) {
      NA_character_
    } else {
      block_names[b]
    }

    if(is.na(nm) || !nzchar(nm)) {
      stop("Every sample threshold block must identify its observed variable.")
    }

    nm <- sub("^taus", "", nm)
    nm <- sub("\\..*$", "", nm)
    return(nm)

  }, FUN.VALUE = character(1L))

  if(anyDuplicated(block_variables)) {
    stop("More than one sample threshold block was found for an observed variable.")
  }

  seen <- setNames(integer(length(unique(threshold_variables))),
                   unique(threshold_variables))
  result <- vector("list", length(threshold_variables))

  for(h in seq_along(threshold_variables)) {

    variable <- threshold_variables[h]
    b <- match(variable, block_variables)

    if(is.na(b)) {
      stop("No sample threshold block was found for variable '", variable, "'.")
    }

    seen[variable] <- seen[variable]+1L
    values <- c(threshold_blocks[[b]])
    position <- seen[variable]

    if(position > length(values)) {
      stop("The model contains more thresholds than the sample block for variable '",
           variable, "'.")
    }

    result[[h]] <- values[position]

  }

  result <- unlist(result, use.names = FALSE)

  #### Result ####

  return(result)

}
