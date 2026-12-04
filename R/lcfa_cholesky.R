.lcfa_cholesky_block <- function(model, covariance, labels) {

  values <- model
  suppressWarnings(storage.mode(values) <- "double")
  free <- is.na(values)
  positions <- which(free & lower.tri(model, diag = TRUE))
  target <- 1L*free
  diag(target) <- 1L
  dimnames(target) <- list(labels, labels)
  variances <- diag(values)

  if(any(!is.na(variances) & (!is.finite(variances) | variances <= 0))) {
    stop("positive = TRUE requires positive fixed variances in ", covariance, ".")
  }
  if(!length(positions)) {
    if(inherits(try(chol(values), silent = TRUE), "try-error")) {
      stop("The fixed covariance matrix ", covariance, " is not positive definite.")
    }
  } else if(any(values[lower.tri(values)] != 0, na.rm = TRUE)) {
    stop("The sparse LLt transformation requires fixed off-diagonal entries ",
         "in a partially free ", covariance, " matrix to be zero.")
  }

  list(covariance = covariance, target = target, variances = variances,
       output_labels = model,
       positions = positions)

}

# The same covariance label can use a shared Cholesky coordinate when its
# mapping to the covariance is identical at every occurrence of the label.
.lcfa_cholesky_equalities <- function(blocks, models) {

  entries <- list()
  for(nm in names(blocks)) {
    block <- blocks[[nm]]
    ij <- arrayInd(block$positions, dim(block$target))
    if(!nrow(ij)) next
    inputs <- paste0(nm, "[", ij[, 1L], ",", ij[, 2L], "]")
    blocks[[nm]]$input_labels <- setNames(inputs, inputs)
    # With no free covariance to an earlier variable, var_i = exp(2*x_ii).
    independent <- rowSums(block$target*lower.tri(block$target)) == 0L
    entries[[nm]] <- data.frame(block = nm, row = ij[, 1L], col = ij[, 2L],
                                label = as.character(block$output_labels[ij]),
                                input = inputs, slot = seq_len(nrow(ij)),
                                variance = ij[, 1L] == ij[, 2L] & independent[ij[, 1L]])
  }
  entries <- do.call(rbind, entries)
  if(is.null(entries)) return(blocks)

  # A loading (or another model coefficient) sharing a covariance label
  # would constrain the transformed covariance, not its Cholesky input.
  other_labels <- unlist(lapply(models, function(model) {
    unlist(model[intersect(c("lambda", "beta", "gamma", "alpha", "nu", "tau"), names(model))],
           use.names = FALSE)
  }), use.names = FALSE)
  cross_block <- intersect(entries$label, other_labels)
  if(length(cross_block)) {
    stop("positive = TRUE cannot equate covariance label '", cross_block[1L],
         "' to a loading, regression, intercept or threshold.")
  }

  tied <- duplicated(entries$label) | duplicated(entries$label, fromLast = TRUE)
  if(!any(tied)) return(blocks)
  repeated <- split(which(tied), entries$label[tied])
  # Compare each block once, so a fully tied matrix needs one comparison
  # per group pair irrespective of the number of equality constraints.
  patterns <- lapply(blocks, function(block) {
    matrix(as.character(block$output_labels), nrow(block$target))
  })
  distinct <- unique(patterns)
  pattern <- vapply(patterns, function(m) {
    which(vapply(distinct, identical, logical(1L), m))[1L]
  }, integer(1L))
  for(rows in repeated) {
    same <- entries[rows, , drop = FALSE]
    if(!all(same$variance)) {
      equal_block <- all(same$row == same$row[1L] & same$col == same$col[1L]) &&
        length(unique(pattern[same$block])) == 1L
      if(!equal_block) {
        stop("The equality constraint on covariance label '", same$label[1L],
             "' cannot be represented by shared sparse Cholesky coordinates.")
      }
    }

    for(i in seq_len(nrow(same))[-1L]) {
      nm <- same$block[i]
      row <- same$row[i]
      col <- same$col[i]
      blocks[[nm]]$input_labels[same$slot[i]] <- same$input[1L]
      # Each transformed covariance needs its own output slot for the
      # gradient to pass through its group's transformation exactly once.
      output <- paste0(blocks[[nm]]$covariance, "[", row, ",", col, "]")
      blocks[[nm]]$output_labels[row, col] <- output
      blocks[[nm]]$output_labels[col, row] <- output
    }
  }
  blocks
}

.lcfa_cholesky_starts <- function(start, blocks) {

  for(nm in intersect(names(start), names(blocks))) {
    if(!is.matrix(start[[nm]])) next
    block <- blocks[[nm]]
    # Older fits supplied a square X with covariance crossprod(X).
    v <- block$variances
    v[is.na(v)] <- 1
    X <- diag(sqrt(v), nrow = length(v))
    dimnames(X) <- dimnames(block$target)
    X <- insert_partial_object(X, start[[nm]], object_name = nm)
    if(!length(block$positions)) {
      start[[nm]] <- NULL
      next
    }
    L <- tryCatch(t(chol(crossprod(X))), error = function(e) {
      stop("Starting factor '", nm, "' must have full rank.")
    })
    fixed <- !is.na(block$variances)
    L[fixed, ] <- L[fixed, , drop = FALSE]/diag(L)[fixed]
    diag(L) <- log(diag(L))
    start[[nm]] <- unname(L[block$positions])
  }

  return(start)

}
