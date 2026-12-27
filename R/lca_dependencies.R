# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

# Tell Positron which names list2env() creates below.
if(FALSE) {
  multinomial_names <- patterns_multinomial <- NULL
  multinomial_factor_lengths <- multinomial_factor_levels <- NULL
}

#### Auxiliary functions for create_lca_dataList ####

extract_cov_pairs <- function(model) {

  flatten_text <- function(x) {
    if(is.null(x)) {
      return(character(0))
    }

    if(is.list(x)) {
      return(unlist(lapply(x, flatten_text), use.names = FALSE))
    }

    out <- tryCatch(as.character(x), error = function(e) character(0))
    out[!is.na(out)]
  }

  txt <- flatten_text(model)

  if(length(txt) == 0L || !any(grepl("~~", txt, fixed = TRUE))) {
    return(NULL)
  }

  lines <- unlist(strsplit(txt, "\n", fixed = TRUE), use.names = FALSE)
  lines <- trimws(lines[grepl("~~", lines, fixed = TRUE)])

  if(length(lines) == 0L) {
    return(NULL)
  }

  pairs_list <- lapply(lines, function(line) {

    line <- sub("#.*$", "", line)
    line <- trimws(line)

    vars <- trimws(unlist(strsplit(line, "\\s*~~\\s*"), use.names = FALSE))
    vars <- vars[nzchar(vars)]

    if(length(vars) < 2L) {
      return(NULL)
    }

    out <- t(utils::combn(vars, 2))
    colnames(out) <- c("lhs", "rhs")
    out

  })

  pairs_list <- Filter(Negate(is.null), pairs_list)

  if(length(pairs_list) == 0L) {
    return(NULL)
  }

  pairs <- do.call(rbind, pairs_list)

  # Remove duplicated/reversed pairs:
  pairs <- t(apply(pairs, 1L, sort))
  colnames(pairs) <- c("lhs", "rhs")
  pairs <- unique(pairs)

  as.data.frame(pairs, stringsAsFactors = FALSE)

}

group_connected_pairs <- function(pairs) {

  if(!is.data.frame(pairs) || ncol(pairs) < 2L) {
    stop("`pairs` must be a data.frame with at least two columns.")
  }

  lhs <- as.character(pairs[[1L]])
  rhs <- as.character(pairs[[2L]])

  if(anyNA(lhs) || anyNA(rhs)) {
    stop("`pairs` cannot contain NA values.")
  }

  # Preserve order of first appearance
  elements <- unique(c(rbind(lhs, rhs)))

  # Create adjacency list
  adj <- setNames(vector("list", length(elements)), elements)

  for (i in seq_along(lhs)) {
    a <- lhs[i]
    b <- rhs[i]

    adj[[a]] <- unique(c(adj[[a]], b))
    adj[[b]] <- unique(c(adj[[b]], a))
  }

  visited <- setNames(rep(FALSE, length(elements)), elements)

  element_groups <- list()
  pair_groups <- list()

  for (el in elements) {

    if(visited[[el]]) next

    stack <- el
    group <- character()

    while (length(stack) > 0L) {

      current <- stack[[1L]]
      stack <- stack[-1L]

      if(visited[[current]]) next

      visited[[current]] <- TRUE
      group <- c(group, current)

      neighbours <- adj[[current]]
      neighbours <- neighbours[!visited[neighbours]]

      stack <- c(stack, neighbours)
    }

    # Pairs involved in this connected component
    pair_idx <- lhs %in% group & rhs %in% group

    element_groups[[length(element_groups) + 1L]] <- group
    pair_groups[[length(pair_groups) + 1L]] <- pairs[pair_idx, , drop = FALSE]
  }

  names(element_groups) <- paste0("group", seq_along(element_groups))
  names(pair_groups) <- paste0("group", seq_along(pair_groups))

  list(
    elements = element_groups,
    pairs = pair_groups
  )
}

parse_lca_dependencies <- function(model, gaussian = NULL, multinomial = NULL) {

  dependencies <- list(
    all_pairs = NULL,
    gaussian_pairs = NULL,
    multinomial_pairs = NULL,
    multinomial_groups = NULL
  )

  error_covs <- extract_cov_pairs(model)

  if(is.null(error_covs)) {
    return(dependencies)
  }

  error_covs$lhs <- as.character(error_covs$lhs)
  error_covs$rhs <- as.character(error_covs$rhs)

  dependencies$all_pairs <- error_covs

  #### Check unsupported dependency statements ####

  # Variables belonging to different likelihoods cannot be modeled jointly

  supported <- (
    error_covs$lhs %in% gaussian &
      error_covs$rhs %in% gaussian
  ) | (
    error_covs$lhs %in% multinomial &
      error_covs$rhs %in% multinomial
  )

  supported <- supported & error_covs$lhs != error_covs$rhs

  unsupported <- error_covs[!supported, , drop = FALSE]

  if(nrow(unsupported) > 0L) {

    unsupported_names <- paste(
      unsupported$lhs,
      unsupported$rhs,
      sep = " ~~ "
    )

    stop(
      "Unsupported residual dependency/dependencies: ",
      paste(unsupported_names, collapse = ", "),
      ". Variables belonging to different likelihoods cannot be modeled jointly."
    )

  }

  #### Gaussian residual-dependency pairs ####

  if(length(gaussian) > 1L) {

    keep <- error_covs$lhs %in% gaussian &
      error_covs$rhs %in% gaussian &
      error_covs$lhs != error_covs$rhs

    gaussian_pairs <- error_covs[keep, , drop = FALSE]

    if(nrow(gaussian_pairs) > 0L) {
      dependencies$gaussian_pairs <- gaussian_pairs
    }

  }

  #### Multinomial residual-dependency pairs ####

  if(length(multinomial) > 1L) {

    keep <- error_covs$lhs %in% multinomial &
      error_covs$rhs %in% multinomial &
      error_covs$lhs != error_covs$rhs

    multinomial_pairs <- error_covs[keep, , drop = FALSE]

    if(nrow(multinomial_pairs) > 0L) {
      dependencies$multinomial_pairs <- multinomial_pairs
      dependencies$multinomial_groups <- group_connected_pairs(multinomial_pairs)
    }

  }

  #### Return ####

  return(dependencies)

}

check_mvgaussian <- function(gaussian, dependencies = NULL) {

  # If at least two items are gaussian, check which of them are involved in
  # covariance structures in the model argument so they are modeled with a
  # multivariate normal distribution. Create also a target matrix where TRUE
  # means that a given covariance is estimated and FALSE means that it is fixed
  # to zero. The diagonal of target should be FALSE because variances are
  # not estimated directly but parameterized as exp(log variances):

  ngaussian <- length(gaussian)
  mvgaussian <- target <- NULL

  if(ngaussian > 1L && !is.null(dependencies$gaussian_pairs)) {

    error_covs <- dependencies$gaussian_pairs

    candidate_mvgaussian <- unique(c(error_covs$lhs, error_covs$rhs))

    if(length(candidate_mvgaussian) > 1L) {

      mvgaussian <- candidate_mvgaussian
      nmvgaussian <- length(mvgaussian)

      target <- matrix(
        FALSE,
        nrow = nmvgaussian,
        ncol = nmvgaussian,
        dimnames = list(mvgaussian, mvgaussian)
      )

      idx <- cbind(
        match(error_covs$lhs, mvgaussian),
        match(error_covs$rhs, mvgaussian)
      )

      target[idx] <- TRUE
      target[idx[, 2:1, drop = FALSE]] <- TRUE

      # Remove the variables in error_covs from gaussian:
      gaussian <- gaussian[!(gaussian %in% mvgaussian)]
      # These removed variables will be only present in mvgaussian

    }
  }

  result <- list(gaussian = gaussian,
                 mvgaussian = mvgaussian,
                 target = target)

  return(result)

}

check_mvmultinomial <- function(multinomial, dependencies = NULL, patterns) {

  mvmultinomial <- list(any_mvmultinomial = FALSE)

  if(multinomial$any_multinomial && !is.null(dependencies$multinomial_pairs)) {

    list2env(multinomial, envir = environment())

    error_covs <- dependencies$multinomial_pairs

    if(nrow(error_covs) > 0L) {

      npairs <- nrow(error_covs)
      pairs <- vector("list", length = npairs)
      loginter_names <- vector("list", length = npairs)

      for(h in seq_len(npairs)) {

        pairs[[h]] <- c(error_covs[h, 1], error_covs[h, 2])
        loginter_names[[h]] <- paste("log_", pairs[[h]], collapse = "x",
                                     sep = "")
      }

      names(pairs) <- unlist(lapply(pairs, FUN = paste, collapse = "."))

      removed_multinomial <- unique(unlist(pairs))
      keep <- multinomial_names[!(multinomial_names %in% removed_multinomial)]

      groups <- dependencies$multinomial_groups
      indep_pairs <- groups$pairs
      indep_pairs_list <- groups$elements
      joint_names <- vapply(indep_pairs_list, paste, character(1), collapse = ".")
      names(indep_pairs) <- names(indep_pairs_list) <- joint_names
      joint_levels <- lapply(indep_pairs_list, FUN = \(x) {
        make.unique(do.call(paste, c(expand.grid(multinomial_factor_levels[x]),
                                     sep = ".")))
      })
      new_levels <- c(multinomial_factor_levels[keep], joint_levels)
      new_K <- unlist(lapply(new_levels, FUN = length))
      new_J <- length(new_levels)
      njoints <- length(joint_levels)
      multinomial_factor_levels_numeric <-
        setNames(lapply(multinomial_factor_lengths, seq_len),
                 names(multinomial_factor_lengths))
      joint_orderings <- lapply(indep_pairs_list, FUN = \(x) {
        expand.grid(multinomial_factor_levels_numeric[x])
      })

      recoded <- as.data.frame(patterns_multinomial[, keep, drop = FALSE])
      partial_cells <- setNames(vector("list", njoints), joint_names)
      for(name in joint_names) {
        vars <- indep_pairs_list[[name]]
        codes <- patterns_multinomial[, vars, drop = FALSE]
        sizes <- multinomial_factor_lengths[vars]
        # The first item varies fastest in expand.grid().
        strides <- cumprod(c(1, head(sizes, -1L)))
        index <- as.integer(codes %*% strides)
        partial <- is.na(index) & rowSums(!is.na(codes)) > 0L
        if(any(partial)) {
          # Equal integer codes identify exactly the same observed event.
          observed <- codes[partial, , drop = FALSE]
          keys <- do.call(paste, as.data.frame(observed))
          unique_keys <- unique(keys)
          index[partial] <- new_K[name] + match(keys, unique_keys) - 1L
          cells <- as.matrix(joint_orderings[[name]]) - 1L
          partial_cells[[name]] <- lapply(match(unique_keys, keys), function(r) {
            known <- !is.na(observed[r, ])
            matches <- sweep(cells[, known, drop = FALSE], 2L, observed[r, known], "==")
            which(rowSums(matches) == sum(known))
          })
        }
        recoded[[name]] <- index
      }
      patterns_mvmultinomial_recoded <- as.matrix(recoded)
      patterns_mvmultinomial <- as.data.frame(Map(function(index, levels) {
        factor(index, levels = seq_along(levels)-1L, labels = levels, ordered = TRUE)
      }, recoded, new_levels), optional = TRUE)
      joints <- patterns_mvmultinomial[joint_names]

      nremoved_multinomial <- length(removed_multinomial)
      removed_logmultinomial <- removed_multinomial
      removed_multinomial_factor_levels <-
        multinomial_factor_levels[removed_multinomial]
      removed_multinomial_factor_lengths <-
        multinomial_factor_lengths[removed_multinomial]

      mvmultinomial <- list(
        any_mvmultinomial = TRUE,
        npairs = npairs,
        pairs = pairs,
        joints = joints,
        loginter_names = loginter_names,
        removed_multinomial = removed_multinomial,
        new_J = new_J,
        new_K = new_K,
        patterns_mvmultinomial = patterns_mvmultinomial,
        patterns_mvmultinomial_recoded = patterns_mvmultinomial_recoded,
        nremoved_multinomial = nremoved_multinomial,
        removed_logmultinomial = removed_logmultinomial,
        removed_multinomial_factor_levels =
          removed_multinomial_factor_levels,
        removed_multinomial_factor_lengths =
          removed_multinomial_factor_lengths,
        indep_pairs = indep_pairs,
        indep_pairs_list = indep_pairs_list,
        new_levels = new_levels,
        njoints = njoints,
        joint_orderings = joint_orderings
      )
      mvmultinomial$partial_cells <- partial_cells

    }

  }

  return(mvmultinomial)

}
