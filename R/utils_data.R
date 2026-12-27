# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/09/2026

make_design_matrix <- function(covariates, data, drop_levels = TRUE, contrasts = NULL) {

  nobs <- nrow(data)

  if(is.null(covariates) || length(covariates) == 0L) {

    X <- matrix(
      1,
      nrow = nobs,
      ncol = 1L,
      dimnames = list(NULL, "(Intercept)")
    )

  } else {

    if(!is.character(covariates)) {
      stop("covariates must be NULL or a character vector with variable names in data.")
    }

    X_df <- data[, covariates, drop = FALSE]

    # Transform characters into factors:
    char_cols <- vapply(X_df, is.character, logical(1L))
    X_df[char_cols] <- lapply(X_df[char_cols], factor)

    # Create design matrix:
    if(drop_levels) X_df <- droplevels(X_df)
    mf <- model.frame(~ . + 1, data = X_df, na.action = na.pass)
    X  <- model.matrix(~ . + 1, data = mf, contrasts.arg = contrasts)

    # Rename factor dummy columns:
    fac_cols <- names(X_df)[vapply(X_df, is.factor, logical(1L))]

    for(v in fac_cols) {

      term_id <- match(v, attr(terms(~ . + 1, data = X_df), "term.labels"))
      i <- which(attr(X, "assign") == term_id)

      if(length(i) > 0L) {
        old_names <- colnames(X)[i]
        level_names <- substring(old_names, nchar(v) + 1L)
        colnames(X)[i] <- paste0(v, "_", level_names)
      }
    }
  }

  return(X)

}

make_patterns <- function(data, weights = NULL, any_continuous) {

  nobs <- nrow(data)

  if(any_continuous) {

    npatterns <- nobs
    pattern_names <- rownames(data)

    pattern_weights <- if(is.null(weights)) {
      rep(1, nobs)
    } else {
      weights
    }

    result <- list(
      patterns = data,
      npatterns = npatterns,
      pattern_names = pattern_names,
      pattern_weights = pattern_weights,
      full2short = seq_len(npatterns),
      short2full = seq_len(npatterns)
    )

    return(result)
  }

  dt <- data.table::as.data.table(data)
  data_names <- colnames(data)
  # Keep the same group identity for counting and expanding the patterns.
  first_column <- tail(make.unique(c(data_names, ".first")), 1L)
  dt[, (first_column) := .I[1L], by = data_names]
  first <- dt[[first_column]]
  full2short <- unique(first)
  short2full <- match(first, full2short)
  npatterns <- length(full2short)
  pattern_names <- paste("pattern", seq_len(npatterns), sep = "")
  patterns <- as.matrix(data[full2short, , drop = FALSE])
  rownames(patterns) <- pattern_names

  pattern_weights <- if(is.null(weights)) {
    tabulate(short2full, npatterns)
  } else {
    as.numeric(rowsum(weights, short2full, reorder = FALSE))
  }

  result <- list(
    patterns = patterns,
    npatterns = npatterns,
    pattern_names = pattern_names,
    pattern_weights = pattern_weights,
    full2short = full2short,
    short2full = short2full
  )

  return(result)
}

normalize_lcfa_sample_mean <- function(sample.mean, item_names, ngroups,
                                       group_label = NULL,
                                       meanstructure, std.ov) {

  if(is.null(sample.mean)) {

    if(meanstructure) {
      stop("sample.mean= argument is missing, but model contains mean/intercept parameters.")
    }

    sample.mean <- lapply(item_names, FUN = \(x) {
      setNames(rep(0, length(x)), x)
    })

  } else if(ngroups == 1L && !is.list(sample.mean)) {

    sample.mean <- list(sample.mean)

  } else if(!is.list(sample.mean) || length(sample.mean) != ngroups) {

    stop("sample.mean must be a vector or a list with one vector per group")

  }

  if(ngroups > 1L &&
     !is.null(group_label) &&
     !is.null(names(sample.mean))) {

    if(!setequal(names(sample.mean), group_label)) {
      stop("Names of sample.mean must match the groups in sample.cov")
    }

    sample.mean <- sample.mean[group_label]

  }

  result <- vector("list", ngroups)

  for(i in seq_len(ngroups)) {

    x <- sample.mean[[i]]

    if(is.matrix(x)) {

      if(!any(dim(x) == 1L)) {
        stop("Each sample.mean element must be a vector")
      }

      if(ncol(x) == 1L) {
        x_names <- rownames(x)
      } else {
        x_names <- colnames(x)
      }

      x <- c(x)

      if(!is.null(x_names)) {
        names(x) <- x_names
      }

    }

    if(!is.numeric(x) || length(x) != length(item_names[[i]]) ||
       any(!is.finite(x))) {
      stop("Each sample.mean element must contain one finite numeric value for each observed variable")
    }

    if(is.null(names(x))) {

      names(x) <- item_names[[i]]

    } else {

      if(any(names(x) == "") || anyDuplicated(names(x))) {
        stop("sample.mean must have unique, non-empty names")
      }

      unknown <- setdiff(names(x), item_names[[i]])
      missing <- setdiff(item_names[[i]], names(x))

      if(length(unknown) > 0L || length(missing) > 0L) {
        stop("Names of sample.mean must match the observed variables in the model")
      }

      x <- x[item_names[[i]]]

    }

    if(std.ov) {
      x[] <- 0
    }

    result[[i]] <- x

  }

  if(ngroups > 1L && !is.null(group_label)) {
    names(result) <- group_label
  }

  #### Result ####

  return(result)

}
