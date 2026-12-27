# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026

#### Auxiliary functions for fitting and post-estimation ####

fit_lpearson <- function(dataList, modelInfo) {

  #### Identify the sample-matrix parameter block ####

  S_name <- names(modelInfo$trans)[startsWith(names(modelInfo$trans), "S")]

  if(length(S_name) != 1L) {
    stop("Unable to identify the Pearson covariance or correlation matrix")
  }

  S_labels <- c(modelInfo$trans[[S_name]])
  S_values <- c(dataList$S)

  #### Transformed parameters ####

  idx <- match(modelInfo$transparameters_labels, S_labels)

  if(anyNA(idx)) {
    stop("Unable to match the transformed Pearson parameters")
  }

  transparameters <- S_values[idx]
  names(transparameters) <- modelInfo$transparameters_labels

  #### Free parameters ####

  idx <- match(modelInfo$parameters_labels,
               modelInfo$transparameters_labels)

  if(anyNA(idx)) {
    stop("Unable to match the free Pearson parameters")
  }

  parameters <- transparameters[idx]
  names(parameters) <- modelInfo$parameters_labels

  #### Optimizer-style output ####

  Optim <- list(f = 0,
                elapsed = 0,
                parameters = parameters,
                transparameters = transparameters)

  #### Result ####

  return(Optim)

}

compute_se_lpearson <- function(dataList, modelInfo, Optim, control) {

  #### Variance-covariance matrix ####

  if(dataList$nobs < 2L) {

    VCOV <- matrix(0,
                   nrow = modelInfo$nparam,
                   ncol = modelInfo$nparam)

  } else if(dataList$VCOV_type == "standard" && anyNA(dataList$data) &&
            control$missing == "pairwise.complete.obs") {

    # Each pair of covariance estimates shares only the cases on which
    # both pairs were observed. Complete data give the usual divisor N.
    S <- dataList$S
    pairs <- which(lower.tri(S, diag = TRUE), arr.ind = TRUE)
    observed <- !is.na(as.matrix(dataList$data))
    observed_pairs <- observed[, pairs[, 1L], drop = FALSE] &
      observed[, pairs[, 2L], drop = FALSE]
    n <- colSums(observed_pairs)
    if(any(n < 2L)) stop("Each covariance needs at least two joint observations")
    VCOV <- asymptotic_normal(S)*crossprod(observed_pairs)/outer(n, n)

    if(control$std.ov) {
      # Apply the derivative of each correlation to its covariance and
      # the two marginal variances.
      variances <- which(pairs[, 1L] == pairs[, 2L])
      off_diag <- which(pairs[, 1L] != pairs[, 2L])
      D <- matrix(0, length(off_diag), nrow(pairs))
      row <- seq_along(off_diag)
      i <- pairs[off_diag, 1L]
      j <- pairs[off_diag, 2L]
      scale <- sqrt(diag(S)[i]*diag(S)[j])
      rho <- S[cbind(i, j)]/scale
      D[cbind(row, off_diag)] <- 1/scale
      D[cbind(row, variances[i])] <- -0.5*rho/diag(S)[i]
      D[cbind(row, variances[j])] <- -0.5*rho/diag(S)[j]
      VCOV <- D %*% VCOV %*% t(D)
    }

  } else if(dataList$VCOV_type == "standard") {

    VCOV <- asymptotic_normal(dataList$S,
                              cov = !control$std.ov,
                              diag = FALSE)/dataList$nobs

  } else if(dataList$VCOV_type == "robust") {

    VCOV <- asymptotic_general(as.matrix(dataList$data),
                               cov = !control$std.ov,
                               diag = FALSE)/dataList$nobs

  } else {

    stop("Unknown VCOV method")

  }

  if(nrow(VCOV) != length(modelInfo$parameters_labels) ||
     ncol(VCOV) != length(modelInfo$parameters_labels)) {
    stop("The variance-covariance matrix does not match the number of free Pearson parameters")
  }

  rownames(VCOV) <- colnames(VCOV) <- modelInfo$parameters_labels

  se <- sqrt(diag(VCOV))
  names(se) <- modelInfo$parameters_labels

  #### Result ####

  result <- list(VCOV = VCOV,
                 se = se)

  return(result)

}

print_lpearson_message <- function(msg) {

  w <- nchar(msg)+4L

  cat("\n", "+", strrep("-", w), "+\n",
      "|  ", msg, "  |\n",
      "+", strrep("-", w), "+\n\n", sep = "")

  #### Result ####

  return(invisible(NULL))

}
