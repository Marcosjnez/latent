# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 21/08/2026

#### Function to fit the model ####

fit_lmean <- function(dataList, modelInfo, control) {

  means_vector <- paste("means", control$subfix, sep = "")

  if(control$std.ov) {
    means <- rep(0, dataList$nitems)
  } else {
    means <- colMeans(dataList$data, na.rm = TRUE)
  }

  means <- matrix(means,
                  nrow = dataList$nitems,
                  ncol = 1L,
                  dimnames = dimnames(modelInfo$trans[[means_vector]]))

  values <- c(means)
  names(values) <- c(modelInfo$trans[[means_vector]])

  Optim <- list()
  Optim$f <- 0

  Optim$parameters <- values[modelInfo$parameters_labels]
  Optim$transparameters <- values[modelInfo$transparameters_labels]

  names(Optim$parameters) <- modelInfo$parameters_labels
  names(Optim$transparameters) <- modelInfo$transparameters_labels

  Optim$elapsed <- 0

  #### Result ####

  return(Optim)

}

#### Function to compute standard errors ####

compute_se_lmean <- function(dataList, modelInfo, Optim, control) {

  if(dataList$nobs < 2L || control$std.ov) {

    VCOV <- matrix(0,
                   nrow = dataList$nitems,
                   ncol = dataList$nitems)

  } else {

    X <- as.matrix(dataList$data)
    observed <- !is.na(X)
    nobs_item <- colSums(observed)

    if(any(nobs_item == 0L)) {
      stop("Every variable must contain at least one observed value")
    }

    means <- colMeans(X, na.rm = TRUE)
    centered <- sweep(X, MARGIN = 2L, STATS = means, FUN = "-")
    centered[!observed] <- 0

    nobs_pair <- crossprod(observed)
    crossproducts <- crossprod(centered)

    sample_cov <- matrix(0,
                         nrow = dataList$nitems,
                         ncol = dataList$nitems)

    estimable <- nobs_pair > 1L
    sample_cov[estimable] <-
      crossproducts[estimable]/(nobs_pair[estimable]-1L)

    denominator <- outer(nobs_item, nobs_item)
    VCOV <- sample_cov*nobs_pair/denominator

  }

  rownames(VCOV) <- colnames(VCOV) <- modelInfo$parameters_labels

  SE <- list(
    VCOV = VCOV,
    se = sqrt(diag(VCOV))
  )

  names(SE$se) <- modelInfo$parameters_labels

  #### Result ####

  return(SE)

}

#### Function to print progress messages ####

print_lmean_message <- function(msg) {

  w <- nchar(msg)+4L

  cat("\n", "+", strrep("-", w), "+\n",
      "|  ", msg, "  |\n",
      "+", strrep("-", w), "+\n\n", sep = "")

  #### Result ####

  return(invisible(NULL))

}
