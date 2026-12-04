# Conditional least-squares statistics for continuous responses with missing values.
.lcfa_pairwise_dwls_x <- function(Y, X, se_type = "standard", unit_weights = FALSE) {

  Y <- as.matrix(Y)
  X <- as.matrix(X)
  if(!is.numeric(Y) || any(is.infinite(Y))) stop("Continuous responses must be numeric and finite when observed.")
  if(!is.numeric(X) || any(!is.finite(X))) stop("Conditional regressions require complete, finite predictors.")
  items <- colnames(Y)
  predictors <- colnames(X)
  Z <- cbind("1" = 1, X)
  n <- nrow(Y)
  p <- ncol(Y)
  k <- ncol(Z)
  pairs <- which(lower.tri(matrix(0, p, p), diag = TRUE), arr.ind = TRUE)
  reg_names <- c(outer(colnames(Z), items, function(z, y) paste(y, z, sep = "~")))
  cov_names <- paste(items[pairs[, 2L]], items[pairs[, 1L]], sep = "~~")

  coefficients <- matrix(0, p, k, dimnames = list(items, colnames(Z)))
  residuals <- matrix(NA_real_, n, p)
  S <- matrix(0, p, p, dimnames = list(items, items))
  robust <- identical(se_type, "robust")
  influence <- matrix(0, n, if(robust) p*k+nrow(pairs) else p*k)
  reg_columns <- matrix(seq_len(p*k), nrow = k)

  # Fit each indicator on the fixed predictors using all its observed values.
  for(j in seq_len(p)) {
    rows <- which(!is.na(Y[, j]))
    Zj <- Z[rows, , drop = FALSE]
    if(length(rows) <= k) stop("Too few observed values to estimate the regression for ", items[j], ".")
    fit <- stats::lm.fit(Zj, Y[rows, j])
    if(fit$rank < k) stop("The predictor design is rank deficient for ", items[j], ".")
    coefficients[j, ] <- fit$coefficients
    residuals[rows, j] <- fit$residuals
    # QR gives Zj (Zj'Zj)^-1 in pivot order without forming the cross-product.
    design_inverse <- t(backsolve(qr.R(fit$qr), t(qr.Q(fit$qr))))
    columns <- reg_columns[, j]
    influence[rows, columns[fit$qr$pivot]] <- n*design_inverse
    if(robust) {
      influence[rows, columns] <- fit$residuals*influence[rows, columns, drop = FALSE]
    } else {
      # Use the same sample predictor covariance convention as complete DWLS.
      nj <- length(rows)
      slopes <- columns[-1L]
      influence[rows, slopes] <- sqrt((nj-1L)/nj)*influence[rows, slopes, drop = FALSE]
      influence[rows, columns[1L]] <- n/nj -
        influence[rows, slopes, drop = FALSE] %*% colMeans(X[rows, , drop = FALSE])
    }
  }

  for(a in seq_len(nrow(pairs))) {
    j <- pairs[a, 1L]
    l <- pairs[a, 2L]
    rows <- which(!is.na(residuals[, j]) & !is.na(residuals[, l]))
    nij <- length(rows)
    if(nij < 2L) stop("Too few jointly observed responses for ", cov_names[a], ".")
    ej <- residuals[rows, j]
    el <- residuals[rows, l]
    product <- ej*el
    S[j, l] <- S[l, j] <- sum(product)/(nij-1L)
    if(!robust) next

    column <- p*k+a
    influence[rows, column] <- (n/nij)*(product-mean(product))
    # Each pair can use fewer observations than either of its regressions.
    # Propagate estimation of both sets of regression coefficients into S.
    Zpair <- Z[rows, , drop = FALSE]
    influence[, column] <- influence[, column] -
      influence[, reg_columns[, j], drop = FALSE] %*% (crossprod(Zpair, el)/nij) -
      influence[, reg_columns[, l], drop = FALSE] %*% (crossprod(Zpair, ej)/nij)
  }

  if(robust) {
    NACOV <- crossprod(influence)/n
  } else {
    # Under conditional normality the regression and covariance scores are
    # uncorrelated. Two covariance estimates share only their common cases.
    response <- rep(seq_len(p), each = k)
    Vreg <- (crossprod(influence)/n)*S[response, response, drop = FALSE]
    j <- pairs[, 1L]
    l <- pairs[, 2L]
    both <- !is.na(Y[, j, drop = FALSE]) & !is.na(Y[, l, drop = FALSE])
    counts <- colSums(both)
    overlap <- n*crossprod(both)/outer(counts, counts)
    Vcov <- overlap*(S[j, j, drop = FALSE]*S[l, l, drop = FALSE] +
                     S[j, l, drop = FALSE]*S[l, j, drop = FALSE])
    NACOV <- as.matrix(Matrix::bdiag(Vreg, Vcov))
  }
  dimnames(NACOV) <- rep(list(c(reg_names, cov_names)), 2L)
  variances <- diag(NACOV)
  if(!unit_weights && any(!is.finite(variances) | variances <= 0)) {
    stop("No positive sampling variance for DWLS statistic ",
         names(variances)[which(!is.finite(variances) | variances <= 0)[1L]], ".")
  }
  observed <- setNames(c(t(coefficients), S[pairs]), c(reg_names, cov_names))
  weights <- if(unit_weights) setNames(rep(1, length(observed)), names(observed)) else 1/variances
  list(observed = observed, weights = weights, NACOV = NACOV,
       slopes = coefficients[, predictors, drop = FALSE], means = coefficients[, 1L],
       cov = S, thresholds = numeric(0))

}
