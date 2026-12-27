# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/08/2025

# dxt <- function(p, q) {
#
#   # derivative wrt transpose (just a permutation matrix)
#
#   pq <- p*q
#
#   res <- array(0, dim = c(pq, pq))
#   null <- matrix(0, p, q)
#
#   for(i in 1:pq) {
#     temp <- null
#     temp[i] <- 1
#     res[, i] <- c(t(temp))
#   }
#
#   return(res)
#
# }
gLRhat <- function(lambda, phi) {
  p <- nrow(lambda)
  g <- (lambda %*% phi) %x% diag(p)
  transpose <- as.vector(t(matrix(seq_len(p*p), p)))
  g + g[transpose, , drop = FALSE]
}

gPRhat <- function(lambda, q) {
  pairs <- which(lower.tri(diag(q)), arr.ind = TRUE)
  g <- lambda %x% lambda
  g[, pairs[, 1] + q*(pairs[, 2]-1L), drop = FALSE] +
    g[, pairs[, 2] + q*(pairs[, 1]-1L), drop = FALSE]
}

guRhat <- function(p) {
  gURhat(p, which(diag(p) != 0, arr.ind = TRUE))
}

gURhat <- function(p, pairs = which(lower.tri(diag(p), diag = TRUE), arr.ind = TRUE)) {
  g <- matrix(0, p*p, nrow(pairs))
  columns <- seq_len(nrow(pairs))
  g[cbind(pairs[, 1] + p*(pairs[, 2]-1L), columns)] <- 1
  g[cbind(pairs[, 2] + p*(pairs[, 1]-1L), columns)] <- 1
  g
}

.scale_population_error <- function(R, E, fit, misfit, estimator, df, uniquenesses) {

  p <- nrow(R)
  off <- lower.tri(R)
  if(fit == "rmsr" && is.character(misfit)) {
    fraction <- switch(misfit, close = 0.05, acceptable = 0.10,
                       stop("Unknown RMSR target."))
    misfit <- fraction*mean(1-uniquenesses)
  }
  if(!is.numeric(misfit) || length(misfit) != 1L || !is.finite(misfit) || misfit < 0)
    stop("Supply a non-negative numeric misfit for the requested fit index.")
  if(fit == "cfi" && misfit > 1) stop("CFI must be between 0 and 1.")

  if(fit == "rmsr") {
    delta <- misfit^2 * sum(off)
  } else if(fit == "raw") {
    delta <- misfit
  } else if(fit == "rmsea") {
    if(df <= 0) stop("RMSEA requires positive degrees of freedom.")
    delta <- misfit^2 * df
  } else {
    # CFI uses the independence discrepancy of the generated correlation matrix.
    # At the desired CFI, the model discrepancy is (1-CFI) times the null discrepancy.
    if(estimator == "ml") {
      G <- solve(R, E)
      values <- Re(eigen(G, only.values = TRUE)$values)
      null <- -2*sum(log(diag(chol(R))))
      k <- .positive_ml_root(values, function(z) sum(z) - misfit*sum(log1p(z)) - (1-misfit)*null)
    } else {
      r <- R[off]
      e <- E[off]
      aa <- misfit*sum(e^2)
      bb <- (1-misfit)*sum(r*e)
      cc <- (1-misfit)*sum(r^2)
      if(aa == 0 && bb >= 0) return(NULL)
      k <- if(aa == 0) -cc/(2*bb) else (bb + sqrt(bb^2 + aa*cc))/aa
    }
  }

  if(fit != "cfi") {
    if(delta == 0) {
      k <- 0
    } else if(fit == "rmsr" || estimator != "ml") {
      k <- sqrt(delta/sum(E[off]^2))
    } else {
      k <- grid_search(delta, solve(R, E))
    }
  }
  R_error <- R + k*E
  U <- tryCatch(chol(R_error), error = function(e) NULL)
  if(is.null(U)) return(NULL)
  if(fit == "cfi" || (fit == "rmsr" && estimator == "ml")) {
    delta <- if(estimator == "ml") {
      2*sum(log(diag(chol(R))) - log(diag(U))) + k*sum(diag(solve(R, E)))
    } else sum((k*E[off])^2)
  }
  list(R_error = R_error, fit = fit, delta = delta, misfit = misfit, positive = TRUE)
}

.population_error_space <- function(R, lambda, Phi, Psi, estimator, efa) {

  p <- nrow(lambda)
  q <- ncol(lambda)
  off <- lower.tri(R)
  dL <- gLRhat(lambda, Phi)
  dU <- gURhat(p, which(Psi != 0 & lower.tri(Psi, diag = TRUE), arr.ind = TRUE))
  if(efa) {
    derivatives <- cbind(dL, dU)
  } else {
    derivatives <- dL[, as.vector(lambda != 0), drop = FALSE]
    free_phi <- Phi[lower.tri(Phi)] != 0
    if(any(free_phi)) derivatives <- cbind(derivatives, gPRhat(lambda, q)[, free_phi, drop = FALSE])
    derivatives <- cbind(derivatives, dU)
  }
  if(estimator == "ml") {
    inverse <- solve(R)
    B <- vapply(seq_len(ncol(derivatives)), function(j) {
      (inverse %*% matrix(derivatives[, j], p, p) %*% inverse)[off]
    }, numeric(sum(off)))
    dim(B) <- c(sum(off), ncol(derivatives))
  } else {
    B <- derivatives[as.vector(off), , drop = FALSE]
  }
  # Project only the off-diagonal errors, since the diagonal must stay fixed.
  basis <- qr(B)
  if(basis$rank >= sum(off)) stop("The model leaves no direction for population error.")
  df <- p*(p+1)/2 - (if(efa) qr(derivatives)$rank else ncol(derivatives))
  list(basis = basis, df = df)
}

cudeck <- function(R, lambda, Phi, Psi, fit = "rmsr", misfit = "close",
                   estimator = "minres", efa = FALSE) {
  p <- nrow(R)
  off <- lower.tri(R)
  space <- .population_error_space(R, lambda, Phi, Psi, estimator, efa)
  for(attempt in seq_len(100L)) {
    U <- matrix(stats::runif((p+1)*p, -1, 1), p+1, p)
    residual <- stats::cov2cor(crossprod(U)) * sqrt(outer(diag(Psi), diag(Psi)))
    E <- matrix(0, p, p)
    E[off] <- qr.resid(space$basis, residual[off])
    E <- E + t(E)
    if(!any(E != 0)) next
    result <- .scale_population_error(R, E, fit, misfit, estimator, space$df, diag(Psi))
    if(!is.null(result)) return(result)
  }
  stop("Could not generate a positive-definite matrix with the requested misfit.")
}

yuan <- function(R, lambda, Phi, Psi, fit = "rmsr", misfit = "close",
                 estimator = "minres", efa = FALSE) {
  p <- nrow(R)
  off <- lower.tri(R)
  target <- lambda != 0
  targetphi <- Phi != 0
  targetpsi <- Psi != 0
  start <- c(lambda[target], Phi[targetphi & lower.tri(Phi)], Psi[targetpsi & lower.tri(Psi, diag = TRUE)])
  space <- .population_error_space(R, lambda, Phi, Psi, estimator, efa)
  for(attempt in seq_len(100L)) {
    Rerror <- R
    Rerror[off] <- R[off] + stats::runif(sum(off), -1e-6, 1e-6)
    Rerror[upper.tri(R)] <- t(Rerror)[upper.tri(R)]
    cfa <- CFA(Rerror, target, targetphi, targetpsi, estimator = estimator, start = start)
    if(cfa$convergence != 0) next
    # Remove the residual score before enlarging the small fitted residual.
    E <- matrix(0, p, p)
    E[off] <- qr.resid(space$basis, (Rerror-cfa$model)[off])
    E <- E + t(E)
    if(!any(E != 0)) next
    result <- .scale_population_error(R, E, fit, misfit, estimator, space$df, diag(Psi))
    if(!is.null(result)) return(result)
  }
  stop("Could not generate a positive-definite matrix with the requested misfit.")
}
