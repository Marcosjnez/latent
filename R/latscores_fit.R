# Validate covariance matrices; clip only negative roundoff, never a Heywood case.
.latscores_covariance <- function(x, tol, name, positive = FALSE) {
  if (!is.matrix(x) || !is.numeric(x) || any(!is.finite(x))) stop("Invalid ", name, ".")
  size <- max(abs(x), .Machine$double.xmin)
  if (max(abs(x - t(x))) > tol * size * 10) stop(name, " must be symmetric.")
  x <- (x + t(x))/2
  e <- eigen(x, symmetric = TRUE)
  cutoff <- tol * max(abs(e$values), .Machine$double.xmin)
  if (min(e$values) < -cutoff || (positive && min(e$values) <= cutoff)) {
    stop(name, " must be ", if (positive) "positive definite" else "positive semidefinite", ".")
  }
  if (any(e$values < 0)) {
    fixed <- tcrossprod(sweep(e$vectors, 2L, sqrt(pmax(e$values, 0)), "*"))
    dimnames(fixed) <- dimnames(x)
    x <- fixed
  }
  x
}

.latscores_power <- function(x, power, tol, name) {
  x <- .latscores_covariance(x, tol, name, positive = TRUE)
  e <- eigen(x, symmetric = TRUE)
  sweep(e$vectors, 2L, e$values^power, "*") %*% t(e$vectors)
}

# Weights have p rows and q columns: centered_data %*% weights.
latscores_weights <- function(lambda, phi, sigma, method, tol = 1e-10) {
  if (method == "Harman") {
    K <- .latscores_covariance(crossprod(lambda), tol, "loading crossproduct", TRUE)
    return(t(solve(K, t(lambda))))
  }
  R <- chol(sigma)
  Z <- forwardsolve(t(R), lambda)
  G <- backsolve(R, Z)
  if (method == "regression") return(G %*% phi)
  if (method == "Bartlett") {
    K <- .latscores_covariance(crossprod(Z), tol, "loading information matrix", TRUE)
    return(t(solve(K, t(G))))
  }
  H <- .latscores_power(phi, 0.5, tol, "latent covariance")
  D <- if (method == "Green") phi %*% H else H
  # The polar factor U V' equals C (C'C)^(-1/2), C = Sigma^(-1/2) Lambda D.
  # Thin SVD avoids squaring the condition number in the inverse square root.
  sv <- svd(Z %*% D, nu = ncol(lambda), nv = ncol(lambda))
  if (length(sv$d) < ncol(lambda) || min(sv$d) <= tol * max(sv$d)) {
    stop("Covariance-preserving scores require full loading rank in this pattern.")
  }
  backsolve(R, sv$u %*% t(sv$v)) %*% H
}

fit_latscores <- function(dataList, modelInfo) {
  scores <- weights <- patterns <- memberships <- vector("list", dataList$ngroups)
  tol <- modelInfo$control_optimizer$tol
  for (g in seq_len(dataList$ngroups)) {
    X <- dataList$centered[[g]]
    m <- dataList$models[[g]]
    q <- ncol(m$lambda)
    F <- matrix(NA_real_, nrow(X), q, dimnames = list(rownames(X), colnames(m$lambda)))
    rows <- seq_len(nrow(X))
    if (!is.null(m$latent_offset)) rows <- rows[stats::complete.cases(m$latent_offset)]
    membership <- rep.int(NA_integer_, nrow(X))
    if (length(rows) && anyNA(X)) {
      key <- do.call(paste, unname(as.list(as.data.frame(is.na(X[rows, , drop = FALSE])))))
      index <- match(key, unique(key))
      membership[rows] <- index
      rows_by_pattern <- split(rows, index)
    } else {
      membership[rows] <- 1L
      rows_by_pattern <- if (length(rows)) list(rows) else list()
    }
    pats <- wts <- vector("list", length(rows_by_pattern))
    for (k in seq_along(rows_by_pattern)) {
      rows <- rows_by_pattern[[k]]
      obs <- which(!is.na(X[rows[1L], ]))
      pats[[k]] <- list(rows = rows, observed = obs)
      if (dataList$missing == "complete" && length(obs) < ncol(X)) next
      if (!length(obs)) {
        if (dataList$method != "regression") stop("Only regression scores support a completely missing row.")
        B <- matrix(0, 0L, q)
      } else {
        B <- tryCatch(latscores_weights(m$lambda[obs, , drop = FALSE], m$latent_cov,
                                        m$model[obs, obs, drop = FALSE], dataList$method, tol),
                      error = function(e) stop("Group ", dataList$group_label[g],
                        ", observed pattern ", k, ": ", conditionMessage(e), call. = FALSE))
      }
      dimnames(B) <- list(rownames(m$lambda)[obs], colnames(m$lambda))
      wts[[k]] <- B
      F[rows, ] <- sweep(X[rows, obs, drop = FALSE] %*% B, 2L, m$latent_means, "+")
    }
    if (!is.null(m$latent_offset)) F <- F + m$latent_offset
    names(pats) <- names(wts) <- if (length(pats)) paste0("pattern", seq_along(pats)) else character(0L)
    names(membership) <- rownames(X)
    scores[[g]] <- F; weights[[g]] <- wts
    patterns[[g]] <- pats; memberships[[g]] <- membership
  }
  names(scores) <- dataList$scores_group
  names(weights) <- names(patterns) <- names(memberships) <- dataList$group_label
  values <- stats::setNames(unname(unlist(scores)), modelInfo$parameters_labels)
  list(scores = scores, Optim = list(f = 0, convergence = TRUE, iterations = 0L,
       elapsed = 0, parameters = values, transparameters = values,
       weights = weights, patterns = patterns, case_pattern = memberships))
}
