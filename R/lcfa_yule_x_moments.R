# Conditional ordinal probit margins for the Yule first stage.
.lcfa_yule_margin <- function(y, X, item) {
  fail <- function(message) stop("Conditional Yule margin for '", item, "': ", message,
                                 call. = FALSE)
  if(is.factor(y)) {
    categories <- nlevels(y)
    y <- as.integer(y)
  } else {
    if(!(is.numeric(y) || is.logical(y)) || any(is.infinite(y))) {
      fail("supply finite numeric categories or a factor with ordered levels.")
    }
    values <- sort(unique(y[!is.na(y)]))
    categories <- length(values)
    y <- match(y, values)
  }
  ok <- !is.na(y)
  counts <- tabulate(y[ok], nbins = categories)
  if(categories < 2L || any(counts == 0L)) {
    fail("each category must have observations and at least two categories are required.")
  }
  m <- categories - 1L
  q <- ncol(X)
  observed <- which(ok)
  yl <- y[ok] - 1L
  yu <- y[ok]
  lower <- yl > 0L
  upper <- yu <= m
  if(length(observed) <= q) {
    fail("the predictor design for the observed responses is rank deficient.")
  }

  # Centering and scaling only affect the numerical fit. The reported cutpoints
  # are at X = 0 and the slopes are on the original predictor scale.
  z <- X[ok, , drop = FALSE]
  center <- colMeans(z)
  scale <- apply(z, 2L, stats::sd)
  if(any(scale == 0)) fail("the predictor design for the observed responses is rank deficient.")
  z <- sweep(sweep(z, 2L, center), 2L, scale, "/")
  if(qr(z)$rank < q) fail("the predictor design for the observed responses is rank deficient.")
  ti <- seq_len(m)
  bi <- m + seq_len(q)
  vlo <- vup <- cbind(matrix(0, length(observed), m), -z)
  vlo[cbind(which(lower), yl[lower])] <- 1
  vup[cbind(which(upper), yu[upper])] <- 1

  interval_probability <- function(a, b) {
    p <- stats::pnorm(b) - stats::pnorm(a)
    idx <- a > 0
    p[idx] <- stats::pnorm(a[idx], lower.tail = FALSE) -
      stats::pnorm(b[idx], lower.tail = FALSE)
    p
  }
  likelihood <- function(par, deriv = FALSE) {
    tau <- par[ti]
    if(any(diff(tau) <= 0)) return(-Inf)
    eta <- drop(z %*% par[bi])
    cuts <- c(-Inf, tau, Inf)
    a <- cuts[yl + 1L] - eta
    b <- cuts[yu + 1L] - eta
    prob <- interval_probability(a, b)
    if(any(prob <= 0 | !is.finite(prob))) return(-Inf)
    ll <- sum(log(prob))
    if(!deriv) return(ll)
    lo <- stats::dnorm(a) / prob
    up <- stats::dnorm(b) / prob
    score <- up * vup - lo * vlo
    # Negative observed Hessian of the ordinal log likelihood.
    a[!lower] <- 0
    b[!upper] <- 0
    info <- crossprod(score) + crossprod(vup, (b * up) * vup) -
      crossprod(vlo, (a * lo) * vlo)
    list(ll = ll, score = score, info = info)
  }

  par <- c(stats::qnorm(cumsum(counts)[ti] / length(observed)), rep(0, q))
  for(iter in seq_len(60L)) {
    fit <- likelihood(par, deriv = TRUE)
    inv <- tryCatch(chol2inv(chol(fit$info)), error = function(e) NULL)
    if(is.null(inv) || !all(is.finite(inv)) || rcond(fit$info) < 1e-12) {
      fail("the information matrix is singular. Check the categories and predictor separation.")
    }
    g <- colSums(fit$score)
    step <- drop(inv %*% g)
    if(max(abs(step)) < 1e-10 * (1 + max(abs(par)))) break
    if(iter == 60L) fail("ordinal probit estimation did not converge. Check predictor separation.")
    step_size <- 1
    repeat {
      proposal <- par + step_size * step
      new_ll <- likelihood(proposal)
      if(new_ll >= fit$ll - 1e-13 * (1 + abs(fit$ll))) break
      step_size <- step_size / 2
      if(step_size < 1e-10) fail("ordinal probit estimation did not converge.")
    }
    par <- proposal
  }

  transform <- diag(m + q)
  transform[ti, bi] <- rep(center / scale, each = m)
  transform[cbind(bi, bi)] <- 1 / scale
  coef <- drop(transform %*% par)
  names(coef) <- c(paste0(item, "|t", ti), paste(item, colnames(X), sep = "~"))
  n <- nrow(X)
  influence <- matrix(0, n, m + q, dimnames = list(NULL, names(coef)))
  influence[ok, ] <- n * fit$score %*% inv %*% t(transform)
  eta <- numeric(n)
  eta[ok] <- drop(z %*% par[bi])
  cuts <- outer(-eta, par[ti], "+")
  probability <- interval_probability(cbind(-Inf, cuts), cbind(cuts, Inf))
  if(any(probability <= 0)) fail("fitted category probabilities are numerically zero.")
  list(y = y, coefficients = coef, influence = influence, probability = probability,
       density = stats::dnorm(cuts))
}

.lcfa_yule_x_moments <- function(Y, X) {
  X <- as.matrix(X)
  Y <- as.data.frame(Y)
  items <- names(Y)
  predictors <- colnames(X)
  n <- nrow(X)
  q <- ncol(X)
  p <- ncol(Y)
  if(!is.numeric(X) || !all(is.finite(X)) || n != nrow(Y) || !n || !p || !q ||
     is.null(predictors)) {
    stop("Conditional Yule moments require named indicators and complete numeric predictors.")
  }
  margins <- lapply(items, function(item) .lcfa_yule_margin(Y[[item]], X, item))
  thresholds <- unlist(lapply(margins, function(a) head(a$coefficients, -q)))
  slopes <- t(matrix(unlist(lapply(margins, function(a) tail(a$coefficients, q))),
                     nrow = q, ncol = p))
  dimnames(slopes) <- list(items, predictors)
  cov <- diag(p)
  dimnames(cov) <- list(items, items)
  pairs <- which(lower.tri(cov), arr.ind = TRUE)
  names_obs <- c(names(thresholds), c(outer(items, predictors, paste, sep = "~")),
                 if(nrow(pairs)) paste(items[pairs[, 2L]], items[pairs[, 1L]], sep = "~~"))
  influence <- matrix(0, n, length(names_obs), dimnames = list(NULL, names_obs))
  for(a in margins) influence[, names(a$coefficients)] <- a$influence

  # Fitting the margins contributes to the sampling variation of every pair.
  # d contains the derivatives with respect to the conditional probit cutpoints.
  margin_effect <- function(a, derivative) {
    d <- a$density * derivative
    gradient <- c(colSums(d), -crossprod(X, rowSums(d)))
    drop(a$influence %*% gradient)
  }
  for(k in seq_len(nrow(pairs))) {
    i <- pairs[k, 2L]
    j <- pairs[k, 1L]
    a <- margins[[i]]
    b <- margins[[j]]
    pair <- tryCatch(.lcfa_yule_pair(a$y, b$y, a$probability, b$probability),
                     error = function(e) stop("Conditional Yule pair '", items[i], "' and '",
                                              items[j], "': ", conditionMessage(e), call. = FALSE))
    cov[i, j] <- cov[j, i] <- pair$value
    influence[, length(thresholds) + p * q + k] <-
      pair$influence + margin_effect(a, pair$margin1) + margin_effect(b, pair$margin2)
  }
  observed <- setNames(c(thresholds, slopes, cov[pairs]), names_obs)
  NACOV <- crossprod(influence) / n
  list(observed = observed, thresholds = thresholds, slopes = slopes, cov = cov,
       means = setNames(numeric(p), items), NACOV = NACOV)
}
