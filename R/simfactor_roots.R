# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/08/2025

.positive_ml_root <- function(values, discrepancy) {
  # Find the root before the perturbed covariance reaches its singular boundary.
  magnitude <- max(abs(values))
  values <- values/magnitude
  limit <- if(min(values) < 0) (1-.Machine$double.eps)/-min(values) else Inf
  upper <- min(1, limit)
  f <- function(k) discrepancy(k*values)
  while(f(upper) < 0) {
    if(upper >= limit) stop("The target exceeds the numerically positive-definite range.")
    upper <- min(2*upper, limit)
  }
  stats::uniroot(f, c(0, upper), tol = 1e-13)$root/magnitude
}

grid_search <- function(delta, G) {

  if(delta == 0) return(0)
  values <- eigen(G, only.values = TRUE)$values
  if(any(abs(Im(values)) > 1e-8 * max(Mod(values)))) stop("Expected a covariance error direction with real eigenvalues.")
  values <- Re(values)
  if(!any(values != 0) || !is.finite(delta) || delta < 0) stop("Invalid ML discrepancy or error direction.")

  .positive_ml_root(values, function(z) sum(z-log1p(z))-delta)
}

opt <- function(x, delta, G) {
  grid_search(delta, G)
}

opt_error <- function(x, delta, G) {
  tryCatch(opt(x, delta, G), error = function(e) x)
}

root_ml <- function(x, delta, G) {

  I <- diag(nrow(G))
  f <- x*sum(diag(G)) - log(det(I + x*G)) - delta

  return(f^2)

}
groot_ml <- function(x, delta, G) {

  I <- diag(nrow(G))
  f <- x*sum(diag(G)) - log(det(I + x*G)) - delta
  g <- sum(diag(G)) - sum(diag(solve(I + x*G) %*% G))
  g <- 2*g*f

  return(g)

}
