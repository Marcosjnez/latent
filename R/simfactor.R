# Author: Marcos Jimenez
# email: m.j.jimenezhenriquez@vu.nl
# Modification date: 10/08/2025

#' @title
#' Simulate factor structures with misspecification errors
#' @description
#'
#' Simulate factor and bifactor structures with crossloadings, correlated factors, and more.
#'
#' @usage
#'
#' simfactor(nfactors = 3, nitems = 4, loadings = "medium",
#' crossloadings = 0, correlations_g = 0.3, correlations = 0,
#' estimator = "uls", fit = "rmsr", misfit = "close",
#' error_method = "cudeck", efa = FALSE,
#' ngenerals = 0, loadings_g = "medium",
#' pure = FALSE,
#' lambda = NULL, Phi = NULL, Psi = NULL)
#'
#' @param nfactors Number of factors.
#' @param nitems Number of items per factor.
#' @param loadings Loadings' magnitude on the factors: "low", "medium" or "high". Defaults to "medium".
#' @param crossloadings Magnitude of the cross-loadings among the group factors. Defaults to 0.
#' @param correlations Correlation among the factors. Defaults to 0.
#' @param estimator Estimator used to generate population error. Defaults to "uls".
#' @param fit Fit index used to control the population error. One of \code{"rmsr"},
#'   \code{"rmsea"}, \code{"cfi"}, or \code{"raw"} for the estimator discrepancy.
#' @param misfit Target value of the selected fit index. For RMSR, \code{"close"} and
#'   \code{"acceptable"} use 5 and 10 percent of the mean communality. A numeric
#'   zero or \code{"zero"} requests the model without population error.
#' @param error_method Method used to control population error: c("yuan", "cudeck"). Defaults to "cudeck".
#' @param efa Reproduce the error with EFA or CFA. Defaults to FALSE (CFA).
#' @param ngenerals Number of general factors.
#' @param loadings_g Loadings' magnitude on the general factors: "low", "medium" or "high". Defaults to "medium".
#' @param correlations_g Correlation among the general factors. Defaults to 0.3.
#' @param pure Fix a pure item on each general factor. Defaults to FALSE.
#' @param lambda Custom loading matrix. If Phi is NULL, then all the factors will be correlated at the value given in correlations.
#' @param Phi Custom Phi matrix. If lambda is NULL, then Phi should be conformable to the loading matrix specified with the above arguments.
#' @param Psi Custom residual covariance matrix. Its off-diagonal entries
#'   specify residual covariances. Its diagonal is set to the uniquenesses.
#'
#' @details The population correlation matrix is
#' \deqn{R=\Lambda\Phi\Lambda^\top+\Psi,}{
#' R = Lambda Phi Lambda' + Psi,}
#' where \eqn{\Phi} is the factor correlation matrix and \eqn{\Psi} is the
#' residual covariance. Each uniqueness is one minus the corresponding
#' diagonal of the common covariance \eqn{\Lambda\Phi\Lambda^\top}{
#' Lambda Phi Lambda'}. This makes each response have unit variance.
#' \code{R_error} is the population matrix after the requested misspecification
#' is added. With \code{misfit = 0} it equals \code{R}. Sampling from either
#' matrix adds a separate source of variation.
#'
#' \code{simfactor} generates bi-factor and generalized bifactor patterns with cross-loadings, pure items and
#' correlations among the general and group factors. When \code{crossloadings} is different than 0, one cross-loading
#' is introduced for an item pertaining to each group factor. When \code{pure} is TRUE, one item loading of each group
#' factor is removed so that the item loads entirely on the general factor. To maintain the item communalities
#' constant upon these modifications, the item loading on the other factors may shrink (if adding cross-loadings)
#' or increase (if setting pure items).
#'
#' Loading magnitudes may range between 0.3-0.5 ("low"), 0.4-0.6 ("medium") and 0.5-0.7 ("high"). Custom ranges can be supplied as vectors (i.e., c(0.2, 0.5))
#'
#' @return List with the following objects:
#' \item{lambda}{Population loading matrix.}
#' \item{Phi}{Population factor correlation matrix.}
#' \item{Psi}{Population covariance matrix between the errors.}
#' \item{R}{Model correlation matrix.}
#' \item{R_error}{Model correlation matrix with misspecification errors.}
#' \item{uniquenesses}{Population uniquenesses.}
#' \item{delta}{Population discrepancy corresponding to the requested misfit.}
#' \item{fit, misfit}{The fit index and the misfit target used.}
#'
#' @references
#' Cudeck, R., & Browne, M. W. (1992). Constructing a covariance matrix that yields a specified minimizer and a specified minimum discrepancy function value. \emph{Psychometrika, 57}(3), 357–369. \doi{10.1007/BF02295424}
#'
#' Jiménez, M., Abad, F. J., Garcia-Garzon, E., & Garrido, L. E. (2023). Exploratory Bi-factor Analysis with Multiple General Factors. \emph{Multivariate Behavioral Research, 58}(6), 1072–1089. \doi{10.1080/00273171.2023.2189571}
#'
#' Jiménez, M., Abad, F. J., Garcia-Garzon, E., Golino, H., Christensen, A. P., & Garrido, L. E. (2023). Dimensionality assessment in bifactor structures with multiple general factors: A network psychometrics approach. \emph{Psychological Methods}. Advance online publication. \doi{10.1037/met0000590}
#'
#' Yuan, K.-H., & Hayashi, K. (2003). Bootstrap approach to inference and power analysis based on three test statistics for covariance structure models. \emph{British Journal of Mathematical and Statistical Psychology, 56}(1), 93–110. \doi{10.1348/000711003321645368}
#'
#' @examples
#' set.seed(12)
#' sim <- simfactor(nfactors = 2, nitems = 3, correlations = 0.4,
#'                  misfit = 0)
#' common <- sim$lambda %*% sim$Phi %*% t(sim$lambda)
#' max(abs(sim$R - (common + sim$Psi)))
#' # Sample 200 continuous responses from the population model
#' responses <- matrix(rnorm(200 * 6), 200, 6) %*% chol(sim$R)
#' round(cor(responses)[1:3, 1:3], 2)
#'
#' @export
simfactor <- function(nfactors = 3, nitems = 4,
                      loadings = "medium", crossloadings = 0,
                      correlations_g = 0.3, correlations = 0,
                      estimator = "uls", fit = "rmsr", misfit = "close",
                      error_method = "cudeck", efa = FALSE,
                      ngenerals = 0, loadings_g = "medium",
                      pure = FALSE,
                      lambda = NULL, Phi = NULL, Psi = NULL) {

  estimator <- match.arg(estimator, c("uls", "minres", "ml"))
  fit <- match.arg(fit, c("rmsr", "raw", "cfi", "rmsea"))
  error_method <- match.arg(error_method, c("cudeck", "yuan"))
  generated <- is.null(lambda)
  if(generated) {
    counts <- c(nfactors, nitems, ngenerals)
    if(length(counts) != 3L || any(!is.finite(counts) | counts != floor(counts)) ||
       min(nfactors, nitems) < 1 || ngenerals < 0) stop("Invalid factor or item count.")
    loading_range <- function(x) {
      if(is.character(x)) x <- switch(x, low = c(.3, .5), medium = c(.4, .6), high = c(.5, .7))
      if(length(x) == 1L && is.numeric(x)) x <- rep(x, 2L)
      if(!is.numeric(x) || length(x) != 2L || any(!is.finite(x)) || x[1] > x[2])
        stop("Supply low, medium, high or an ordered numeric loading range.")
      x
    }
    group_range <- loading_range(loadings)
    general_range <- loading_range(loadings_g)
    if(abs(crossloadings) > .4) stop("Crossloadings are too large")
    if(pure && ngenerals == 0) stop("Pure general-factor items require a general factor.")
    if(pure && nitems == 1L && crossloadings != 0) stop("Pure and cross-loaded items must be distinct.")
    n_groups <- max(1L, ngenerals)*nfactors
    p <- n_groups*nitems
    q <- ngenerals+n_groups
    group <- rep(seq_len(n_groups), each = nitems)
    general <- rep(seq_len(max(1L, ngenerals)), each = nfactors*nitems)
  } else {
    if(!is.matrix(lambda) || !is.numeric(lambda) || !length(lambda) || any(!is.finite(lambda)))
      stop("lambda must be a finite numeric matrix.")
    p <- nrow(lambda)
    q <- ncol(lambda)
  }

  if(is.null(Phi)) {
    Phi <- matrix(correlations, q, q)
    if(generated && ngenerals > 0) {
      generals <- seq_len(ngenerals)
      Phi[generals, generals] <- correlations_g
      Phi[generals, -generals] <- Phi[-generals, generals] <- 0
    }
    diag(Phi) <- 1
  }
  if(!is.matrix(Phi) || !all(dim(Phi) == q) || !isSymmetric(unname(Phi)) ||
     any(!is.finite(Phi)) || any(diag(Phi) != 1) ||
     min(eigen(Phi, symmetric = TRUE, only.values = TRUE)$values) < -1e-10)
    stop("Phi must be a conformable factor correlation matrix.")

  diagonal_psi <- is.null(Psi)
  if(diagonal_psi) Psi <- matrix(0, p, p)
  if(!is.matrix(Psi) || !all(dim(Psi) == p) || any(!is.finite(Psi)))
    stop("Psi must be a conformable residual covariance matrix.")
  Psi <- (Psi + t(Psi))/2
  for(attempt in seq_len(100L)) {
    if(generated) {
      lambda <- matrix(0, p, q, dimnames = list(paste0("item", seq_len(p)),
                       c(if(ngenerals) paste0("G", seq_len(ngenerals)), paste0("S", seq_len(n_groups)))))
      lambda[cbind(seq_len(p), ngenerals+group)] <- stats::runif(p, group_range[1], group_range[2])
      if(ngenerals) {
        lambda[cbind(seq_len(p), general)] <- stats::runif(p, general_range[1], general_range[2])
      }
      if(pure) {
        rows <- (seq_len(n_groups)-1L)*nitems + floor(nitems/2) + 1L
        s <- cbind(rows, ngenerals+group[rows])
        g <- cbind(rows, general[rows])
        covariance <- Phi[cbind(g[, 2], s[, 2])]
        h2 <- lambda[g]^2 + lambda[s]^2 + 2*lambda[g]*lambda[s]*covariance
        lambda[g] <- ifelse(lambda[g] < 0, -1, 1)*sqrt(pmax(h2, 0))
        lambda[s] <- 0
      }
      if(crossloadings != 0 && nfactors > 1L) {
        rows <- seq.int(1L, p, by = nitems)
        # First item of each group also loads on the previous group of the same general factor.
        previous <- group[rows] - 1L
        first <- previous %% nfactors == 0L
        previous[first] <- previous[first] + nfactors
        columns <- ngenerals + previous
        main <- lambda[rows, , drop = FALSE]
        covariance <- main %*% Phi
        h2 <- rowSums(main * covariance)
        # Scale the original loadings to retain each communality after adding the cross-loading.
        linear <- crossloadings * covariance[cbind(seq_along(rows), columns)]
        discriminant <- linear^2 + h2*(h2-crossloadings^2)
        scale <- (sqrt(pmax(discriminant, 0))-linear)/h2
        if(any(discriminant < -1e-14 | !is.finite(scale) | scale < 0)) {
          if(attempt == 100L) stop("The cross-loadings exceed the available item communalities.")
          next
        }
        lambda[rows, ] <- main * scale
        lambda[cbind(rows, columns)] <- crossloadings
      }
    }
    common <- tcrossprod(lambda %*% Phi, lambda)
    uniquenesses <- 1 - diag(common)
    diag(Psi) <- uniquenesses
    if(all(uniquenesses >= 0) && (diagonal_psi ||
       min(eigen(Psi, symmetric = TRUE, only.values = TRUE)$values) >= -1e-10)) break
    if(!generated || attempt == 100L) stop("The loadings and covariances produce invalid residual variances or covariances.")
  }
  R <- common + Psi
  diag(R) <- 1
  delta <- 0

  # Add population error to the population model correlation matrix:

  exact <- misfit %in% c(0, "zero") || (fit == "cfi" && identical(misfit, 1))
  if(!exact) {

    if(error_method == "cudeck") {

      cudeck_ <- cudeck(R = R, lambda = lambda, Phi = Phi, Psi = Psi,
                        fit = fit, misfit = misfit, efa = efa,
                        estimator = estimator)
      R_error <- cudeck_$R_error
      delta <- cudeck_$delta
      misfit <- cudeck_$misfit

    } else if(error_method == "yuan") {

      yuan_ <- yuan(R = R, lambda = lambda, Phi = Phi, Psi = Psi,
                    fit = fit, misfit = misfit,
                    estimator = estimator, efa = efa)
      R_error <- yuan_$R_error
      delta <- yuan_$delta
      misfit <- yuan_$misfit

    }

  } else {

    R_error <- R

  }

  return( list(lambda = lambda, Phi = Phi, Psi = Psi,
               uniquenesses = uniquenesses,
               R = R, R_error = R_error, fit = fit, delta = delta,
               misfit = misfit) )

}
