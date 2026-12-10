#' Measurement models for discrete and continuous latent variables
#'
#' A latent variable explains associations among observed responses. In a latent
#' class model it indexes a finite set of response distributions. In a factor
#' model it is continuous and its loadings describe how the observed variables
#' covary. The fitting functions share methods for inspecting estimates, model
#' fit and uncertainty.
#'
#' @section Choosing a model:
#' \itemize{
#' \item \code{\link{lca}} fits latent class and profile models. For an
#' independent observation, the likelihood is
#' \eqn{p(y)=\sum_{k=1}^K \pi_k p(y\mid Z=k)}{p(y) = sum_k pi[k] p(y | Z=k)}.
#' Class probabilities sum to one. Supply \code{id} and \code{time} for a
#' hidden Markov model, where latent states are connected by transition
#' probabilities. The \code{transition} formula can make these probabilities
#' depend on predictors.
#' \item \code{\link{lcfa}} fits a specified factor model. With loading matrix
#' \eqn{\Lambda}{Lambda}, factor covariance \eqn{\Phi}{Phi} and residual
#' covariance \eqn{\Theta}{Theta}, the implied observed covariance is
#' \eqn{\Lambda\Phi\Lambda^\top+\Theta}{Lambda Phi Lambda' + Theta}.
#' \code{\link{lefa}} estimates an exploratory loading pattern and
#' \code{\link{lrotate}} rotates a solution. Use \code{\link{latscores}}
#' to predict individual factor scores from a fitted model.
#' \item \code{\link{lmean}}, \code{\link{lpearson}} and \code{\link{lmvnorm}}
#' estimate means, Pearson moments and Gaussian means and covariances.
#' \code{\link{lpoly}} estimates ordinal thresholds and polychoric correlations.
#' \code{\link{lyule}} estimates associations between binary indicators.
#' \code{\link{pois_reg}} fits log-linear models for counts.
#' }
#'
#' @section Reading a fit:
#' Use \code{\link{latInspect}} for fitted model quantities and
#' \code{\link{getfit}} for fit statistics available for the model. The
#' \code{\link[stats]{vcov}} and \code{\link{se}} methods give sampling
#' uncertainty. The \code{\link{jacobian}} method relates transformed
#' quantities to their inputs, and \code{\link{hessian}} describes the
#' curvature of the fitted objective. For uncertainty carried between fits,
#' see \code{\link{se.multistep}} and \code{\link{se.multistage}}.
#'
#' @examples
#' fit <- lcfa(data = HolzingerSwineford1939,
#'             model = "visual =~ x1 + x2 + x3 + x4")
#' latInspect(fit, "lambda")
#' latInspect(fit, "parameter_table")
#'
"_PACKAGE"
