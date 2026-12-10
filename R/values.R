#' Four binary indicators of universalistic and particularistic values
#'
#' Responses of 216 people to four questions on social values. The binary
#' indicators are suitable for latent class or tetrachoric correlation examples.
#'
#' @format A data frame with 216 rows and four variables:
#' \describe{
#'   \item{A, B, C, D}{Responses to the four items, each coded 1 or 2.}
#' }
#' @source The \code{values} data distributed with \pkg{poLCA}.
#' @examples
#' with(values, table(A, B))
#' colMeans(values == 2)
"values"
