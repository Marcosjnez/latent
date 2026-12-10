#' Additional datasets for latent variable models
#'
#' Individual survey and achievement records and summary statistics for
#' multitrait-multimethod analyses.
#'
#' @name latent-data
#' @aliases ESS_datLCA hs_academic icases mtmm
#' @docType data
#' @keywords datasets
#' @usage
#' ESS_datLCA
#' hs_academic
#' icases
#' mtmm
#' @format \describe{
#'   \item{\code{ESS_datLCA}}{A data frame of 18,060 European Social Survey
#'     respondents. The first eight columns are political participation
#'     indicators coded 1 or 2. The remaining columns give gender
#'     (\code{gndr}), age (\code{agea}) and country (\code{cntry}).}
#'   \item{\code{hs_academic}}{A data frame of 500 students with four binary
#'     school history indicators (\code{hm}, \code{he}, \code{voc},
#'     \code{nocol}) and achievement scores (\code{ach9} through
#'     \code{ach12}) for grades 9 through 12.}
#'   \item{\code{icases}}{A data frame of 28,143 respondents with 136 variables
#'     from the five HEXACO samples. The \code{sample} column is a character
#'     vector. See \code{\link{hexaco}} for the item and scale layout.}
#'   \item{\code{mtmm}}{A list of summaries for \code{ABCD}, \code{HBN},
#'     \code{NICHD_Grade6} and \code{NICHD_Age15}. Each entry contains
#'     variable-specific sample sizes (\code{N}), means (\code{Mean}),
#'     standard deviations (\code{SD}), a correlation matrix (\code{R}) and
#'     a covariance matrix (\code{S}).}
#' }
#' @examples
#' table(ESS_datLCA$cntry)
#' colMeans(hs_academic[paste0("ach", 9:12)], na.rm = TRUE)
#' table(icases$sample)
#' mtmm$ABCD$R[1:3, 1:3]
NULL
