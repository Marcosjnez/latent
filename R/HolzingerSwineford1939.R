#' Nine cognitive tests in two schools
#'
#' Test scores of seventh- and eighth-grade pupils in the Pasteur and
#' Grant-White schools. The nine tests are commonly used to illustrate a
#' three-factor model for visual ability, verbal ability and processing speed.
#'
#' @format A data frame with 301 rows and 15 variables:
#' \describe{
#'   \item{id}{Student identifier.}
#'   \item{sex, school, grade}{Sex, school, and grade level.}
#'   \item{ageyr, agemo}{Age in years and additional months.}
#'   \item{x1, x2, x3, x4, x5, x6, x7, x8, x9}{Scores on the nine cognitive tests.}
#' }
#' @source The \code{HolzingerSwineford1939} data distributed with \pkg{lavaan},
#'   from the study by Holzinger and Swineford (1939).
#' @examples
#' table(HolzingerSwineford1939$school)
#' cor(HolzingerSwineford1939[c("x1", "x2", "x3")])
"HolzingerSwineford1939"
