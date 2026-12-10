#' Six annual assessments of adolescent empathy
#'
#' Simulated longitudinal data for 467 adolescents. Each row represents one
#' adolescent, with one score per subscale at each of six annual assessments.
#'
#' @format A data frame with 467 rows and 13 variables:
#' \describe{
#'   \item{ec1, ec2, ec3, ec4, ec5, ec6}{Empathic concern subscale means at waves 1 through 6.}
#'   \item{pt1, pt2, pt3, pt4, pt5, pt6}{Perspective taking subscale means at waves 1 through 6.}
#'   \item{sex}{Sex, recorded as a factor with levels F and M.}
#' }
#' @source The \code{empathy} dataset in \pkg{tidySEM}, based on Van Lissa
#'   et al. (2014), \doi{10.1007/s10964-014-0152-5}.
#' @examples
#' colMeans(empathy[paste0("ec", 1:6)])
#' cor(empathy$ec1, empathy$ec6)
"empathy"
