#' Attitudes toward survey participation in the 1982 General Social Survey
#'
#' Interview responses and respondent characteristics from the 1982 General
#' Social Survey. This version has four categorical interview indicators and
#' additional demographic variables.
#'
#' @format A data frame with 1,644 rows and 10 variables:
#' \describe{
#'   \item{ID}{Respondent identifier.}
#'   \item{ACCURACY, COOPERAT, UNDERSTA, PURPOSE}{Interview items on accuracy,
#'     cooperation, understanding and purpose. \code{PURPOSE} includes explicit
#'     response levels \code{"NAP"}, \code{"DK"} and \code{"NA"}.}
#'   \item{RACE, SEX, EDUCR, MARITAL, AGE}{Race, sex, education category, marital status, and age.}
#' }
#' @source General Social Survey, 1982, NORC at the University of Chicago.
#' @examples
#' with(gss82, table(COOPERAT, UNDERSTA))
#' levels(gss82$PURPOSE)
"gss82"
