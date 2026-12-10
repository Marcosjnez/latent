#' HEXACO personality items and scale scores from five samples
#'
#' Personality item responses and scale scores from the industry, mooc, fire,
#' student and dutch samples. One row represents one respondent.
#'
#' @format A data frame with 28,143 rows and 136 variables from five samples.
#' The first four columns are \code{sample}, \code{studyid}, \code{age} and
#' \code{female}. The study identifier names the source study. Age and the
#' female indicator are entirely missing in this version. Columns 5 to 104
#' contain the 100 HEXACO items. The remaining columns contain an intelligence
#' variable, facet scores and domain scores.
#' @source The HEXACO project data at \url{https://osf.io/72zp3/}.
#'
#' @examples
#' table(hexaco$sample)
#' fear_items <- c("hexemfea146", "hexemfea170", "hexemfea74", "hexemfea2")
#' mooc <- hexaco[hexaco$sample == "mooc", fear_items]
#' colMeans(mooc, na.rm = TRUE)
"hexaco"
